"""A third data source: IQ-TREE random trees + Sailfish/msasim alignments.

    iqtree -r N -rlen MIN MEAN MAX   ->  <name>/newick/random_tree_0001.nwk
    msasim JC + Gamma, no indels     ->  <name>/fasta/random_tree_0001.fasta

That layout is the whole integration: ``real_datasets.list_datasets`` claims any directory
holding both a ``fasta/`` and a ``newick/`` and pairs them by stem, so what is written here
is read by ``RealLoader`` and swept by the code the downloaded datasets already use.

**Indels are off by default and that is load-bearing.** ``JC_similarity_matrix`` takes its
alphabet size from the data (``spectraltree/similarities.py:39``), so one gap character
makes k=5 and the correction is wrong. At zero rates msasim takes an explicit no-indel
path (``msasim/protocol.py:43``) and every sequence is exactly ``root_seq_size`` long over
{A,C,G,T}. ``scripts/generate_dataset.py`` is the CLI and the gatekeeper for that.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
from typing import Callable, Dict, List, Optional, Tuple

# IQ-TREE 3 dropped ``-r`` from ``-h`` in favour of AliSim's ``-t RANDOM{model,n}``, but
# the old flag still generates a Yule-Harding tree and still honours ``-rlen`` (verified on
# 3.1.4). AliSim would insist on simulating an alignment too, which is msasim's job here.
IQTREE_CANDIDATES = ("iqtree3", "iqtree2", "iqtree")
# Trees IQ-TREE draws, and trees our own builders draw. Both routes get the SAME msasim
# JC+Gamma alignment afterwards, so a set of configs over these models differs in the
# topology and in nothing else.
IQTREE_MODELS = ("yh", "bd")
# "bd_ultra" is ours, straight from dendropy: ULTRAMETRIC, an exact taxon count, and
# seeded locally. "birth_death" is spectraltree's wrapper and is neither of the first two
# (see the guard in _make_insilico_tree) -- it stays only because older runs name it.
INSILICO_MODELS = ("kingman", "kingman_mean", "birth_death", "bd_ultra",
                   "lopsided", "balanced_binary")
ULTRAMETRIC_MODELS = ("bd_ultra", "kingman", "kingman_mean")
TREE_MODELS = IQTREE_MODELS + INSILICO_MODELS

STEM_FMT = "random_tree_{:04d}"


@dataclass(frozen=True)
class SailfishSpec:
    """Everything that changes the trees or the alignments, and nothing else.

    Every field lands in the dataset name or in ``manifest.json``, because two generations
    that differ in any of them must not share a screen cache -- the same reasoning as
    :func:`src.runners.generated_source.source_name`.
    """

    n_taxa: int
    n_trees: int = 10
    root_seq_size: int = 1000
    rlen: Tuple[float, float, float] = (0.001, 0.1, 0.5)
    gamma_alpha: float = 1.0
    gamma_categories: int = 4
    insertion_rate: float = 0.0
    deletion_rate: float = 0.0
    zipf_alpha: float = 1.7
    zipf_maxlen: int = 50
    # "yh" = IQ-TREE's Yule-Harding random tree (``-r``), "bd" = a birth-death tree
    # through AliSim's ``RANDOM{bd{birth/death},n}``. Both honour ``rlen``, so the two
    # populations differ in topology model and in nothing else.
    tree_model: str = "yh"
    bd_rates: Tuple[float, float] = (0.1, 0.05)
    # For the INSILICO_MODELS: the builder's own parameters (pop_size, birth_rate,
    # death_rate, edge_length) and the factor their branch lengths are multiplied by
    # before msasim reads them -- a coalescent tree's lengths are in coalescent units,
    # msasim wants substitutions per site. ``rlen`` is IQ-TREE's knob and does not
    # apply to these.
    tree_params: Dict[str, float] = field(default_factory=dict)
    mutation_rate: float = 0.1
    # Only for an ULTRAMETRIC model: rescale the tree so root-to-tip is exactly this,
    # instead of multiplying by ``mutation_rate``. A birth-death tree's height grows with
    # the death rate (measured 5.73 / 6.62 / 10.53 at b=0.5, d=0 / 0.25 / 0.4), so two
    # rate settings are not comparable in divergence until one of them is pinned.
    tree_height: float = 0.0
    tree_seed_base: int = 1000
    msa_seed_base: int = 90000
    iqtree_bin: Optional[str] = None
    # Rejection-sampled to the eta buckets rather than drawn blind. It belongs in the
    # name because such a population is CONDITIONED: sharing a name -- and so a screen
    # cache -- with an unconditioned one would mix two different distributions.
    pooled: bool = False
    # WHICH operator's eta the pool was conditioned on. It belongs in the name for the
    # same reason ``pooled`` does: trees accepted on L(S)'s eta and trees accepted on
    # L_sym's eta are two different populations, and a dataset that mixes them is one
    # the name cannot describe. None/"S" keeps the plain ``_buckets`` every dataset on
    # disk carries.
    bucket_arm: Optional[str] = None

    def __post_init__(self):
        if self.n_taxa < 4:
            raise ValueError(f"n_taxa must be >= 4, got {self.n_taxa}")
        if self.n_trees < 1:
            raise ValueError(f"n_trees must be >= 1, got {self.n_trees}")
        if self.root_seq_size < 1:
            raise ValueError(f"root_seq_size must be >= 1, got {self.root_seq_size}")
        lo, mean, hi = self.rlen
        if not lo <= mean <= hi:
            raise ValueError(f"rlen must be (min <= mean <= max), got {self.rlen}")
        if min(self.insertion_rate, self.deletion_rate) < 0:
            raise ValueError("indel rates must be non-negative")
        if self.gamma_categories < 1:
            raise ValueError("gamma_categories must be >= 1")
        if self.tree_model not in TREE_MODELS:
            raise ValueError(f"tree_model must be one of {TREE_MODELS}, "
                             f"got {self.tree_model!r}")
        birth, death = self.bd_rates
        if birth <= 0 or death < 0 or death >= birth:
            raise ValueError("bd_rates must be (birth > death >= 0), got "
                             f"{self.bd_rates}")

    @property
    def has_indels(self) -> bool:
        return bool(self.insertion_rate or self.deletion_rate)

    @property
    def name(self) -> str:
        """Dataset directory name -- the parameters that make two runs incomparable."""
        # "yule" is spelled out for the Yule-Harding default because every dataset on
        # disk is named that way; a second model gets its own tag and its own rates, so
        # the two cannot share a screen cache.
        if self.tree_model == "bd":
            birth, death = self.bd_rates
            model = f"bd{birth:g}-{death:g}"
        elif self.tree_model in INSILICO_MODELS:
            # the builder's parameters are part of the tree, so they are part of the name
            args = "".join(f"{k[0]}{v:g}" for k, v in sorted(self.tree_params.items()))
            # the branch-length scale is part of the tree: either the mutation rate the
            # lengths were multiplied by, or the root-to-tip height they were pinned to
            scale = (f"h{self.tree_height:g}" if self.tree_height > 0
                     else f"mu{self.mutation_rate:g}")
            model = f"{self.tree_model}{args}_{scale}"
        else:
            model = "yule"
        parts = [f"sailfish_{model}_n{self.n_taxa}",
                 f"L{self.root_seq_size}",
                 f"g{self.gamma_alpha:g}x{self.gamma_categories}"]
        if self.has_indels:
            parts.append(f"indel{self.insertion_rate:g}-{self.deletion_rate:g}")
        if self.pooled:
            arm = self.bucket_arm
            parts.append("buckets" if arm in (None, "S") else f"buckets{arm}")
        return "_".join(parts)

    def stems(self) -> List[str]:
        return [STEM_FMT.format(i) for i in range(1, self.n_trees + 1)]

    def seeds_for(self, index: int) -> Tuple[int, int]:
        """The ``(tree, msa)`` seed pair the blind path uses for tree ``index``."""
        return self.tree_seed_base + index, self.msa_seed_base + index


def find_iqtree(spec: SailfishSpec) -> str:
    """The IQ-TREE binary to shell out to, or a message naming how to get one."""
    if spec.iqtree_bin:
        # shutil.which does NOT expand ~ or $VARS, so a perfectly good path written the
        # way everyone writes it ("~/iqtree-3.1.4-Linux-intel/bin/iqtree3") would be
        # reported as "not found". Expand before looking, and hand back the expanded
        # form so the subprocess gets something it can execute.
        cand = os.path.expanduser(os.path.expandvars(str(spec.iqtree_bin)))
        if shutil.which(cand) is None:
            extra = ("" if cand == str(spec.iqtree_bin) else f" (expanded to {cand!r})")
            raise FileNotFoundError(
                f"iqtree binary not found: {spec.iqtree_bin!r}{extra}")
        return cand
    for cand in IQTREE_CANDIDATES:
        if shutil.which(cand):
            return cand
    raise FileNotFoundError(
        "no IQ-TREE binary on PATH (looked for " + ", ".join(IQTREE_CANDIDATES) +
        "). Install one with `brew install iqtree3`, or pass iqtree_bin=.")


def iqtree_version(binary: str) -> str:
    out = subprocess.run([binary, "--version"], capture_output=True, text=True)
    first = (out.stdout or out.stderr).strip().splitlines()
    return first[0] if first else binary


def preflight(spec: Optional["SailfishSpec"] = None) -> List[str]:
    """What is missing before a run can start, as actionable lines (empty = ready).

    Checked up front rather than discovered per attempt: ``attempt`` catches its own
    exceptions so one bad seed cannot end a run, which means a missing ``msasim`` would
    not raise -- it would quietly fail every one of ``--max-attempts`` tries and report
    an empty dataset after burning the whole job.
    """
    problems: List[str] = []
    try:
        import msasim                                      # noqa: F401
    except ImportError:
        problems.append("msasim is not installed   ->  pip install msasim "
                        "(wheels exist for macOS arm64 and manylinux x86_64)")
    if (spec or SailfishSpec(n_taxa=4)).tree_model in INSILICO_MODELS:
        return problems          # our own builders draw the tree; nothing external
    try:
        find_iqtree(spec or SailfishSpec(n_taxa=4))
    except FileNotFoundError as exc:
        problems.append(f"{exc}\n      on a cluster: `module load iqtree` or a conda "
                        f"env, then pass --iqtree-bin")
    return problems


def msasim_version() -> str:
    """msasim exposes no ``__version__``; the installed distribution's metadata does."""
    from importlib.metadata import PackageNotFoundError, version
    try:
        return version("msasim")
    except PackageNotFoundError:
        return "unknown"


def make_tree(spec: SailfishSpec, seed: int, stem: str, newick_dir: Path,
              binary: Optional[str] = None) -> Path:
    """One random Yule-Harding tree with ``-rlen`` branch lengths.

    ``seed`` and ``stem`` are separate arguments because rejection sampling needs them to
    be: the seed advances on every *attempt*, while the name is only chosen once a tree is
    *accepted*. The blind path passes ``spec.seeds_for(index)`` and the index's stem, which
    is what it always did.
    """
    binary = binary or find_iqtree(spec)
    newick_dir.mkdir(parents=True, exist_ok=True)
    dest = newick_dir / f"{stem}.nwk"
    lo, mean, hi = spec.rlen
    rlen = ["-rlen", f"{lo:g}", f"{mean:g}", f"{hi:g}"]

    if spec.tree_model in INSILICO_MODELS:
        return _make_insilico_tree(spec, seed, dest)
    if spec.tree_model == "bd":
        return _make_bd_tree(spec, seed, stem, dest, binary, rlen)

    proc = subprocess.run(
        [binary, "-redo", "-r", str(spec.n_taxa), *rlen,
         "-seed", str(int(seed)), str(dest)],
        capture_output=True, text=True)
    # iqtree leaves a sibling .log next to the tree; it is not a newick and nothing reads it
    log = dest.with_suffix(".nwk.log")
    if log.exists():
        log.unlink()
    if proc.returncode != 0 or not dest.exists() or dest.stat().st_size == 0:
        raise RuntimeError(
            f"iqtree failed for {stem} at seed {seed} (exit {proc.returncode}):\n"
            f"{(proc.stderr or proc.stdout)[-2000:]}")
    return dest


def _make_insilico_tree(spec: SailfishSpec, seed: int, dest: Path) -> Path:
    """One tree from our own builders (``src/models/tree_models.py``), as a newick file.

    The alignment is msasim's either way, so the only difference between this and the
    IQ-TREE route is who draws the topology -- which is the whole point of running a set
    of configs over tree models.

    Branch lengths are multiplied by ``mutation_rate``: a coalescent tree's lengths are
    in coalescent units and msasim reads substitutions per site. The old in-process
    route applied the same factor inside its own sequence simulation.

    dendropy's draws use their own global RNG, so the seed is set globally here and the
    accepted tree is kept as a FILE -- which is what makes a rejection-sampled tree
    reproducible at all.
    """
    import random

    random.seed(int(seed))
    np.random.seed(int(seed) % (2 ** 32))
    if spec.tree_model == "bd_ultra":
        tree = _dendropy_bd_ultrametric(spec, seed)
    else:
        from .tree_models import get_tree_factory
        factory = get_tree_factory(spec.tree_model,
                                   dict(spec.tree_params, num_taxa=spec.n_taxa))
        tree = factory()

    scale = spec.mutation_rate
    if spec.tree_height > 0:
        if spec.tree_model not in ULTRAMETRIC_MODELS:
            raise ValueError(f"tree_height only means something on an ultrametric tree; "
                             f"{spec.tree_model!r} is not one of {ULTRAMETRIC_MODELS}")
        depth = max(leaf.distance_from_root() for leaf in tree.leaf_node_iter())
        if depth <= 0:
            raise RuntimeError(f"{spec.tree_model} produced a zero-height tree")
        scale = spec.tree_height / depth
    for edge in tree.preorder_edge_iter():
        if edge.length is not None:
            edge.length = float(edge.length) * scale
    tree.write(path=str(dest), schema="newick", suppress_rooting=True,
               unquoted_underscores=True)
    got = _leaf_count(dest)
    if got != spec.n_taxa:
        extra = ""
        if spec.tree_model == "birth_death" and got < spec.n_taxa:
            # spectraltree asks dendropy for num_TOTAL_tips, which counts the extinct
            # lineages too, so a non-zero death rate leaves fewer LIVE taxa than asked
            # (measured 45, 63 and 72 of 120 at death 0.25). That is paper-backing code
            # and not ours to change, and AliSim's birth-death gives an exact count with
            # the rates honoured -- which is why no config uses this model.
            extra = (" -- the builder counts extinct tips, so a death rate loses taxa; "
                     "use tree_model='bd' (IQ-TREE) for birth-death")
        raise RuntimeError(f"{spec.tree_model} produced {got} leaves, "
                           f"wanted {spec.n_taxa}{extra}")
    return dest


def _dendropy_bd_ultrametric(spec: SailfishSpec, seed: int):
    """An ULTRAMETRIC birth-death tree with exactly ``n_taxa`` live taxa.

    dendropy's own sampler, asked for ``num_extant_tips`` and told to drop the extinct
    lineages: the survivors are then all contemporaneous, so every leaf sits the same
    distance from the root (measured spread 3e-15 at m=40 for death rates 0, 0.25 and
    0.4, with the count exact at every one).

    ``spectraltree.unrooted_birth_death_tree`` can do neither: it asks for
    ``num_total_tips``, which counts the extinct lineages, so a death rate loses taxa.
    Seeded locally through ``rng=`` as well, so this tree does not depend on the global
    RNG the way dendropy's Kingman draw does.
    """
    import random as _random

    import dendropy
    from dendropy.model import birthdeath

    params = spec.tree_params
    birth = float(params.get("birth_rate", 0.5))
    death = float(params.get("death_rate", 0.25))
    if birth <= 0 or death < 0 or death >= birth:
        raise ValueError(f"bd_ultra needs birth > death >= 0, got {birth} / {death}")
    namespace = dendropy.TaxonNamespace([f"T{i}" for i in range(1, spec.n_taxa + 1)])
    return birthdeath.birth_death_tree(
        birth_rate=birth, death_rate=death, num_extant_tips=int(spec.n_taxa),
        taxon_namespace=namespace, rng=_random.Random(int(seed)),
        is_retain_extinct_tips=False)


def _leaf_count(path: Path) -> int:
    """Leaves in a one-line newick, or 0 if it is not one.

    Enough to decide whether a tree file is complete, without importing dendropy into
    the generator: ``make_tree`` runs once per rejection-sampling attempt.
    """
    try:
        text = path.read_text().strip()
    except OSError:
        return 0
    if not text.endswith(";") or "(" not in text:
        return 0
    return text.count(",") + 1


def _make_bd_tree(spec: SailfishSpec, seed: int, stem: str, dest: Path,
                  binary: str, rlen: List[str]) -> Path:
    """A birth-death tree, through AliSim's ``RANDOM{bd{birth/death},n}``.

    ``-r`` builds Yule-Harding trees and nothing else, so a birth-death topology has to
    come from AliSim's tree generator -- which insists on simulating an alignment after
    writing the tree, and on IQ-TREE 3.1.4 that stage SEGFAULTS (measured on macOS, for
    ``bd`` and for ``yh`` alike, i.e. it is the alignment stage, not the model). The tree
    is already written and complete when it happens -- 30-leaf trees parse, branch
    lengths honour ``-rlen``, and the same seed gives the same tree -- so the exit code
    cannot be the test here. The leaf count is: a short alignment is asked for to keep
    that stage cheap, the tree is validated, and the alignment msasim will replace is
    deleted. If the tree is NOT there or not complete, this raises with the output.
    """
    prefix = dest.with_suffix("")          # iqtree appends its own suffixes
    birth, death = spec.bd_rates
    proc = subprocess.run(
        [binary, "-redo", "--alisim", str(prefix),
         "-t", f"RANDOM{{bd{{{birth:g}/{death:g}}},{spec.n_taxa}}}",
         *rlen, "-m", "JC", "--length", "1", "-seed", str(int(seed))],
        capture_output=True, text=True)

    produced = prefix.with_suffix(".treefile")
    leaves = _leaf_count(produced)
    for junk in (prefix.with_suffix(".phy"), prefix.with_suffix(".fa"),
                 prefix.with_suffix(".treefile.log"), prefix.with_suffix(".log"),
                 prefix.with_suffix(".ckp.gz")):
        if junk.exists():
            junk.unlink()
    if leaves != spec.n_taxa:
        if produced.exists():
            produced.unlink()
        raise RuntimeError(
            f"iqtree produced no usable birth-death tree for {stem} at seed {seed} "
            f"(exit {proc.returncode}, {leaves} leaves, wanted {spec.n_taxa}):\n"
            f"{(proc.stderr or proc.stdout)[-2000:]}")
    produced.replace(dest)
    return dest


def make_msa(spec: SailfishSpec, tree_path: Path, seed: int, fasta_dir: Path) -> Path:
    """One alignment on ``tree_path``: JC + Gamma, indels per the spec (zero by default).

    In-process rather than a subprocess -- msasim is a Python package, which is what lets
    this drop the environment-activation half of the cluster scripts entirely.
    """
    from msasim import (ALPHABET_CODES, MODEL_CODES, ReplacementModelSpec,
                        SimProtocol, Simulator, SiteRateModelSpec, ZipfDistribution)

    fasta_dir.mkdir(parents=True, exist_ok=True)
    dest = fasta_dir / f"{tree_path.stem}.fasta"

    protocol = SimProtocol(
        tree=str(tree_path),
        root_seq_size=spec.root_seq_size,
        insertion_rate=spec.insertion_rate,
        deletion_rate=spec.deletion_rate,
        insertion_dist=ZipfDistribution(spec.zipf_alpha, spec.zipf_maxlen),
        deletion_dist=ZipfDistribution(spec.zipf_alpha, spec.zipf_maxlen),
        seed=int(seed),
    )
    replacement = ReplacementModelSpec(
        model=MODEL_CODES.NUCJC,
        alphabet=ALPHABET_CODES.DNA,
        site_rate_model=SiteRateModelSpec(gamma_alpha=spec.gamma_alpha,
                                          gamma_categories=spec.gamma_categories),
    )
    Simulator(protocol, replacement_model=replacement)().write_msa(str(dest))

    if not dest.exists() or dest.stat().st_size == 0:
        raise RuntimeError(f"msasim wrote no alignment for {tree_path.name}")
    return dest


def _done(newick_dir: Path, fasta_dir: Path, stem: str) -> bool:
    nwk, fa = newick_dir / f"{stem}.nwk", fasta_dir / f"{stem}.fasta"
    return (nwk.exists() and nwk.stat().st_size > 0
            and fa.exists() and fa.stat().st_size > 0)


def generate(spec: SailfishSpec, out_root: Path, name: Optional[str] = None,
             log: Callable[[str], None] = print) -> Path:
    """Write ``<out_root>/<name>/{fasta,newick}`` and its manifest; return the directory.

    Resumable: an index whose tree and alignment are both already on disk is skipped, so an
    interrupted generation is finished by re-running the same command.
    """
    binary = find_iqtree(spec)
    dataset = Path(out_root) / (name or spec.name)
    newick_dir, fasta_dir = dataset / "newick", dataset / "fasta"
    started = time.time()

    log(f"iqtree : {iqtree_version(binary)}")
    log(f"msasim : {msasim_version()}")
    log(f"into   : {dataset}")

    built = skipped = 0
    for i in range(1, spec.n_trees + 1):
        stem = STEM_FMT.format(i)
        if _done(newick_dir, fasta_dir, stem):
            skipped += 1
            log(f"  {stem}  (already on disk)")
            continue
        t0 = time.time()
        tree_seed, msa_seed = spec.seeds_for(i)
        tree = make_tree(spec, tree_seed, stem, newick_dir, binary)
        make_msa(spec, tree, msa_seed, fasta_dir)
        built += 1
        log(f"  {stem}  {time.time() - t0:5.1f}s")

    write_manifest(dataset, spec, binary, elapsed=time.time() - started)
    log(f"done   : {built} built, {skipped} already there, "
        f"{time.time() - started:.1f}s")
    return dataset


def write_manifest(dataset: Path, spec: SailfishSpec, binary: str,
                   elapsed: float = 0.0, fill: Optional[dict] = None) -> Path:
    """Record every parameter beside the data, so a dataset explains itself later.

    ``fill`` carries the rejection-sampling terms when there were any. Its ``last_seed``
    is what a resumed run continues from, and its presence is how a reader -- or a later
    run -- knows this population is conditioned on eta rather than drawn blind.
    """
    dest = dataset / "manifest.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    body = {
        "generator": "sailfish_sim",
        "spec": asdict(spec),
        "iqtree": iqtree_version(binary),
        "iqtree_bin": binary,
        "msasim": msasim_version(),
        "written": time.strftime("%Y-%m-%d %H:%M:%S"),
        "elapsed_sec": round(elapsed, 1),
    }
    if fill:
        body["fill"] = fill
    dest.write_text(json.dumps(body, indent=2, default=str) + "\n")
    return dest
