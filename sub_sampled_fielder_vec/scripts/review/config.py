"""Which manuscript the review machinery looks at.

Two trees, same pattern as before: BASELINE is frozen and never edited, WORKING is the
copy that receives approved items, so `diff baseline/sections working/sections` is the
whole reviewed delta. Changing version is a one-line edit here.
"""

from __future__ import annotations

from pathlib import Path

BASELINE = "v10.5"
WORKING = "v11"

REPO_ROOT = Path(__file__).resolve().parents[2]      # sub_sampled_fielder_vec
OVERLEAFS = REPO_ROOT / "docs" / "overleafs"


def version_dir(name: str) -> Path:
    return OVERLEAFS / name


def master(version: str | Path) -> Path:
    """The one thesis_*.tex in a version directory.

    Discovered rather than named, because the file is thesis_v10_5.tex in one tree and
    thesis_v11.tex in the other and nothing good comes of hardcoding either.
    """
    d = version if isinstance(version, Path) else version_dir(version)
    hits = sorted(p for p in d.glob("thesis_*.tex") if not p.name.endswith(".bak"))
    if not hits:
        raise FileNotFoundError(f"no thesis_*.tex in {d}")
    return hits[0]


def sections(version: str | Path) -> Path:
    d = version if isinstance(version, Path) else version_dir(version)
    return d / "sections"


def sibling(version: str | Path, suffix: str) -> Path:
    """The master's companion file: .aux, .log, .pdf, .synctex.gz."""
    m = master(version)
    return m.with_suffix(suffix) if suffix.startswith(".") else m.parent / (m.stem + suffix)


BASELINE_DIR = version_dir(BASELINE)
WORKING_DIR = version_dir(WORKING)
