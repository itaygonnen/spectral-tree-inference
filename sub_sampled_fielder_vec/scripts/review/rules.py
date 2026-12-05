"""The review rules, each one generalised from a note the professor actually wrote.

A rule PROPOSES. It never files an item on its own: this project has already seen two of
three highest-severity tool findings be the tool's own bug, and four of six de-AI flags be
false. Every rule therefore returns evidence a human can check in seconds, and the item's
`Verified` line is still earned by reading.

  R1 usage          "do we use proposition 2?"
  R2 provenance     "Lemma 3: not clear where we got E_L < Delta lambda"
  R3 hygiene        "Lemma 5: why the messy inequality in the middle?"
  R4 interpretation "Remark after Theorem 2: the meaning, the dependence on eta"
"""

from __future__ import annotations

import argparse
import re
import statistics
import sys

from . import config, deps, numbers

GOVERNING = r"\eta"          # the parameter the paper turns on
CONDITION_RE = re.compile(r"\b(provided|assume|assuming|suppose|whenever|if)\b", re.I)
CONSEQUENCE_RE = re.compile(
    r"\b(therefore|hence|so that|means that|in other words|that is|consequently|"
    r"up to|order|asymptotic|regime|compared|sub-?linear|grows|scales)\b", re.I)
# \b after "le" fails on `\le2`, which LaTeX writes constantly -- a digit is a word
# character, so the boundary is not there. Guard against LETTERS instead, which is what
# actually distinguishes \le from \leq.
_NOT_ALPHA = r"(?![A-Za-z])"
RELATION_RE = re.compile("|".join([
    r"\\leq" + _NOT_ALPHA, r"\\le" + _NOT_ALPHA, r"\\lesssim" + _NOT_ALPHA,
    r"\\geq" + _NOT_ALPHA, r"\\ge" + _NOT_ALPHA, r"\\gtrsim" + _NOT_ALPHA,
    r"\\approx" + _NOT_ALPHA, r"<", r">", r"="]))
BOUND_RE = re.compile("|".join([
    r"\\leq" + _NOT_ALPHA, r"\\le" + _NOT_ALPHA, r"\\lesssim" + _NOT_ALPHA,
    r"\\geq" + _NOT_ALPHA, r"\\ge" + _NOT_ALPHA, r"\\gtrsim" + _NOT_ALPHA]))
# a parameter range (\delta>0, p \ge C_0 log m/m) is a hypothesis, not a bound the
# statement asserts, so it does not count towards "how many bounds does this state?"
PARAM_RANGE_RE = re.compile(r"^\s*\\?[A-Za-z]\w*\s*(?:\\[gl]e[q]?(?![A-Za-z])|[<>])")
DISPLAY_RE = re.compile(r"\\begin\{(?:equation|align|gather|multline)\*?\}|\\\[")
MACRO_RE = re.compile(r"\\([A-Za-z]{2,})")
PLACEHOLDER_RE = re.compile(r"lemma \?|\?\?|\bTODO\b|\bTBD\b|\\textcolor|\(Remark[^)]*\)", re.I)


def _words(tex: str) -> int:
    """Words outside maths -- a statement's prose length, not its symbol count."""
    prose = re.sub(r"\$[^$]*\$|\\\[.*?\\\]|\\begin\{equation\*?\}.*?\\end\{equation\*?\}",
                   " ", tex, flags=re.S)
    prose = re.sub(r"\\[A-Za-z]+\*?(\[[^\]]*\])?(\{[^}]*\})?", " ", prose)
    return len([w for w in re.split(r"\W+", prose) if w])


# ---------------------------------------------------------------- R1
def r1_usage(graph: deps.Graph, nums: numbers.Numbers) -> list[dict]:
    """Every numbered statement is used, or is a headline result. Deterministic."""
    out = []
    for label, meta in graph.statements().items():
        dependants = [p[-1] for p in graph.affects(label, depth=1)]
        prose = graph.prose_sites(label)
        if dependants or prose:
            continue
        out.append({
            "rule": "R1", "label": label, "kind": "conceptual" if meta["env"] in
            ("theorem", "lemma", "proposition", "corollary") else "presentational",
            "where": f"{meta['file']}:{meta['line']}",
            "number": nums.describe(label),
            "finding": "no statement depends on it and no prose mentions it",
            "evidence": {"dependants": [], "prose_sites": [],
                         "proof_at": graph.proofs.get(label)},
        })
    for label, where in graph.proofs.items():
        if label not in graph.labels:
            out.append({
                "rule": "R1", "label": label, "kind": "conceptual",
                "where": where, "number": None,
                "finding": "a proof of a statement that is not in the document",
                "evidence": {"proof_at": where},
            })
    return out


# ---------------------------------------------------------------- R3
def r3_hygiene(graph: deps.Graph, nums: numbers.Numbers) -> list[dict]:
    """A statement states hypotheses and one conclusion; derivation belongs to the proof."""
    bodies, metrics = {}, {}
    for label, meta in graph.statements().items():
        tex = graph.statement_tex(label)
        if not tex:
            continue
        bodies[label] = tex
        displays = len(DISPLAY_RE.findall(tex))
        chains = [len(RELATION_RE.findall(d)) for d in
                  re.split(r"\\begin\{equation\*?\}|\\\[", tex)[1:]]
        inline = max((len(RELATION_RE.findall(x)) for x in re.findall(r"\$[^$]+\$", tex)),
                     default=0)
        groups = re.findall(r"\$[^$]+\$", tex) + re.split(
            r"\\begin\{equation\*?\}|\\\[", tex)[1:]
        bounds = sum(1 for gexp in groups
                     if BOUND_RE.search(gexp) and not PARAM_RANGE_RE.match(gexp.strip("$ ")))
        metrics[label] = {"displays": displays, "words": _words(tex), "bounds": bounds,
                          "longest_display_chain": max(chains, default=0),
                          "longest_inline_chain": inline,
                          "placeholders": PLACEHOLDER_RE.findall(tex),
                          "env": meta["env"]}
    out = []
    by_env: dict[str, list[int]] = {}
    for m in metrics.values():
        by_env.setdefault(m["env"], []).append(m["words"])
    median = {e: statistics.median(v) for e, v in by_env.items()}

    for label, m in metrics.items():
        why = []
        if m["displays"] > 1:
            why.append(f"{m['displays']} displayed equations")
        if m["longest_display_chain"] >= 3:
            why.append(f"a display chaining {m['longest_display_chain']} relations")
        if m["longest_inline_chain"] >= 3:
            why.append(f"an inline chain of {m['longest_inline_chain']} relations")
        if m["bounds"] >= 3:
            why.append(f"{m['bounds']} separate bounds, so at least one is an "
                       "intermediate step rather than the conclusion")
        if m["words"] > 1.5 * median[m["env"]]:
            why.append(f"{m['words']} words against a {m['env']} median of "
                       f"{median[m['env']]:.0f}")
        if m["placeholders"]:
            why.append(f"unresolved placeholder {m['placeholders'][0]!r}")
        if not why:
            continue
        meta = graph.labels[label]
        out.append({
            "rule": "R3", "label": label, "kind": "presentational",
            "where": f"{meta['file']}:{meta['line']}", "number": nums.describe(label),
            "finding": "the statement carries working that belongs in the proof: "
                       + "; ".join(why),
            "evidence": m,
        })
    return out


# ---------------------------------------------------------------- R2
def r2_provenance(graph: deps.Graph, nums: numbers.Numbers) -> list[dict]:
    """A hypothesis must be traceable: who establishes the quantity it constrains?"""
    uses: dict[str, set[str]] = {}
    for label in graph.statements():
        tex = graph.statement_tex(label) or ""
        uses[label] = set(MACRO_RE.findall(tex))

    out = []
    for label, meta in graph.statements().items():
        tex = graph.statement_tex(label) or ""
        if not CONDITION_RE.search(tex):
            continue
        cited = set(re.findall(r"\\(?:[Cc]ref|ref|eqref)\*?\{([^}]*)\}", tex))
        cited = {c.strip() for grp in cited for c in grp.split(",")}
        # macros that appear in a conditional clause of this statement
        clause = " ".join(re.findall(
            r"(?:provided|assume|assuming|suppose|whenever|if)\b(.{0,160})", tex, re.I | re.S))
        syms = {m for m in MACRO_RE.findall(clause) if m not in ("Cref", "cref", "ref", "eqref")}
        if not syms:
            continue
        sources = sorted(
            other for other in graph.statements()
            if other != label and syms & uses.get(other, set()))
        if any(s in cited for s in sources):
            continue
        out.append({
            "rule": "R2", "label": label, "kind": "presentational",
            "where": f"{meta['file']}:{meta['line']}", "number": nums.describe(label),
            "finding": "a hypothesis is stated without naming where it is established",
            "evidence": {"symbols": sorted(syms)[:6],
                         "candidate_sources": [f"{s} ({nums.describe(s)})" for s in sources[:6]],
                         "cited_here": sorted(cited)},
        })
    return out


# ---------------------------------------------------------------- R4
def r4_interpretation(graph: deps.Graph, nums: numbers.Numbers) -> list[dict]:
    """A headline result must be followed by what it means and how it scales."""
    out = []
    for label, meta in graph.statements().items():
        # A definition or an assumption is cited by everything that uses the object; that
        # is not the same as being a result whose meaning has to be drawn out.
        if meta["env"] not in ("theorem", "lemma", "proposition", "corollary"):
            continue
        dependants = graph.affects(label, depth=1)
        if meta["env"] != "theorem" and len(dependants) < 3:
            continue
        path = config.sections(config.WORKING) / meta["file"]
        lines = path.read_text(encoding="utf-8").splitlines()
        end = next((i for i in range(meta["line"] - 1, len(lines))
                    if f"\\end{{{meta['env']}}}" in lines[i]), meta["line"])
        after = []
        for ln in lines[end + 1:end + 25]:
            if re.match(r"\s*\\(?:begin\{(?:theorem|lemma|proposition|corollary|definition"
                        r"|assumption|condition|remark)|(?:sub)*section|paragraph)", ln):
                break
            after.append(ln.split("%")[0])
        prose = " ".join(after).strip()
        has_param = GOVERNING in prose
        has_conseq = bool(CONSEQUENCE_RE.search(prose))
        holes = PLACEHOLDER_RE.findall(prose)
        if prose and has_param and has_conseq and not holes:
            continue
        out.append({
            "rule": "R4", "label": label, "kind": "presentational",
            "where": f"{meta['file']}:{meta['line']}", "number": nums.describe(label),
            "finding": ("the reading of the result is an unwritten placeholder"
                        if holes else "a headline result with no reading of what it means")
                       + ("" if has_param else f"; {GOVERNING} is not mentioned after it"),
            "evidence": {"dependants": len(dependants), "placeholders": holes,
                         "prose_after": prose[:240] or "(nothing before the next environment)",
                         "mentions_parameter": has_param, "draws_consequence": has_conseq},
        })
    return out


RULES = {"R1": r1_usage, "R2": r2_provenance, "R3": r3_hygiene, "R4": r4_interpretation}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--rule", choices=sorted(RULES), help="run one rule")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--verbose", action="store_true", help="print each candidate in full")
    args = ap.parse_args(argv)

    graph = deps.Graph().scan()
    nums = numbers.Numbers(config.WORKING if
                           config.sibling(config.WORKING, ".aux").is_file() else config.BASELINE)
    chosen = [args.rule] if args.rule else sorted(RULES)
    total = 0
    print(f"{len(graph.statements())} numbered statements examined\n")
    for name in chosen:
        hits = RULES[name](graph, nums)
        total += len(hits)
        print(f"{name}  {len(hits)} candidate(s)")
        for h in hits:
            num = f"{h['number']}  " if h["number"] else ""
            print(f"    {num}{h['label']}  ({h['where']})")
            print(f"      {h['finding']}")
            if args.verbose:
                for k, v in h["evidence"].items():
                    print(f"        {k}: {v}")
        print()
    print(f"{total} candidate(s) in all -- each needs reading before it becomes an item")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
