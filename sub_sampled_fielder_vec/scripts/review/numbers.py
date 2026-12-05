"""The dictionary between printed numbers and labels.

The professor writes "Proposition 2"; the register keys on `prop:C-within`. Only the
build knows which is which, and it writes it down: cleveref puts

    \\newlabel{prop:C-within@cref}{{[proposition][2][]2}...

into the .aux, giving environment, counter and printed form for every label. Reading it
is the only way to resolve a note without guessing.

**The mapping is per version and it moves.** `prop:coherence` was Proposition 2 in v10;
Proposition 2 in v10.5 is `prop:C-within`, because a section was dropped and five
statements renumbered. A note always travels with the version it was written against.
"""

from __future__ import annotations

import argparse
import re
import sys

from . import config

CREF_RE = re.compile(
    r"\\newlabel\{(?P<label>[^}]+)@cref\}\{\{\[(?P<kind>[^\]]*)\]"
    r"\[(?P<counter>[^\]]*)\]\[(?P<parent>[^\]]*)\](?P<printed>[^}]*)\}")

STATEMENT_KINDS = {"theorem", "lemma", "proposition", "corollary",
                   "definition", "assumption", "condition", "remark"}


class Numbers:
    """label <-> (kind, printed number), both directions, for one version."""

    def __init__(self, version: str):
        self.version = version
        self.by_label: dict[str, dict] = {}
        self.by_number: dict[tuple[str, str], list[str]] = {}
        aux = config.sibling(version, ".aux")
        if not aux.is_file():
            raise FileNotFoundError(
                f"no {aux.name} -- build {config.master(version).name} first; "
                "without it a printed number cannot be resolved")
        for m in CREF_RE.finditer(aux.read_text(encoding="utf-8", errors="ignore")):
            kind, printed = m.group("kind"), m.group("printed")
            self.by_label[m.group("label")] = {
                "kind": kind, "printed": printed, "version": version}
            self.by_number.setdefault((kind, printed), []).append(m.group("label"))

    # -- queries ------------------------------------------------------------
    def describe(self, label: str) -> str | None:
        """`prop:C-within` -> 'Proposition 2'."""
        hit = self.by_label.get(label)
        if not hit:
            return None
        return f"{hit['kind'].capitalize()} {hit['printed']}"

    def resolve(self, phrase: str) -> dict:
        """'Proposition 2' -> the label, or an explanation of why not.

        Never guesses. An unresolvable phrase is reported as such, because a note
        attached to the wrong statement is worse than a note left unattached.
        """
        m = re.match(r"\s*([A-Za-z]+)\s*\.?\s*([A-Za-z]?\d+(?:\.\d+)*)\s*$", phrase)
        if not m:
            return {"ok": False, "why": f"not a 'Kind Number' phrase: {phrase!r}"}
        kind, printed = m.group(1).lower(), m.group(2)
        hits = self.by_number.get((kind, printed), [])
        if not hits:
            near = sorted(p for (k, p) in self.by_number if k == kind)
            return {"ok": False, "why": f"no {kind} numbered {printed} in {self.version}"
                                        + (f" (it has {kind} {', '.join(near)})" if near else "")}
        if len(hits) > 1:
            return {"ok": False, "why": f"{phrase} is ambiguous: {', '.join(hits)}"}
        return {"ok": True, "label": hits[0], "kind": kind, "printed": printed,
                "version": self.version}

    def statements(self) -> dict[str, dict]:
        return {k: v for k, v in self.by_label.items()
                if v["kind"] in STATEMENT_KINDS}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--version", default=config.WORKING)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("phrase", nargs="*", help="e.g. 'Proposition 2'")
    args = ap.parse_args(argv)

    try:
        nums = Numbers(args.version)
    except FileNotFoundError as exc:
        print(exc, file=sys.stderr)
        return 2

    if args.phrase:
        got = nums.resolve(" ".join(args.phrase))
        print(got.get("label") if got["ok"] else f"unresolved -- {got['why']}")
        return 0 if got["ok"] else 1

    stmts = nums.statements()
    print(f"{args.version}: {len(nums.by_label)} labels, {len(stmts)} numbered statements")
    bad = [k for k, v in stmts.items() if nums.resolve(f"{v['kind']} {v['printed']}")
           .get("label") != k and len(nums.by_number[(v["kind"], v["printed"])]) == 1]
    print(f"round-trip failures: {len(bad)}{': ' + ', '.join(bad) if bad else ''}")
    if args.check:
        for phrase in ("Theorem 2", "Proposition 2", "Lemma 3", "Lemma 5",
                       "Lemma 4", "Corollary 1", "Condition C1"):
            got = nums.resolve(phrase)
            print(f"  {phrase:15} -> {got['label'] if got['ok'] else 'UNRESOLVED: ' + got['why']}")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
