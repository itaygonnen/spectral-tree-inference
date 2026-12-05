# Review rules

Each rule generalises a note the professor actually wrote, so that the same class of
defect is caught on every version without waiting for him to catch it again. The notes
that produced them are in `professor/`.

Implemented in `scripts/review/rules.py`. Run them with:

```bash
cd sub_sampled_fielder_vec && python -m scripts.review.rules --all --verbose
```

**A rule proposes; it never files.** Two of the three highest-severity findings the
off-the-shelf tools produced on this manuscript were the tools' own bugs, and four of six
de-AI flags were false. So every rule returns evidence a reader can check in seconds, and
an item's `Verified` line is still earned by reading.

## Resolving what he writes

He cites results by printed number; the register keys on labels. Only the build knows the
correspondence, and it writes it into the `.aux`:

```
\newlabel{prop:C-within@cref}{{[proposition][2][]2}...
```

`scripts/review/numbers.py` reads that into a two-way map. **The map is per version and it
moves**: `prop:coherence` was Proposition 2 in v10; Proposition 2 in v10.5 is
`prop:C-within`, because a section was dropped and five statements renumbered. Every note
is therefore stored with the version it was written against, and an unresolvable phrase is
reported as unresolved rather than attached to a guess.

---

## R1 · Usage

> "do we use proposition 2? (the former, the coherence one)"

**Property.** Every numbered statement is used by a later result, cited in prose, or is a
headline result. Nothing is stated and then abandoned.

**Check.** Deterministic, from the label graph. Also flags the inverse: a *proof* whose
subject is not in the document.

**Evidence.** The citing sites or their absence, and the proof location.

**On v10.5 it finds** four statements nothing uses, and two proofs in Appendix A of
statements the rewrite removed.

## R2 · Hypothesis provenance

> "Lemma 3 : it is not clear where did we get E_L < delta lambda"

**Property.** A hypothesis is traceable: it is an assumption of the paper, the conclusion
of another result, or discharged visibly where it is used. The reader never has to
reconstruct where a precondition comes from.

**Check.** Assisted. For each statement with a conditional clause, take the macros in that
clause, find the statements whose bodies constrain those same symbols, and flag when none
of them is cited inside the statement.

**Evidence.** The symbols, every candidate source, and what the statement does cite.

**Note on his example.** Lemma 3 in v10.5 is `lem:B-bernstein`, which *concludes* a bound
on `‖E_L‖` and never assumes `E_L < Δλ`. That hypothesis is **Lemma 4**, `lem:neumann`,
which is what the rule flags. Either his numbering differed or it was a miscount; the rule
finds the statement rather than the number.

## R3 · Statement hygiene

> "Lemma 5 - why we need the messy inequality in the middle? it belongs to the actual
> proof, not the statement of the lemma."

**Property.** A statement carries hypotheses and one conclusion. Intermediate derivation
belongs to the proof, so the statement can be quoted whole.

**Check.** Deterministic. Inside each statement: displayed equations, relations chained in
one display, **separate bounds asserted**, words against the median for that environment,
and unresolved placeholders.

The bound count is the one that catches his example. Lemma 5 states a concentration
inequality, then a second bound after a union bound; each is a single relation, so a
chain metric never sees it. Counting *how many bounds the statement asserts* does — three,
which means at least one is working rather than the conclusion.

**Evidence.** The counts beside the median, and which display should move.

## R4 · Interpretation debt

> "Remark in the end of theorem 2 (final sample and sub linear of rate), the meaning of
> the theorem, and the dependence of eta."

**Property.** A headline result is followed by prose saying what it means and how it
behaves in the governing parameter. A correct theorem whose significance the reader must
infer is unfinished.

**Check.** Assisted. Headline = a theorem, or a lemma/proposition/corollary with three or
more dependants. Definitions and assumptions are excluded: they are cited by everything
that uses the object, which is not the same as being a result whose meaning must be drawn
out. In the prose between the statement and the next environment, require the governing
parameter and a consequence marker, and flag any placeholder.

**Evidence.** The following prose quoted, whether the parameter appears, what consequence
is drawn.

**On v10.5 it finds** Theorem 2's remark is literally unwritten —
`(Remark - total number of required samples)` — and η appears nowhere after the theorem.

## R5 · Conceptual or cosmetic

> "the note is not clear. You claim this is not condition as in concept? or just the
> noting is wrong cosmetically?"

**Property.** This one governs the register, not the manuscript. Every item declares
`Kind: conceptual` (the mathematics changes) or `Kind: presentational` (only the reading
changes). He had to ask because an item of mine described a label prefix that did not
match its environment without saying which of the two it was.

**Check.** Deterministic. `Kind` is a required field and `register.py lint` rejects an
item that omits it or uses any other value.

**Evidence.** For a conceptual item, what changes in the mathematics if it is wrong. For a
presentational one, an explicit statement that no claim moves.
