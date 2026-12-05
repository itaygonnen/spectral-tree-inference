# Decisions and notes from the v10/v11 review round

Written against **v10** (the register that preceded the v10.5 rewrite), 18 November 2026.
Kept because three of these carry notes that never reached the reviewer, and because one
of them is the source of rule **R5**.

The items they refer to no longer exist: the v10.5 rewrite renumbered the manuscript and
the register was reset. They are archived as feedback, not as open work.

| item | decision | what the item said |
|---|---|---|
| S2/01 | approved | "terminal" misspelled "termianl" in the MRCA definition |
| S3/01 | needs work | the infinity-norm symbol typed with `\l` (Polish barred l) instead of `\ell` |
| S3/02 | approved | three typos and a hand-written `\ref` in the cost argument |
| S3/03 | needs work | the estimator's unbiasedness commented out, five later passages resting on it |
| S3/04 | approved | eight blocks of replaced prose left commented in the file |
| S3/05 | approved | the formal Problem statement commented out |
| S4/01 | approved | doubled "the and the" |
| S4/02 | needs work | C1 named like an assumption but written as a condition |

## The notes, verbatim

### S3/01 — on a notation fix

> This needs to include all the places we use this, in notations we can not change only
> one place.

**Acted on.** Every notation item now carries a `Coverage` field stating whether the patch
catches every occurrence, measured rather than asserted. On that item the answer was that
`\l` occurred exactly once and `\ell` was already correct in 48 places.

### S3/03 — on an item about commented-out prose

> the uncommented part is too long.

**Open as a lesson.** The item reported that a paragraph had been commented out; the reply
is about the *remaining live text* being too long. A register that only reports what was
removed cannot answer a question about what is left.

### S4/02 — on the clarity of the item itself

> the note is not clear. You claim this is not condition as in concept? or just the noting
> is wrong cosmetically?

**This is rule R5.** The item described a label prefix that did not match its environment,
without saying whether the object was misclassified (the mathematics is wrong) or merely
misnamed (only the reading is wrong). Every item now has to declare which.
