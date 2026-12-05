### [PRF/01] The second-order remainder is discarded, and on the stated bounds it is larger than the margin
- **Anchor:** sections/5-newtheory.tex:267 (thm:main-sim)
- **Source:** manual
- **Category:** unjustified-discard
- **Type:** proof-gap
- **Severity:** blocking
- **Kind:** conceptual
- **Context:** Step 2 of the new proof of Theorem 2. It splits the coordinate error into a
  leading term and a remainder R, then keeps only the leading term.
- **Item:** The proof treats R as negligible against the margin c2, citing a bound that only
  gives an order. Written out, the leading ratio is a constant, so R is of constant order
  while c2 shrinks like 1 over the root of m eta. The discard therefore needs a second,
  stronger condition on p than the one being proved.
- **Affects:** none
- **Patch:** none
- **Status:** open
- **Coverage:** the same discard is relied on wherever the rate is quoted; your own note
  beside it asks the same question, and writes c2 as 1/(eta m) where Step 1 and Lemma 1 both
  give c2 as 1 over the root of (eta m)
- **Verified:** yes -- the bound is Lemma C-remainder's order statement at line 265, the
  margin is Step 1's c2 at line 249, and Lemma 1 at line 46 agrees with it; the orders were
  compared by hand and go the wrong way
