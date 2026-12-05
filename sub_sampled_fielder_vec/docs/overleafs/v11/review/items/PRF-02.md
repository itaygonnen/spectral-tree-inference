### [PRF/02] The strong-signal step needs the Bernstein constant to be small next to beta-zero, and never says so
- **Anchor:** sections/5-newtheory.tex:259 (thm:main-sim)
- **Source:** manual
- **Category:** hidden-assumption
- **Type:** proof-gap
- **Severity:** blocking
- **Kind:** conceptual
- **Context:** The end of Step 1, which has to put the sampling error below the spectral gap
  so that the Neumann expansion applies.
- **Item:** Substituting the theorem's own rate into Lemma 3's bound and comparing with
  Lemma 2's gap, the inequality holds only when the Bernstein constant is at most about four
  times beta-zero. Beta-zero is an exponential in the tree depth and can be very small, so
  the step does not follow for a deep tree. The constant is never pinned, and your red note
  marks the same spot.
- **Affects:** none
- **Patch:** none
- **Status:** open
- **Coverage:** the same unstated requirement carries into Step 2, which assumes the
  strong-signal regime this step is supposed to establish
- **Verified:** yes -- the substitution was done by hand from the rate at line 19, Lemma 3
  at line 84 and Lemma 2 at line 67; using p > rate is legitimate, since it is the theorem's
  hypothesis, so the defect is the missing constant, not circularity
