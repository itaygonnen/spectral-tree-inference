### [REF/02] Appendix A still proves two statements the document no longer contains
- **Anchor:** sections/A-spectral-geometry.tex:93
- **Source:** rules.py R1
- **Category:** orphan-proof
- **Type:** structure
- **Severity:** blocking
- **Kind:** conceptual
- **Context:** Appendix A carries the proofs for the spectral-geometry results of the old
  section 6.
- **Item:** It contains a proof of the coherence proposition and a proof of the imbalance
  tolerance corollary. Neither statement is in the document any more, so the appendix proves
  things the reader has never been shown.
- **Affects:** none
- **Patch:** none
- **Status:** open
- **Coverage:** two proofs, at lines 93 and 127; the rest of Appendix A proves statements
  that are still present
- **Verified:** yes -- both appear as proof titles naming labels absent from the live
  document, and both are among the build's undefined references
