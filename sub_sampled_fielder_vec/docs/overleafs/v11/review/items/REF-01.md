### [REF/01] Commenting out two sections left the document citing thirteen things it no longer contains
- **Anchor:** sections/1-introduction.tex:67
- **Source:** deps.py
- **Category:** dangling-reference
- **Type:** structure
- **Severity:** blocking
- **Kind:** conceptual
- **Context:** The master now comments out the topological-scaling and proof-outline
  sections, whose material was merged into the new section 5.
- **Item:** Thirteen references across five files point at five labels that left the
  document with those sections. The introduction sends the reader to two sections that are
  not there, and Appendix C defers twice to a proof outline that is gone.
- **Affects:** none
- **Patch:** none
- **Status:** open
- **Coverage:** all thirteen: four to sec:outline, three to sec:bridging, two to
  prop:coherence, and one each to cor:tolerance, eq:per-node-cond, eq:coherence_definition
  and eq:eta_distance_bound
- **Verified:** yes -- the label graph reports exactly the thirteen the build reports, file
  and line for file and line; v10 built with none
