### [USE/01] Four numbered statements are never used
- **Anchor:** sections/C-entrywise-perturbation.tex:11 (lem:C-series)
- **Source:** rules.py R1
- **Category:** uncited-statement
- **Type:** structure
- **Severity:** material
- **Kind:** presentational
- **Context:** Two lemmas opening Appendix C, the similarity definition in the background,
  and the corollary that turns the theorem into a statement about NMI.
- **Item:** Nothing cites any of them. The two appendix lemmas are rebuilt from scratch by
  the results that follow them, and the NMI corollary is the bridge between the theorem and
  the experiments, so its being uncited is the more surprising.
- **Affects:** none
- **Patch:** none
- **Status:** open
- **Coverage:** four of twenty-nine numbered statements: lem:C-series, lem:C-first,
  def:similarity and cor:nmi
- **Verified:** yes -- the label graph finds no statement and no prose citing any of them,
  and a grep for each label confirms it
