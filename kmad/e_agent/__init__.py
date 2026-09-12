"""K-MAD E-Agent: module definition and naming, module evaluation, parameter
advice when a module does not qualify, and a report.

Two behaviour modes, chosen by `--mode`:

  manuscript  (default)  exactly the component described in Methods 2.6:
                         three-database ORA, themes, R1-R6 diagnostic flags and
                         advisory parameter recommendations.  No numeric module
                         score, because Methods 2.6 does not define one.
  extended               adds an advisory composite score per module.  Clearly
                         labelled, never feeds any reported number.
"""
