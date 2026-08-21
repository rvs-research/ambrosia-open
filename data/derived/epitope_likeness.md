# Do the selected patches look like epitopes, or just like conserved surface?

Selected patches: K101, L361, G349, V216  |  compared against 51 other surface patches

| property | selected 4 | all others | direction | percentile |
|---|---|---|---|---|
| fraction charged (D/E/K/R) | 0.47 | 0.37 | higher | 58th |
| fraction polar (N/Q/S/T/H/Y) | 0.20 | 0.21 | lower | 53th |
| protrusion from centre of mass (A) | 24.48 | 24.31 | higher | 60th |
| exposed area (A^2) | 678.00 | 625.06 | higher | 64th |
| mean pLDDT (higher = more rigid) | 97.53 | 89.86 | higher | 58th |
| conservation (natural) | 0.83 | 0.65 | higher | 93th |

## Reading

- Charge: selected 47% vs surface average 38%.
- Protrusion: selected 24.5 A vs surface average 24.3 A.

**Verdict:** The selected patches differ from average surface on one epitope-associated property only. Weak, ambiguous signal.

## The limit of this whole approach

Structure-based B-cell epitope predictors reach AUC ~0.6-0.7 in blind tests - barely better than
a coin flip. Nothing computed in this repository can establish where IgE binds. Conservation
analysis answers a different and narrower question: *given* that you target a site, will the
antibody still work across natural Amb a 1 variation? That answer is solid. The epitope question
is not, and only a serum experiment closes it.