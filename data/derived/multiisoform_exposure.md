# Is each patch actually on the surface of every isoform?

Weakness #1 in the README was that exposure came from the Amb a 1.1 model alone. Recomputed here
on all five AlphaFold models (RSA >= 0.25), mapped into reference numbering.

- residues exposed in the reference isoform: **146**
- of those, exposed in all 5 isoforms: **120**
- of those, exposed ONLY in the reference: **2**

| # | patch | mean isoforms exposing | % residues exposed in all 5 | % reference-only | verdict |
|---|---|---|---|---|---|
| 1 | E147 | 4.5 / 5 | 75 % | 0 % | robust |
| 2 | D122 | 4.5 / 5 | 75 % | 0 % | robust |
| 3 | K101 | 5.0 / 5 | 100 % | 0 % | robust |
| 4 | G349 | 4.6 / 5 | 71 % | 0 % | robust |
| 5 | E373 | 5.0 / 5 | 100 % | 0 % | robust |
| 6 | V216 | 4.9 / 5 | 88 % | 0 % | robust |
| 7 | L361 | 4.8 / 5 | 88 % | 0 % | robust |
| 8 | N348 | 4.1 / 5 | 62 % | 12 % | mostly holds |
| 9 | R113 | 5.0 / 5 | 100 % | 0 % | robust |
| 10 | L178 | 4.4 / 5 | 71 % | 0 % | mostly holds |
| 11 | G143 | 5.0 / 5 | 100 % | 0 % | robust |
| 12 | S380 | 4.1 / 5 | 75 % | 12 % | mostly holds |

## Reading

Of the top 8 combined-ranked patches: **7 robust**, **0 fragile**.

Survive the stricter test - exposed in essentially every isoform, so the conservation figures
attached to them mean what they appear to mean:
  - **E147** (rank #1, combined 0.516, conservation 0.74)
  - **D122** (rank #2, combined 0.410, conservation 0.69)
  - **K101** (rank #3, combined 0.382, conservation 0.91)
  - **G349** (rank #4, combined 0.358, conservation 0.83)
  - **E373** (rank #5, combined 0.332, conservation 0.74)
  - **V216** (rank #6, combined 0.295, conservation 0.75)
  - **L361** (rank #7, combined 0.281, conservation 0.85)

## Caveat

All five structures are AlphaFold predictions. Consistent exposure across five models built by the
same method is weaker evidence than it looks: correlated errors stay correlated. It rules out the
crude failure mode - a patch buried in four isoforms out of five - and not much more.