# Do the ragweed target patches survive on mugwort Art v 6?

Amb a 1 (P27759) vs Art v 6 (A0PJ16), full length: **59.6 % identical**.

A patch conserved in both means one antibody could block ragweed *and* mugwort.

| rank | patch | ragweed residues | mugwort residues | identical | verdict |
|---|---|---|---|---|---|
| 1 * | K101 | `T90,L93,D95,D96,N99,K101,E102` | `T90,S93,D95,N96,N99,K101,P102` | 4/7 (57 %) | ragweed-specific |
| 2 * | L361 | `D358,V360,L361,T362,P363,E364,S366,A367` | `D358,H360,L361,T362,P363,E364,K366,S367` | 5/8 (62 %) | partial |
| 3 * | G349 | `D316,R318,L346,E347,N348,G349,I351` | `N316,P318,L346,E347,N348,G349,I351` | 5/7 (71 %) | partial |
| 4 | N348 | `D290,K291,D316,K320,L346,E347,N348,G349` | `T290,S291,N316,K320,L346,E347,N348,G349` | 5/8 (62 %) | partial |
| 5 | E147 | `E92,D122,V124,R126,K145,E147,D170,V387` | `C92,D122,V124,K126,N145,E147,D170,T387` | 4/8 (50 %) | ragweed-specific |
| 6 * | V216 | `D170,K172,V173,D193,K214,V216,D217,Q240` | `D170,K172,V173,D193,H214,P216,D217,Q240` | 6/8 (75 %) | partial |
| 7 | E373 | `I49,K343,P371,E373,P374,E376,S380` | `I49,K343,P371,E373,P374,S376,Q380` | 5/7 (71 %) | partial |
| 8 | D122 | `E92,E120,R121,D122,V124,G143,K145,E147` | `C92,K120,K121,D122,V124,G143,N145,E147` | 4/8 (50 %) | ragweed-specific |
| 9 | T90 | `T88,T90,E92,L93,K101,E102,E120,R121` | `V88,T90,C92,S93,K101,P102,K120,K121` | 2/8 (25 %) | ragweed-specific |
| 10 | R113 | `D83,D85,N112,R113,P114,D183` | `G83,E85,D112,K113,P114,D183` | 2/6 (33 %) | ragweed-specific |

`*` = patch selected for the ragweed cocktail in the main README.

## Reading

- Best cross-reactive patch among the selected four: **V216**, 75 % identical on mugwort.
- Patches shared at >= 85 % across the top 10: **none**.

No patch clears 85 %. The two allergens diverge exactly where they are most exposed, which is
normal - surface residues are the least constrained. A dual blocker would need a different
target site from the ragweed-optimal one, and that is a real trade-off, not a detail.

## Scanning all patches for a dual ragweed+mugwort target

The four patches above were optimised for ragweed alone. Searching all 55 surface
patches for sites that hold up in *both* plants, scored by the weaker of the two:

| patch | conserved in ragweed | identical on mugwort | weaker side | area |
|---|---|---|---|---|
| V216 | 0.75 | 0.75 | **0.75** | 668 A^2 |
| G349 | 0.83 | 0.71 | **0.71** | 673 A^2 |
| E373 | 0.74 | 0.71 | **0.71** | 623 A^2 |
| D59 | 0.85 | 0.70 | **0.70** | 689 A^2 |
| I49 | 0.71 | 0.67 | **0.67** | 442 A^2 |
| R39 | 0.75 | 0.67 | **0.67** | 940 A^2 |
| V353 | 0.66 | 0.71 | **0.66** | 483 A^2 |
| N322 | 0.66 | 0.67 | **0.66** | 425 A^2 |

**No dual target reaches 0.80 on both sides.** Best available is V216 at
0.75 on its weaker side (75% ragweed / 75% mugwort).
A single antibody covering both plants is therefore not supported by this analysis. Covering
both would need two separate antibodies, one per plant - which is a real cost, and worth
knowing before anyone designs anything.

## The same caveat as everywhere else

This is sequence conservation only. It says an antibody *could* physically bind both proteins at
this site. It does not say IgE binds there in either plant. Nothing here has been tested.