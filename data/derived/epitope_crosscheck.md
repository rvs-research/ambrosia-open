# Amb a 1 target patches - cross-check against experimental epitopes

## A. IEDB coverage of Amb a 1

- Amb a 1 peptides in IEDB mappable onto P27759: **59** (267 could not be mapped - they come from other isoforms)
- of those, with any B-cell assay: **2**
- of those, with a confirmed **IgE** isotype: **1**
- with a T-cell assay: **57**
- conformational (discontinuous) epitopes in IEDB for Amb a 1: **0**

> The public IgE epitope map of the dominant ragweed allergen is effectively empty.
> Amb a 1 IgE binding is known to be largely conformational, which is precisely what
> linear peptide scans cannot see. This is the gap the project exists to fill.

### Mapped IgE-reactive peptides

| range | peptide | PMID |
|---|---|---|
| 265-279 | `TFTDNVDQRMPRCRH` | 34411692 |

## B. Overlap of ranked patches with mapped epitopes

| rank | center | residues | overlaps IgE peptide | overlaps any B-cell peptide | overlaps T-cell peptide |
|---|---|---|---|---|---|
| 1 | K101 | 7 | - | - | 79-94, 87-102, 93-104, 95-110, 96-107 |
| 2 | L361 | 8 | - | - | 350-365, 358-373, 366-381 |
| 3 | G349 | 7 | - | - | 303-318, 311-326, 334-349, 342-357, 350-365 |
| 4 | N348 | 8 | - | - | 279-294, 287-302, 303-318, 311-326, 319-334, 334-349, 342-357 |
| 5 | E147 | 8 | - | - | 111-126, 119-134, 135-150, 143-158, 159-174, 167-182, 374-389, 381-396, 79-94, 87-102 |
| 6 | V216 | 8 | - | - | 159-174, 167-182, 183-198, 191-206, 199-214, 201-215, 204-215, 207-222, 215-230, 231-246, 239-254 |
| 7 | E373 | 7 | - | - | 334-349, 342-357, 358-373, 366-381, 374-389, 39-54, 47-62 |
| 8 | D122 | 8 | - | - | 111-126, 119-134, 132-143, 135-150, 143-158, 79-94, 87-102 |
| 9 | T90 | 8 | - | - | 111-126, 119-134, 79-94, 87-102, 93-104, 95-110, 96-107 |
| 10 | R113 | 6 | - | - | 103-118, 111-126, 175-190, 183-198, 71-86, 79-94 |

## C. Geometric compatibility - can one cocktail cover several patches?

Pairwise centroid distances between the top 10 patches (A):

| | K101 | L361 | G349 | N348 | E147 | V216 | E373 | D122 | T90 | R113 |
|---|---|---|---|---|---|---|---|---|---|---|
| **K101** | - | 46 | 51 | 47 | 17 | 25 | 45 | 16 | 8 | 19 |
| **L361** | 46 | - | 32 | 32 | 41 | 37 | 21 | 42 | 44 | 34 |
| **G349** | 51 | 32 | - | 4 | 36 | 30 | 21 | 40 | 48 | 49 |
| **N348** | 47 | 32 | 4 | - | 33 | 27 | 20 | 36 | 44 | 47 |
| **E147** | 17 | 41 | 36 | 33 | - | 17 | 33 | 6 | 13 | 25 |
| **V216** | 25 | 37 | 30 | 27 | 17 | - | 34 | 22 | 26 | 31 |
| **E373** | 45 | 21 | 21 | 20 | 33 | 34 | - | 34 | 41 | 38 |
| **D122** | 16 | 42 | 40 | 36 | 6 | 22 | 34 | - | 10 | 23 |
| **T90** | 8 | 44 | 48 | 44 | 13 | 26 | 41 | 10 | - | 18 |
| **R113** | 19 | 34 | 49 | 47 | 25 | 31 | 38 | 23 | 18 | - |

Greedy non-overlapping selection (>= 25 A apart), best score first:

1. **K101** - cons(natural) 0.910, SASA 670 A^2, pLDDT 97.4 - `T90,L93,D95,D96,N99,K101,E102`
2. **L361** - cons(natural) 0.849, SASA 701 A^2, pLDDT 97.0 - `D358,V360,L361,T362,P363,E364,S366,A367`
3. **G349** - cons(natural) 0.827, SASA 673 A^2, pLDDT 98.1 - `D316,R318,L346,E347,N348,G349,I351`
4. **V216** - cons(natural) 0.750, SASA 668 A^2, pLDDT 97.6 - `D170,K172,V173,D193,K214,V216,D217,Q240`

=> a **4-antibody cocktail** is geometrically supported on this surface.