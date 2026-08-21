# Transferring the cedar IgE epitope map onto ragweed

Cry j 1 (P18632) vs Amb a 1 (P27759): **42.9 % identical** over the alignment.

- Cry j 1 peptides that **bound IgE**: **37**
- Cry j 1 peptides tested and found **negative**: **160**
- protein-wide hit rate (positive / all tested evidence): **0.24**

Most of the cedar data is a saturating overlapping-peptide scan, and most peptides did NOT bind.
Counting every tested peptide as an epitope would tile the protein uniformly and erase all signal,
so positives and negatives are kept apart. The metric below is the local hit rate: of the cedar
peptide evidence overlapping this region, what share was IgE-positive.

| patch | conservation rank | hit rate | vs baseline | pos cov | neg cov | conserved |
|---|---|---|---|---|---|---|
| S380 | #35 | **0.53** | 2.2x | 2.6 | 2.4 | 0.57 |
| G45 | #53 | **0.45** | 1.9x | 1.3 | 1.6 | 0.44 |
| G157 | #40 | **0.44** | 1.8x | 2.3 | 3.0 | 0.63 |
| Q391 | #39 | **0.42** | 1.7x | 2.6 | 3.6 | 0.82 |
| Y47 | #42 | **0.41** | 1.7x | 1.6 | 2.2 | 0.56 |
| E373 | #7 | **0.36** | 1.5x | 2.3 | 4.0 | 0.74 |
| G143 | #36 | **0.36** | 1.5x | 2.8 | 4.9 | 0.70 |
| E147 | #5 | **0.34** | 1.4x | 2.6 | 5.0 | 0.74 |
| P395 | #45 | **0.32** | 1.3x | 1.5 | 3.1 | 0.63 |
| G191 | #32 | **0.31** | 1.3x | 2.2 | 4.8 | 0.69 |
| D59 | #19 | **0.31** | 1.3x | 2.0 | 4.5 | 0.85 |
| D170 | #25 | **0.30** | 1.2x | 2.0 | 4.7 | 0.65 |

`*` = one of the four patches selected on conservation alone.

## Reading

- **K101** (selected): hit rate 0.29 = 1.2x baseline.
- **V216** (selected): hit rate 0.27 = 1.1x baseline.
- **G349** (selected): hit rate 0.20 = 0.8x baseline.
- **L361** (selected): hit rate 0.16 = 0.6x baseline.

**The selected patches are NOT enriched for transferred epitopes.** Where the immune system
attacks the cedar homologue is not where our conservation filter pointed. Two readings, and
we cannot yet tell them apart: either conservation is the wrong filter for finding epitopes
(likely), or cedar and ragweed genuinely differ in what IgE sees (also likely).

Highest transferred hit rate of any patch: **S380** (0.53 = 2.2x baseline, conservation 0.57) - `G45,A46,Y47,E373,E376,L379,S380,S383`. It was ranked #35 on conservation.
If the goal is to hit an IgE epitope rather than merely a conserved surface, this deserves a
second look.

## What this is worth

Cedar and ragweed share a fold, not a patient population. Clinical cross-reactivity between them
is limited, and an epitope at a homologous position is not the same epitope. This analysis cannot
establish that any Amb a 1 site binds human IgE.

What it does do is replace *no information at all* with a prior drawn from the best-studied member
of the same allergen family - and it costs nothing, which matters when reagents are out of reach.