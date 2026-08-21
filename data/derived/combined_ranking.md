# Combined ranking: conservation x transferred IgE evidence

Both signals at once, as a geometric mean, so a patch cannot compensate for failing one of them.
Cedar hit-rate baseline: 0.24. Median evidence volume: 7.4 (patches below it are marked *thin*).

| # | patch | combined | conserved | cedar hit | vs base | evidence | was #N on conservation |
|---|---|---|---|---|---|---|---|
| 1 | **E147** | 0.516 | 0.74 | 0.34 | 1.4x | 7.6 | #5 |
| 2 | **D122** | 0.410 | 0.69 | 0.30 | 1.2x | 8.0 | #8 |
| 3 | **K101** <-prev | 0.382 | 0.91 | 0.29 | 1.2x | 6.9 [thin] | #1 |
| 4 | **G349** <-prev | 0.358 | 0.83 | 0.20 | 0.8x | 8.6 | #3 |
| 5 | **E373** | 0.332 | 0.74 | 0.36 | 1.5x | 6.3 [thin] | #7 |
| 6 | **V216** <-prev | 0.295 | 0.75 | 0.27 | 1.1x | 6.4 [thin] | #6 |
| 7 | **L361** <-prev | 0.281 | 0.85 | 0.16 | 0.6x | 8.0 | #2 |
| 8 | **N348** | 0.277 | 0.84 | 0.18 | 0.7x | 8.5 | #4 |
| 9 | **R113** | 0.273 | 0.76 | 0.21 | 0.9x | 8.0 | #10 |
| 10 | **L178** | 0.270 | 0.70 | 0.23 | 1.0x | 7.4 | #15 |
| 11 | **G143** | 0.268 | 0.70 | 0.36 | 1.5x | 7.6 | #36 |
| 12 | **S380** | 0.260 | 0.57 | 0.53 | 2.2x | 5.0 [thin] | #35 |
| 13 | **T90** | 0.254 | 0.65 | 0.25 | 1.0x | 7.0 [thin] | #9 |
| 14 | **P185** | 0.242 | 0.68 | 0.24 | 1.0x | 7.7 | #24 |
| 15 | **E92** | 0.241 | 0.61 | 0.25 | 1.0x | 7.1 [thin] | #12 |

`<-prev` = one of the four patches selected on conservation alone.

## Where the previous four landed

| patch | combined rank | why it moved |
|---|---|---|
| G349 | #4 | cedar evidence at or below baseline (0.8x baseline) |
| K101 | #3 | held up on both signals (1.2x baseline) |
| L361 | #7 | cedar evidence at or below baseline (0.6x baseline) |
| V216 | #6 | held up on both signals (1.1x baseline) |

## Proposed cocktail (>= 25 A apart, both signals)

1. **E147** - combined 0.516, conservation 0.74, cedar hit 0.34 (1.4x), 690 A^2
   `E92,D122,V124,R126,K145,E147,D170,V387`
2. **G349** - combined 0.358, conservation 0.83, cedar hit 0.20 (0.8x), 673 A^2
   `D316,R318,L346,E347,N348,G349,I351`
3. **L361** - combined 0.281, conservation 0.85, cedar hit 0.16 (0.6x), 701 A^2
   `D358,V360,L361,T362,P363,E364,S366,A367`
4. **R113** - combined 0.273, conservation 0.76, cedar hit 0.21 (0.9x), 545 A^2
   `D83,D85,N112,R113,P114,D183`

## The top 8 patches collapse into 3 faces

Patches overlap in space, so a ranked list overstates how many distinct choices exist. Grouping
the top 8 by centroid separation (< 25 A = same face):

**Face 1** - E147 (#1), D122 (#2), K101 (#3), V216 (#6)
  - 25 residues: `T90,E92,L93,D95,D96,N99,K101,E102,E120,R121,D122,V124,R126,G143,K145,E147,D170,K172,V173,D193,K214,V216,D217,Q240,V387`
  - best conservation in face: 0.91; best cedar signal: 1.4x baseline

**Face 2** - G349 (#4), E373 (#5), N348 (#8)
  - 17 residues: `I49,D290,K291,D316,R318,K320,K343,L346,E347,N348,G349,I351,P371,E373,P374,E376,S380`
  - best conservation in face: 0.84; best cedar signal: 1.5x baseline

**Face 3** - L361 (#7)
  - 8 residues: `D358,V360,L361,T362,P363,E364,S366,A367`
  - best conservation in face: 0.85; best cedar signal: 0.6x baseline

## Reading

**1 patch(es) clear both bars** (conservation >= 0.75 AND cedar signal >= 1.2x baseline): K101.
These are the only sites in this analysis that are simultaneously worth targeting and likely to
be targetable across natural pollen. If anything in this repository deserves an experiment
first, it is this short list.

## What this still is not

The cedar signal is transferred across 42.9 % identity from a different plant with a largely
separate patient population. It is the best free prior available for a protein with no IgE map of
its own - and it remains a prior. No site in this table has been shown to bind human IgE to
ragweed. One inhibition experiment on one serum outweighs this entire file.