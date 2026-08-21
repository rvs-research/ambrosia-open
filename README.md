# Open Amb a 1 — a target package for a one-shot ragweed allergy therapy

**Ragweed (*Ambrosia artemisiifolia*) allergy has no fast-acting cure.** Immunotherapy works but takes
3–5 years of near-daily dosing, and roughly half of patients quit. Meanwhile, cat allergy — a smaller
market — got something close to a "magic shot" in 2018: two monoclonal IgG antibodies against the cat
allergen Fel d 1 that block IgE from ever seeing it. One injection, effect within days.

Nobody has built that for ragweed. This repository is an attempt to work out exactly why, and to
publish everything a lab or company would need to try.

**Everything here is open. No patents are sought on anything in this repo.**

Developed by **R.V.S.** — independent researcher, no institution, no lab, no funding.
Contact: **rvs.research@protonmail.com** · Project: <https://github.com/rvs-research/ambrosia-open>

---

## The short version

The cat drug works because Fel d 1 is essentially one protein. Ragweed's dominant allergen, **Amb a 1**,
is not — it is a family of isoforms sharing only **67–82 % sequence identity**. An antibody raised
against one isoform can simply miss the others. That is the technical reason the cat playbook was
never transplanted to ragweed, and it is a *solvable* problem: you need antibodies aimed at the parts
of Amb a 1 that do not vary.

So this project asks one concrete question:

> **Which surfaces of Amb a 1 are simultaneously exposed, conserved across the natural population,
> and big enough for an antibody to grip?**

We computed the answer. It is in [`data/derived/target_patches_ranked.tsv`](data/derived/target_patches_ranked.tsv).

---

## What we found

### 1. The public IgE map of the world's most important weed allergen is empty

| Resource | Amb a 1 content |
|---|---|
| Protein Data Bank — experimental structures | **0** (only Amb a 8 and Amb a 11 are solved) |
| IEDB — conformational (discontinuous) epitopes | **0** |
| IEDB — peptides with a confirmed **IgE** assay, mappable to P27759 | **1** |
| IEDB — peptides with a T-cell assay | 57 |

Amb a 1 drives >90 % of IgE reactivity to ragweed pollen, and after fifty years of study there is one
publicly recorded IgE-binding peptide and no experimental structure. The reason is mechanical: Amb a 1
IgE epitopes are largely **conformational**, and the linear peptide scans that fill IEDB cannot see
them. This gap is the single biggest thing standing between ragweed and a blocking-antibody drug.

### 2. Isoform divergence is the real obstacle — and it is quantified here

Pairwise identity to Amb a 1.1 (P27759), full length:

| Isoform | Identity |
|---|---|
| Amb a 1.4 (P28744) | 81.6 % |
| Amb a 1.2 (P27760) | 76.8 % |
| Amb a 1.3 (P27761) | 76.6 % |
| Amb a 1.5 / Amb a 2 (P27762) | 67.0 % |

Across **19 curated natural Amb a 1 sequences**, only **140 of 371** mature residues (37.7 %) are
fully invariant. Any antibody programme that ignores this will produce a drug that works on some
pollen and not other pollen.

### 3. Four conserved surface patches survive that filter

Ranked by conservation across the natural population × solvent exposure × model confidence, then
filtered so that the selected patches sit ≥ 25 Å apart and can be bound by separate antibodies
at the same time:

| # | Centre | Residues (P27759 numbering) | Conservation | Exposed area | pLDDT |
|---|---|---|---|---|---|
| 1 | **K101** | T90, L93, D95, D96, N99, K101, E102 | 0.91 | 670 Å² | 97.4 |
| 2 | **L361** | D358, V360, L361, T362, P363, E364, S366, A367 | 0.85 | 701 Å² | 97.0 |
| 3 | **G349** | D316, R318, L346, E347, N348, G349, I351 | 0.83 | 673 Å² | 98.1 |
| 4 | **V216** | D170, K172, V173, D193, K214, V216, D217, Q240 | 0.75 | 668 Å² | 97.6 |

None overlaps the N36 glycosylation site, none sits at a chain terminus, all are modelled at
pLDDT > 97. Full ranking of 55 patches, including the rejected ones and why they were rejected, is in
[`data/derived/target_patches_ranked.tsv`](data/derived/target_patches_ranked.tsv).

**This is a hypothesis, not a result.** It is a structure- and sequence-derived prediction that has
not been tested against a single patient serum. Saying so plainly is the point — see *Status* below.

### 4. Borrowing cedar's epitope map — and what it says about the four patches

Ragweed has no IgE map. But Amb a 1 belongs to the plant **pectate-lyase allergen family**, and one
family member is among the most heavily studied allergens in existence: **Cry j 1** from Japanese
cedar, driven by the scale of sugi pollinosis in Japan. IEDB holds real IgE assay data for it.

Cry j 1 and Amb a 1 are 42.9 % identical. Projecting the cedar data onto Amb a 1 numbering gives a
prior where there was none — for free.

One methodological trap had to be avoided: **IEDB records negative assays too.** For Cry j 1 the data
is a saturating overlapping-peptide scan — **37 peptides bound IgE, 160 did not.** Counting all 197 as
"epitopes" tiles the protein uniformly and erases the signal entirely. (This analysis made exactly
that mistake first; the corrected split is what the script now does.) The usable metric is the local
**hit rate** — of the cedar peptide evidence overlapping a region, what share was IgE-positive.
Protein-wide baseline: **0.24**.

**The result does not corroborate the four conservation-picked patches:**

| patch | hit rate | vs baseline |
|---|---|---|
| K101 | 0.29 | 1.2× |
| V216 | 0.27 | 1.1× |
| G349 | 0.20 | 0.8× |
| L361 | 0.16 | 0.6× |

All four sit at or below baseline. Conservation did not find the regions the immune system attacks in
the homologue. That is a negative result about our own method and it is reported as one.

**A different candidate emerges from the evidence instead.** The highest transferred hit rate belongs
to a patch centred on **S380** — `G45, A46, Y47, E373, E376, L379, S380, S383` — at **0.53, 2.2×
baseline**. Neighbouring patches (E373, Y47, G45) score highly too, so this is a consistent spatial
cluster rather than one lucky row. Conservation across ragweed isoforms is only 0.57, which is exactly
why the original filter buried it at rank #35.

So the project now holds **two competing targets, optimised for different things**:

- **K101** — will work across every Amb a 1 isoform, but nothing suggests IgE binds there.
- **S380 cluster** — the best available evidence that IgE binds this region of the fold, but an
  antibody would miss a fraction of natural isoforms.

Which is the better bet is not resolvable by computation. It is resolvable by one serum experiment.

Full analysis: [`data/derived/family_epitope_transfer.md`](data/derived/family_epitope_transfer.md).

### 5. Scoring both signals together — the current best answer

Conservation and transferred evidence disagreed, so the next step was to demand both: a geometric
mean of the two, so that failing either one cannot be bought off by excelling at the other, gated on
model quality, patch size, and how much cedar evidence actually overlaps each site (thin evidence is
flagged, not silently ranked). Full table: [`data/derived/combined_ranking.tsv`](data/derived/combined_ranking.tsv).

Two things came out of it.

**K101 survives.** It is the only patch in the whole set clearing both bars — conservation ≥ 0.75
(it has 0.91, the highest anywhere) and cedar signal ≥ 1.2× baseline. The conservation-first pick was
not vindicated as a *group*, but its best member holds up under an independent test.

**The ranking is really about faces, not patches.** Patches overlap in space, so a top-8 list
overstates how many distinct choices exist. Grouped by centroid separation, the top 8 collapse into
**three faces — effectively two**:

| face | patches | residues | best conservation | best cedar signal |
|---|---|---|---|---|
| **1** | E147 (#1), D122 (#2), **K101** (#3), V216 (#6) | 25 | **0.91** | 1.4× |
| **2** | G349 (#4), E373 (#5), N348 (#8) | 17 | 0.84 | **1.5×** |
| 3 | L361 (#7) | 8 | 0.85 | 0.6× — fails |

Face 1 holds three of the top four scores and the only both-bars patch. Face 2 carries the strongest
transferred IgE signal. Face 3 is a conservation artefact and should be dropped.

**Face 1 is the recommendation**, with Face 2 as the second arm of a two-antibody cocktail — they sit
36–51 Å apart, so both can be bound at once. S380, the evidence-only winner from step 4, falls to #12
once its poor conservation (0.57) and thin evidence volume are accounted for; it is not dead, but it
is not the lead.

### 6. One antibody will not cover ragweed and mugwort

Co-sensitisation to ragweed and mugwort is common, so a dual blocker was worth checking. Mugwort's
counterpart to Amb a 1 is **Art v 6**, 59.6 % identical. Across all 55 surface patches, **none reaches
80 % conservation on both plants** — the best, V216, manages 0.75/0.75. The two allergens diverge
precisely where they are most exposed, which is where an antibody has to bind.

**A single molecule covering both plants is not supported.** Covering both needs two antibodies. This
is a negative result, and publishing it is the point — it stops the next person spending a year on it.
See [`data/derived/mugwort_crossover.md`](data/derived/mugwort_crossover.md).

---

## Status — what is and is not established

| Claim | Standing |
|---|---|
| Amb a 1 has no experimental structure; IEDB has ~1 IgE peptide for it | **Verified** from PDB/IEDB APIs, reproducible by `scripts/` |
| Isoform identity is 67–82 %; 37.7 % of mature residues are invariant | **Computed** from UniProt sequences, reproducible |
| The four patches are conserved, exposed and geometrically compatible | **Computed** from AlphaFold models, reproducible |
| Cry j 1 IgE data is 37 positive / 160 negative peptides; hit-rate baseline 0.24 | **Computed** from IEDB, reproducible |
| The four conserved patches are *not* enriched for transferred cedar epitopes | **Computed** — a negative result about our own method |
| The S380 cluster carries the best transferred IgE signal (2.2× baseline) | **Computed**, but rests on 42.9 % identity to a different species |
| One antibody cannot cover both ragweed and mugwort | **Computed** from Art v 6 alignment |
| The four patches are IgE epitopes | **Untested hypothesis, and now with evidence pointing elsewhere** |
| Antibodies against them would block patient IgE | **Untested hypothesis** |
| A blocking-IgG cocktail would relieve ragweed symptoms | **Untested**, but directly precedented by REGN1908-1909 in cat allergy |

The gap between rows 3 and 4 is one inhibition ELISA. See [`protocols/experiments.md`](protocols/experiments.md).

### Known weaknesses of this analysis

1. ~~Surface exposure is computed on the Amb a 1.1 model only.~~ **Fixed** in
   `scripts/09_multiisoform_exposure.py`. SASA is now computed on all five isoform models and mapped
   into reference numbering. The worry was legitimate but did not bite: of 146 residues exposed in the
   reference, **120 are exposed in all five isoforms and only 2 are reference-only**. Of the top 8
   ranked patches, **7 are robust** (exposed in ≥ 4.5/5 isoforms on average) and none is fragile;
   K101, E373 and R113 are exposed in 5/5. Caveat that remains: five AlphaFold models share a method,
   so correlated errors stay correlated — this rules out the crude failure mode, not subtle ones.
2. **The structures are AlphaFold predictions, not experiments.** pLDDT > 97 across the selected
   patches is reassuring about the backbone; it says nothing about side-chain rotamers, which is what
   an antibody actually contacts.
3. **The 19-sequence set is dominated by North American reference material.** European invasive
   populations are barely represented, and that is where a large share of affected people live.
4. **Conservation is not the same as immunodominance, and we measured how little it buys us.**
   `scripts/05_epitope_likeness.py` compares the four selected patches against the other 51 surface
   patches on properties empirically associated with B-cell epitopes. Result: conservation sits at the
   **93rd percentile** — that is the signal the ranking is built on — but charge (58th), protrusion
   (60th), area (64th) and rigidity (58th) are all **indistinguishable from average surface**. The
   selection is therefore driven *entirely* by conservation, and this repository contains **no evidence
   whatsoever that these four patches are IgE epitopes.** Structure-based B-cell epitope predictors
   reach AUC ~0.6–0.7 in blind tests; none was used here, because none would have been trustworthy.

   What the analysis *does* answer reliably is a narrower question: **given** that you target a site on
   Amb a 1, will your antibody still work across natural variation? For these four, yes. That
   constraint is real and independent of where IgE turns out to bind.

---

## Reproduce it

```bash
pip install biopython numpy
python scripts/00_fetch_data.py        # UniProt, PDB, AlphaFold, IEDB — all public APIs
python scripts/01_conserved_surface.py # conservation x SASA on the reference isoform
python scripts/02_natural_variation.py # curate the natural Amb a 1 set from the lyase family
python scripts/03_target_patches.py    # rank patches for antibody targeting
python scripts/04_epitope_crosscheck.py# check against IEDB, check cocktail geometry
python scripts/05_epitope_likeness.py  # do the patches even look like epitopes? (mostly no)
python scripts/06_mugwort_crossover.py # can one antibody cover mugwort too? (no)
python scripts/07_family_epitope_transfer.py # borrow the cedar IgE map
python scripts/08_combined_ranking.py  # score both signals together -> the current answer
python scripts/09_multiisoform_exposure.py # is each patch on the surface of ALL five isoforms?
```

Then open `data/derived/target_patches.pml` in PyMOL to see the targets on the surface.

---

## What we are asking for

**If you are a lab with patient sera:** the fastest possible falsification of this work is an
inhibition ELISA or a peptide/mutant panel against the four patches. It is cheap. Please do it and
publish the answer either way — a negative result here is as useful as a positive one, because it
redirects everyone's effort.

**If you are a structural group:** Amb a 1 has never been crystallised. That is a publishable
structure sitting unclaimed, and it would replace the AlphaFold models this analysis rests on.

**If you are a company (ALK-Abelló, Stallergenes Greer, Regeneron, anyone):** take it. There is no
patent on anything in this repository and none will be filed. The target package is deliberately
positioned so it does not block you from patenting the antibodies you raise against it.

**Contact for all of the above: rvs.research@protonmail.com** — including to say the analysis is wrong.

**If you are an allergic person with no lab:** see [`protocols/experiments.md`](protocols/experiments.md).
There is real work you can do for the price of a used laptop.

---

## Licence

**CC0 1.0 Universal** — public domain, worldwide, no conditions. Use it commercially, republish it,
strip the attribution; none of that requires our permission.

CC0 waives copyright but not patents, so the patent commitment is stated separately in
[`NOTICE.md`](NOTICE.md): **no patent has been filed and none will be sought** on any target, epitope,
sequence or method here. Publishing is intended to create prior art and keep these targets public.

That deliberately leaves you free to patent the antibodies and formulations *you* develop against
these targets. We hold nothing back and we claim nothing. If this ends up in a drug, that is the
entire point.

Upstream data (UniProt, PDB, AlphaFold DB, IEDB) carries its own terms — see [`NOTICE.md`](NOTICE.md).

## Background reading

- Orengo *et al.* (2018) *Nature Communications* 9:1421 — anti-Fel d 1 IgG blocks cat allergy. The
  precedent this project is built on.
- Wopfner *et al.* (2005) *Int Arch Allergy Immunol* — ragweed allergen inventory.
- Bouley *et al.* (2015) *J Allergy Clin Immunol* — identification of Amb a 11.
- The IEDB and AlphaFold DB, whose emptiness on Amb a 1 defines the problem.
