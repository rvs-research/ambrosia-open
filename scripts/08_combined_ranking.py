#!/usr/bin/env python3
"""
Rank Amb a 1 surface patches on BOTH signals at once.

Until now the project used one signal at a time and each ranking disagreed with the other:

  - conservation alone  -> K101, L361, G349, V216   (works on every isoform; no epitope evidence)
  - cedar IgE transfer  -> S380 cluster             (evidence it is attacked; poorly conserved)

A usable target needs both. An antibody against an unconserved site misses real pollen; an
antibody against a site IgE ignores blocks nothing. So combine them multiplicatively - a
geometric mean, so that being bad at either one cannot be bought off by being good at the other.

Two honesty gates are built in:
  - evidence volume: the cedar hit rate for a patch backed by almost no overlapping peptides is
    noise. Patches below the median evidence volume are flagged, not silently ranked.
  - the cedar signal is a transfer across 42.9 % identity to a different plant. It is a prior,
    not a measurement, and the combined score inherits that weakness.

Output: data/derived/combined_ranking.tsv
        data/derived/combined_ranking.md
"""
import pathlib
import numpy as np
from Bio.PDB import PDBParser

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW, DER = ROOT / "data/raw", ROOT / "data/derived"
REF, SIGNAL_END = "P27759", 25
MIN_SEPARATION = 25.0
PREVIOUS = {"K101", "L361", "G349", "V216"}


def load_tsv(p):
    rows = []
    with open(p) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
    return rows


patches = load_tsv(DER / "target_patches_ranked.tsv")
cedar = {r["center"]: r for r in load_tsv(DER / "cedar_transfer_per_patch.tsv")}
baseline_hit = float(next(iter(cedar.values()))["baseline_hit"])

st = PDBParser(QUIET=True).get_structure(REF, RAW / f"af_models/AF-{REF}.pdb")
coords = {r.id[1]: (r["CB"] if "CB" in r else r["CA"]).get_coord()
          for r in st[0]["A"] if r.id[1] > SIGNAL_END}

merged = []
for p in patches:
    c = cedar.get(p["center"])
    if c is None:
        continue
    pos = [int(t[1:]) for t in p["residues"].split(",")]
    merged.append(dict(
        center=p["center"], cons_rank=int(p["rank"]),
        cons=float(p["cons_natural"]), hit=float(c["hit_rate"]),
        evidence=float(c["evidence_volume"]),
        sasa=float(p["patch_sasa"]), plddt=float(p["mean_plddt"]),
        flags=p["flags"], residues=p["residues"], pos=pos,
        centroid=np.mean([coords[i] for i in pos if i in coords], axis=0),
    ))

med_evidence = float(np.median([m["evidence"] for m in merged]))

# normalise each signal to 0-1 across the observed range, then take their geometric mean
cons_v = np.array([m["cons"] for m in merged])
hit_v = np.array([m["hit"] for m in merged])
norm = lambda v: (v - v.min()) / (v.max() - v.min()) if v.max() > v.min() else np.zeros_like(v)
cons_n, hit_n = norm(cons_v), norm(hit_v)

for m, cn, hn in zip(merged, cons_n, hit_n):
    m["cons_n"], m["hit_n"] = float(cn), float(hn)
    # geometric mean: a zero on either axis zeroes the patch, which is the intended behaviour
    m["combined"] = float(np.sqrt(max(cn, 0) * max(hn, 0)))
    gates = 1.0
    if m["flags"] != "-":
        gates *= 0.5
    if m["evidence"] < med_evidence:
        gates *= 0.7
        m["thin_evidence"] = True
    else:
        m["thin_evidence"] = False
    m["combined"] *= gates * min(m["sasa"] / 800.0, 1.2) * (m["plddt"] / 100.0)

merged.sort(key=lambda m: -m["combined"])

# a cocktail needs patches far enough apart to be bound simultaneously
cocktail = []
for m in merged:
    if m["combined"] <= 0:
        continue
    if all(np.linalg.norm(m["centroid"] - q["centroid"]) >= MIN_SEPARATION for q in cocktail):
        cocktail.append(m)
    if len(cocktail) == 4:
        break

with open(DER / "combined_ranking.tsv", "w") as fh:
    fh.write("rank\tcenter\tcombined\tconservation\tcedar_hit_rate\tcedar_vs_baseline"
             "\tevidence_volume\tthin_evidence\tconservation_only_rank\tsasa\tplddt\tflags\tresidues\n")
    for i, m in enumerate(merged, 1):
        fh.write(f"{i}\t{m['center']}\t{m['combined']:.4f}\t{m['cons']:.3f}\t{m['hit']:.3f}\t"
                 f"{m['hit'] / baseline_hit:.2f}\t{m['evidence']:.2f}\t{int(m['thin_evidence'])}\t"
                 f"{m['cons_rank']}\t{m['sasa']:.0f}\t{m['plddt']:.1f}\t{m['flags']}\t{m['residues']}\n")

lines = []
w = lines.append
w("# Combined ranking: conservation x transferred IgE evidence\n")
w("Both signals at once, as a geometric mean, so a patch cannot compensate for failing one of them.")
w(f"Cedar hit-rate baseline: {baseline_hit:.2f}. Median evidence volume: {med_evidence:.1f} "
  "(patches below it are marked *thin*).\n")
w("| # | patch | combined | conserved | cedar hit | vs base | evidence | was #N on conservation |")
w("|---|---|---|---|---|---|---|---|")
for i, m in enumerate(merged[:15], 1):
    tag = " [thin]" if m["thin_evidence"] else ""
    old = " <-prev" if m["center"] in PREVIOUS else ""
    w(f"| {i} | **{m['center']}**{old} | {m['combined']:.3f} | {m['cons']:.2f} | {m['hit']:.2f} | "
      f"{m['hit'] / baseline_hit:.1f}x | {m['evidence']:.1f}{tag} | #{m['cons_rank']} |")
w("\n`<-prev` = one of the four patches selected on conservation alone.\n")

w("## Where the previous four landed\n")
w("| patch | combined rank | why it moved |")
w("|---|---|---|")
for c in sorted(PREVIOUS):
    m = next((x for x in merged if x["center"] == c), None)
    if m is None:
        continue
    i = merged.index(m) + 1
    reason = ("cedar evidence at or below baseline" if m["hit"] <= baseline_hit
              else "held up on both signals")
    w(f"| {c} | #{i} | {reason} ({m['hit'] / baseline_hit:.1f}x baseline) |")
w("")

w(f"## Proposed cocktail (>= {MIN_SEPARATION:.0f} A apart, both signals)\n")
for i, m in enumerate(cocktail, 1):
    w(f"{i}. **{m['center']}** - combined {m['combined']:.3f}, conservation {m['cons']:.2f}, "
      f"cedar hit {m['hit']:.2f} ({m['hit'] / baseline_hit:.1f}x), {m['sasa']:.0f} A^2"
      + ("  [thin evidence]" if m["thin_evidence"] else ""))
    w(f"   `{m['residues']}`")
w("")

# The ranking lists patches, but patches overlap in space. Collapse the top hits into the
# distinct FACES of the protein they actually represent - that is the real unit of targeting.
TOP_N = 8
top = merged[:TOP_N]
faces, assigned = [], set()
for m in top:
    if m["center"] in assigned:
        continue
    # only take patches not already claimed, or a patch bridging two groups lands in both
    grp = [q for q in top if q["center"] not in assigned
           and np.linalg.norm(m["centroid"] - q["centroid"]) < MIN_SEPARATION]
    for q in grp:
        assigned.add(q["center"])
    faces.append(grp)

w(f"## The top {TOP_N} patches collapse into {len(faces)} faces\n")
w("Patches overlap in space, so a ranked list overstates how many distinct choices exist. Grouping")
w(f"the top {TOP_N} by centroid separation (< {MIN_SEPARATION:.0f} A = same face):\n")
for i, grp in enumerate(faces, 1):
    members = ", ".join(f"{q['center']} (#{merged.index(q) + 1})" for q in grp)
    res = sorted({t for q in grp for t in q["residues"].split(",")}, key=lambda t: int(t[1:]))
    best_c = max(q["cons"] for q in grp)
    best_h = max(q["hit"] for q in grp)
    w(f"**Face {i}** - {members}")
    # a face is spatial, not sequential: distant residues in the chain can sit side by side
    w(f"  - {len(res)} residues: `{','.join(res)}`")
    w(f"  - best conservation in face: {best_c:.2f}; best cedar signal: {best_h / baseline_hit:.1f}x baseline")
    w("")

best = merged[0]
survivors = [m for m in merged[:10] if m["cons"] >= 0.75 and m["hit"] >= baseline_hit * 1.2]
w("## Reading\n")
if survivors:
    w(f"**{len(survivors)} patch(es) clear both bars** (conservation >= 0.75 AND cedar signal >= 1.2x "
      f"baseline): {', '.join(m['center'] for m in survivors)}.")
    w("These are the only sites in this analysis that are simultaneously worth targeting and likely to")
    w("be targetable across natural pollen. If anything in this repository deserves an experiment")
    w("first, it is this short list.\n")
else:
    w("**No patch clears both bars** (conservation >= 0.75 and cedar signal >= 1.2x baseline).")
    w("The two requirements genuinely conflict on this protein: the conserved surfaces are not the")
    w("attacked ones, and vice versa. That is a real finding about Amb a 1, not a defect of the")
    w("scoring - and it means any real programme must consciously trade coverage against potency")
    w(f"rather than assume a site exists that does both. Best compromise available: **{best['center']}** "
      f"(conservation {best['cons']:.2f}, cedar {best['hit'] / baseline_hit:.1f}x baseline).\n")

w("## What this still is not\n")
w("The cedar signal is transferred across 42.9 % identity from a different plant with a largely")
w("separate patient population. It is the best free prior available for a protein with no IgE map of")
w("its own - and it remains a prior. No site in this table has been shown to bind human IgE to")
w("ragweed. One inhibition experiment on one serum outweighs this entire file.")

(DER / "combined_ranking.md").write_text("\n".join(lines), encoding="utf-8")
print("\n".join(lines))
