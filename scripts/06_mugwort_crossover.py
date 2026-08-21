#!/usr/bin/env python3
"""
Does any Amb a 1 target patch also exist on mugwort Art v 6?

Ragweed (Ambrosia) and mugwort (Artemisia) are both Asteraceae and their pollen
seasons overlap. Many patients react to both. Art v 6 is the mugwort pectate lyase -
the structural counterpart of Amb a 1.

If a target patch is conserved in BOTH, one blocking antibody covers two plants.
That roughly doubles the addressable patient population for the same molecule, which
is the difference between a niche product and a viable one.

This is free to compute and needs no reagents.

Output: data/derived/mugwort_crossover.md
"""
import pathlib, urllib.request
import numpy as np
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW, DER = ROOT / "data/raw", ROOT / "data/derived"

REF = "P27759"            # Amb a 1.1 - ragweed
ARTV6 = "A0PJ16"          # Artemisia vulgaris pectate lyase = Art v 6
SELECTED = ["K101", "L361", "G349", "V216"]

STD = set("ACDEFGHIKLMNPQRSTVWY")
clean = lambda s: "".join(c if c in STD else "X" for c in s.upper())

# fetch Art v 6 if absent
f = RAW / "artv6.fasta"
if not f.exists():
    url = f"https://rest.uniprot.org/uniprotkb/{ARTV6}.fasta"
    f.write_bytes(urllib.request.urlopen(url, timeout=60).read())

ref = clean(str(next(r for r in SeqIO.parse(RAW / "allergens.fasta", "fasta") if REF in r.id).seq))
artv6 = clean(str(next(SeqIO.parse(f, "fasta")).seq))

aligner = Align.PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1)
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aln = aligner.align(ref, artv6)[0]

# map every Amb a 1 position to the aligned Art v 6 residue
mapping, ri = {}, -1
same = tot = 0
for ca, cb in zip(aln[0], aln[1]):
    if ca != "-":
        ri += 1
        mapping[ri + 1] = cb
        tot += 1
        same += (ca == cb)
overall = same / tot

# load the ranked patches
rows = []
with open(DER / "target_patches_ranked.tsv") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))

lines = []
w = lines.append
w("# Do the ragweed target patches survive on mugwort Art v 6?\n")
w(f"Amb a 1 ({REF}) vs Art v 6 ({ARTV6}), full length: **{overall * 100:.1f} % identical**.\n")
w("A patch conserved in both means one antibody could block ragweed *and* mugwort.\n")
w("| rank | patch | ragweed residues | mugwort residues | identical | verdict |")
w("|---|---|---|---|---|---|")

results = []
for r in rows[:10]:
    toks = r["residues"].split(",")
    pos = [int(t[1:]) for t in toks]
    mug = [mapping.get(p, "-") for p in pos]
    hits = sum(1 for t, m in zip(toks, mug) if t[0] == m)
    frac = hits / len(pos)
    mugstr = ",".join(f"{m}{p}" for m, p in zip(mug, pos))
    if frac >= 0.85:
        verdict = "**SHARED** - one antibody could cover both"
    elif frac >= 0.6:
        verdict = "partial"
    else:
        verdict = "ragweed-specific"
    results.append((r["center"], frac, verdict, r["cons_natural"]))
    star = " *" if r["center"] in SELECTED else ""
    w(f"| {r['rank']}{star} | {r['center']} | `{r['residues']}` | `{mugstr}` | "
      f"{hits}/{len(pos)} ({frac * 100:.0f} %) | {verdict} |")
w("\n`*` = patch selected for the ragweed cocktail in the main README.\n")

sel = [x for x in results if x[0] in SELECTED]
best = max(sel, key=lambda x: x[1])
shared = [x for x in results if x[1] >= 0.85]

w("## Reading\n")
w(f"- Best cross-reactive patch among the selected four: **{best[0]}**, "
  f"{best[1] * 100:.0f} % identical on mugwort.")
w(f"- Patches shared at >= 85 % across the top 10: "
  f"**{', '.join(x[0] for x in shared) if shared else 'none'}**.\n")

if shared:
    w("A dual-plant blocker is therefore **not ruled out by sequence**. That matters: ragweed and")
    w("mugwort seasons overlap, co-sensitisation is common, and a molecule covering both is worth")
    w("far more than one covering either alone.\n")
else:
    w("No patch clears 85 %. The two allergens diverge exactly where they are most exposed, which is")
    w("normal - surface residues are the least constrained. A dual blocker would need a different")
    w("target site from the ragweed-optimal one, and that is a real trade-off, not a detail.\n")

# ---------------------------------------------------------------
# The ragweed-optimal patches were chosen without mugwort in mind.
# Ask the other question: scanning ALL patches, does a dual target exist anywhere?
# ---------------------------------------------------------------
dual = []
for r in rows:
    toks = r["residues"].split(",")
    pos = [int(t[1:]) for t in toks]
    mug = [mapping.get(p, "-") for p in pos]
    frac_mug = sum(1 for t, m in zip(toks, mug) if t[0] == m) / len(pos)
    cons_rag = float(r["cons_natural"])
    # a dual target must hold up in BOTH plants - the weaker side caps the value
    dual.append((r["center"], cons_rag, frac_mug, min(cons_rag, frac_mug),
                 float(r["patch_sasa"]), ",".join(f"{m}{p}" for m, p in zip(mug, pos)),
                 r["residues"]))
dual.sort(key=lambda x: -x[3])

w("## Scanning all patches for a dual ragweed+mugwort target\n")
w(f"The four patches above were optimised for ragweed alone. Searching all {len(rows)} surface")
w("patches for sites that hold up in *both* plants, scored by the weaker of the two:\n")
w("| patch | conserved in ragweed | identical on mugwort | weaker side | area |")
w("|---|---|---|---|---|")
for c, cr, fm, mn, area, mugstr, ragstr in dual[:8]:
    w(f"| {c} | {cr:.2f} | {fm:.2f} | **{mn:.2f}** | {area:.0f} A^2 |")
w("")

best_dual = dual[0]
if best_dual[3] >= 0.80:
    w(f"**A dual target does exist: {best_dual[0]}** - {best_dual[1]:.0%} conserved across ragweed")
    w(f"isoforms and {best_dual[2]:.0%} identical on mugwort. Residues (ragweed numbering):")
    w(f"`{best_dual[6]}`. This is a better starting point than the ragweed-only cocktail if the")
    w("goal is to help co-sensitised patients, who are a large share of the affected population.\n")
else:
    w(f"**No dual target reaches 0.80 on both sides.** Best available is {best_dual[0]} at")
    w(f"{best_dual[3]:.2f} on its weaker side ({best_dual[1]:.0%} ragweed / {best_dual[2]:.0%} mugwort).")
    w("A single antibody covering both plants is therefore not supported by this analysis. Covering")
    w("both would need two separate antibodies, one per plant - which is a real cost, and worth")
    w("knowing before anyone designs anything.\n")

w("## The same caveat as everywhere else\n")
w("This is sequence conservation only. It says an antibody *could* physically bind both proteins at")
w("this site. It does not say IgE binds there in either plant. Nothing here has been tested.")

(DER / "mugwort_crossover.md").write_text("\n".join(lines), encoding="utf-8")
print("\n".join(lines))
