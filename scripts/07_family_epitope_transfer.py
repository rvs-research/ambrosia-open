#!/usr/bin/env python3
"""
Borrow the IgE epitope map that ragweed does not have.

The problem: Amb a 1 has ~1 curated IgE peptide in IEDB. Nothing to build on.

The opportunity: Amb a 1 belongs to the plant pectate-lyase allergen family, and one
member of that family is among the most intensively studied allergens on earth -
Cry j 1 from Japanese cedar, because sugi pollinosis affects a large share of Japan.
IEDB holds hundreds of B-cell/IgE records for it.

So: map the Cry j 1 IgE epitopes onto the shared fold, project them into Amb a 1
numbering, and ask whether they land on the four patches we selected on conservation
alone. If they do, the selection stops being a guess.

HONEST LIMIT, stated up front: IgE epitopes are largely species-specific, and cedar
and ragweed do not cross-react much clinically. Homologous position is NOT the same
as homologous epitope. What this can legitimately show is whether the immune system
tends to focus on the same REGIONS of this fold across species - which is a real
phenomenon in allergen families and is hypothesis-generating, not proof.

Output: data/derived/family_epitope_transfer.md
"""
import json, pathlib, urllib.request
import numpy as np
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW, DER = ROOT / "data/raw", ROOT / "data/derived"

REF = "P27759"        # Amb a 1.1 - ragweed
CRYJ1 = "P18632"      # Cry j 1 - Japanese cedar
CEDAR_TAXON = 3369
SELECTED = ["K101", "L361", "G349", "V216"]

STD = set("ACDEFGHIKLMNPQRSTVWY")
clean = lambda s: "".join(c if c in STD else "X" for c in s.upper())


def fetch(path, url):
    if not path.exists():
        path.write_bytes(urllib.request.urlopen(url, timeout=90).read())
    return path


fetch(RAW / "cryj1.fasta", f"https://rest.uniprot.org/uniprotkb/{CRYJ1}.fasta")
fetch(RAW / "iedb_cedar.json",
      f"https://query-api.iedb.org/epitope_search?parent_source_antigen_source_org_iri="
      f"eq.NCBITaxon:{CEDAR_TAXON}&select=linear_sequence,parent_source_antigen_names,"
      f"antibody_isotypes,qualitative_measures,bcell_ids,pubmed_ids&limit=1000")

ref = clean(str(next(r for r in SeqIO.parse(RAW / "allergens.fasta", "fasta") if REF in r.id).seq))
cry = clean(str(next(SeqIO.parse(RAW / "cryj1.fasta", "fasta")).seq))

# ---- 1. Cry j 1 IgE epitopes, mapped onto Cry j 1 numbering ----
# CRITICAL: IEDB records negative assay results too. The cedar set is dominated by
# overlapping-peptide scans where most peptides did NOT bind IgE. Treating every record
# as an epitope tiles the whole protein uniformly and destroys all signal. Split them.
cedar = json.load(open(RAW / "iedb_cedar.json"))
pos_eps, neg_eps = [], []
for e in cedar:
    if not any("Cry j 1" in a for a in (e.get("parent_source_antigen_names") or [])):
        continue          # Cry j 2 is a polygalacturonase - different fold, not transferable
    if "IgE" not in (e.get("antibody_isotypes") or []):
        continue
    pep = clean((e.get("linear_sequence") or "").strip())
    if len(pep) < 5:
        continue
    i = cry.find(pep)
    if i < 0:
        continue
    measures = e.get("qualitative_measures") or []
    rng = (i + 1, i + len(pep))
    if any("Positive" in m for m in measures):
        pos_eps.append(rng)
    elif measures == ["Negative"]:
        neg_eps.append(rng)

uniq = sorted(set(pos_eps))
uniq_neg = sorted(set(neg_eps))

# ---- 2. align Cry j 1 -> Amb a 1, project epitope coverage ----
aligner = Align.PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1)
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aln = aligner.align(ref, cry)[0]

ref2cry, ri, ci = {}, 0, 0
for ca, cb in zip(aln[0], aln[1]):
    if ca != "-":
        ri += 1
    if cb != "-":
        ci += 1
    if ca != "-" and cb != "-":
        ref2cry[ri] = ci
identity = sum(1 for ca, cb in zip(aln[0], aln[1]) if ca == cb and ca != "-") / len(ref)

# coverage by IgE-POSITIVE cedar peptides, and separately by peptides tested and found NEGATIVE
density = np.zeros(len(ref) + 1)
neg_density = np.zeros(len(ref) + 1)
tested = np.zeros(len(ref) + 1, dtype=bool)
for p in range(1, len(ref) + 1):
    c = ref2cry.get(p)
    if c is None:
        continue
    density[p] = sum(1 for a, b in uniq if a <= c <= b)
    neg_density[p] = sum(1 for a, b in uniq_neg if a <= c <= b)
    tested[p] = density[p] > 0 or neg_density[p] > 0

# ---- 3. score every patch by transferred epitope density ----
rows = []
with open(DER / "target_patches_ranked.tsv") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))

scored = []
for r in rows:
    pos = [int(t[1:]) for t in r["residues"].split(",")]
    p_cov = float(np.mean([density[p] for p in pos]))
    n_cov = float(np.mean([neg_density[p] for p in pos]))
    # of the cedar peptide evidence overlapping this region, what share was IgE-POSITIVE
    hit_rate = p_cov / (p_cov + n_cov) if (p_cov + n_cov) > 0 else float("nan")
    scored.append(dict(center=r["center"], rank=int(r["rank"]),
                       mean_cov=p_cov, neg_cov=n_cov, hit_rate=hit_rate,
                       frac_in_epitope=float(np.mean([density[p] > 0 for p in pos])),
                       cons=float(r["cons_natural"]), residues=r["residues"]))
scored = [s for s in scored if not np.isnan(s["hit_rate"])]
scored.sort(key=lambda x: -x["hit_rate"])

mature = range(26, len(ref) + 1)
baseline = float(np.mean([density[p] for p in mature]))
baseline_neg = float(np.mean([neg_density[p] for p in mature]))
baseline_hit = baseline / (baseline + baseline_neg) if (baseline + baseline_neg) > 0 else 0

# export for script 08, which combines this evidence with conservation
with open(DER / "cedar_transfer_per_patch.tsv", "w") as fh:
    fh.write("center\thit_rate\tpos_cov\tneg_cov\tevidence_volume\tbaseline_hit\n")
    for s in scored:
        fh.write(f"{s['center']}\t{s['hit_rate']:.4f}\t{s['mean_cov']:.3f}\t{s['neg_cov']:.3f}\t"
                 f"{s['mean_cov'] + s['neg_cov']:.3f}\t{baseline_hit:.4f}\n")

lines = []
w = lines.append
w("# Transferring the cedar IgE epitope map onto ragweed\n")
w(f"Cry j 1 ({CRYJ1}) vs Amb a 1 ({REF}): **{identity * 100:.1f} % identical** over the alignment.\n")
w(f"- Cry j 1 peptides that **bound IgE**: **{len(uniq)}**")
w(f"- Cry j 1 peptides tested and found **negative**: **{len(uniq_neg)}**")
w(f"- protein-wide hit rate (positive / all tested evidence): **{baseline_hit:.2f}**\n")
w("Most of the cedar data is a saturating overlapping-peptide scan, and most peptides did NOT bind.")
w("Counting every tested peptide as an epitope would tile the protein uniformly and erase all signal,")
w("so positives and negatives are kept apart. The metric below is the local hit rate: of the cedar")
w("peptide evidence overlapping this region, what share was IgE-positive.\n")
w("| patch | conservation rank | hit rate | vs baseline | pos cov | neg cov | conserved |")
w("|---|---|---|---|---|---|---|")
for s in scored[:12]:
    star = " *" if s["center"] in SELECTED else ""
    ratio = s["hit_rate"] / baseline_hit if baseline_hit else 0
    w(f"| {s['center']}{star} | #{s['rank']} | **{s['hit_rate']:.2f}** | {ratio:.1f}x | "
      f"{s['mean_cov']:.1f} | {s['neg_cov']:.1f} | {s['cons']:.2f} |")
w("\n`*` = one of the four patches selected on conservation alone.\n")

sel = [s for s in scored if s["center"] in SELECTED]
best_sel = max(sel, key=lambda x: x["hit_rate"])
top = scored[0]

w("## Reading\n")
for s in sorted(sel, key=lambda x: -x["hit_rate"]):
    ratio = s["hit_rate"] / baseline_hit if baseline_hit else 0
    w(f"- **{s['center']}** (selected): hit rate {s['hit_rate']:.2f} = {ratio:.1f}x baseline.")
w("")
if best_sel["hit_rate"] > baseline_hit * 1.3:
    w(f"**The conservation-only selection is partly corroborated.** {best_sel['center']} sits in a")
    w("region that is immunodominant in the cedar homologue. That is independent evidence - the")
    w("conservation analysis knew nothing about epitopes - and it upgrades that patch from guess to")
    w("hypothesis with support.\n")
else:
    w("**The selected patches are NOT enriched for transferred epitopes.** Where the immune system")
    w("attacks the cedar homologue is not where our conservation filter pointed. Two readings, and")
    w("we cannot yet tell them apart: either conservation is the wrong filter for finding epitopes")
    w("(likely), or cedar and ragweed genuinely differ in what IgE sees (also likely).\n")
if top["center"] not in SELECTED:
    w(f"Highest transferred hit rate of any patch: **{top['center']}** ({top['hit_rate']:.2f} = "
      f"{top['hit_rate'] / baseline_hit if baseline_hit else 0:.1f}x baseline, conservation "
      f"{top['cons']:.2f}) - `{top['residues']}`. It was ranked #{top['rank']} on conservation.")
    w("If the goal is to hit an IgE epitope rather than merely a conserved surface, this deserves a")
    w("second look.\n")

# regions the cedar data actively argues against
dead = [s for s in scored if s["hit_rate"] == 0.0 and s["neg_cov"] >= 3]
if dead:
    w(f"**Negative evidence.** {len(dead)} patches sit in regions where cedar peptides were tested")
    w("and consistently failed to bind IgE: " + ", ".join(s["center"] for s in dead[:12]) +
      ("..." if len(dead) > 12 else "") + ".")
    w("Weak grounds to exclude an Amb a 1 site outright, but free grounds to rank it last.\n")

w("## What this is worth\n")
w("Cedar and ragweed share a fold, not a patient population. Clinical cross-reactivity between them")
w("is limited, and an epitope at a homologous position is not the same epitope. This analysis cannot")
w("establish that any Amb a 1 site binds human IgE.")
w("")
w("What it does do is replace *no information at all* with a prior drawn from the best-studied member")
w("of the same allergen family - and it costs nothing, which matters when reagents are out of reach.")

(DER / "family_epitope_transfer.md").write_text("\n".join(lines), encoding="utf-8")
print("\n".join(lines))
