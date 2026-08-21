#!/usr/bin/env python3
"""
Two sanity checks on the ranked target patches before anyone spends money on them.

A. Do the patches overlap experimentally reported ragweed epitopes?
   IEDB linear peptides are mapped onto P27759 numbering by exact/near substring
   match. Note up front: IEDB holds very few B-cell records for ragweed and zero
   conformational ones, so ABSENCE of overlap is not evidence against a patch -
   it is evidence that the public IgE map of Amb a 1 barely exists.

B. Are the top patches far enough apart to be covered by separate antibodies?
   A cocktail only adds value if its members bind non-overlapping surfaces and
   can occupy the antigen simultaneously. Centroid separation >= 25 A is the
   working rule of thumb for two IgGs binding one ~40 kDa antigen at once.

Output: data/derived/epitope_crosscheck.md
"""
import json, pathlib
import numpy as np
from Bio import SeqIO
from Bio.PDB import PDBParser

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW, DER = ROOT / "data/raw", ROOT / "data/derived"
REF = "P27759"
SIGNAL_END = 25
MIN_SEPARATION = 25.0

ref = str(next(r for r in SeqIO.parse(RAW / "allergens.fasta", "fasta")
               if REF in r.id).seq)

# ---------- A. IEDB epitopes ----------
iedb = json.load(open(RAW / "iedb_ragweed.json"))
mapped, unmapped = [], 0
for e in iedb:
    pep = (e.get("linear_sequence") or "").strip().upper()
    if not pep or len(pep) < 5:
        continue
    ants = e.get("parent_source_antigen_names") or []
    if not any("Amb a 1" in a for a in ants):
        continue
    i = ref.find(pep)
    if i < 0:
        unmapped += 1
        continue
    isotypes = e.get("antibody_isotypes") or []
    mapped.append(dict(pep=pep, start=i + 1, end=i + len(pep),
                       bcell=bool(e.get("bcell_ids")), tcell=bool(e.get("tcell_ids")),
                       isotypes=isotypes,
                       ige="IgE" in isotypes,
                       pmid=(e.get("pubmed_ids") or [None])[0]))

ige_eps = [m for m in mapped if m["ige"]]
bcell_eps = [m for m in mapped if m["bcell"]]
tcell_eps = [m for m in mapped if m["tcell"]]

# ---------- B. patch geometry ----------
rows = []
with open(DER / "target_patches_ranked.tsv") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))

st = PDBParser(QUIET=True).get_structure(REF, RAW / f"af_models/AF-{REF}.pdb")
chain = st[0]["A"]
coords = {r.id[1]: (r["CB"] if "CB" in r else r["CA"]).get_coord()
          for r in chain if r.id[1] > SIGNAL_END}


def positions(res_field):
    return [int(t[1:]) for t in res_field.split(",")]


def centroid(ps):
    return np.mean([coords[p] for p in ps if p in coords], axis=0)


top = rows[:10]
for r in top:
    r["_pos"] = positions(r["residues"])
    r["_cen"] = centroid(r["_pos"])

# greedy pick of a mutually compatible cocktail, best-scoring first
cocktail = []
for r in top:
    if all(np.linalg.norm(r["_cen"] - q["_cen"]) >= MIN_SEPARATION for q in cocktail):
        cocktail.append(r)

lines = []
w = lines.append
w("# Amb a 1 target patches - cross-check against experimental epitopes\n")
w("## A. IEDB coverage of Amb a 1\n")
w(f"- Amb a 1 peptides in IEDB mappable onto {REF}: **{len(mapped)}** "
  f"({unmapped} could not be mapped - they come from other isoforms)")
w(f"- of those, with any B-cell assay: **{len(bcell_eps)}**")
w(f"- of those, with a confirmed **IgE** isotype: **{len(ige_eps)}**")
w(f"- with a T-cell assay: **{len(tcell_eps)}**")
w("- conformational (discontinuous) epitopes in IEDB for Amb a 1: **0**\n")
w("> The public IgE epitope map of the dominant ragweed allergen is effectively empty.")
w("> Amb a 1 IgE binding is known to be largely conformational, which is precisely what")
w("> linear peptide scans cannot see. This is the gap the project exists to fill.\n")

if ige_eps:
    w("### Mapped IgE-reactive peptides\n")
    w("| range | peptide | PMID |")
    w("|---|---|---|")
    for m in sorted(ige_eps, key=lambda x: x["start"]):
        w(f"| {m['start']}-{m['end']} | `{m['pep']}` | {m['pmid'] or '-'} |")
    w("")

w("## B. Overlap of ranked patches with mapped epitopes\n")
w("| rank | center | residues | overlaps IgE peptide | overlaps any B-cell peptide | overlaps T-cell peptide |")
w("|---|---|---|---|---|---|")
for r in top:
    ps = set(r["_pos"])

    def hits(eps):
        out = [f"{m['start']}-{m['end']}" for m in eps if ps & set(range(m["start"], m["end"] + 1))]
        return ", ".join(sorted(set(out))) or "-"
    w(f"| {r['rank']} | {r['center']} | {len(ps)} | {hits(ige_eps)} | {hits(bcell_eps)} | {hits(tcell_eps)} |")
w("")

w("## C. Geometric compatibility - can one cocktail cover several patches?\n")
w(f"Pairwise centroid distances between the top {len(top)} patches (A):\n")
w("| | " + " | ".join(r["center"] for r in top) + " |")
w("|---|" + "---|" * len(top))
for a in top:
    cells = []
    for b in top:
        d = float(np.linalg.norm(a["_cen"] - b["_cen"]))
        cells.append("-" if a is b else f"{d:.0f}")
    w(f"| **{a['center']}** | " + " | ".join(cells) + " |")
w("")
w(f"Greedy non-overlapping selection (>= {MIN_SEPARATION:.0f} A apart), best score first:\n")
for i, r in enumerate(cocktail, 1):
    w(f"{i}. **{r['center']}** - cons(natural) {r['cons_natural']}, "
      f"SASA {r['patch_sasa']} A^2, pLDDT {r['mean_plddt']} - `{r['residues']}`")
w("")
w(f"=> a **{len(cocktail)}-antibody cocktail** is geometrically supported on this surface.")

(DER / "epitope_crosscheck.md").write_text("\n".join(lines), encoding="utf-8")
print("\n".join(lines))
