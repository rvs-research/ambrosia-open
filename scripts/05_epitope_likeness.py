#!/usr/bin/env python3
"""
Honesty check: do the top-ranked patches actually LOOK like antibody epitopes,
or did we just find the most conserved surface and call it a target?

These are different questions and the distinction matters:

  - Conservation predicts "an antibody raised here will work on every isoform".
    It says NOTHING about where IgE binds. Plants are under no selective pressure
    to hide from human IgE; Amb a 1 is conserved because pectate lyase has to fold
    and function, not because of immunology.

  - So we need an independent signal. Known B-cell/IgE epitopes are empirically
    enriched in: protruding surface, charged and polar residues, and flexible
    (low-pLDDT / high-B-factor) backbone.

This compares the four selected patches against every other surface patch on the
same protein. If they are indistinguishable from average surface, the ranking is
driven purely by conservation and should be described that way.

Output: data/derived/epitope_likeness.md
"""
import pathlib
import numpy as np
from Bio.PDB import PDBParser

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW, DER = ROOT / "data/raw", ROOT / "data/derived"
REF, SIGNAL_END = "P27759", 25
SELECTED = ["K101", "L361", "G349", "V216"]

CHARGED = set("DEKR")
POLAR = set("NQSTHY")


def load_tsv(p):
    rows = []
    with open(p) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
    return rows


patches = load_tsv(DER / "target_patches_ranked.tsv")
scores = {int(r["pos"]): r for r in load_tsv(DER / "ambA1_residue_scores.tsv")}

st = PDBParser(QUIET=True).get_structure(REF, RAW / f"af_models/AF-{REF}.pdb")
chain = st[0]["A"]
coords = {r.id[1]: (r["CB"] if "CB" in r else r["CA"]).get_coord()
          for r in chain if r.id[1] > SIGNAL_END}
com = np.mean(list(coords.values()), axis=0)


def describe(p):
    pos = [int(t[1:]) for t in p["residues"].split(",")]
    aas = [t[0] for t in p["residues"].split(",")]
    prot = float(np.mean([np.linalg.norm(coords[i] - com) for i in pos if i in coords]))
    return dict(
        center=p["center"],
        charged=sum(a in CHARGED for a in aas) / len(aas),
        polar=sum(a in POLAR for a in aas) / len(aas),
        protrusion=prot,
        plddt=float(p["mean_plddt"]),
        cons=float(p["cons_natural"]),
        sasa=float(p["patch_sasa"]),
    )


allp = [describe(p) for p in patches]
sel = [d for d in allp if d["center"] in SELECTED]
rest = [d for d in allp if d["center"] not in SELECTED]


def cmp(field, label, higher_is_epitope_like=True):
    s = np.mean([d[field] for d in sel])
    r = np.mean([d[field] for d in rest])
    # percentile of the selected mean within the full distribution
    dist = sorted(d[field] for d in allp)
    pct = 100.0 * sum(1 for v in dist if v < s) / len(dist)
    arrow = "higher" if s > r else "lower"
    return f"| {label} | {s:.2f} | {r:.2f} | {arrow} | {pct:.0f}th |"


lines = []
w = lines.append
w("# Do the selected patches look like epitopes, or just like conserved surface?\n")
w(f"Selected patches: {', '.join(SELECTED)}  |  compared against {len(rest)} other surface patches\n")
w("| property | selected 4 | all others | direction | percentile |")
w("|---|---|---|---|---|")
w(cmp("charged", "fraction charged (D/E/K/R)"))
w(cmp("polar", "fraction polar (N/Q/S/T/H/Y)"))
w(cmp("protrusion", "protrusion from centre of mass (A)"))
w(cmp("sasa", "exposed area (A^2)"))
w(cmp("plddt", "mean pLDDT (higher = more rigid)"))
w(cmp("cons", "conservation (natural)"))
w("")

chg_sel = np.mean([d["charged"] for d in sel])
chg_all = np.mean([d["charged"] for d in allp])
pro_sel = np.mean([d["protrusion"] for d in sel])
pro_all = np.mean([d["protrusion"] for d in allp])

w("## Reading\n")
w(f"- Charge: selected {chg_sel:.0%} vs surface average {chg_all:.0%}.")
w(f"- Protrusion: selected {pro_sel:.1f} A vs surface average {pro_all:.1f} A.\n")
if chg_sel > chg_all * 1.1 and pro_sel > pro_all * 1.02:
    verdict = ("The selected patches are more charged AND more protruding than typical surface. "
               "That is weakly epitope-like - consistent with, but far from proof of, IgE binding.")
elif chg_sel > chg_all * 1.1 or pro_sel > pro_all * 1.02:
    verdict = ("The selected patches differ from average surface on one epitope-associated property "
               "only. Weak, ambiguous signal.")
else:
    verdict = ("The selected patches are indistinguishable from average surface on epitope-associated "
               "properties. The ranking is driven ENTIRELY by conservation. Describe it that way and "
               "do not imply these are predicted epitopes.")
w(f"**Verdict:** {verdict}\n")
w("## The limit of this whole approach\n")
w("Structure-based B-cell epitope predictors reach AUC ~0.6-0.7 in blind tests - barely better than")
w("a coin flip. Nothing computed in this repository can establish where IgE binds. Conservation")
w("analysis answers a different and narrower question: *given* that you target a site, will the")
w("antibody still work across natural Amb a 1 variation? That answer is solid. The epitope question")
w("is not, and only a serum experiment closes it.")

(DER / "epitope_likeness.md").write_text("\n".join(lines), encoding="utf-8")
print("\n".join(lines))
