#!/usr/bin/env python3
"""
Rank conformational surface patches on Amb a 1 by how usable they are as targets
for a passive blocking-IgG cocktail.

A patch is a good target only if it is simultaneously:
  1. solvent-exposed        - an IgG has to physically reach it
  2. conserved across the natural Amb a 1 population (19 seqs), not just the
     5 reference isoforms - otherwise the mAb misses a fraction of real pollen
  3. modelled confidently   - low pLDDT means we do not know the geometry
  4. large enough           - a mAb epitope buries ~600-900 A^2 of antigen surface
  5. not the N-glycan       - plant CCD glycans are IgE-reactive but clinically
                              near-irrelevant, and glycoform varies; avoid N36

Outputs: data/derived/target_patches_ranked.tsv
         data/derived/target_patches.pml   (PyMOL session: colour the targets)
"""
import pathlib
import numpy as np
from Bio.PDB import PDBParser

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW, DER = ROOT / "data/raw", ROOT / "data/derived"

REF = "P27759"
SIGNAL_END = 25
GLYCO_SITE = 36            # UniProt: N-linked GlcNAc on N36
RSA_EXPOSED = 0.25
PATCH_RADIUS = 10.0
MIN_PATCH_RES = 6
MIN_PLDDT = 80.0
TERMINAL_MARGIN = 8        # residues at either end of the mature chain are floppy in silico


def load_tsv(path):
    rows = []
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
    return rows


struct_rows = {int(r["pos"]): r for r in load_tsv(DER / "ambA1_residue_scores.tsv")}
nat_rows = {int(r["pos"]): r for r in load_tsv(DER / "ambA1_conservation_natural.tsv")}
n_seqs = int(next(iter(nat_rows.values()))["n_seqs"])

st = PDBParser(QUIET=True).get_structure(REF, RAW / f"af_models/AF-{REF}.pdb")
chain = st[0]["A"]
coords = {}
for res in chain:
    i = res.id[1]
    if i <= SIGNAL_END:
        continue
    at = res["CB"] if "CB" in res else res["CA"]
    coords[i] = at.get_coord()

last = max(coords)
merged = {}
for i, s in struct_rows.items():
    if i not in nat_rows:
        continue
    merged[i] = dict(
        pos=i, aa=s["aa"],
        rsa=float(s["rsa"]), sasa=float(s["sasa"]), plddt=float(s["plddt"]),
        cons_iso=float(s["conservation"]),
        cons_nat=float(nat_rows[i]["conservation_natural"]),
        variants=nat_rows[i]["observed_aa"],
    )

surface = [i for i, r in merged.items() if r["rsa"] >= RSA_EXPOSED]

patches = []
for c in surface:
    mem = [p for p in surface if np.linalg.norm(coords[p] - coords[c]) <= PATCH_RADIUS]
    if len(mem) < MIN_PATCH_RES:
        continue
    rs = [merged[p] for p in mem]
    area = sum(r["sasa"] for r in rs)
    plddt = float(np.mean([r["plddt"] for r in rs]))
    cons_nat = float(np.mean([r["cons_nat"] for r in rs]))
    cons_iso = float(np.mean([r["cons_iso"] for r in rs]))
    n_inv = sum(1 for r in rs if r["cons_nat"] == 1.0)

    flags = []
    if GLYCO_SITE in mem:
        flags.append("GLYCAN")
    if any(p <= SIGNAL_END + TERMINAL_MARGIN or p >= last - TERMINAL_MARGIN for p in mem):
        flags.append("TERMINUS")
    if plddt < MIN_PLDDT:
        flags.append("LOW_PLDDT")

    # cocktail-ability: conservation dominates (a mAb that misses isoforms is useless),
    # surface area gates whether an IgG paratope can get enough contact.
    score = cons_nat ** 2 * min(area / 800.0, 1.25) * (plddt / 100.0)
    if flags:
        score *= 0.5 ** len(flags)

    patches.append(dict(center=c, center_aa=merged[c]["aa"], n=len(mem), area=area,
                        plddt=plddt, cons_nat=cons_nat, cons_iso=cons_iso,
                        frac_inv=n_inv / len(mem), score=score,
                        flags=";".join(flags) or "-",
                        members=sorted(mem)))

# collapse patches that are essentially the same surface (>70% shared residues)
patches.sort(key=lambda p: -p["score"])
final = []
for p in patches:
    ms = set(p["members"])
    if any(len(ms & set(q["members"])) / len(ms) > 0.70 for q in final):
        continue
    final.append(p)

with open(DER / "target_patches_ranked.tsv", "w") as fh:
    fh.write("rank\tcenter\tn_res\tscore\tcons_natural\tcons_isoform\tfrac_invariant"
             "\tpatch_sasa\tmean_plddt\tflags\tresidues\n")
    for k, p in enumerate(final, 1):
        res = ",".join(f"{merged[i]['aa']}{i}" for i in p["members"])
        fh.write(f"{k}\t{p['center_aa']}{p['center']}\t{p['n']}\t{p['score']:.3f}\t{p['cons_nat']:.3f}\t"
                 f"{p['cons_iso']:.3f}\t{p['frac_inv']:.3f}\t{p['area']:.0f}\t{p['plddt']:.1f}\t"
                 f"{p['flags']}\t{res}\n")

colours = ["red", "orange", "yellow", "green", "cyan", "magenta"]
with open(DER / "target_patches.pml", "w") as fh:
    fh.write(f"# Amb a 1 ({REF}) blocking-antibody target patches\n")
    fh.write(f"load ../data/raw/af_models/AF-{REF}.pdb, amba1\n")
    fh.write(f"hide everything\nshow surface, amba1 and resi {SIGNAL_END + 1}-{last}\n")
    fh.write("color grey80, amba1\n")
    for k, p in enumerate(final[:6], 1):
        sel = "+".join(str(i) for i in p["members"])
        fh.write(f"select target{k}, amba1 and resi {sel}\n")
        fh.write(f"color {colours[k - 1]}, target{k}\n")
    fh.write("set transparency, 0.1\nbg_color white\norient\n")

print(f"Amb a 1 target-patch ranking  (natural conservation over {n_seqs} sequences)\n")
print(f"{'#':>2} {'center':>7} {'n':>3} {'score':>6} {'cons':>6} {'%inv':>5} "
      f"{'SASA':>6} {'pLDDT':>6}  {'flags':<16} residues")
for k, p in enumerate(final[:15], 1):
    res = ",".join(f"{merged[i]['aa']}{i}" for i in p["members"])
    print(f"{k:>2} {p['center_aa']}{p['center']:>6} {p['n']:>3} {p['score']:>6.3f} "
          f"{p['cons_nat']:>6.3f} {p['frac_inv'] * 100:>4.0f}% {p['area']:>6.0f} {p['plddt']:>6.1f}  "
          f"{p['flags']:<16} {res[:60]}")

print(f"\nclean (unflagged) patches: {sum(1 for p in final if p['flags'] == '-')} of {len(final)}")
