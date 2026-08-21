#!/usr/bin/env python3
"""
Amb a 1 conserved-surface epitope scan.

Question this answers:
  A passive blocking-IgG cocktail (the Fel d 1 / REGN1908-1909 playbook) only works
  for ragweed if the antibodies bind epitopes present on ALL Amb a 1 isoforms.
  Fel d 1 is essentially monomorphic; Amb a 1 is not - 5 isoforms, ~65-90% identity.
  So: which surface patches of Amb a 1 are BOTH solvent-exposed AND conserved
  across every isoform? Those, and only those, are cocktail-able targets.

Inputs : data/raw/allergens.fasta, data/raw/af_models/AF-*.pdb
Outputs: data/derived/ambA1_residue_scores.tsv
         data/derived/ambA1_patches.tsv
"""
import json, pathlib, itertools
import numpy as np
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW, DER = ROOT / "data/raw", ROOT / "data/derived"
DER.mkdir(parents=True, exist_ok=True)

REF = "P27759"                                    # Amb a 1.1 / "Antigen E" - reference numbering
ISOFORMS = {"P27759": "Amb a 1.1", "P27760": "Amb a 1.2", "P27761": "Amb a 1.3",
            "P28744": "Amb a 1.4", "P27762": "Amb a 1.5 (Amb a 2)"}
SIGNAL_END = 25                                   # UniProt: signal peptide 1-25 in all five
RSA_EXPOSED = 0.25                                # standard cutoff for "surface"
PATCH_RADIUS = 10.0                               # Angstrom, ~ mAb epitope footprint radius

# Tien et al. 2013, theoretical max ASA (A^2)
MAXASA = {"ALA":129,"ARG":274,"ASN":195,"ASP":193,"CYS":167,"GLU":223,"GLN":225,
          "GLY":104,"HIS":224,"ILE":197,"LEU":201,"LYS":236,"MET":224,"PHE":240,
          "PRO":159,"SER":155,"THR":172,"TRP":285,"TYR":263,"VAL":174}

# ---------- 1. sequences ----------
seqs = {r.id.split("|")[1]: str(r.seq) for r in SeqIO.parse(RAW / "allergens.fasta", "fasta")}
ref_seq = seqs[REF]

aligner = Align.PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1)
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")

# conservation in REF numbering: fraction of isoforms carrying the identical residue
n_iso = len(ISOFORMS)
ident = np.zeros(len(ref_seq))
pair_id = {}
for acc in ISOFORMS:
    if acc == REF:
        ident += 1.0
        pair_id[acc] = 1.0
        continue
    aln = aligner.align(ref_seq, seqs[acc])[0]
    a, b = aln[0], aln[1]
    ri = -1
    same = tot = 0
    for ca, cb in zip(a, b):
        if ca != "-":
            ri += 1
            if ca == cb:
                ident[ri] += 1.0
                same += 1
            tot += 1
    pair_id[acc] = same / tot
conservation = ident / n_iso

# ---------- 2. structure: SASA + pLDDT on the mature chain only ----------
st = PDBParser(QUIET=True).get_structure(REF, RAW / f"af_models/AF-{REF}.pdb")
chain = st[0]["A"]
for res in [r for r in chain if r.id[1] <= SIGNAL_END]:
    chain.detach_child(res.id)            # signal peptide is cleaved in vivo; would falsely bury real surface
ShrakeRupley().compute(st[0], level="R")

rows = []
for res in chain:
    i = res.id[1]
    rsa = res.sasa / MAXASA.get(res.get_resname(), 200)
    plddt = float(np.mean([a.get_bfactor() for a in res]))
    rows.append(dict(pos=i, aa=ref_seq[i-1], resname=res.get_resname(),
                     conservation=round(float(conservation[i-1]), 3),
                     sasa=round(res.sasa, 1), rsa=round(float(rsa), 3),
                     plddt=round(plddt, 1),
                     exposed=int(rsa >= RSA_EXPOSED)))

with open(DER / "ambA1_residue_scores.tsv", "w") as fh:
    fh.write("pos\taa\tresname\tconservation\tsasa\trsa\tplddt\texposed\n")
    for r in rows:
        fh.write(f"{r['pos']}\t{r['aa']}\t{r['resname']}\t{r['conservation']}\t"
                 f"{r['sasa']}\t{r['rsa']}\t{r['plddt']}\t{r['exposed']}\n")

# ---------- 3. contiguous surface patches ----------
coords, idx = {}, {}
for res in chain:
    at = res["CB"] if "CB" in res else res["CA"]
    coords[res.id[1]] = at.get_coord()
by_pos = {r["pos"]: r for r in rows}
surface = [r["pos"] for r in rows if r["exposed"]]

patches = []
for c in surface:
    members = [p for p in surface if np.linalg.norm(coords[p] - coords[c]) <= PATCH_RADIUS]
    if len(members) < 6:
        continue
    cons = np.mean([by_pos[p]["conservation"] for p in members])
    plddt = np.mean([by_pos[p]["plddt"] for p in members])
    area = sum(by_pos[p]["sasa"] for p in members)
    n_invariant = sum(1 for p in members if by_pos[p]["conservation"] == 1.0)
    patches.append(dict(center=c, center_aa=by_pos[c]["aa"], n=len(members),
                        mean_cons=round(float(cons), 3), frac_invariant=round(n_invariant/len(members), 3),
                        mean_plddt=round(float(plddt), 1), area=round(area, 0),
                        members=",".join(f"{by_pos[p]['aa']}{p}" for p in sorted(members))))

patches.sort(key=lambda p: (-p["mean_cons"], -p["area"]))
with open(DER / "ambA1_patches.tsv", "w") as fh:
    fh.write("center\tcenter_aa\tn_res\tmean_conservation\tfrac_invariant\tmean_plddt\tpatch_sasa\tmembers\n")
    for p in patches:
        fh.write(f"{p['center']}\t{p['center_aa']}\t{p['n']}\t{p['mean_cons']}\t{p['frac_invariant']}\t"
                 f"{p['mean_plddt']}\t{p['area']}\t{p['members']}\n")

# ---------- 4. console summary ----------
print(f"Reference {REF} ({ISOFORMS[REF]}), mature chain {SIGNAL_END+1}-{len(ref_seq)}")
print("\nPairwise identity to reference:")
for acc, v in pair_id.items():
    print(f"  {ISOFORMS[acc]:<22} {v*100:5.1f}%")
print(f"\nMature residues            : {len(rows)}")
print(f"Surface (RSA>={RSA_EXPOSED})        : {len(surface)}")
inv_surf = [r for r in rows if r['exposed'] and r['conservation']==1.0]
print(f"Surface AND invariant      : {len(inv_surf)}  ({len(inv_surf)/len(surface)*100:.1f}% of surface)")
print(f"Candidate patches (>=6 res): {len(patches)}")
print("\nTop 12 conserved surface patches:")
print(f"{'center':>8} {'n':>3} {'cons':>6} {'%inv':>6} {'pLDDT':>6} {'SASA':>7}  members")
for p in patches[:12]:
    print(f"{p['center_aa']}{p['center']:>7} {p['n']:>3} {p['mean_cons']:>6.3f} "
          f"{p['frac_invariant']*100:>5.0f}% {p['mean_plddt']:>6.1f} {p['area']:>7.0f}  {p['members'][:78]}")
