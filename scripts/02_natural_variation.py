#!/usr/bin/env python3
"""
Filter the ragweed pectate-lyase gene family down to true Amb a 1 orthologues,
then recompute conservation over the NATURAL population, not just the 5 reference
isoforms. A blocking-mAb epitope has to survive real-world allelic variation.

Output: data/derived/ambA1_family.fasta  (curated Amb a 1 set)
        data/derived/ambA1_conservation_natural.tsv
"""
import pathlib
import numpy as np
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW, DER = ROOT / "data/raw", ROOT / "data/derived"

REF = "P27759"
MIN_LEN, MAX_LEN = 380, 405     # full-length Amb a 1 is 392-398 aa incl. signal peptide
MIN_ID = 0.60                   # Amb a 1.5/Amb a 2 sits at 0.669 - keep the whole allergen clade

aligner = Align.PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1)
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")

STD = set("ACDEFGHIKLMNPQRSTVWY")


def clean(s):
    """UniProt TrEMBL entries from genome projects carry X/B/Z/U; BLOSUM62 chokes on them."""
    return "".join(c if c in STD else "X" for c in s.upper())


recs = {r.id.split("|")[1]: r for r in SeqIO.parse(RAW / "pectate_lyases_all.fasta", "fasta")}
ref = clean(str(recs[REF].seq))


def pid(a, b):
    aln = aligner.align(a, b)[0]
    s = t = 0
    for ca, cb in zip(aln[0], aln[1]):
        if ca != "-":
            t += 1
            s += (ca == cb)
    return s / t


kept, rejected = {}, []
for acc, r in recs.items():
    s = clean(str(r.seq))
    if s.count("X") > 5:
        rejected.append((acc, len(s), "ambiguous residues"))
        continue
    if not (MIN_LEN <= len(s) <= MAX_LEN):
        rejected.append((acc, len(s), "length"))
        continue
    p = pid(ref, s)
    if p < MIN_ID:
        rejected.append((acc, len(s), f"identity {p:.2f}"))
        continue
    kept[acc] = (s, p)

print(f"pectate lyase family entries : {len(recs)}")
print(f"kept as Amb a 1 orthologues  : {len(kept)}")
print(f"rejected (paralogue/fragment): {len(rejected)}\n")
for acc, (s, p) in sorted(kept.items(), key=lambda kv: -kv[1][1]):
    print(f"  {acc:<12} len={len(s):>3}  id_to_ref={p * 100:5.1f}%")

# conservation in REF numbering across the curated natural set
n = len(kept)
ident = np.zeros(len(ref))
aa_at = [dict() for _ in range(len(ref))]
for acc, (s, _) in kept.items():
    aln = aligner.align(ref, s)[0]
    ri = -1
    for ca, cb in zip(aln[0], aln[1]):
        if ca != "-":
            ri += 1
            if ca == cb:
                ident[ri] += 1
            aa_at[ri][cb] = aa_at[ri].get(cb, 0) + 1
cons = ident / n

with open(DER / "ambA1_conservation_natural.tsv", "w") as fh:
    fh.write("pos\tref_aa\tn_seqs\tconservation_natural\tobserved_aa\n")
    for i, c in enumerate(cons):
        obs = ",".join(f"{k}:{v}" for k, v in sorted(aa_at[i].items(), key=lambda kv: -kv[1]))
        fh.write(f"{i + 1}\t{ref[i]}\t{n}\t{c:.3f}\t{obs}\n")

with open(DER / "ambA1_family.fasta", "w") as fh:
    for acc, (s, _) in kept.items():
        fh.write(f">{acc}\n{s}\n")

mature = cons[25:]
print(f"\nMature chain (26-{len(ref)}) over {n} natural sequences:")
print(f"  fully invariant residues : {int((mature == 1.0).sum())} / {len(mature)} ({(mature == 1.0).mean() * 100:.1f}%)")
print(f"  >=90% conserved          : {int((mature >= 0.9).sum())} ({(mature >= 0.9).mean() * 100:.1f}%)")
print(f"  mean conservation        : {mature.mean():.3f}")
