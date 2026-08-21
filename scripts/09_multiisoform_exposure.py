#!/usr/bin/env python3
"""
Close known weakness #1.

Every ranking so far measured sequence conservation across all isoforms but computed
solvent exposure on the Amb a 1.1 model ALONE. That is a real hole: a residue can be
identical in every isoform and still be buried in some of them - different loop packing,
different neighbours. An antibody cannot bind what is not on the surface, so a patch that
is exposed only in the reference isoform is a false positive, and nothing in this repo
would have caught it.

Here: recompute SASA on all five isoform models, map each into reference numbering, and
report how many isoforms actually present each patch to the outside.

Output: data/derived/multiisoform_exposure.tsv
        data/derived/multiisoform_exposure.md
"""
import pathlib
import numpy as np
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW, DER = ROOT / "data/raw", ROOT / "data/derived"

REF = "P27759"
ISOFORMS = {"P27759": "Amb a 1.1", "P27760": "Amb a 1.2", "P27761": "Amb a 1.3",
            "P28744": "Amb a 1.4", "P27762": "Amb a 1.5"}
SIGNAL_END = 25            # UniProt: signal peptide 1-25 in all five
RSA_EXPOSED = 0.25

MAXASA = {"ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167, "GLU": 223, "GLN": 225,
          "GLY": 104, "HIS": 224, "ILE": 197, "LEU": 201, "LYS": 236, "MET": 224, "PHE": 240,
          "PRO": 159, "SER": 155, "THR": 172, "TRP": 285, "TYR": 263, "VAL": 174}

STD = set("ACDEFGHIKLMNPQRSTVWY")
clean = lambda s: "".join(c if c in STD else "X" for c in s.upper())

seqs = {r.id.split("|")[1]: clean(str(r.seq))
        for r in SeqIO.parse(RAW / "allergens.fasta", "fasta")}
ref_seq = seqs[REF]

aligner = Align.PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1)
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")


def rsa_profile(acc):
    """Per-residue RSA on the mature chain of one isoform model."""
    st = PDBParser(QUIET=True).get_structure(acc, RAW / f"af_models/AF-{acc}.pdb")
    chain = st[0]["A"]
    for res in [r for r in chain if r.id[1] <= SIGNAL_END]:
        chain.detach_child(res.id)
    ShrakeRupley().compute(st[0], level="R")
    return {r.id[1]: r.sasa / MAXASA.get(r.get_resname(), 200) for r in chain}


def map_to_ref(acc):
    """reference position -> position in this isoform"""
    if acc == REF:
        return {i: i for i in range(1, len(ref_seq) + 1)}
    aln = aligner.align(ref_seq, seqs[acc])[0]
    m, ri, ii = {}, 0, 0
    for ca, cb in zip(aln[0], aln[1]):
        if ca != "-":
            ri += 1
        if cb != "-":
            ii += 1
        if ca != "-" and cb != "-":
            m[ri] = ii
    return m


profiles = {a: rsa_profile(a) for a in ISOFORMS}
maps = {a: map_to_ref(a) for a in ISOFORMS}

# per reference position: in how many isoforms is it exposed?
exposure_count, per_iso = {}, {}
for p in range(SIGNAL_END + 1, len(ref_seq) + 1):
    vals = {}
    for a in ISOFORMS:
        ip = maps[a].get(p)
        rsa = profiles[a].get(ip) if ip else None
        vals[a] = rsa
    per_iso[p] = vals
    exposure_count[p] = sum(1 for v in vals.values() if v is not None and v >= RSA_EXPOSED)

# re-evaluate the patches
rows = []
with open(DER / "combined_ranking.tsv") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))

results = []
for r in rows:
    pos = [int(t[1:]) for t in r["residues"].split(",")]
    counts = [exposure_count.get(p, 0) for p in pos]
    results.append(dict(
        center=r["center"], rank=int(r["rank"]), combined=float(r["combined"]),
        cons=float(r["conservation"]),
        mean_iso_exposed=float(np.mean(counts)),
        frac_all5=float(np.mean([c == 5 for c in counts])),
        frac_ref_only=float(np.mean([c <= 1 for c in counts])),
        residues=r["residues"], pos=pos))

with open(DER / "multiisoform_exposure.tsv", "w") as fh:
    fh.write("rank\tcenter\tcombined\tconservation\tmean_isoforms_exposing"
             "\tfrac_residues_exposed_in_all5\tfrac_residues_reference_only\tresidues\n")
    for x in results:
        fh.write(f"{x['rank']}\t{x['center']}\t{x['combined']:.4f}\t{x['cons']:.3f}\t"
                 f"{x['mean_iso_exposed']:.2f}\t{x['frac_all5']:.3f}\t{x['frac_ref_only']:.3f}\t"
                 f"{x['residues']}\n")

lines = []
w = lines.append
w("# Is each patch actually on the surface of every isoform?\n")
w("Weakness #1 in the README was that exposure came from the Amb a 1.1 model alone. Recomputed here")
w(f"on all five AlphaFold models (RSA >= {RSA_EXPOSED}), mapped into reference numbering.\n")

allpos = list(range(SIGNAL_END + 1, len(ref_seq) + 1))
ref_exposed = [p for p in allpos if (per_iso[p][REF] or 0) >= RSA_EXPOSED]
w(f"- residues exposed in the reference isoform: **{len(ref_exposed)}**")
w(f"- of those, exposed in all 5 isoforms: **{sum(1 for p in ref_exposed if exposure_count[p] == 5)}**")
w(f"- of those, exposed ONLY in the reference: "
  f"**{sum(1 for p in ref_exposed if exposure_count[p] == 1)}**\n")

w("| # | patch | mean isoforms exposing | % residues exposed in all 5 | % reference-only | verdict |")
w("|---|---|---|---|---|---|")
for x in results[:12]:
    if x["mean_iso_exposed"] >= 4.5:
        v = "robust"
    elif x["mean_iso_exposed"] >= 3.5:
        v = "mostly holds"
    else:
        v = "**FRAGILE**"
    w(f"| {x['rank']} | {x['center']} | {x['mean_iso_exposed']:.1f} / 5 | "
      f"{x['frac_all5'] * 100:.0f} % | {x['frac_ref_only'] * 100:.0f} % | {v} |")
w("")

top8 = results[:8]
robust = [x for x in top8 if x["mean_iso_exposed"] >= 4.5]
fragile = [x for x in top8 if x["mean_iso_exposed"] < 3.5]

w("## Reading\n")
w(f"Of the top 8 combined-ranked patches: **{len(robust)} robust**, **{len(fragile)} fragile**.\n")
if fragile:
    w("Fragile patches were ranked on an exposure figure that only holds for one isoform out of five.")
    w("An antibody raised against them would bind reference pollen and could miss the rest - the exact")
    w("failure this project exists to avoid:")
    for x in fragile:
        w(f"  - **{x['center']}** (rank #{x['rank']}): surface in only {x['mean_iso_exposed']:.1f}/5 isoforms")
    w("")
if robust:
    w("Survive the stricter test - exposed in essentially every isoform, so the conservation figures")
    w("attached to them mean what they appear to mean:")
    for x in robust:
        w(f"  - **{x['center']}** (rank #{x['rank']}, combined {x['combined']:.3f}, "
          f"conservation {x['cons']:.2f})")
    w("")

w("## Caveat\n")
w("All five structures are AlphaFold predictions. Consistent exposure across five models built by the")
w("same method is weaker evidence than it looks: correlated errors stay correlated. It rules out the")
w("crude failure mode - a patch buried in four isoforms out of five - and not much more.")

(DER / "multiisoform_exposure.md").write_text("\n".join(lines), encoding="utf-8")
print("\n".join(lines))
