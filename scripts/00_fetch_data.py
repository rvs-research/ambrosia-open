#!/usr/bin/env python3
"""
Pull every input this project uses from public APIs. No credentials, no licences.

Sources: UniProt (sequences + features), RCSB PDB (what is solved and what is not),
AlphaFold DB (models), IEDB query API (epitopes).

Run first. Everything downstream reads from data/raw/.
"""
import json, pathlib, sys, time, urllib.request, urllib.error

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW = ROOT / "data/raw"
MODELS = RAW / "af_models"
for d in (RAW, MODELS, ROOT / "data/derived"):
    d.mkdir(parents=True, exist_ok=True)

TAXON = 4212  # Ambrosia artemisiifolia
ALLERGENS = {
    "P27759": "Amb a 1.1 (Antigen E) - reference",
    "P27760": "Amb a 1.2",
    "P27761": "Amb a 1.3",
    "P28744": "Amb a 1.4",
    "P27762": "Amb a 1.5 / Amb a 2",
    "V5LU01": "Amb a 11 (cysteine protease)",
}


def get(url, timeout=90):
    req = urllib.request.Request(url, headers={"User-Agent": "open-amba1/1.0"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except (urllib.error.URLError, TimeoutError) as e:
            if attempt == 2:
                raise
            print(f"    retry {attempt + 1} after {e}", file=sys.stderr)
            time.sleep(3)


def save(path, data):
    path.write_bytes(data)
    print(f"  {path.relative_to(ROOT)}  ({len(data):,} bytes)")


print("1. UniProt: reference allergen sequences")
accs = "+OR+".join(f"accession:{a}" for a in ALLERGENS)
save(RAW / "allergens.fasta",
     get(f"https://rest.uniprot.org/uniprotkb/search?query={accs}&format=fasta&size=20"))

print("2. UniProt: full records (signal peptide, glycosylation, disulfides)")
for acc in ALLERGENS:
    save(RAW / f"{acc}.json", get(f"https://rest.uniprot.org/uniprotkb/{acc}.json"))

print("3. UniProt: the whole ragweed pectate-lyase family (natural variation)")
save(RAW / "pectate_lyases_all.fasta",
     get(f"https://rest.uniprot.org/uniprotkb/stream?query=organism_id:{TAXON}"
         "%20AND%20(pectate%20lyase%20OR%20%22Amb%20a%201%22)&format=fasta"))

print("4. AlphaFold DB: models (note which accessions have none)")
for acc in ALLERGENS:
    try:
        meta = json.loads(get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", timeout=45))
        url = meta[0]["pdbUrl"]
        save(MODELS / f"AF-{acc}.pdb", get(url))
        print(f"    {acc}: global pLDDT {meta[0]['globalMetricValue']}")
    except Exception as e:
        print(f"    {acc}: NO MODEL IN AFDB ({e}) - fold it locally to close this gap")

print("5. RCSB PDB: what is actually solved for this organism")
pdb_status = {}
for acc in ALLERGENS:
    try:
        m = json.loads(get(f"https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{acc}", timeout=45))
        ids = sorted({e["pdb_id"] for v in m.values() for e in v})
    except Exception:
        ids = []
    pdb_status[acc] = ids
    print(f"    {acc} ({ALLERGENS[acc]}): {ids or 'NO EXPERIMENTAL STRUCTURE'}")
save(RAW / "pdb_status.json", json.dumps(pdb_status, indent=2).encode())

print("6. IEDB: every curated ragweed epitope")
fields = ("structure_id,linear_sequence,linear_sequence_length,structure_type,structure_descriptions,"
          "parent_source_antigen_names,antibody_isotypes,qualitative_measures,pubmed_ids,"
          "bcell_ids,tcell_ids")
save(RAW / "iedb_ragweed.json",
     get(f"https://query-api.iedb.org/epitope_search?"
         f"parent_source_antigen_source_org_iri=eq.NCBITaxon:{TAXON}&select={fields}&limit=1000"))

print("\nDone. Next: python scripts/01_conserved_surface.py")
