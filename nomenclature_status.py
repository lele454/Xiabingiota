#!/usr/bin/env python3
"""What already has a name and what is left to name, straight from GTDB.

Before inventing an epithet one has to know which genomes already carry a
published Candidatus name: the paper has to preserve those, not replace them.
This script says which GTDB label each published name corresponds to, and lists
genus by genus how many epithets are still missing.

Usage
  python3 scripts/nomenclature_status.py --data-dir DIR
"""
import csv, glob, gzip, os, re, sys
from collections import defaultdict

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir")
print("Base:", DATA_DIR)

# names already settled
ALREADY_NAMED = {
    "GCA_030429345.1": ("Xiabingia", "floccicola", "type species of the phylum"),
    "GCA_030685015.1": ("Idupisca", "apkallu", ""),
    "GCA_020634015.1": ("Lernihydra", "limosa", ""),
}

s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
target, nome_s1 = [], {}
with open(s1) as f:
    for line in csv.DictReader(f, delimiter="\t"):
        a = (line.get("Accession") or "").strip()
        if a and (line.get("Phylum") or "").strip() == "Xiabingiota":
            target.append(a)
            nome_s1[a] = (line.get("Genome") or "").strip()
print("Xiabingiota genomes in Table_S1: %d" % len(target))

# --- metadados do GTDB -------------------------------------------------
meta_f = None
for pattern in ("**/bac120_metadata*.tsv.gz", "**/bac120_metadata*.tsv",
               "**/*metadata*.tsv.gz", "**/*metadata*.tsv"):
    hits = glob.glob(os.path.join(DATA_DIR, pattern), recursive=True)
    if hits:
        meta_f = sorted(hits, key=len)[0]
        break

info = {}
if meta_f:
    print("Metadados:", os.path.relpath(meta_f, DATA_DIR))
    open_maybe_gzip = gzip.open if meta_f.endswith(".gz") else open
    quero = {a: a for a in target}
    quero.update({a.replace("GCA_", "GCF_"): a for a in target})
    with open_maybe_gzip(meta_f, "rt", errors="replace") as f:
        header = [c.strip() for c in f.readline().rstrip("\n").split("\t")]
        def idx(*n):
            for x in n:
                for i, c in enumerate(header):
                    if c.lower() == x:
                        return i
            return None
        ia = idx("accession")
        itax = idx("gtdb_taxonomy")
        iorg = idx("ncbi_organism_name")
        intax = idx("ncbi_taxonomy")
        isp = idx("ncbi_species_taxid")
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if ia is None or len(c) <= ia:
                continue
            acc = c[ia].strip()
            acc = re.sub(r"^(RS_|GB_)", "", acc)
            a = quero.get(acc) or quero.get(acc.replace("GCF_", "GCA_"))
            if a is None:
                continue
            info[a] = {
                "gtdb": c[itax].strip() if itax is not None and len(c) > itax else "",
                "org": c[iorg].strip() if iorg is not None and len(c) > iorg else "",
                "ncbi": c[intax].strip() if intax is not None and len(c) > intax else "",
            }
else:
    print("WARNING: bac120_metadata not found. Without it a name cannot be confirmed")
    print("published Candidatus name; the table carries only what Table_S1 holds.")

# --- look for a Candidatus name in any field ---------------------------
CANDIDATES = re.compile(r"Candidatus\s+([A-Z][a-z]+)(?:\s+([a-z]+))?|^\s*([A-Z][a-z]{3,})\s+([a-z]{3,})\s*$")

def acha_nome(d):
    for campo in ("org", "ncbi", "gtdb"):
        v = d.get(campo, "")
        m = re.search(r"Candidatus\s+([A-Z][a-z]+)(?:\s+([a-z]+))?", v)
        if m:
            return (m.group(1), m.group(2) or "", campo)
    return None

def labels(d):
    """GTDB placeholder genus and species."""
    g = s = ""
    for part in d.get("gtdb", "").split(";"):
        part = part.strip()
        if part.startswith("g__"):
            g = part[3:]
        elif part.startswith("s__"):
            s = part[3:]
    return g, s

print("\n" + "=" * 92)
print("ESTADO DE each genome")
print("%-26s %-16s %-22s %s"
      % ("Table_S1 label", "genero GTDB", "name already in use", "our name"))
por_genero = defaultdict(list)
for a in sorted(target, key=lambda x: nome_s1[x]):
    d = info.get(a, {})
    g, s = labels(d)
    if not g:
        g = nome_s1[a].split()[0]
    existente = acha_nome(d) if d else None
    txt_ex = ("Ca. %s %s (%s)" % (existente[0], existente[1] or "sp.", existente[2])
              if existente else "-")
    nosso = ALREADY_NAMED.get(a)
    txt_nosso = ("%s %s" % (nosso[0], nosso[1])) if nosso else "FALTA"
    print("%-26s %-16s %-22s %s"
          % (nome_s1[a][:26], g[:16], txt_ex[:22], txt_nosso))
    por_genero[g].append((a, nome_s1[a], nosso, existente))

print("\n" + "=" * 92)
print("BY GENUS: HOW MANY EPITHETS ARE MISSING")
faltam_sp = faltam_gen = 0
for g, membros in sorted(por_genero.items()):
    nomeados = [m for m in membros if m[2]]
    gen_nome = nomeados[0][2][0] if nomeados else None
    if gen_nome is None:
        ex = [m[3] for m in membros if m[3]]
        gen_nome = ("Ca. " + ex[0][0]) if ex else None
    falta_aqui = len(membros) - len(nomeados)
    faltam_sp += falta_aqui
    if gen_nome is None:
        faltam_gen += 1
    print("  %-16s %d genome(s), genus = %-14s epithets to create: %d"
          % (g, len(membros), gen_nome or "FALTA GENERO", falta_aqui))

print("\nSUMMARY: %d species epithets and %d genus names are still missing."
      % (faltam_sp, faltam_gen))
print("\nNOTE: a published Candidatus name has priority and must be preserved,")
print("not replaced. If the 'name already in use' column shows Nanshea or")
print("Rixusitia, that is the genus of that label, and our work there is")
print("reduces to a species epithet. Check the SeqCode registry too before")
print("before submitting: NCBI metadata is sometimes out of date.")
print("=== TERMINADO: estado_nomenclatura.py ===")
