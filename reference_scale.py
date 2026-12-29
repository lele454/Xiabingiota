#!/usr/bin/env python3
"""Do the giants fall on the scale of a bis-His protein known from structure?

Composition alone does not separate a ligating histidine from a structural one:
a cytochrome's length is proportional to its number of haems, so any background
correction proportional to length removes part of the signal. The regression
becomes ill-posed and the number cannot be defended.

What can be defended is a comparison with a protein whose ligation was solved
by structure. In MtrA of Shewanella all ten haems are bis-His (Pitts et al.
2003, 10.1074/jbc.m302582200). If the Xiabingiota giants give the same
histidines per haem as MtrA and its relatives, they sit on the bis-His line.

The script fetches the references from UniProt by name and organism, prints the
accession it found so that you can check it, and computes everything with the
SAME code as the phylum's own cytochromes.

Usage
  python3 scripts/reference_scale.py --data-dir DIR
"""
import csv, glob, gzip, json, os, re, sys
import urllib.parse, urllib.request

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

MIN_HAEMS = 4
CXXCH = re.compile(r"(?=(C..CH))")

# name, UniProt query, and what the literature says about the ligation
REFS = [
    ("MtrA",  'protein_name:"decaheme cytochrome c MtrA" AND organism_name:"Shewanella oneidensis"',
     "10 haems, bis-His by MCD/EPR"),
    # MtrC and OmcA are not in Swiss-Prot: without reviewed:true, and filtering by
    # a size that avoids landing on a fragment
    ("MtrC",  'gene:mtrC AND organism_name:"Shewanella oneidensis" AND length:[600 TO 800]',
     "10 haems, bis-His, surface-exposed"),
    ("OmcA",  'gene:omcA AND organism_name:"Shewanella oneidensis" AND length:[600 TO 850]',
     "10 haems, bis-His, surface-exposed"),
    ("NrfB",  'gene:nrfB AND organism_name:"Escherichia coli" AND reviewed:true',
     "5 haems, bis-His"),
    ("NrfA",  'gene:nrfA AND organism_name:"Escherichia coli" AND reviewed:true',
     "4 CXXCH + 1 catalytic CXXCK (only 4 counted here, as expected)"),
    ("OmcS",  'gene:omcS AND organism_name:"Geobacter sulfurreducens" AND reviewed:true',
     "6 haems, nanowire"),
]
API = "https://rest.uniprot.org/uniprotkb/search?"


def metricas(seq):
    n = len(CXXCH.findall(seq))
    return {"aa": len(seq), "hemes": n,
            "his": seq.count("H"), "met": seq.count("M"),
            "his_por_heme": round(seq.count("H") / float(n), 2) if n else None,
            "met_por_heme": round(seq.count("M") / float(n), 2) if n else None,
            "aa_por_heme": round(len(seq) / float(n), 1) if n else None}


print("\n" + "=" * 100)
print("REFERENCES WHOSE LIGATION WAS SOLVED BY STRUCTURE")
print("%-7s %-12s %6s %6s %9s %9s %10s  %s"
      % ("name", "acesso", "aa", "hemes", "His/heme", "Met/heme", "aa/heme",
         "ligacao publicada"))
ref_linhas = []
for rot, consulta, nota in REFS:
    url = API + urllib.parse.urlencode(
        {"query": consulta, "fields": "accession,sequence,protein_name",
         "format": "json", "size": "1"})
    try:
        with urllib.request.urlopen(url, timeout=40) as r:
            d = json.load(r)
    except Exception as e:
        print("%-7s  network error: %s" % (rot, str(e)[:48]))
        continue
    res = d.get("results") or []
    if not res:
        print("%-7s  UniProt returned nothing for that query" % rot)
        continue
    acc = res[0].get("primaryAccession", "?")
    seq = (res[0].get("sequence") or {}).get("value", "")
    if not seq:
        print("%-7s  %s with no sequence" % (rot, acc))
        continue
    m = metricas(seq)
    if not m["hemes"]:
        print("%-7s %-12s %6d %6d   (no CXXCH: check that this is the right protein)"
              % (rot, acc, m["aa"], m["hemes"]))
        continue
    ref_linhas.append(dict(name=rot, acesso=acc, nota=nota, **m))
    print("%-7s %-12s %6d %6d %9.2f %9.2f %10.1f  %s"
          % (rot, acc, m["aa"], m["hemes"], m["his_por_heme"],
             m["met_por_heme"], m["aa_por_heme"], nota))

if not ref_linhas:
    print("\nNo reference obtained. Without the network the scale cannot be built;")
    print("run it again with the network, or send over the references' FASTA files.")
    sys.exit(1)

# --- the phylum's cytochromes, same code -------------------------------
s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
target, name = [], {}
with open(s1) as f:
    for line in csv.DictReader(f, delimiter="\t"):
        a = (line.get("Accession") or "").strip()
        if a and (line.get("Phylum") or "").strip() == "Xiabingiota":
            target.append(a)
            name[a] = (line.get("Genome") or "").strip()

cit = []
for acc in target:
    for p in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
        h = glob.glob(os.path.join(DATA_DIR, p), recursive=True)
        if h:
            path = sorted(h, key=len)[0]
            break
    else:
        continue
    open_maybe_gzip = gzip.open if path.endswith(".gz") else open
    header, buf = None, []
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if header:
                    seq = "".join(buf).replace("*", "")
                    if len(CXXCH.findall(seq)) >= MIN_HAEMS:
                        cit.append(dict(genome=name[acc], protein=header,
                                        **metricas(seq)))
                header, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if header:
        seq = "".join(buf).replace("*", "")
        if len(CXXCH.findall(seq)) >= MIN_HAEMS:
            cit.append(dict(genome=name[acc], protein=header, **metricas(seq)))


def med(v):
    v = sorted(v)
    return float("nan") if not v else (
        v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2)


print("\n" + "=" * 100)
print("XIABINGIOTA ON THE SAME SCALE")
faixas = [("gigantes, >= 20", lambda r: r["hemes"] >= 20),
          ("10 a 19", lambda r: 10 <= r["hemes"] < 20),
          ("4 a 9", lambda r: r["hemes"] < 10)]
print("%-18s %5s %9s %9s %10s" % ("classe", "n", "His/heme", "Met/heme", "aa/heme"))
for rot, filtro in faixas:
    sub = [r for r in cit if filtro(r)]
    if sub:
        print("%-18s %5d %9.2f %9.2f %10.1f"
              % (rot, len(sub), med([r["his_por_heme"] for r in sub]),
                 med([r["met_por_heme"] for r in sub]),
                 med([r["aa_por_heme"] for r in sub])))

bis = [r for r in ref_linhas if "bis-His" in r["nota"] and "His/Lys" not in r["nota"]]
if bis:
    print("\n  referencias bis-His: His/heme de %.2f a %.2f, aa/heme de %.1f a %.1f"
          % (min(r["his_por_heme"] for r in bis),
             max(r["his_por_heme"] for r in bis),
             min(r["aa_por_heme"] for r in bis),
             max(r["aa_por_heme"] for r in bis)))
    g = [r for r in cit if r["hemes"] >= 20]
    if g:
        inside = sum(1 for r in g
                     if min(x["his_por_heme"] for x in bis) - 0.3
                     <= r["his_por_heme"]
                     <= max(x["his_por_heme"] for x in bis) + 0.3)
        print("  giants within that range (slack 0.3): %d of %d" % (inside, len(g)))

d = os.path.join(DATA_DIR, "16_heme")
os.makedirs(d, exist_ok=True)
t = os.path.join(d, "escala_referencia.tsv")
with open(t, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["conjunto", "name", "acesso_ou_prot", "aa", "hemes",
                "his_por_heme", "met_por_heme", "aa_por_heme", "nota"])
    for r in ref_linhas:
        w.writerow(["referencia", r["name"], r["acesso"], r["aa"], r["hemes"],
                    r["his_por_heme"], r["met_por_heme"], r["aa_por_heme"],
                    r["nota"]])
    for r in cit:
        w.writerow(["Xiabingiota", r["genome"], r["prot"], r["aa"], r["hemes"],
                    r["his_por_heme"], r["met_por_heme"], r["aa_por_heme"], ""])
print("\ngravado: %s" % t)

print("\n" + "=" * 100)
print("HOW TO READ")
print("Check the accession UniProt returned for each reference before")
print("using it: the query is by name and organism, and may return the wrong protein.")
print("If a reference's haem count does not match the published one (MtrA is")
print("MtrC 10, NrfB 5, OmcS 6), the row is not usable. NrfA is the")
print("the exception: it counts 4 because its fifth haem is CXXCK, lysine-ligated.")
print("\nGiants with His/haem and aa/haem inside the range of the bis-His references:")
print("the architecture is the same, and MtrA's potential range becomes the")
print("a legitimate comparison. Outside the range: the analogy does not hold and the")
print("the conclusion about potential falls.")
print("\nCAUTION: this is an analogy of composition with a known structure, not a measurement")
print("of coordination. The paper's sentence says 'composition consistent with', never")
print("'bis-His haems'.")
print("=== TERMINADO: escala_referencia.py ===")
