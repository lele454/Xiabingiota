#!/usr/bin/env python3
"""Where does the haem get in? The TonB-dependent receptors.

The list of conserved neighbours turned up two things that were not in the
original haem transport search: periplasmic TonB (K03832) and an outer-membrane
receptor for iron complexes (K02014). In Gram-negative bacteria haem does not
cross the outer membrane by diffusion: it enters through a TonB-dependent beta
barrel receptor, driven by the proton motive force through the TonB-ExbB-ExbD
complex. That family was not among the 14 "haem uptake" KOs of Table S4, which
is why the earlier search returned everything below threshold.

This script counts the whole TonB machinery across the 22 genomes, searching by
KO and also by word in the definition, because many receptors appear only as
"outer membrane receptor" with no haem-specific KO. And it compares phylum
against sister, which is what gives the number meaning.

Usage
  python3 scripts/tonb_heme_entry.py --data-dir DIR
"""
import csv, glob, os, re, sys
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
OUT_DIR = os.path.join(DATA_DIR, "figures", "tonb_por_genoma.tsv")

# the motor: TonB-ExbB-ExbD. Without it no receptor works.
MOTOR = {"K03832": "TonB", "K03561": "ExbB", "K03562": "ExbD",
         "K03559": "ExbD/TolR", "K02013": "ABC do complexo de ferro (permease)",
         "K02015": "ABC do complexo de ferro (ATPase)",
         "K02016": "ABC do complexo de ferro (ligante)"}
# the outer-membrane receptors
RECEPTOR_KO = {"K02014": "outer-membrane receptor, iron complex",
               "K16087": "haem/haemoglobin receptor",
               "K16088": "haem receptor", "K16089": "haem receptor"}
RECEPTOR_TEXT = (r"tonb-dependent|outermembrane receptor|outer membrane receptor|"
                r"hemin receptor|heme receptor|haem receptor|hemophore|"
                r"siderophore receptor|ferric.*receptor")


def anotacao():
    out = defaultdict(dict)
    for p in sorted(glob.glob(os.path.join(
            DATA_DIR, "15_functional_profile", "annotation_*.tsv"))):
        with open(p, errors="replace") as f:
            header = [c.strip().lower() for c in f.readline().rstrip("\n").split("\t")]
            def col(*n):
                for x in n:
                    if x in header:
                        return header.index(x)
                return None
            ip, ik = col("protein", "id"), col("ko")
            idf = col("definition", "ko definition")
            if ip is None:
                continue
            for ln in f:
                c = ln.rstrip("\n").split("\t")
                if len(c) <= ip or not c[ip].strip():
                    continue
                pid = c[ip].strip()
                m = re.match(r"(GC[AF]_\d+\.\d+)", pid)
                if not m:
                    continue
                out[m.group(1)][pid] = (
                    c[ik].strip() if ik is not None and len(c) > ik else "",
                    c[idf].strip() if idf is not None and len(c) > idf else "")
    return out


s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
phylum, name = {}, {}
with open(s1) as f:
    r = csv.DictReader(f, delimiter="\t")
    for line in r:
        a = (line.get("Accession") or "").strip()
        if a:
            phylum[a] = (line.get("Phylum") or "").strip()
            name[a] = (line.get("Genome") or "").strip()

anot = anotacao()
print("genomes with annotation: %d" % len(anot))

rows = []
for acc in sorted(phylum, key=lambda x: (phylum[x] != "Xiabingiota", name[x])):
    d = anot.get(acc, {})
    motor = {k: 0 for k in MOTOR}
    rec_ko = rec_txt = 0
    exemplos = []
    for pid, (ko, df) in d.items():
        if ko in motor:
            motor[ko] += 1
        if ko in RECEPTOR_KO:
            rec_ko += 1
            if len(exemplos) < 3:
                exemplos.append("%s %s" % (ko, df[:40]))
        elif df and re.search(RECEPTOR_TEXT, df, re.I):
            rec_txt += 1
            if len(exemplos) < 3:
                exemplos.append("(txt) %s" % df[:46])
    rows.append({"genome": name[acc], "acesso": acc, "phylum": phylum[acc],
                   "TonB": motor["K03832"], "ExbB": motor["K03561"],
                   "ExbD": motor["K03562"] + motor["K03559"],
                   "receptor_KO": rec_ko, "receptor_texto": rec_txt,
                   "ABC_ferro": motor["K02013"] + motor["K02015"] + motor["K02016"],
                   "exemplos": "; ".join(exemplos)})

print("\n" + "=" * 86)
print("MAQUINARIA TonB, per genome")
print("%-26s %-16s %5s %5s %5s %9s %9s %8s"
      % ("genome", "phylum", "TonB", "ExbB", "ExbD", "recep.KO", "recep.txt", "ABC Fe"))
for l in rows:
    print("%-26s %-16s %5d %5d %5d %9d %9d %8d"
          % (l["genome"][:26], l["phylum"][:16], l["TonB"], l["ExbB"], l["ExbD"],
             l["receptor_KO"], l["receptor_texto"], l["ABC_ferro"]))

def summary(f):
    sub = [l for l in rows if l["phylum"] == f]
    if not sub:
        return
    n = len(sub)
    def q(c):
        v = sorted(l[c] for l in sub)
        return v[n // 2], sum(1 for x in v if x > 0)
    print("\n%s (%d genomes):" % (f, n))
    for c, rot in (("TonB", "TonB"), ("ExbB", "ExbB"), ("ExbD", "ExbD"),
                   ("receptor_KO", "receptors by KO"),
                   ("receptor_texto", "receptors by text"),
                   ("ABC_ferro", "ABC de ferro")):
        med, com = q(c)
        print("   %-22s mediana %2d   present em %d de %d" % (rot, med, com, n))

summary("Xiabingiota")
summary("Delongbacteria")

print("\n" + "=" * 86)
print("HOW TO READ")
print("A complete motor (TonB + ExbB + ExbD) with receptors is the classical route of")
print("haem entry in a Gram-negative. If the phylum has the motor and receptors and")
print("and the sister does not, the entry route has been found. If neither has it, the haem gets in")
print("some other way, and then the paper's question stays open - but with one")
print("one family fewer to suspect.")
print("\nCAUTION: 'receptor_text' catches any TonB-dependent receptor, not")
print("haem alone. That family transports siderophore, vitamin B12, nickel and")
print("more. Finding receptors does not prove they are for haem; it proves that an")
print("an outer-membrane import route exists. Which substrate each one carries")
print("comes only from the family's phylogeny or from experiment.")

with open(OUT_DIR, "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("\ngravado: %s" % OUT_DIR)
print("=== TERMINADO: tonb_entrada_hemo.py ===")
