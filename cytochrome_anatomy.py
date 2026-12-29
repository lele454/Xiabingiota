#!/usr/bin/env python3
"""What ARE the cytochromes that carry 95% of the haem?

NrfA and the octahaem account for 85 of 1704 haems. The other 1619 sit in
proteins with no KO, the ten largest among them, and have never been
characterised. This script measures three things in every Xiabingiota
cytochrome:

1. LOCALISATION. A type I signal peptide (periplasm) against a type II signal
   with a lipobox (anchored, surface exposed). In Shewanella and Geobacter the
   terminal cytochrome is a surface-exposed lipoprotein: that is how the
   electron reaches an external acceptor without a barrel. The script also
   counts transmembrane helices, which point to an inner-membrane anchor.

2. HOW MUCH OF THE PROTEIN IS HAEM. The fraction of residues inside the region
   that holds the motifs, against what is left outside it.

3. WHAT IS LEFT. Every continuous motif-free stretch of 80 residues or more is
   extracted to a FASTA file. Those are the candidate domains: run them against
   Pfam or InterPro and the acceptor's chemistry comes out of there, if it is
   anywhere.

Usage
  python3 scripts/cytochrome_anatomy.py --data-dir DIR
"""
import csv, glob, gzip, os, re, sys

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
MIN_DOM = 80                      # minimum length of a haem-free stretch
CXXCH = re.compile(r"(?=(C..CH))")

# lipobox: the invariant C at signal peptidase II's cleavage site
LIPOBOX = re.compile(r"[LVIAMFGST][ASTVIG][GASNQ]C")

KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5,
      "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
      "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
      "Y": -1.3, "V": 4.2}


STRONG = set("ILVFMWC")


def hidrofobico(seq, jan=19, cutoff=1.6, min_fortes=9):
    """Genuinely hydrophobic windows.

    A Kyte-Doolittle mean alone will not do: an alanine-rich linker between
    haems passes the cutoff without being a helix. A real transmembrane helix
    is rich in I, L, V, F and M, so the window also needs min_strong of those.
    """
    if len(seq) < jan:
        return 0
    vals = [KD.get(c, 0.0) for c in seq]
    strong = [1 if c in STRONG else 0 for c in seq]
    total, nf = sum(vals[:jan]), sum(strong[:jan])
    picos, inside = 0, False
    for i in range(len(seq) - jan + 1):
        if i:
            total += vals[i + jan - 1] - vals[i - 1]
            nf += strong[i + jan - 1] - strong[i - 1]
        alto = total / jan >= cutoff and nf >= min_fortes
        if alto and not inside:
            picos += 1
        inside = alto
    return picos


def classifica_sinal(seq):
    """Type II (lipobox), type I (signal without lipobox), or none."""
    n = seq[:45]
    m = LIPOBOX.search(n)
    if m and 12 <= m.end() <= 42:
        # the stretch before the lipobox has to be hydrophobic, like a signal
        if hidrofobico(n[:m.end()], jan=11, cutoff=1.4, min_fortes=5):
            return "II (lipobox)", m.end()
    # tipo I: n-regiao curta, h-regiao hidrofobica nos primeiros 30
    if hidrofobico(seq[:30], jan=11, cutoff=1.8, min_fortes=6):
        return "I", None
    return "-", None


def acha_faa(acc):
    for p in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
        h = glob.glob(os.path.join(DATA_DIR, p), recursive=True)
        if h:
            return sorted(h, key=len)[0]
    return None


def le_faa(path):
    open_maybe_gzip = gzip.open if path.endswith(".gz") else open
    pid, buf = None, []
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if pid:
                    yield pid, "".join(buf).replace("*", "")
                pid, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if pid:
        yield pid, "".join(buf).replace("*", "")


# --- which are Xiabingiota, and which have a KO ------------------------
s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
target, name = [], {}
with open(s1) as f:
    for line in csv.DictReader(f, delimiter="\t"):
        a = (line.get("Accession") or "").strip()
        if a and (line.get("Phylum") or "").strip() == "Xiabingiota":
            target.append(a)
            name[a] = (line.get("Genome") or "").strip()

ko_de = {}
for p in sorted(glob.glob(os.path.join(DATA_DIR, "15_functional_profile",
                                       "annotation_*.tsv"))):
    with open(p, errors="replace") as f:
        header = [c.strip().lower() for c in f.readline().rstrip("\n").split("\t")]
        ip = header.index("protein") if "protein" in header else 0
        ik = header.index("ko") if "ko" in header else None
        idf = header.index("definition") if "definition" in header else None
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) <= ip:
                continue
            ko_de[c[ip].strip()] = (
                (c[ik].strip() if ik is not None and len(c) > ik else ""),
                (c[idf].strip() if idf is not None and len(c) > idf else ""))

# --- varre ------------------------------------------------------------
rows, dominios = [], []
for acc in sorted(target, key=lambda x: name[x]):
    p = acha_faa(acc)
    if p is None:
        continue
    for pid, seq in le_faa(p):
        pos = [m.start() for m in CXXCH.finditer(seq)]
        if len(pos) < MIN_HAEMS:
            continue
        ko, df = ko_de.get(pid, ("", ""))
        kind, cutoff = classifica_sinal(seq)
        tmh = hidrofobico(seq[cutoff or 0:])
        prim, ult = pos[0], pos[-1] + 5
        frac = (ult - prim) / float(len(seq))
        # motif-free stretches: before the first, between consecutive ones, after the last
        lacunas = []
        bordas = [0] + [x + 5 for x in pos] + [len(seq)]
        ini = [0] + [x + 5 for x in pos]
        end = pos + [len(seq)]
        for a0, b0 in zip(ini, end):
            if b0 - a0 >= MIN_DOM:
                lacunas.append((a0, b0))
        largest = max((b - a for a, b in lacunas), default=0)
        rows.append({"genome": name[acc], "prot": pid.split("__")[-1],
                       "aa": len(seq), "hemes": len(pos), "ko": ko or "-",
                       "signal": kind, "tmh": tmh, "frac_heme": frac,
                       "maior_sem_heme": largest, "def": df[:34]})
        for a0, b0 in lacunas:
            dominios.append((">%s|hemes=%d|%d-%d" % (pid, len(pos), a0 + 1, b0),
                             seq[a0:b0]))

if not rows:
    sys.exit("ERROR: no cytochrome found. Check the .faa files.")
rows.sort(key=lambda r: -r["hemes"])

print("\n" + "=" * 112)
print("ANATOMY OF THE XIABINGIOTA MULTI-HAEM CYTOCHROMES")
print("%-22s %6s %5s %6s %-9s %12s %4s %6s %7s"
      % ("genome", "prot", "hemes", "aa", "KO", "signal", "TMH",
         "%heme", "sem_heme"))
for r in rows[:40]:
    print("%-22s %6s %5d %6d %-9s %12s %4d %5.0f%% %7d"
          % (r["genome"][:22], r["prot"], r["hemes"], r["aa"], r["ko"][:9],
             r["signal"], r["tmh"], 100 * r["frac_heme"], r["maior_sem_heme"]))
if len(rows) > 40:
    print("... %d more (all of them in the TSV)" % (len(rows) - 40))

# --- summary by class --------------------------------------------------
def conta(filtro):
    return sum(1 for r in rows if filtro(r))

print("\n" + "=" * 112)
print("SUMMARY")
print("  cytochromes in total: %d" % len(rows))
print("  no KO: %d   with KO: %d"
      % (conta(lambda r: r["ko"] == "-"), conta(lambda r: r["ko"] != "-")))
print("  type II signal (lipobox, exposed): %d" % conta(lambda r: r["signal"].startswith("II")))
print("  type I signal (periplasm):        %d" % conta(lambda r: r["signal"] == "I"))
print("  no signal detected:               %d" % conta(lambda r: r["signal"] == "-"))
print("  with a transmembrane helix:       %d" % conta(lambda r: r["tmh"] > 0))

grandes = [r for r in rows if r["hemes"] >= 20]
if grandes:
    print("\n  Among those with 20 haems or more (%d):" % len(grandes))
    print("     type II: %d, type I: %d, no signal: %d, with TMH: %d"
          % (sum(1 for r in grandes if r["signal"].startswith("II")),
             sum(1 for r in grandes if r["signal"] == "I"),
             sum(1 for r in grandes if r["signal"] == "-"),
             sum(1 for r in grandes if r["tmh"] > 0)))
    print("     longest haem-free stretch, median: %d aa"
          % sorted(r["maior_sem_heme"] for r in grandes)[len(grandes) // 2])

# --- grava -------------------------------------------------------------
d = os.path.join(DATA_DIR, "16_heme")
os.makedirs(d, exist_ok=True)
t = os.path.join(d, "anatomia_citocromos.tsv")
with open(t, "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("\ngravado: %s" % t)

fa = os.path.join(d, "dominios_sem_heme.faa")
with open(fa, "w") as f:
    for header, seq in dominios:
        f.write("%s\n%s\n" % (header, seq))
print("written: %s  (%d stretches of %d aa or more)" % (fa, len(dominios), MIN_DOM))

print("\n" + "=" * 112)
print("WHAT TO DO WITH THIS")
print("Send haem_free_domains.faa to InterProScan, or to HMMER against Pfam.")
print("If a catalytic domain comes out, the acceptor's chemistry is there. If only")
print("a binding domain or nothing, the proteins are a pure conduit and the acceptor")
print("lies outside them.")
print("\nMETHOD CAVEAT: lipobox and TMH here come from a sequence heuristic, not from")
print("a trained predictor. They serve to order the list and say whether it is worth running")
print("SignalP 6 or LipoP on the candidates; they do NOT carry the paper's sentence.")
print("An N-terminal helix cannot be told from a signal peptide by")
print("hydrophobicity: one anchored in the membrane may come out here as type I.")
print("A type II cytochrome among the largest is the result that changes the hypothesis.")
print("=== TERMINADO: anatomia_citocromos.py ===")
