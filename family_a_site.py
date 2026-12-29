#!/usr/bin/env python3
"""Does family A keep the catalytic haem of the NrfA superfamily?

Foldseek said the six proteins of family A carry the fold of the NrfA
superfamily, not that of the Mtr proteins. A fold tells you kinship; it does
not tell you chemistry. What tells you chemistry is one residue:

  CXXCH  -> a conducting haem. Proximal histidine, iron passing the electron.
  CXXCK  -> a CATALYTIC haem. Lysine in place of the histidine. This is the
            active-site signature of NrfA and of the octahaem nitrite
            reductases: the haem the substrate touches.

If family A has CXXCK, it remains a reductase of a soluble substrate and the
question "reduces what?" stays narrow. If it has lost it, the protein has been
repurposed and the question is open.

MIND THE HAEM COUNT. The regular expression C..CH does NOT find CXXCK. If there
is one, family A has TEN haems (nine CXXCH plus one CXXCK), not nine - and the
manuscript's "decahaem" label was right all along. The script counts both ways
and says which to use.

It does not trust the regular expression alone: every CXXCK found goes through
three checks.
  1. Do both ends lie outside every canonical CXXCH?
  2. Is the position conserved across the six members of the family?
  3. What does the same count give in the sequence shuffled 200 times?

References: sequences taken from the PDB itself, by the codes that CAME OUT of
the Foldseek search, so no accession is guessed from memory. Measured with the
same code as the phylum's own proteins.

Usage
  python3 scripts/family_a_site.py --data-dir DIR
  python3 scripts/family_a_site.py --data-dir DIR --offline
"""
import csv, glob, gzip, json, os, random, re, subprocess, sys, tempfile
import urllib.parse, urllib.request

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

OFFLINE = "--offline" in sys.argv
argv = [a for a in sys.argv[1:] if not a.startswith("--")]

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir")
print("Base:", DATA_DIR)

CXXCH = re.compile(r"(?=(C..CH))")
CXXCK = re.compile(r"(?=(C..CK))")
N_SHUFFLES = 200
random.seed(20261227)

# PDB -> (label, what the literature says). Codes taken from your own
# Foldseek output, none of it from memory.
REFS_PDB = [
    ("6I5B", "OcwA",   "nonahaem, surface terminal reductase, Thermincola"),
    ("6QVM", "undeca", "S-layer undecahaem, Carboxydothermus"),
    ("8BCX", "NrfA_Gm", "NrfA de Geobacter metallireducens"),
    ("2OT4", "ONR",    "nitrito redutase octaheme"),
    ("6R2Q", "MtrA",   "NEGATIVE CONTROL: a bis-His conduit, no CXXCK"),
    ("6QYC", "MtrC",   "NEGATIVE CONTROL: a bis-His conduit, no CXXCK"),
]
UNIPROT = "https://rest.uniprot.org/uniprotkb/search?"
RCSB = "https://www.rcsb.org/fasta/entry/%s"


def read_fasta(text):
    """Devolve [(cabecalho, sequencia)] de um texto FASTA."""
    out_dir, header, buf = [], None, []
    for ln in text.splitlines():
        if ln.startswith(">"):
            if header is not None:
                out_dir.append((header, "".join(buf)))
            header, buf = ln[1:].strip(), []
        elif header is not None:
            buf.append(ln.strip())
    if header is not None:
        out_dir.append((header, "".join(buf)))
    return out_dir


def abre_proteoma(path):
    open_maybe_gzip = gzip.open if path.endswith(".gz") else open
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        return read_fasta(f.read())


def posicoes(seq):
    """Positions of the CXXCH and CXXCK motifs, and which CXXCK are independent."""
    ph = [m.start() for m in CXXCH.finditer(seq)]
    pk = [m.start() for m in CXXCK.finditer(seq)]
    # residues already used by a canonical motif
    used = set()
    for i in ph:
        used.update(range(i, i + 5))
    indep = [i for i in pk if i not in used and (i + 4) not in used]
    return ph, pk, indep


def nulo_embaralhado(seq, n=N_SHUFFLES):
    """Quantos CXXCK independentes o acaso da nessa composicao."""
    letras = list(seq)
    tot = 0
    for _ in range(n):
        random.shuffle(letras)
        s = "".join(letras)
        _, _, ind = posicoes(s)
        tot += len(ind)
    return tot / float(n)


def metricas(seq):
    ph, pk, indep = posicoes(seq)
    n = len(ph)
    return {"aa": len(seq), "cxxch": n, "cxxck": len(pk),
            "cxxck_indep": len(indep), "pos_cxxck": indep,
            "hemes_total": n + len(indep),
            "his_por_heme": round(seq.count("H") / float(n), 2) if n else None,
            "met_por_heme": round(seq.count("M") / float(n), 2) if n else None}


def contexto(seq, i, flanco=6):
    a, b = max(0, i - flanco), min(len(seq), i + 5 + flanco)
    return "%s[%s]%s" % (seq[a:i], seq[i:i + 5], seq[i + 5:b])


# ----------------------------------------------------------------- family A
def acha_familia_a():
    """Family A accessions: from the Foldseek search file, else rebuilt."""
    for pattern in ("**/familiaA_foldseek.tsv", "**/familia_a*.tsv",
                   "**/familiaA*.tsv"):
        for t in glob.glob(os.path.join(DATA_DIR, pattern), recursive=True):
            names = set()
            with open(t, errors="replace") as f:
                for line in csv.DictReader(f, delimiter="\t"):
                    for ch in ("query", "consulta", "prot", "protein"):
                        if line.get(ch):
                            names.add(line[ch].split()[0])
                            break
            if names:
                print("Family A read from %s: %d proteins"
                      % (os.path.basename(t), len(names)))
                return names
    return None


def proteomas_xiabingiota():
    s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
    if not os.path.exists(s1):
        sys.exit("ERROR: could not find supplementary/Table_S1_genomes.tsv")
    target, name = [], {}
    with open(s1, errors="replace") as f:
        for line in csv.DictReader(f, delimiter="\t"):
            a = (line.get("Accession") or "").strip()
            if a and (line.get("Phylum") or "").strip() == "Xiabingiota":
                target.append(a)
                name[a] = (line.get("Genome") or "").strip() or a
    prots = []
    for acc in target:
        path = None
        for p in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
            h = glob.glob(os.path.join(DATA_DIR, p), recursive=True)
            if h:
                path = sorted(h, key=len)[0]
                break
        if not path:
            continue
        for header, seq in abre_proteoma(path):
            if seq and set(seq[:60]) <= set("ACDEFGHIKLMNPQRSTVWYXBZUO*"):
                prots.append((name[acc], header.split()[0], seq.replace("*", "")))
    return prots


def por_criterio(cands):
    """Plan B: 9 CXXCH and 450 to 600 aa, the family A profile."""
    out_dir = set(c for g, c, s in cands
                if len(CXXCH.findall(s)) == 9 and 450 <= len(s) <= 600)
    print("   criterion (9 CXXCH, 450 to 600 aa): %d proteins" % len(out_dir))
    if out_dir:
        print("   CHECK that these are the same six as in the Foldseek search.")
    return out_dir


def reconstroi_familia(prots):
    """Cluster by phmmer, as in the structural search, and take the 9-haem group."""
    cands = [(g, c, s) for g, c, s in prots if len(CXXCH.findall(s)) >= 8]
    if not cands:
        return set()
    if not any(os.access(os.path.join(d, "phmmer"), os.X_OK)
               for d in os.environ.get("PATH", "").split(os.pathsep) if d):
        print("WARNING: phmmer is not no PATH. Usando so o criterio de")
        print("       size and count.")
        return por_criterio(cands)
    tmp = tempfile.mkdtemp(prefix="familiaA_")
    fa = os.path.join(tmp, "cands.faa")
    with open(fa, "w") as f:
        for g, c, s in cands:
            f.write(">%s\n%s\n" % (c, s))
    tbl = os.path.join(tmp, "hits.tbl")
    subprocess.run(["phmmer", "--tblout", tbl, "-E", "1e-50", "--noali",
                    fa, fa], stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL, check=False)
    parent = {c: c for g, c, s in cands}

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    if os.path.exists(tbl):
        with open(tbl, errors="replace") as f:
            for ln in f:
                if ln.startswith("#"):
                    continue
                campos = ln.split()
                if len(campos) < 3:
                    continue
                a, b = campos[0], campos[2]
                if a in parent and b in parent:
                    parent[root(a)] = root(b)
    groups = {}
    for g, c, s in cands:
        groups.setdefault(root(c), []).append((c, s))
    agrupou = any(len(m) > 1 for m in groups.values())
    if not agrupou:
        print("WARNING: phmmer linked no protein to any other (everything came out")
        print("       alone). Falling back on the size and count criterion.")
        return por_criterio(cands)
    print("\nCytochrome groups with 8 haems or more:")
    escolhido = set()
    for r, membros in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        hemes = sorted(set(len(CXXCH.findall(s)) for c, s in membros))
        tams = sorted(len(s) for c, s in membros)
        print("   %2d proteins, haems %s, %d to %d aa"
              % (len(membros), hemes, tams[0], tams[-1]))
        if hemes == [9] and len(membros) >= 3 and not escolhido:
            escolhido = set(c for c, s in membros)
    if escolhido:
        print("   -> family A = the group of %d with 9 CXXCH" % len(escolhido))
        return escolhido
    print("   no group with 9 CXXCH and 3 or more members.")
    print("   Falling back on the size and count criterion.")
    return por_criterio(cands)


# ---------------------------------------------------------------- referencias
def baixa_referencias():
    refs = []
    if OFFLINE:
        print("\n(--offline: skipping the references)")
        return refs
    print("\n" + "=" * 96)
    print("REFERENCES (PDB sequences, codes taken from the Foldseek search)")
    print("%-6s %-9s %5s %7s %7s %8s  %s"
          % ("PDB", "name", "aa", "CXXCH", "CXXCK", "haems", "what it is"))
    for pdb, rot, nota in REFS_PDB:
        try:
            with urllib.request.urlopen(RCSB % pdb, timeout=40) as r:
                text = r.read().decode("utf-8", "replace")
        except Exception as e:
            print("%-6s %-9s network error: %s" % (pdb, rot, str(e)[:44]))
            continue
        cadeias = read_fasta(text)
        if not cadeias:
            print("%-6s %-9s the PDB returned no FASTA" % (pdb, rot))
            continue
        # the chain with the MOST motifs is the cytochrome's. Not the longest:
        # in 6R2Q (the MtrAB complex) the longest is the MtrB barrel, with no haem.
        header, seq = max(cadeias,
                       key=lambda cs: (len(CXXCH.findall(cs[1])), len(cs[1])))
        m = metricas(seq)
        refs.append(dict(source=pdb, name=rot, nota=nota, **m))
        print("%-6s %-9s %5d %7d %7d %8d  %s"
              % (pdb, rot, m["aa"], m["cxxch"], m["cxxck_indep"],
                 m["hemes_total"], nota))
    # NrfA de E. coli, o caso de livro-texto do CXXCK
    try:
        url = UNIPROT + urllib.parse.urlencode(
            {"query": 'gene:nrfA AND organism_name:"Escherichia coli" '
                      'AND reviewed:true',
             "fields": "accession,sequence", "format": "json", "size": "1"})
        with urllib.request.urlopen(url, timeout=40) as r:
            d = json.load(r)
        res = (d.get("results") or [])
        if res:
            acc = res[0].get("primaryAccession", "?")
            seq = (res[0].get("sequence") or {}).get("value", "")
            if seq:
                m = metricas(seq)
                refs.append(dict(source=acc, name="NrfA_Ec",
                                 nota="livro-texto: 4 CXXCH + 1 CXXCK", **m))
                print("%-6s %-9s %5d %7d %7d %8d  %s"
                      % (acc[:6], "NrfA_Ec", m["aa"], m["cxxch"],
                         m["cxxck_indep"], m["hemes_total"],
                         "livro-texto: 4 CXXCH + 1 CXXCK"))
    except Exception as e:
        print("NrfA of E. coli: network error: %s" % str(e)[:48])
    return refs


# ---------------------------------------------------------------------- main
prots = proteomas_xiabingiota()
if not prots:
    sys.exit("ERROR: none proteoma de Xiabingiota encontrado.")
print("Xiabingiota proteins read: %d" % len(prots))

target = acha_familia_a()
if not target:
    print("the Foldseek search table was not found; rebuilding family A.")
    target = reconstroi_familia(prots)
if not target:
    sys.exit("ERROR: could not identify family A.")

membros = [(g, c, s) for g, c, s in prots if c in target]
if not membros:
    sys.exit("ERROR: the family A names did not match the proteomes.")

refs = baixa_referencias()

print("\n" + "=" * 96)
print("FAMILY A")
print("%-20s %-22s %5s %7s %7s %8s %9s"
      % ("genome", "protein", "aa", "CXXCH", "CXXCK", "haems", "His/heme"))
rows = []
for g, c, s in sorted(membros, key=lambda x: x[1]):
    m = metricas(s)
    rows.append(dict(genome=g, protein=c, seq=s, **m))
    print("%-20s %-22s %5d %7d %7d %8d %9.2f"
          % (g[:20], c[-22:], m["aa"], m["cxxch"], m["cxxck_indep"],
             m["hemes_total"], m["his_por_heme"]))

com_ck = [r for r in rows if r["cxxck_indep"]]
print("\n" + "=" * 96)
print("CONFERENCIA DO CXXCK")
if not com_ck:
    print("no independent CXXCK in any of the %d members." % len(rows))
    print("Reading: family A carries the superfamily fold but does NOT")
    print("the catalytic lysine haem. It has been repurposed. The haem count")
    print("is 9, and 'nonahaem' is right.")
else:
    print("CXXCK independente em %d de %d membros.\n" % (len(com_ck), len(rows)))
    for r in com_ck:
        for i in r["pos_cxxck"]:
            frac = (i + 2.5) / float(r["aa"])
            print("   %-22s pos %4d de %4d (%.0f%% da cadeia)  %s"
                  % (r["prot"][-22:], i + 1, r["aa"], 100 * frac,
                     contexto(r["seq"], i)))
    esp = sum(nulo_embaralhado(r["seq"]) for r in rows) / float(len(rows))
    obs = sum(len(r["pos_cxxck"]) for r in rows) / float(len(rows))
    print("\n   Observed, mean per protein: %.2f" % obs)
    print("   Acaso (200 embaralhamentos):   %.2f" % esp)
    if esp > 0:
        print("   Observed over chance:          %.1fx" % (obs / esp))
    fracs = sorted(round((i + 2.5) / float(r["aa"]), 3)
                   for r in com_ck for i in r["pos_cxxck"])
    if len(fracs) > 1:
        print("   Posicao relativa: %.0f%% a %.0f%% da cadeia (amplitude %.0f pontos)"
              % (100 * fracs[0], 100 * fracs[-1], 100 * (fracs[-1] - fracs[0])))
        print("   Amplitude estreita = posicao conservada = motivo real.")
    print("\n   IF the CXXCK is confirmed, family A has TEN haems, not nine,")
    print("   and 'decahaem' in the manuscript was right. Do not change the label")
    print("   before looking at these numbers.")

d = os.path.join(DATA_DIR, "16_heme")
os.makedirs(d, exist_ok=True)
t = os.path.join(d, "sitio_familiaA.tsv")
campos = ["genome", "prot", "aa", "cxxch", "cxxck", "cxxck_indep",
          "hemes_total", "his_por_heme", "met_por_heme"]
with open(t, "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=campos, extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow(r)
    for r in refs:
        w.writerow({"genome": "REFERENCIA " + r["fonte"], "prot": r["name"],
                    "aa": r["aa"], "cxxch": r["cxxch"], "cxxck": r["cxxck"],
                    "cxxck_indep": r["cxxck_indep"],
                    "hemes_total": r["hemes_total"],
                    "his_por_heme": r["his_por_heme"],
                    "met_por_heme": r["met_por_heme"]})
print("\nTabela: %s" % t)
print("\n" + "=" * 96)
print("FINISHED.")
