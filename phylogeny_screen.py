#!/usr/bin/env python3
"""Are CAIWAD01, JAJVIF01 and CAYTYR01 really phyla? Two trees.

Tree 1: ribosomal proteins, taken here from the genomes themselves (KOfam
profiles).
Tree 2: the 120 GTDB markers (the published alignment, filtered on download).
The species of all three phyla go in, together with each one's closest phyla
and the largest bacterial phyla.

Cutoff, fixed in advance: a phylum stands if all of its species form a single
monophyletic group with UFBoot at or above 95 in both trees.

Output
  09_phylogeny/taxa.tsv and the two alignments and trees, which
  phylogeny_final.py and several later scripts read

Usage
  python3 scripts/phylogeny_screen.py --data-dir DIR

Safe to interrupt and restart: it resumes where it stopped.
"""
import argparse
import csv
import glob
import gzip
import io
import json
import os
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import zipfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_ROOT = str(_DATA.parent) if _DATA else ""
DATA_DIR = str(_DATA) if _DATA else ""
PHYLA = ["CAIWAD01", "JAJVIF01", "CAYTYR01"]
URL_MSA = ("https://data.gtdb.ecogenomic.org/releases/latest/genomic_files_reps/"
           "bac120_msa_reps.faa.gz")
API = ("https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{}/download"
       "?include_annotation_type=GENOME_FASTA")
UFB = 95                               # cutoffs fixed in advance
N_PERTO, N_POR_FILO, N_GRANDES, MAX_ALVO = 12, 3, 30, 20
MODEL = "LG+F+R5"
# genomes whose position is in doubt
UNCERTAIN = {"022072165": "tipo previsto de JAJVIF01",
          "026394215": "tipo alternativo de JAJVIF01",
          "030429345": "tipo de CAIWAD01",
          "043821115": "tipo previsto de CAYTYR01",
          "003153935": "tipo alternativo de CAYTYR01"}
RIBO = ("K02863 K02864 K02867 K02871 K02874 K02876 K02878 K02881 K02884 K02886 "
        "K02887 K02888 K02890 K02892 K02895 K02906 K02926 K02931 K02933 K02939 "
        "K02946 K02948 K02950 K02952 K02954 K02956 K02959 K02961 K02963 K02965 "
        "K02967 K02982 K02986 K02988 K02990 K02992 K02994 K02996").split()


def find(prog, teste="-h"):
    candidates = [os.path.join(d, prog) for d in
            os.environ.get("PATH", "").split(os.pathsep) if d]
    for r in ("~/micromamba", "~/miniconda3", "~/anaconda3", "~/miniforge3",
              "~/mambaforge", "~/.local/share/mamba"):
        r = os.path.expanduser(r)
        candidates += sorted(glob.glob(f"{r}/envs/*/bin/{prog}")) + [f"{r}/bin/{prog}"]
    for c in dict.fromkeys(candidates):
        if os.path.isfile(c) and os.access(c, os.X_OK):
            try:
                p = subprocess.run([c, teste], stdout=subprocess.DEVNULL,
                                   stderr=subprocess.DEVNULL, timeout=60,
                                   env=environment(c))
            except (OSError, subprocess.TimeoutExpired):
                continue
            if p.returncode == 0:
                return c
    return None


def environment(prog):
    """Put the program's directory on PATH (barrnap needs nhmmer from there)."""
    e = dict(os.environ)
    e["PATH"] = os.path.dirname(prog) + os.pathsep + e.get("PATH", "")
    return e


def run(cmd, folder=None):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True, env=environment(cmd[0]), cwd=folder)
    if p.returncode:
        sys.exit(f"ERROR in {os.path.basename(cmd[0])}: {p.stderr[-400:]}")
    return p.stdout


def iter_fasta(c):
    n, s = None, []
    with (gzip.open if c.endswith(".gz") else open)(c, "rt") as f:
        for l in f:
            if l[0] == ">":
                if n:
                    yield n, "".join(s)
                n, s = l[1:].strip(), []
            else:
                s.append(l.strip())
    if n:
        yield n, "".join(s)


def key(s):
    m = re.search(r"GC[AF]_(\d{9})", s or "")
    return m.group(1) if m else None


class No:
    __slots__ = ("f", "name", "pai", "comp", "dist", "nivel")

    def __init__(self, parent=None):
        self.f, self.name, self.parent, self.comp, self.dist = [], "", parent, 0.0, 0.0
        self.level = 0


def read_newick(txt):
    root = atual = No()
    depois2p = False
    for m in re.finditer(r"'(?:[^']|'')*'|[(),:;]|[^(),:;']+", txt):
        t = m.group()
        if t == "(":
            n = No(atual)
            atual.f.append(n)
            atual = n
            depois2p = False
        elif t == ",":
            n = No(atual.parent)
            atual.parent.f.append(n)
            atual = n
            depois2p = False
        elif t == ")":
            atual = atual.parent
            depois2p = False
        elif t == ":":
            depois2p = True
        elif t == ";":
            break
        elif depois2p and t.strip():
            atual.comp = float(t)
        elif t.strip():
            atual.name = t.strip().strip("'")
    return root


def find_on_disk(name, dicas):
    for d in dicas:
        c = os.path.join(DATA_ROOT, d, name)
        if os.path.exists(c) and os.path.getsize(c) > 1e5:
            return c
    a = glob.glob(glob.escape(DATA_ROOT) + "/**/" + name, recursive=True)
    return a[0] if a else None


def find_kofam(dado):
    for c in [dado, "~/db/kofam", "~/db/kofamscan", "~/kofam",
              "~/databases/kofam"]:
        for d in ([os.path.expanduser(c), os.path.join(os.path.expanduser(c),
                                                       "db")] if c else []):
            if os.path.isdir(d + "/profiles") and os.path.exists(d + "/ko_list"):
                return d
    sys.exit("ERROR: KOfam not found. give it with --kofam DIR")


def eutils(prog, **par):
    par["tool"] = "arvore_filos"
    for i in range(6):
        try:
            with urllib.request.urlopen(
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/" + prog,
                    data=urllib.parse.urlencode(par, doseq=True).encode(),
                    timeout=180) as r:
                t = r.read().decode("utf-8", "replace")
            time.sleep(1)
            return t
        except OSError:
            time.sleep(3 * (i + 1))
    raise OSError("eutils")


def download_via_eutils(acc):
    """An alternative to the Datasets API: assemble the contigs through E-utilities."""
    ids = json.loads(eutils("esearch.fcgi", db="assembly", retmode="json",
                            term=f'"{acc}"[Assembly Accession]'))[
        "esearchresult"]["idlist"]
    if not ids:
        return None
    esperado = json.loads(eutils("esummary.fcgi", db="assembly", id=ids[0],
                                 retmode="json"))["result"][ids[0]]
    meta, wgs = esperado.get("meta", ""), esperado.get("wgs", "")
    m = re.search(r'category="total_length" sequence_tag="all">(\d+)', meta)
    c = re.search(r'category="contig_count" sequence_tag="all">(\d+)', meta)
    if not m or not c or not wgs:
        return None
    letras = re.match(r"[A-Z]+", wgs).group(0)
    casas = 6 if len(letras) == 4 else 7
    nuc = [f"{wgs[:len(letras) + 2]}{k:0{casas}d}"
           for k in range(1, int(c.group(1)) + 1)]
    parts = [eutils("efetch.fcgi", db="nuccore", rettype="fasta",
                     retmode="text", id=",".join(nuc[i:i + 100]))
              for i in range(0, len(nuc), 100)]
    t = "\n".join(y.strip() for y in parts) + "\n"
    n = sum(len(l) for l in t.splitlines() if not l.startswith(">"))
    # accept it only if the size matches NCBI's
    return t if m and abs(n - int(m.group(1))) <= 0.01 * int(m.group(1)) else None


def download(acc, folder):
    out = os.path.join(folder, acc + ".fna")
    if os.path.exists(out) and os.path.getsize(out) > 1000:
        return acc, out
    for i in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(
                    API.format(acc), headers={"User-Agent": "arvore_filos"}),
                    timeout=180) as r:
                z = zipfile.ZipFile(io.BytesIO(r.read()))
            n = [x for x in z.namelist() if x.endswith(".fna")]
            if not n:
                return acc, None
            with open(out + ".part", "wb") as f:
                f.write(z.read(n[0]))
            os.replace(out + ".part", out)
            return acc, out
        except Exception:
            time.sleep(4 * (i + 1))
    try:
        t = download_via_eutils(acc)
    except Exception:
        t = None
    if t:
        with open(out + ".part", "w") as f:
            f.write(t)
        os.replace(out + ".part", out)
        return acc, out
    return acc, None


def as_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return 0.0


def dist(a, b):
    v, n = set(), a
    while n is not None:
        v.add(id(n))
        n = n.parent
    n = b
    while id(n) not in v:
        n = n.parent
    return a.dist + b.dist - 2 * n.dist


def choose(meta, arv, tab):
    """-> a list of dicts: name (accession used), rep (GTDB key), phylum, species."""
    csv.field_size_limit(10 ** 9)
    M = defaultdict(list)
    with gzip.open(meta, "rt", encoding="utf-8", errors="replace") as f:
        r = csv.reader(f, delimiter="\t")
        ix = {c: i for i, c in enumerate(next(r))}
        for v in r:
            if v[ix["gtdb_representative"]].lower() not in ("t", "true"):
                continue
            x = dict(z.split("__", 1) for z in v[ix["gtdb_taxonomy"]].split(";")
                     if "__" in z)
            M[x.get("p", "")].append(dict(
                name=re.sub(r"^(RS|GB)_", "", v[ix["accession"]]),
                rep=key(v[ix["accession"]]), phylum=x.get("p", ""),
                cl=x.get("c", ""), esp=x.get("s", ""),
                co=as_float(v[ix["checkm2_completeness"]]),
                ct=as_float(v[ix["checkm2_contamination"]])))
    hq = {}
    with open(tab, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["phylum"] in PHYLA:
                hq.setdefault(re.sub("^s__", "", r["species"]), r["accession"])
    T = []
    for p in PHYLA:
        L = sorted(M[p], key=lambda g: (g["esp"] not in hq, -g["co"], g["name"]))
        n = 0
        for g in L:
            if g["esp"] in hq:
                g["name"] = hq[g["esp"]]      # the genome that has been validated
            elif g["co"] < 80 or g["ct"] > 5 or n >= MAX_ALVO:
                continue
            T.append(g)
            n += 1
    with open(arv, encoding="utf-8") as f:
        root = read_newick(f.read())
    leaf, stack = {}, [root]
    while stack:
        n = stack.pop()
        for x in n.f:
            x.dist = n.dist + x.comp
            stack.append(x)
        if not n.f:
            leaf[key(n.name)] = n
    # up to N_PER_PHYLUM good genomes of each phylum, from different classes
    rep = {}
    for p, L in M.items():
        if p in PHYLA or not p:
            continue
        L = sorted((g for g in L if g["rep"] in leaf),
                   key=lambda g: (-(g["co"] - 5 * g["ct"]), g["name"]))
        use, cls = [], Counter()
        for volta in range(N_POR_FILO):
            for g in L[:400]:
                if len(use) < N_POR_FILO and g not in use and cls[g["cl"]] <= volta:
                    use.append(g)
                    cls[g["cl"]] += 1
        rep[p] = use
    perto = {}
    for p in PHYLA:
        al = [leaf[g["rep"]] for g in T if g["phylum"] == p and g["rep"] in leaf]
        d = sorted((min(dist(a, leaf[g["rep"]]) for a in al for g in L), q)
                   for q, L in rep.items() if L and al)
        perto[p] = [q for _, q in d[:N_PERTO]]
    neighbour = {q for L in perto.values() for q in L}
    gr = [q for q in sorted(rep, key=lambda q: (-len(M[q]), q))
          if q not in neighbour and not q.startswith("Patescibacteri")][:N_GRANDES]
    for q in sorted(neighbour):
        T += rep[q]
    for q in gr:
        T += rep[q][:1]
    return [g for g in T if g["rep"] in leaf], perto


def download_msa(reps, dest):
    """Stream the GTDB alignment and keep only the chosen species."""
    err = ""
    for i in range(4):
        found = {}
        try:
            with urllib.request.urlopen(urllib.request.Request(
                    URL_MSA, headers={"User-Agent": "arvore_filos"}),
                    timeout=300) as r, gzip.open(r, "rt") as f:
                k, n = None, 0
                for l in f:
                    if l[0] == ">":
                        k, n = key(l), n + 1
                        if n % 20000 == 0:
                            print(f"\r  {n} species read", end="", flush=True)
                    elif k in reps:
                        found[k] = found.get(k, "") + l.strip()
            print()
            with open(dest + ".part", "w") as o:
                for k, s in found.items():
                    o.write(f">{k}\n{s}\n")
            os.replace(dest + ".part", dest)
            return
        except (OSError, EOFError) as e:
            err = e
            print(f"\n  WARNING: {e}; tento again", flush=True)
            time.sleep(10 * (i + 1))
    sys.exit(f"ERROR: could not download the GTDB alignment: {err}")


def predict_genes(prod, fna, faa):
    if os.path.exists(faa) and os.path.getsize(faa) > 1000:
        return faa
    p = subprocess.run([prod, "-i", fna, "-a", faa + ".part", "-o", os.devnull,
                        "-q"], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
    if p.returncode or not os.path.exists(faa + ".part"):
        return None
    os.replace(faa + ".part", faa)
    return faa


def ribosomal_alignment(faas, kofam, hs, ha, tmp, cpus):
    """{genome: concatenated sequence}, n markers."""
    lim = {}
    with open(os.path.join(kofam, "ko_list"), encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["knum"] in RIBO and "ribosomal protein" in r["definition"]:
                lim[r["knum"]] = as_float(r["threshold"])
    use = [k for k in RIBO if k in lim
            and os.path.exists(f"{kofam}/profiles/{k}.hmm")]
    if len(use) < 25:
        sys.exit(f"ERROR: so {len(use)} ribosomal profiles in KOfam.")
    tudo, seq = os.path.join(tmp, "all_proteins.faa"), {}
    with open(tudo, "w") as o:
        for g, c in faas.items():
            for i, (_, s) in enumerate(iter_fasta(c)):
                s = s.replace("*", "")
                seq[f"{g}|{i}"] = s
                o.write(f">{g}|{i}\n{s}\n")

    def one_profile(k):
        hmm, tb = f"{kofam}/profiles/{k}.hmm", os.path.join(tmp, k + ".tbl")
        run([hs, "--cpu", "1", "-E", "1e-5", "--tblout", tb, "-o", os.devnull,
               hmm, tudo])
        mel = {}
        with open(tb) as f:
            for l in f:
                if l[0] != "#":
                    c = l.split()
                    g, b = c[0].split("|")[0], float(c[5])
                    if b >= 0.5 * lim[k] and b > mel.get(g, (0,))[0]:
                        mel[g] = (b, c[0])
        if len(mel) < 0.5 * len(faas):
            return k, {}
        q = os.path.join(tmp, k + ".faa")
        with open(q, "w") as o:
            for g, (_, x) in mel.items():
                o.write(f">{g}\n{seq[x]}\n")
        out = {}
        for l in run([ha, "--trim", "--amino", "--outformat", "A2M", hmm,
                        q]).splitlines():
            if l.startswith(">"):
                g = l[1:].split()[0]
                out[g] = ""
            else:                      # profile columns only
                out[g] += re.sub(r"[a-z.\s]", "", l)
        return k, out
    A, n = {g: "" for g in faas}, 0
    with ThreadPoolExecutor(cpus) as ex:
        for k, al in ex.map(one_profile, use):
            if al:
                L = len(next(iter(al.values())))
                n += 1
                for g in A:
                    A[g] += al.get(g, "-" * L)
    return A, n


def trim_alignment(A):
    """Drop columns more than 50% gaps, and genomes with less than 50%."""
    gs = list(A)
    if not gs:
        return {}
    col = [i for i in range(len(A[gs[0]]))
           if sum(A[g][i] in "-X." for g in gs) <= 0.5 * len(gs)]
    B = {g: "".join(A[g][i] for i in col) for g in gs}
    return {g: s for g, s in B.items()
            if sum(c not in "-X." for c in s) >= 0.5 * len(col)}


def run_iqtree_tree(iq, A, name, folder, cpus):
    tf = os.path.join(folder, name + ".treefile")
    # the .treefile appears before the end; the .iqtree only on completion
    end = os.path.join(folder, name + ".iqtree")
    al = os.path.join(folder, name + ".faa")
    new = "".join(f">{g}\n{s}\n" for g, s in A.items())
    old = open(al).read() if os.path.exists(al) else ""
    if old != new:                  # alinhamento mudou: comeca do zero
        for c in glob.glob(glob.escape(os.path.join(folder, name)) + ".*"):
            os.remove(c)
        with open(al, "w") as f:
            f.write(new)
    if not os.path.exists(end):
        t0 = time.time()
        p = subprocess.Popen([iq, "-s", name + ".faa", "-m", MODEL, "-B", "1000",
                              "--alrt", "1000", "-T", str(cpus), "--seed", "1",
                              "--prefix", name, "--quiet"], cwd=folder,
                             stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                             text=True)
        while p.poll() is None:
            time.sleep(5)
            u = ""
            try:
                with open(os.path.join(folder, name + ".log"),
                          errors="replace") as f:
                    u = ([l.strip() for l in f if "teration" in l] or [""])[-1]
            except OSError:
                pass
            print(f"\r  {(time.time() - t0) / 60:.0f} min | {u[:60]:<60}", end="",
                  flush=True)
        print()
        if p.returncode or not os.path.exists(end):
            sys.exit(f"ERROR in IQ-TREE ({name}): {p.stderr.read()[-400:]}\n"
                     f"Veja {folder}/{name}.log")
    with open(tf) as f:
        return read_newick(f.read())


def score_clades(root, info):
    """For each phylum: the best branch separating it from the rest."""
    order, s = [], [root]
    while s:
        n = s.pop()
        order.append(n)
        s += n.f
    F = {}
    for n in reversed(order):
        F[id(n)] = (frozenset([n.name]) if not n.f else
                    frozenset().union(*(F[id(x)] for x in n.f)))
    all_items, R = F[id(root)], {}
    for p in PHYLA:
        P = frozenset(g for g in all_items if info[g]["phylum"] == p)
        if len(P) < 2:
            R[p] = None
            continue
        mel = None
        for n in order:
            if n is root or not n.f:
                continue
            for side in (F[id(n)], all_items - F[id(n)]):
                j = len(side & P) / len(side | P)
                if mel is None or j > mel[0]:
                    mel = (j, side, n)
        j, side, n = mel
        m = re.match(r"([\d.]+)/([\d.]+)", n.name)
        # sister: the smallest group holding the phylum and something else
        candidates = [x for y in order if y is not root and y.f
                for x in (F[id(y)], all_items - F[id(y)]) if side < x]
        neighbour = min(candidates, key=len) - side if candidates else frozenset()
        R[p] = dict(n=len(P), monophyletic=j == 1, alrt=as_float(m.group(1)) if m else 0,
                    ufb=as_float(m.group(2)) if m else 0, outside=sorted(P - side),
                    intruder=sorted(side - P), side=side,
                    neighbour=Counter(info[g]["phylum"] for g in neighbour).most_common(3))
    return R, all_items


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DATA_DIR)
    ap.add_argument("--meta")
    ap.add_argument("--tree")
    ap.add_argument("--kofam")
    ap.add_argument("--cpus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    a = ap.parse_args()
    tab = os.path.join(a.base, "01_type_check", "type_candidates.tsv")
    if not os.path.exists(tab):
        sys.exit(f"ERROR: could not find {tab} (is the data directory set?)")
    meta = a.meta or find_on_disk("bac120_metadata.tsv.gz", [
        "filos_candidatos_genomica_comparativa/00_gtdb_metadata"])
    arv = a.tree or find_on_disk("bac120.tree", [
        "filos_candidatos_genomica_comparativa/04_diagnostico/Zixibacteria"])
    if not meta or not arv:
        sys.exit(f"ERROR: faltou metadata ({meta}) or tree ({arv}) do GTDB.")
    prod, hs, ha = find("prodigal"), find("hmmsearch"), find("hmmalign")
    iq = None
    for p in ("iqtree3", "iqtree2", "iqtree"):
        c = find(p, "--version")
        if c and re.search(r"version [23]", run([c, "--version"])):
            iq = c
            break
    if not all((prod, hs, ha, iq)):
        sys.exit(f"ERROR: faltam programas. prodigal: {prod} | hmmsearch: {hs} | "
                 f"hmmalign: {ha} | iqtree 2 ou 3: {iq}\nInstale: micromamba "
                 "create -y -n arvore_ok -c conda-forge -c bioconda iqtree "
                 "hmmer prodigal")
    kofam = find_kofam(a.kofam)
    out_dir = os.path.join(a.base, "09_phylogeny")
    d_fna, d_faa, tmp = (os.path.join(out_dir, x) for x in
                         ("genomes", "proteins", "markers"))
    for d in (d_fna, d_faa, tmp):
        os.makedirs(d, exist_ok=True)

    print("[1/5] Choosing the species (a few minutes)", flush=True)
    T, perto = choose(meta, arv, tab)
    info = {g["name"]: g for g in T}
    print(f"  {len(T)} species of {len({g['phylum'] for g in T})} phyla; "
          + ", ".join(f"{p} {sum(g['phylum'] == p for g in T)}" for p in PHYLA),
          flush=True)

    print("[2/5] Reference genomes and proteins", flush=True)
    faas, missing = {}, []
    for g in info:
        c = os.path.join(a.base, "03_proteins", g + ".faa")
        if os.path.exists(c) and os.path.getsize(c) > 1000:
            faas[g] = c
        else:
            missing.append(g)

    def preparar(g):
        c = os.path.join(d_faa, g + ".faa")
        if os.path.exists(c) and os.path.getsize(c) > 1000:
            return g, c
        _, f = download(g, d_fna)
        return g, predict_genes(prod, f, c) if f else None
    with ThreadPoolExecutor(4) as ex:
        for i, (g, c) in enumerate(ex.map(preparar, missing), 1):
            if c:
                faas[g] = c
            print(f"\r  {i}/{len(missing)}", end="", flush=True)
    print()
    without = [g for g in info if g not in faas]
    if len(without) > 0.1 * len(info):
        sys.exit(f"ERROR: {len(without)} genomes did not arrive; run it again.")
    faas = {g: faas[g] for g in info if g in faas}

    print("[3/5] Alinhamentos (o do GTDB le ~375 MB)", flush=True)
    A1, nm = ribosomal_alignment(faas, kofam, hs, ha, tmp, a.cpus)
    A1 = trim_alignment(A1)
    msa = os.path.join(out_dir, "gtdb_msa_selected.faa")
    reps = {g["rep"]: g["name"] for g in T}
    if not os.path.exists(msa):
        download_msa(set(reps), msa)
    B = {k: s for k, s in iter_fasta(msa)}
    if set(reps) - set(B) and len(set(reps) - set(B)) > 0.1 * len(reps):
        os.remove(msa)
        sys.exit("ERROR: too many species missing from the alignment; run it again.")
    A2 = trim_alignment({reps[k]: s for k, s in B.items() if k in reps})
    size = lambda A: f"{len(A)} species, {len(next(iter(A.values())))} posicoes"
    print(f"  ribossomais: {nm} proteins, {size(A1)}\n  GTDB: {size(A2)}",
          flush=True)

    print("[4/5] Trees (the slow step: may take hours)", flush=True)
    names = {"ribosomal": "ribossomais", "gtdb_bac120": "GTDB bac120"}
    R, tem = {}, {}
    for k, A in (("ribosomal", A1), ("gtdb_bac120", A2)):
        print(f"  {names[k]}", flush=True)
        R[k], tem[k] = score_clades(run_iqtree_tree(iq, A, k, out_dir, a.cpus), info)

    print("[5/5] Tables", flush=True)
    with open(os.path.join(out_dir, "taxa.tsv"), "w", encoding="utf-8") as f:
        f.write("tip\tphylum\tclass\tspecies\tcompleteness\tcontamination\n")
        for g in T:
            f.write(f"{g['name']}\t{g['phylum']}\t{g['cl']}\t{g['esp']}\t"
                    f"{g['co']}\t{g['ct']}\n")
    print("\n=== SUMMARY ===")
    print(f"Species: {len(T)} | phyla: {len({g['phylum'] for g in T})} | modelo "
          f"{MODEL}")
    print(f"Ribossomais: {nm} proteins, {size(A1)}\nGTDB: {size(A2)}\n")
    fmt_names = lambda L: ", ".join(f"{g} ({info[g]['phylum']})" for g in L[:6]) + (
        f" and {len(L) - 6}" if len(L) > 6 else "")
    passes = []
    for p in PHYLA:
        print(p)
        bom = []
        for k in R:
            r = R[k][p]
            if r is None:
                print(f"  {names[k]:<12} too few species in the tree")
                bom.append(False)
                continue
            bom.append(r["unico"] and r["ufb"] >= UFB)
            print(f"  {names[k]:<12} {r['n']} species | "
                  f"{'monophyletic' if r['unico'] else 'is not monophyletic'} | "
                  f"UFBoot {r['ufb']:g} | SH-aLRT {r['alrt']:g} | neighbour: "
                  + ", ".join(f"{q} {n}" for q, n in r["viz"]))
            if r["outside"]:
                print(f"      left out: {fmt_names(r['outside'])}")
            if r["intruso"]:
                print(f"      from another phylum, inside: {fmt_names(r['intruso'])}")
        if all(bom):
            passes.append(p)
        print(f"  -> {'PASSES' if all(bom) else 'FAILS'}")
    print("\nGenomas-tipo:")
    for g, x in info.items():
        if key(g) in UNCERTAIN:
            print(f"  {g} ({UNCERTAIN[key(g)]}): " + "; ".join(
                f"{names[k]} " + ("absent from the tree" if g not in tem[k]
                                  or R[k][x["phylum"]] is None else
                                  "within the phylum"
                                  if g in R[k][x["phylum"]]["side"] else "EXCLUDE")
                for k in R))
    print("\nFilos closest no GTDB:")
    for p in PHYLA:
        print(f"  {p}: {', '.join(perto[p][:6])}")
    if without:
        print(f"\nGenomes that did not download: {', '.join(without)}")
    print(f"\nCutoff: monophyletic with UFBoot >= {UFB} in both trees.")
    print("VERDICT: " + (f"seguem {len(passes)}: {', '.join(passes)}" if passes
                          else "no phylum passes"))
    print(f"\nSaida: {out_dir}\n=== TERMINADO: arvore_filos.py ===")


if __name__ == "__main__":
    main()
