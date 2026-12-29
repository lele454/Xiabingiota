#!/usr/bin/env python3
"""Direction: was respiration gained by CAIWAD01 or lost by UBA4055
(Delongbacteria)?

1. Climbs the GTDB tree from the ancestor of the two phyla and samples the next
   relatives, level by level (up to 6 levels, 60 species).
2. Applies the same metabolic rules to all of them.
3. Reconstructs by parsimony the state of the two phyla's common ancestor. A
   direction is accepted only if it wins both with gain = loss AND with gain
   costing twice a loss. Nodes with support below 90 become polytomies.

It reuses the proteins already predicted. Safe to interrupt and restart.

Usage
  python3 scripts/respiration_direction.py --data-dir DIR
"""
import argparse
import csv
import glob
import gzip
import io
import json
import os
import random
import re
import shutil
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

DATA_DIR = str(_DATA) if _DATA else ""
MAIN = ["CAIWAD01", "CAYTYR01", "JAJVIF01"]
RESERVES = ["SM23-81", "JAUVQV01", "CBDUZB01"]
API = ("https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{}/download"
       "?include_annotation_type=GENOME_FASTA")

# rule: a list of groups; every group needs at least one KO present
# notable = counts towards the verdict
TRAITS = [
    # name, counts for the verdict, rule
    ("C fixation: Wood-Ljungdahl", 1, [["K14138"], ["K00198"], ["K00197", "K00194"]]),
    ("C fixation: reverse TCA (ACL)", 1, [["K15230"], ["K15231"]]),
    ("C fixation: Calvin (RuBisCO+PRK)", 1, [["K01601"], ["K00855"]]),
    ("N2 fixation (nifDK)", 1, [["K02586"], ["K02591"]]),
    ("nitrate reduction (narG/napA)", 1, [["K00370", "K02567"]]),
    ("nitrite to ammonium (nrfA)", 1, [["K03385"]]),
    ("nitrite to NO (nirK/nirS)", 1, [["K00368", "K15864"]]),
    ("N2O reduction (nosZ)", 1, [["K00376"]]),
    ("anammox (hzsA/hdh)", 1, [["K20932", "K20935"]]),
    ("sulfite/sulfate red. (dsrAB+aprA)", 1, [["K11180"], ["K11181"], ["K00394"]]),
    ("sulfur oxidation (soxB)", 1, [["K17224"]]),
    ("sulfide:quinone (sqr)", 1, [["K17218"]]),
    ("thiosulfate/polysulfide (phsA)", 1, [["K08352"]]),
    ("[NiFe] group 1 (hyaB)", 1, [["K06281"]]),
    ("[NiFe] group 3 (hoxH/mvhA)", 1, [["K00436", "K14126"]]),
    ("[NiFe] group 4 (hycE/echE/mbhL)", 1, [["K15830", "K14090", "K18016"]]),
    ("[FeFe] hydrogenase (hndD/hydA)", 1, [["K18332", "K00533"]]),
    ("methane oxidation (pmoA)", 1, [["K10944"]]),
    ("aerobic, low affinity/cbb3 (HCO)", 0, [["K02274", "K00404", "K02827", "K02298"]]),
    ("aerobic, high affinity (cydA)", 0, [["K00425"]]),
    ("complex I (nuoD)", 0, [["K00333"]]),
    ("Rnf (rnfC)", 0, [["K03615"]]),
    ("pyruvate:Fd (porA/nifJ)", 0, [["K00169", "K03737"]]),
    ("acetate (ackA)", 0, [["K00925"]]),
    ("flagellum (flhA+fliF)", 0, [["K02400"], ["K02409"]]),
]
CONTROL = "K03043"                              # rpoB
COMPETITORS = ["K00123", "K00399"]              # fdoG, mcrA
RESPIRATION = ["nitrate reduction (narG/napA)", "nitrite to ammonium (nrfA)",
           "nitrite to NO (nirK/nirS)", "N2O reduction (nosZ)",
           "sulfite/sulfate red. (dsrAB+aprA)",
           "thiosulfate/polysulfide (phsA)", "aerobic, low affinity/cbb3 (HCO)",
           "aerobic, high affinity (cydA)"]
MULTIHAEM = "multiheme cytochrome (10+ CXXCH)"
FERMENTERS = "no known respiration (fermentative)"

PAIR = ("CAIWAD01", "UBA4055")
MAX_NIVEIS, POR_NIVEL, MIN_NIVEL, MAX_TOTAL = 6, 12, 3, 60
MIN_SUPPORT = 90.0
# the "respiratory apparatus" that separates the two phyla
KEY = [MULTIHAEM, "flagellum (flhA+fliF)", "complex I (nuoD)",
         "N2O reduction (nosZ)", "nitrite to ammonium (nrfA)",
         "aerobic, low affinity/cbb3 (HCO)", "sulfide:quinone (sqr)"]
# cutoffs fixed before seeing the data
MIN_TO_DECIDE = 4
DATA_ROOT = str(_DATA.parent) if _DATA else ""
TREE_URL = "https://data.gtdb.ecogenomic.org/releases/latest/bac120.tree"


def find(prog):
    candidates = [os.path.join(d, prog) for d in
            os.environ.get("PATH", "").split(os.pathsep) if d]
    for r in ("~/micromamba", "~/miniconda3", "~/anaconda3", "~/miniforge3",
              "~/mambaforge", "~/.local/share/mamba"):
        r = os.path.expanduser(r)
        candidates += sorted(glob.glob(f"{r}/envs/*/bin/{prog}")) + [f"{r}/bin/{prog}"]
    for c in dict.fromkeys(candidates):
        if os.path.isfile(c) and os.access(c, os.X_OK):
            try:   # so serve se realmente abrir
                p = subprocess.run([c, "-h"], stdout=subprocess.DEVNULL,
                                   stderr=subprocess.DEVNULL, timeout=60)
            except (OSError, subprocess.TimeoutExpired):
                continue
            if p.returncode == 0:
                return c
    return None


def find_kofam(dado):
    for c in [dado, "~/db/kofam", "~/db/kofamscan", "~/kofam",
              "~/databases/kofam"]:
        for d in ([os.path.expanduser(c), os.path.join(os.path.expanduser(c),
                                                       "db")] if c else []):
            if os.path.isdir(d + "/profiles") and os.path.exists(d + "/ko_list"):
                return d
    sys.exit("ERROR: KOfam not found. give it with --kofam DIR")


def eutils(prog, **par):
    par["tool"] = "metabolismo_filos"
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
                    API.format(acc), headers={"User-Agent": "metabolismo_filos"}),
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


def predict_genes(prod, fna, faa):
    if os.path.exists(faa) and os.path.getsize(faa) > 1000:
        return True
    p = subprocess.run([prod, "-i", fna, "-a", faa + ".part", "-o", os.devnull,
                        "-q"], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
    if p.returncode or not os.path.exists(faa + ".part"):
        return False
    os.replace(faa + ".part", faa)
    return True


def iter_fasta(c):
    n, s = None, []
    with open(c) as f:
        for l in f:
            if l.startswith(">"):
                if n:
                    yield n, "".join(s)
                n, s = l[1:].split()[0], []
            else:
                s.append(l.strip().replace("*", ""))
    if n:
        yield n, "".join(s)


def search_profiles(faas, kofam, out_dir, hmmsearch, cpus):
    kos = sorted({k for _, _, r in TRAITS for g in r for k in g}
                 | {CONTROL} | set(COMPETITORS))
    lim = {}
    with open(os.path.join(kofam, "ko_list"), encoding="utf-8") as f:
        header = f.readline().rstrip("\n").split("\t")
        a, b, c = map(header.index, ("knum", "threshold", "score_type"))
        for l in f:
            v = l.rstrip("\n").split("\t")
            try:
                lim[v[a]] = (float(v[b]), v[c])
            except (ValueError, IndexError):
                pass
    missing, hmm = [], os.path.join(out_dir, "markers.hmm")
    with open(hmm, "wb") as o:
        for k in kos:
            p = os.path.join(kofam, "profiles", k + ".hmm")
            if os.path.exists(p) and k in lim:
                with open(p, "rb") as f:
                    o.write(f.read())
            else:
                missing.append(k)
    if missing:
        print(f"  WARNING: profiles unusable in this KOfam (absent or without a threshold): "
              f"{missing}")
    if CONTROL in missing:
        sys.exit("ERROR: the control profile (rpoB) is missing; KOfam is incomplete.")
    tudo, heme = os.path.join(out_dir, "all.faa"), {}
    with open(tudo, "w") as o:
        for g, c in faas.items():
            m = 0
            for n, s in iter_fasta(c):
                o.write(f">{g}|{n}\n{s}\n")
                m = max(m, len(re.findall(r"(?=C..CH)", s)))
            heme[g] = m
    tbl = os.path.join(out_dir, "markers.tbl")
    p = subprocess.run([hmmsearch, "--cpu", str(cpus), "-E", "1e-5", "--noali",
                        "-o", os.devnull, "--tblout", tbl, hmm, tudo],
                       stderr=subprocess.PIPE, text=True)
    os.remove(tudo)
    if p.returncode:
        sys.exit("ERROR in hmmsearch: " + p.stderr[-400:])
    best = {}
    with open(tbl) as f:
        for l in f:
            if l.startswith("#"):
                continue
            v = l.split()
            ko = v[3] if re.fullmatch(r"K\d{5}", v[3]) else v[2]
            if ko in lim:
                t, kind = lim[ko]
                rel = float(v[8] if kind == "domain" else v[5]) / t
                if v[0] not in best or rel > best[v[0]][1]:
                    best[v[0]] = (ko, rel)
    est, folg = defaultdict(set), defaultdict(set)
    for protein, (ko, rel) in best.items():
        g = protein.split("|")[0]
        if rel >= 1:
            est[g].add(ko)
        if rel >= 0.6:
            folg[g].add(ko)
    return est, folg, heme, set(missing)


class No:
    __slots__ = ("f", "name", "sup")

    def __init__(self):
        self.f, self.name, self.sup = [], "", None


def read_newick(txt):
    root = atual = No()
    stack, depois2p = [], False
    for t in re.findall(r"'(?:[^']|'')*'|[(),:;]|[^(),:;']+", txt):
        if t == "(":
            n = No()
            atual.f.append(n)
            stack.append(atual)
            atual = n
            depois2p = False
        elif t == ",":
            n = No()
            stack[-1].f.append(n)
            atual = n
            depois2p = False
        elif t == ")":
            atual = stack.pop()
            depois2p = False
        elif t == ":":
            depois2p = True
        elif t == ";":
            break
        elif not depois2p and t.strip():
            atual.name = t.strip().strip("'")
    return root


def ordem_pos(root):
    s, o = [root], []
    while s:
        n = s.pop()
        o.append(n)
        s.extend(n.f)
    return o[::-1]



def key(s):
    m = re.search(r"GC[AF]_(\d{9})", s)
    return m.group(1) if m else None


def rank(t, l):
    m = re.search(rf"(?:^|;){l}__([^;]*)", t)
    return m.group(1) if m else ""


def achar_no_hd(name, dicas):
    for d in dicas:
        c = os.path.join(DATA_ROOT, d, name)
        if os.path.exists(c) and os.path.getsize(c) > 1e5:
            return c
    a = glob.glob(glob.escape(DATA_ROOT) + "/**/" + name, recursive=True)
    return a[0] if a else None


def ler_reps(meta):
    csv.field_size_limit(10 ** 9)
    R = {}
    with gzip.open(meta, "rt", encoding="utf-8", errors="replace") as f:
        r = csv.reader(f, delimiter="\t")
        ix = {c: i for i, c in enumerate(next(r))}
        for v in r:
            if v[ix["gtdb_representative"]].lower() not in ("t", "true"):
                continue
            try:
                hq = (float(v[ix["checkm2_completeness"]]) > 90
                      and float(v[ix["checkm2_contamination"]]) < 5)
            except ValueError:
                hq = False
            a = v[ix["accession"]]
            R[key(a)] = (re.sub(r"^(RS|GB)_", "", a), v[ix["gtdb_taxonomy"]],
                           hq, float(v[ix["genome_size"]] or 0)
                           if "genome_size" in ix else 0.0)
    return R


def suporte(n):
    m = re.match(r"^(\d+(?:\.\d+)?)", n.name)
    return m.group(1) if m else "?"


def leaves(n):
    return [key(x.name) for x in ordem_pos(n) if not x.f]


def choose(ks, R, limit):
    """Round-robin across phyla and, within them, across orders."""
    queue = defaultdict(lambda: defaultdict(list))
    for k in sorted(ks):
        t = R[k][1]
        queue[rank(t, "p")][rank(t, "o")].append(k)
    rng = random.Random(1)
    giros = {}
    for p, o in queue.items():
        for l in o.values():
            rng.shuffle(l)
        ordens = sorted(o)
        rng.shuffle(ordens)
        g = []
        while any(o[x] for x in ordens):
            g += [o[x].pop() for x in ordens if o[x]]
        giros[p] = g
    out = []
    ps = sorted(giros, key=lambda p: -len(giros[p]))
    while len(out) < limit and any(giros.values()):
        for p in ps:
            if giros[p] and len(out) < limit:
                out.append(giros[p].pop(0))
    return out



def custo(root, est, no, fixo, w):
    """Minimum tree cost with the ancestor `node` fixed at 0 or 1.
    w = the cost of a gain; a loss costs 1. A polytomy means uncertainty."""
    D, INF = {}, 1e9
    for n in ordem_pos(root):
        if not n.f:
            d = [0.0, INF] if est[n.name] == 0 else [INF, 0.0]
        else:
            d = []
            for s in (0, 1):
                p = w if s == 0 else 1.0
                if len(n.f) == 2:
                    d.append(sum(min(D[id(x)][s], D[id(x)][1 - s] + p)
                                 for x in n.f))
                else:
                    d.append(min(sum(D[id(x)][s] for x in n.f),
                                 p + sum(min(D[id(x)]) for x in n.f)))
        if n is no:
            d[1 - fixo] = INF
        D[id(n)] = d
    return min(D[id(root)])


def prune(root, keep, tmpdir):
    """Subtree with the requested tips. `keep` = the original node to locate."""
    new, target = {}, None
    sup = lambda n: float(suporte(n)) if suporte(n) != "?" else None
    vals = [v for v in (sup(n) for n in ordem_pos(root) if n.f)
            if v is not None]
    esc = 100.0 if vals and max(vals) <= 1 else 1.0
    for n in ordem_pos(root):
        if not n.f:
            k = key(n.name)
            if k in keep:
                x = No()
                x.name = k
                new[id(n)] = x
            continue
        fs = [new.pop(id(c)) for c in n.f if id(c) in new]
        if len(fs) == 1:
            new[id(n)] = fs[0]
        elif fs:
            x = No()
            v = sup(n)
            x.sup = v * esc if v is not None else None
            x.f = fs
            new[id(n)] = x
        if n is tmpdir:
            target = new.get(id(n))
    r = new[id(root)]
    fracos = 0
    for n in ordem_pos(r):
        fs = []
        for c in n.f:
            # the pair's ancestor is kept: its support has already been checked
            if c.f and c is not target and (c.sup is None or c.sup < MIN_SUPPORT):
                fs += c.f
                fracos += 1
            else:
                fs.append(c)
        n.f = fs
    return r, target, fracos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DATA_DIR)
    ap.add_argument("--meta")
    ap.add_argument("--tree")
    ap.add_argument("--kofam")
    ap.add_argument("--cpus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    a = ap.parse_args()
    if not os.path.isdir(a.base):
        sys.exit(f"ERROR: directory not found (is the data directory set?): {a.base}")
    prod, hs = find("prodigal"), find("hmmsearch")
    if not prod or not hs:
        sys.exit(f"ERROR: preciso de prodigal ({prod}) e hmmsearch ({hs}).")
    kofam = find_kofam(a.kofam)
    meta = a.meta or achar_no_hd("bac120_metadata.tsv.gz", [
        "filos_candidatos_genomica_comparativa/00_gtdb_metadata"])
    arv = str(_DATA) if _DATA else ""
    if not meta or not arv:
        sys.exit(f"ERROR: faltou metadata ({meta}) or tree ({arv}) do GTDB.")
    out_dir = os.path.join(a.base, "06_direction")
    d_fna, d_faa = (os.path.join(a.base, x) for x in ("02_genomes",
                                                      "03_proteins"))
    for d in (out_dir, d_fna, d_faa):
        os.makedirs(d, exist_ok=True)

    print("[1/4] Relatives in the GTDB tree", flush=True)
    R = ler_reps(meta)
    with open(arv) as f:
        root = read_newick(f.read())
    pos, parent = ordem_pos(root), {}
    for n in pos:
        for x in n.f:
            parent[id(x)] = n
    par = {k for k, v in R.items() if rank(v[1], "p") in PAIR}
    cont, no = {}, None
    for n in pos:
        cont[id(n)] = (sum(cont[id(x)] for x in n.f) if n.f
                       else int(key(n.name) in par))
    tot = cont[id(root)]
    if not tot:
        sys.exit("ERROR: the two phyla are not both in the tree.")
    no = next(n for n in pos if cont[id(n)] == tot)
    if len(leaves(no)) != tot:
        sys.exit("ERROR: other phyla sit inside the group; they are not sisters "
                 "exclusive to this tree.")
    print(f"  ancestral de {' + '.join(PAIR)}: suporte {suporte(no)}")
    group = {}
    for p in PAIR:
        ks = sorted(k for k in par if rank(R[k][1], "p") == p and R[k][2])
        group[p] = ks
    levels, atual, total = [], no, 0
    while id(atual) in parent and len(levels) < MAX_NIVEIS and total < MAX_TOTAL:
        q = parent[id(atual)]
        ks = [k for x in q.f if x is not atual for k in leaves(x) if k in R]
        hq = [k for k in ks if R[k][2]]
        atual = q
        if len(hq) < MIN_NIVEL:
            print(f"  (nivel pulado, so {len(hq)} HQ: " + ", ".join(
                sorted({rank(R[k][1], 'p') for k in ks})[:4]) + ")")
            continue
        e = choose(hq, R, min(POR_NIVEL, MAX_TOTAL - total))
        total += len(e)
        c = Counter(rank(R[k][1], "p") for k in ks)
        name = f"nivel {len(levels) + 1}"
        levels.append((name, suporte(q), c))
        group[name] = e
        print(f"  {name} [suporte {suporte(q)}]: " + ", ".join(
            f"{x} {y}" for x, y in c.most_common(6))
            + (f" and {len(c) - 6} phyla" if len(c) > 6 else "")
            + f" -> {len(e)} amostradas")
    if len(levels) < 2:
        sys.exit("ERROR: fewer than 2 levels of relatives; cannot polarise.")

    ac = {k: R[k][0] for l in group.values() for k in l}
    print(f"[2/4] {len(ac)} genomes: download and proteins", flush=True)

    def pronto(x):
        c = os.path.join(d_faa, x + ".faa")
        return os.path.exists(c) and os.path.getsize(c) > 1000
    missing = [x for x in ac.values() if not pronto(x)]
    print(f"  {len(ac) - len(missing)} ja prontos, {len(missing)} a baixar",
          flush=True)
    fna = {}
    with ThreadPoolExecutor(3) as ex:
        for i, (x, c) in enumerate(ex.map(lambda x: download(x, d_fna), missing), 1):
            fna[x] = c
            if i % 10 == 0:
                print(f"  baixados {i}/{len(missing)}", flush=True)
    with ThreadPoolExecutor(a.cpus) as ex:
        list(ex.map(lambda x: fna[x] and predict_genes(
            prod, fna[x], os.path.join(d_faa, x + ".faa")), missing))
    faas = {k: os.path.join(d_faa, x + ".faa") for k, x in ac.items()
            if pronto(x)}
    if len(faas) < len(ac):
        print(f"  WARNING: {len(ac) - len(faas)} genomes with no proteins")
    if len(faas) < 0.8 * len(ac):
        sys.exit("ERROR: fewer than 80% of the genomes are ready; run it again.")
    group = {n: [k for k in l if k in faas] for n, l in group.items()}

    print("[3/4] hmmsearch", flush=True)
    est, folg, heme, missing = search_profiles(faas, kofam, out_dir, hs, a.cpus)

    print("[4/4] Estado do ancestral", flush=True)
    names = [t[0] for t in TRAITS] + [MULTIHAEM, FERMENTERS]
    outside = {n for n, _, r in TRAITS if any(set(g) <= missing for g in r)}

    def profile(g, ks):
        d = {n: int(all(any(k in ks[g] for k in x) for x in r))
             for n, _, r in TRAITS}
        d[MULTIHAEM] = int(heme[g] >= 10)
        d[FERMENTERS] = int(not any(d[x] for x in RESPIRATION) and not d[MULTIHAEM])
        return d
    P = {g: profile(g, est) for g in faas}
    for g in P:
        P[g][FERMENTERS] = min(P[g][FERMENTERS], profile(g, folg)[FERMENTERS])
    sub, target, fracos = prune(root, set(faas), no)

    dec = {}
    for n in names:
        if n in outside:
            continue
        e = {g: P[g][n] for g in faas}
        dif = []
        for w in (1.0, 2.0):
            c0, c1 = (custo(sub, e, target, s, w) for s in (0, 1))
            dif.append(c1 - c0)          # > 0: the absence is cheap
        r = ("ABSENT" if min(dif) > 0 else "PRESENT" if max(dif) < 0
             else "AMBIGUOUS")
        fa, fb = (sum(e[g] for g in group[p]) / len(group[p]) for p in PAIR)
        ev = ""
        if abs(fa - fb) >= 0.4:
            alto, baixo = (PAIR if fa > fb else PAIR[::-1])
            ev = {"ABSENT": f"GAIN em {alto}", "PRESENT": f"LOSS em {baixo}",
                  "AMBIGUOUS": "indefinido"}[r]
        dec[n] = (r, dif, ev)

    order = list(group)
    with open(os.path.join(out_dir, "ancestral_states.tsv"), "w") as f:
        f.write("trait\tancestor\tcost_difference_equal\t"
                "cost_difference_gain2\t" + "\t".join(order) + "\n")
        for n, (r, d, ev) in dec.items():
            f.write(f"{n}\t{r}\t{d[0]:g}\t{d[1]:g}\t" + "\t".join(
                f"{sum(P[g][n] for g in group[q])}/{len(group[q])}"
                for q in order) + "\n")
    with open(os.path.join(out_dir, "traits_by_genome.tsv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["group", "accession", "phylum", "order", "species",
                    "genome_size", "rpoB", "max_hemes"] + names)
        for q in order:
            for g in group[q]:
                t = R[g][1]
                w.writerow([q.replace("nivel", "level"), R[g][0], rank(t, "p"),
                            rank(t, "o"), rank(t, "s"), int(R[g][3]),
                            int(CONTROL in est[g]), heme[g]]
                           + [P[g][n] for n in names])

    print("\n=== SUMMARY ===")
    print(f"Suporte do par: {suporte(no)} | nos fracos colapsados: {fracos}")
    for name, s, c in levels:
        print(f"  {name} [suporte {s}]: " + ", ".join(
            f"{x} {y}" for x, y in c.most_common(6))
            + (f" and {len(c) - 6} phyla" if len(c) > 6 else ""))
    print("\nPercentage of species carrying each trait\n")
    print(f"{'':<37}" + "".join(f"{q[:9]:>10}" for q in order)
          + "   ancestral   leitura")
    print(f"{'species':<37}" + "".join(f"{len(group[q]):>10}" for q in order))
    med = lambda l: sorted(l)[len(l) // 2] if l else 0
    print(f"{'genome, Mb (median)':<37}" + "".join(
        f"{med([R[g][3] for g in group[q]]) / 1e6:>10.1f}" for q in order))
    print(f"{'controle rpoB':<37}" + "".join(
        f"{100 * sum(CONTROL in est[g] for g in group[q]) / max(1, len(group[q])):>10.0f}"
        for q in order))
    trad = {"ABSENT": "absent", "PRESENT": "present", "AMBIGUOUS": "?"}
    for n, (r, d, ev) in dec.items():
        print(f"{'* ' if n in KEY else '  '}{n:<35}" + "".join(
            f"{100 * sum(P[g][n] for g in group[q]) / max(1, len(group[q])):>10.0f}"
            for q in order) + f"   {trad[r]:<10}  {ev}")
    ks = [n for n in KEY if n in dec]
    G = [n for n in ks if dec[n][2].startswith("GAIN")]
    L = [n for n in ks if dec[n][2].startswith("LOSS")]
    v = ("GAIN: respiration was assembled in CAIWAD01"
         if len(G) >= MIN_TO_DECIDE and not L else
         "LOSS: UBA4055 lost respiration"
         if len(L) >= MIN_TO_DECIDE and not G else
         "MIXED: partly gained, partly lost" if G and L else "UNDECIDED")
    print(f"\n* = counts for the verdict. Cutoffs: {MIN_TO_DECIDE} or more of the "
          f"{len(ks)} in the same direction and none against.")
    print(f"Ganhos: {len(G)} | perdas: {len(L)} | indefinidas: "
          f"{len(ks) - len(G) - len(L)}")
    print(f"VERDICT: {v}")
    print(f"\nSaida: {out_dir}")
    print("=== TERMINADO: direcao_respiracao.py ===")


if __name__ == "__main__":
    main()
