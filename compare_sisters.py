#!/usr/bin/env python3
"""Is what stands out in the unnamed phyla also present in their sister phyla?

1. Finds each phylum's sister group in the GTDB reference tree.
2. Picks up to 15 high-quality species from the sister group, spread across
   phyla and orders.
3. Applies to them exactly the same rules as fetch_and_annotate.py.
4. Calls a trait novel below 40% in the sister and inherited at or above 70%
   (cutoffs fixed before the data were seen).

It reuses the proteins already predicted. Safe to interrupt and restart.

Output
  05_sister_comparison/sister_traits.tsv, read by annotate_phylum.py,
  heme_pathways.py and respiration_evolution.py

Usage
  python3 scripts/compare_sisters.py --data-dir DIR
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

MIN_FREQUENCY = 0.70   # a notable trait in the target phylum
# cutoffs fixed before seeing the data: frequency in the sister group
NOVO, HERDADO = 0.40, 0.70
MIN_IRMAOS, MAX_IRMAOS = 5, 15
FOCO = ["CAIWAD01", "CAYTYR01"]      # these decide the verdict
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
                           hq)
    return R


def suporte(n):
    m = re.match(r"^(\d+(?:\.\d+)?)", n.name)
    return m.group(1) if m else "?"


def leaves(n):
    return [key(x.name) for x in ordem_pos(n) if not x.f]


def choose(ks, R):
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
    while len(out) < MAX_IRMAOS and any(giros.values()):
        for p in ps:
            if giros[p] and len(out) < MAX_IRMAOS:
                out.append(giros[p].pop(0))
    return out


def sisters(root, R, phyla):
    parent, n_f = {}, {}
    pos = ordem_pos(root)
    for n in pos:
        for x in n.f:
            parent[id(x)] = n
    res = {}
    for p in phyla:
        target = {k for k, v in R.items() if rank(v[1], "p") == p}
        cont, no = {}, None
        for n in pos:
            cont[id(n)] = (sum(cont[id(x)] for x in n.f) if n.f
                           else int(key(n.name) in target))
        tot = cont[id(root)]
        if not tot:
            print(f"  WARNING: {p} is not in the tree")
            continue
        for n in pos:                 # post-order: the first complete one is the MRCA
            if cont[id(n)] == tot:
                no = n
                break
        intrusos = len(leaves(no)) - tot
        found, levels, atual = [], [], no
        while id(atual) in parent:
            q = parent[id(atual)]
            ks = [k for x in q.f if x is not atual for k in leaves(x)
                  if k in R]
            hq = [k for k in ks if R[k][2]]
            levels.append((suporte(q), Counter(rank(R[k][1], "p") for k in ks)))
            found += hq
            atual = q
            if len(found) >= MIN_IRMAOS:
                break
        res[p] = dict(ks=found, levels=levels, intrusos=intrusos)
    return res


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
    prod, hs = find("prodigal"), find("hmmsearch")
    if not prod or not hs:
        sys.exit(f"ERROR: preciso de prodigal ({prod}) e hmmsearch ({hs}).")
    kofam = find_kofam(a.kofam)
    meta = a.meta or achar_no_hd("bac120_metadata.tsv.gz", [
        "filos_candidatos_genomica_comparativa/00_gtdb_metadata"])
    if not meta:
        sys.exit("ERROR: metadata do GTDB not found.")
    out_dir = os.path.join(a.base, "05_sister_comparison")
    d_fna, d_faa = (os.path.join(a.base, x) for x in ("02_genomes",
                                                      "03_proteins"))
    for d in (out_dir, d_fna, d_faa):
        os.makedirs(d, exist_ok=True)
    arv = a.tree or achar_no_hd("bac120.tree", [
        "filos_candidatos_genomica_comparativa/04_diagnostico/Zixibacteria"])
    if not arv:
        arv = os.path.join(out_dir, "bac120.tree")
        with urllib.request.urlopen(urllib.request.Request(
                TREE_URL, headers={"User-Agent": "Mozilla/5.0"}),
                timeout=180) as r, open(arv + ".part", "wb") as f:
            shutil.copyfileobj(r, f)
        os.replace(arv + ".part", arv)

    print("[1/4] Sister groups in the GTDB tree", flush=True)
    R = ler_reps(meta)
    with open(arv) as f:
        root = read_newick(f.read())
    phyla = MAIN + RESERVES
    I = sisters(root, R, phyla)
    esc = {}
    with open(tab, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["phylum"] in I:
                esc.setdefault((r["phylum"], r["species"]), r["accession"])
    target = {p: [x for (q, _), x in esc.items() if q == p] for p in I}
    irm = {p: [R[k][0] for k in choose(I[p]["ks"], R)] for p in I}
    tax = {v[0]: v[1] for v in R.values()}
    for p in I:
        n = I[p]["niveis"]
        print(f"  {p}: " + " | then ".join(
            f"[suporte {s}] " + ", ".join(f"{x} {q}" for x, q in
                                          c.most_common(5))
            + (f" and {len(c) - 5} phyla" if len(c) > 5 else "")
            for s, c in n))
        if I[p]["intrusos"]:
            print(f"    WARNING: {I[p]['intrusos']} species of other phyla "
                  "inside the group; not monophyletic in this tree")

    all_items = list(dict.fromkeys([x for l in target.values() for x in l]
                               + [x for l in irm.values() for x in l]))
    print(f"[2/4] {len(all_items)} genomes: download and proteins", flush=True)

    def pronto(x):
        c = os.path.join(d_faa, x + ".faa")
        return os.path.exists(c) and os.path.getsize(c) > 1000
    missing = [x for x in all_items if not pronto(x)]
    print(f"  {len(all_items) - len(missing)} ja prontos, {len(missing)} a baixar",
          flush=True)
    with ThreadPoolExecutor(3) as ex:
        fna = {}
        for i, (x, c) in enumerate(ex.map(lambda x: download(x, d_fna), missing), 1):
            fna[x] = c
            if i % 10 == 0:
                print(f"  baixados {i}/{len(missing)}", flush=True)
    with ThreadPoolExecutor(a.cpus) as ex:
        list(ex.map(lambda x: fna[x] and predict_genes(
            prod, fna[x], os.path.join(d_faa, x + ".faa")), missing))
    faas = {x: os.path.join(d_faa, x + ".faa") for x in all_items if pronto(x)}
    without = [x for x in all_items if x not in faas]
    if without:
        print(f"  WARNING: {len(without)} genomes with no proteins: {without[:10]}")
    if len(faas) < 0.8 * len(all_items):
        sys.exit("ERROR: fewer than 80% of the genomes are ready; run it again.")

    print("[3/4] hmmsearch", flush=True)
    est, folg, heme, missing = search_profiles(faas, kofam, out_dir, hs, a.cpus)

    print("[4/4] Comparacao", flush=True)
    names = [t[0] for t in TRAITS] + [MULTIHAEM, FERMENTERS]
    marc = {t[0] for t in TRAITS if t[1]} | {MULTIHAEM, FERMENTERS}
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
    target = {p: [x for x in l if x in faas] for p, l in target.items()}
    irm = {p: [x for x in l if x in faas] for p, l in irm.items()}

    with open(os.path.join(out_dir, "sister_traits.tsv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["compared_with", "role", "accession", "phylum", "order",
                    "species", "rpoB", "max_hemes"] + names)
        for p in I:
            for papel, l in (("target", target[p]), ("sister", irm[p])):
                for g in l:
                    t = tax.get(g, "")
                    w.writerow([p, papel, g, rank(t, "p") or p, rank(t, "o"),
                                rank(t, "s"), int(CONTROL in est[g]), heme[g]]
                               + [P[g][n] for n in names])

    fr = lambda l, n: sum(P[g][n] for g in l) / len(l) if l else 0.0
    print("\n=== SUMMARY ===")
    print("Percentage of species carrying each trait: phylum / sister\n")
    print(f"{'':<37}" + "".join(f"{p:>12}" for p in I))
    print(f"{'species (phylum/sister)':<37}" + "".join(
        f"{f'{len(target[p])}/{len(irm[p])}':>12}" for p in I))
    ctrl = {p: tuple(sum(CONTROL in est[g] for g in l) / max(1, len(l))
                     for l in (target[p], irm[p])) for p in I}
    print(f"{'controle rpoB':<37}" + "".join(
        f"{f'{100 * ctrl[p][0]:.0f}/{100 * ctrl[p][1]:.0f}':>12}" for p in I))
    for n in names:
        if n in outside:
            continue
        print(f"{'* ' if n in marc else '  '}{n:<35}" + "".join(
            f"{f'{100 * fr(target[p], n):.0f}/{100 * fr(irm[p], n):.0f}':>12}"
            for p in I))
    print("\nPhyla used as sisters:")
    for p in I:
        print(f"  {p}: " + ", ".join(f"{x} {q}" for x, q in Counter(
            rank(tax[g], "p") for g in irm[p]).most_common()))
    print(f"\nCaracteristicas marcantes (>= {MIN_FREQUENCY:.0%} of the phylum):")
    new = []
    for p in I:
        ms = [n for n in names if n in marc and n not in outside
              and fr(target[p], n) >= MIN_FREQUENCY]
        if len(irm[p]) < MIN_IRMAOS:
            print(f"  {p}: too few sisters ({len(irm[p])})")
            continue
        for n in ms:
            y = fr(irm[p], n)
            s = ("NEW" if y < NOVO else "HERDADO" if y >= HERDADO
                 else "UNDECIDED")
            print(f"  {p}: {n}: {fr(target[p], n):.0%} against {y:.0%} -> {s}")
            if s == "NEW":
                new.append(p)
        if not ms:
            print(f"  {p}: none")
    k = [p for p in FOCO if p in new]
    v = ("STRONGLY NOVEL" if len(k) == 2 else
         f"NOVIDADE PARTIAL (so {k[0]})" if k else "NOTHING NOVEL IN THE FOCUS PHYLA")
    print(f"\nCutoffs: novel < {NOVO:.0%} in the sister; inherited >= {HERDADO:.0%}. "
          f"Focus phyla: {', '.join(FOCO)}")
    print(f"VERDICT: {v}")
    print(f"\nSaida: {out_dir}")
    print("=== TERMINADO: compara_irmaos.py ===")


if __name__ == "__main__":
    main()
