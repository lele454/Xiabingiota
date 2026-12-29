#!/usr/bin/env python3
"""Metabolism of the unnamed phyla: is there a story here, or only taxonomy?

1. Reads type_candidates.tsv (from check_type_genomes.py) and takes the best
   genome of each species.
2. Downloads those genomes alone from NCBI and predicts their proteins
   (prodigal).
3. Runs hmmsearch against KOfam profiles for respiration, carbon, nitrogen,
   sulfur, hydrogen and fermentation; counts multi-haem cytochromes by the
   CXXCH motif.
4. Applies the cutoffs, which were fixed before the data were seen.

Safe to interrupt and restart.

Outputs
  02_genomes/*.fna and 03_proteins/*.faa, which nearly every later script reads

Usage
  python3 scripts/fetch_and_annotate.py --data-dir DIR
"""
import argparse
import csv
import glob
import io
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import zipfile
from collections import defaultdict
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

# cutoffs fixed before seeing the data
MIN_FREQUENCY = 0.70
MIN_PHYLA = 2
MIN_RPOB = 0.85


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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DATA_DIR)
    ap.add_argument("--kofam")
    ap.add_argument("--cpus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    a = ap.parse_args()
    tab = os.path.join(a.base, "01_type_check", "type_candidates.tsv")
    if not os.path.exists(tab):
        sys.exit(f"ERROR: could not find {tab} (HD montado? checa_tipos rodou?)")
    prod, hs = find("prodigal"), find("hmmsearch")
    if not prod or not hs:
        sys.exit(f"ERROR: preciso de prodigal ({prod}) e hmmsearch ({hs}) "
                 "funcionando.")
    kofam = find_kofam(a.kofam)
    d_fna, d_faa, out_dir = (os.path.join(a.base, x) for x in
                           ("02_genomes", "03_proteins", "04_metabolism"))
    for d in (d_fna, d_faa, out_dir):
        os.makedirs(d, exist_ok=True)

    esc = {}
    with open(tab, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["phylum"] in MAIN + RESERVES:
                esc.setdefault((r["phylum"], r["species"]), r)
    gs = {r["accession"]: r for r in esc.values()}
    print(f"[1/3] {len(gs)} genomes, one per species: download and proteins",
          flush=True)
    with ThreadPoolExecutor(3) as ex:
        fna = dict(ex.map(lambda x: download(x, d_fna), gs))
    faas = {}
    with ThreadPoolExecutor(a.cpus) as ex:
        def one_profile(x):
            faa = os.path.join(d_faa, x + ".faa")
            return x, faa if fna[x] and predict_genes(prod, fna[x], faa) else None
        for i, (x, c) in enumerate(ex.map(one_profile, gs), 1):
            if c:
                faas[x] = c
            if i % 10 == 0:
                print(f"  {i}/{len(gs)}", flush=True)
    without = [x for x in gs if x not in faas]
    if without:
        print(f"  WARNING: {len(without)} genomes with no proteins: {without}")
    if len(faas) < 0.8 * len(gs):
        sys.exit("ERROR: fewer than 80% of the genomes are ready; run it again.")

    print("[2/3] hmmsearch", flush=True)
    est, folg, heme, missing = search_profiles(faas, kofam, out_dir, hs, a.cpus)

    print("[3/3] Tables", flush=True)
    names = [t[0] for t in TRAITS] + [MULTIHAEM, FERMENTERS]
    marc = {t[0] for t in TRAITS if t[1]} | {MULTIHAEM, FERMENTERS}
    impossivel = {n for n, _, r in TRAITS if any(set(g) <= missing for g in r)}

    def profile(g, ks):
        d = {n: int(all(any(k in ks[g] for k in x) for x in r))
             for n, _, r in TRAITS}
        d[MULTIHAEM] = int(heme[g] >= 10)
        d[FERMENTERS] = int(not any(d[x] for x in RESPIRATION) and not d[MULTIHAEM])
        return d

    P = {g: profile(g, est) for g in faas}
    # an absence counts only if it is missing at the loose cutoff too
    F = {g: profile(g, folg) for g in faas}
    for g in P:
        P[g][FERMENTERS] = min(P[g][FERMENTERS], F[g][FERMENTERS])
    with open(os.path.join(out_dir, "traits_by_genome.tsv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["phylum", "accession", "species", "order", "family",
                    "environment", "rpoB", "max_hemes"] + names)
        for g in sorted(faas, key=lambda g: (gs[g]["phylum"], gs[g]["order"])):
            r = gs[g]
            w.writerow([r["phylum"], g, r["species"], r["order"], r["family"],
                        r["environment"], int(CONTROL in est[g]), heme[g]]
                       + [P[g][n] for n in names])

    by = {p: [g for g in faas if gs[g]["phylum"] == p]
           for p in MAIN + RESERVES}
    by = {p: v for p, v in by.items() if v}
    print("\n=== SUMMARY ===")
    print("Species carrying each trait (in brackets, at the cutoff "
          "folgado, se diferente)\n")
    print(f"{'':<37}" + "".join(f"{p:>12}" for p in by))
    print(f"{'species':<37}" + "".join(f"{len(v):>12}" for v in by.values()))
    print(f"{'controle rpoB':<37}" + "".join(
        f"{sum(CONTROL in est[g] for g in v):>12}" for v in by.values()))
    for n in names:
        cel = []
        for v in by.values():
            x, y = sum(P[g][n] for g in v), sum(F[g][n] for g in v)
            cel.append("n/d" if n in impossivel else
                       f"{x} ({y})" if y != x and n != FERMENTERS else str(x))
        print(f"{'* ' if n in marc else '  '}{n:<35}"
              + "".join(f"{c:>12}" for c in cel))
    print("\n* = notable, counts towards the verdict. Reserves: "
          + ", ".join(x for x in RESERVES if x in by))
    print(f"\nMarcantes em {MIN_FREQUENCY:.0%} or more of the species:")
    good, bad = [], []
    for p, v in by.items():
        rp = sum(CONTROL in est[g] for g in v) / len(v)
        ok = [f"{n} {sum(P[g][n] for g in v)}/{len(v)}" for n in names
              if n in marc and n not in impossivel
              and sum(P[g][n] for g in v) >= MIN_FREQUENCY * len(v)]
        if rp < MIN_RPOB:
            bad.append(p)
        elif ok and p in MAIN:
            good.append(p)
        print(f"  {p}{' (reserva)' if p in RESERVES else ''}: "
              + ("; ".join(ok) or "none")
              + (" [controle rpoB baixo]" if rp < MIN_RPOB else ""))
    v = ("DOES NOT STAND: the control is low in the main phyla"
         if len([p for p in bad if p in MAIN]) > 1 else
         "PROCEED: there are notable traits" if len(good) >= MIN_PHYLA
         else "SO TAXONOMIA")
    print(f"\nCortes: {MIN_PHYLA} or more of the {len(MAIN)} phyla "
          f"main ones with a notable one in {MIN_FREQUENCY:.0%} of the species.")
    print(f"VERDICT: {v} ({len(good)} de {len(MAIN)})")
    print(f"\nSaida: {out_dir}")
    print("=== TERMINADO: metabolismo_filos.py ===")


if __name__ == "__main__":
    main()
