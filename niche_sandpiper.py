#!/usr/bin/env python3
"""Niche: do CAIWAD01 and Delongbacteria (UBA4055), sister phyla of opposite
metabolisms, occupy different environments?

1. Downloads from Sandpiper the list of public metagenomes holding each phylum.
2. Downloads from Zenodo the summary of every metagenome (the denominator).
3. Classifies the environment and collapses by study: each study counts once
   per environment, whether it holds 1 run or 200.
4. Measures how far apart the two phyla sit and tests it by permutation.

Usage
  python3 scripts/niche_sandpiper.py --data-dir DIR

If the automatic download fails, take the two "Download CSV (with extras)"
files from the site and run:
  python3 scripts/niche_sandpiper.py --data-dir DIR --csv CAIWAD01.csv UBA4055.csv
"""
import argparse
import csv
import gzip
import io
import json
import os
import random
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR = str(_DATA) if _DATA else ""
API = "https://sandpiper.qut.edu.au/api/taxonomy_search_csv/{}?taxonomy_type=gtdb"
ZENODO = ["https://zenodo.org/api/records/10547493",      # always the newest
          "https://zenodo.org/api/records/18752274"]
A, B = "CAIWAD01", "Delongbacteria"
NAMES = {A: ["p__CAIWAD01"], B: ["p__UBA4055", "p__Delongbacteria"]}

MIN_BASES = 1e9
N_PERMUTATIONS = 5000
# cutoffs fixed before seeing the data (dist = the fraction of studies that would have to
# changing environment so that the two phyla come out equal)
SEPARA, PARCIAL, ALFA = 0.30, 0.15, 0.01

ENVIRONMENT = [
    ("host-associated", r"\bgut\b|\bhuman\b|\bfeces\b|\bfaec\w*|\bfecal\b|"
                        r"\brumen\b|\bsponges?\b|\bcorals?\b|\binsects?\b|"
                        r"\boral\b|\bskin\b|\bhost\b|\bmouse\b|\bbovine\b|"
                        r"\bpigs?\b|\bchicken\b|\bfish\b|\bphyllosphere\b|"
                        r"(?<!treatment )(?<!power )\bplants?\b"),
    ("anaerobic digester", r"anaerobic digest|\bbiogas\b|methanogenic"),
    ("wastewater/sludge", r"waste\s?water|\bsludge\b|\bsewage\b"),
    ("bioreactor", r"bio\s?reactor|fermentation|\benrichment\b|biofilter"),
    ("hydrothermal/hot spring", r"hydrothermal|hot springs?|geothermal"),
    ("cold seep", r"cold seep|mud volcano|hydrocarbon seep"),
    ("hypersaline/soda", r"hypersaline|salt lake|saline lake|soda lake|"
                         r"\bbrine\b|saltern"),
    ("marine sediment", r"\b(?:marine|sea|ocean|coastal|bay|estuar\w*|gulf)\b"
                        r"[^.]{0,25}\bsediments?\b"),
    ("freshwater sediment", r"\b(?:fresh\s?water|lakes?|rivers?|riverine|"
                            r"streams?|creek|reservoir|ponds?)\b"
                            r"[^.]{0,25}\bsediments?\b"),
    ("groundwater/subsurface", r"ground\s?water|\baquifers?\b|\bsubsurface\b|"
                               r"\bboreholes?\b|\bcaves?\b|\bmines?\b"),
    ("mangrove/estuary/marsh", r"\bmangroves?\b|\bestuar\w*|salt\s?marsh|"
                               r"\b(?:inter)?tidal\b"),
    ("wetland/peat", r"\bwetlands?\b|\bpeat\w*|\bbogs?\b|\bfens?\b|\bmarsh\b"),
    ("sediment, unspecified", r"\bsediments?\b"),
    ("microbial mat/biofilm", r"microbial mats?|\bbiofilms?\b|stromatolite"),
    ("marine water", r"\bmarine\b|\bsea\s?water\b|\bocean\w*|\bsea\b|\bgulf\b"),
    ("freshwater", r"fresh\s?water|\blakes?\b|\brivers?\b|\briverine\b|"
                   r"\bstreams?\b|\bponds?\b|\breservoir\b|\bglaci\w*"),
    ("soil/rhizosphere", r"\bsoils?\b|\brhizosphere\b|\bpermafrost\b|"
                         r"\broots?\b|\bcompost\b"),
]


def environment(org, title=""):
    """The declared organism wins; the title only enters when it is vague, or to
    say which water the sediment came from."""
    o = (org or "").lower().replace(" metagenome", "").strip()
    t = (title or "").lower()

    def match_label(s):
        return next((n for n, p in ENVIRONMENT if re.search(p, s)), None)
    r = match_label(o)
    if r is None or r == "sediment, unspecified":
        x = match_label(t)
        if r is None:
            return x or "other/unspecified"
        if x in ("marine sediment", "freshwater sediment", "cold seep",
                 "hydrothermal/hot spring", "mangrove/estuary/marsh",
                 "hypersaline/soda", "wetland/peat", "groundwater/subsurface"):
            return x
        if x in ("marine water",):
            return "marine sediment"
        if x in ("freshwater",):
            return "freshwater sediment"
    return r


def open_maybe_gzip(url, timeout=900):
    return urllib.request.urlopen(urllib.request.Request(
        url, headers={"User-Agent": "nicho_sandpiper (pesquisa academica)"}),
        timeout=timeout)


def baixar_filo(names, destino):
    if os.path.exists(destino) and os.path.getsize(destino) > 500:
        return destino
    err = ""
    for n in names:
        for i in range(3):
            try:
                with open_maybe_gzip(API.format(urllib.parse.quote(n))) as r:
                    d = r.read()
                if d.lstrip()[:1] in (b"{", b"<") or b"relative_abundance" \
                        not in d[:500]:
                    err = d[:200].decode("utf-8", "replace")
                    break
                with open(destino + ".part", "wb") as f:
                    f.write(d)
                os.replace(destino + ".part", destino)
                print(f"  {n}: {d.count(chr(10).encode()) - 1} rows")
                return destino
            except (OSError, urllib.error.URLError) as e:
                err = str(e)
                time.sleep(10 * (i + 1))
    print(f"  WARNING: could not download {names[0]} ({err})")
    return None


def baixar_resumo(folder):
    pronto = os.path.join(folder, "per_acc_summary.csv.gz")
    if os.path.exists(pronto) and os.path.getsize(pronto) > 1e5:
        return pronto
    for z in ZENODO:
        try:
            with open_maybe_gzip(z, 120) as r:
                j = json.load(r)
            fs = [f for f in j.get("files", [])
                  if "per_acc_summary" in f.get("key", "")]
            if not fs:
                continue
            with open_maybe_gzip(fs[0]["links"]["self"]) as r, \
                    open(pronto + ".part", "wb") as o:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    o.write(b)
            os.replace(pronto + ".part", pronto)
            print(f"  overall summary: {fs[0]['key']}")
            return pronto
        except (OSError, ValueError, KeyError) as e:
            print(f"  WARNING: {z}: {e}")
    return None


def as_float(x, p=None):
    try:
        return float(str(x).rstrip("%"))
    except ValueError:
        return p


def ler_filo(c):
    ab = gzip.open if c.endswith(".gz") else open
    out, tot, download, pouca = {}, 0, 0, 0
    with ab(c, "rt", encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            tot += 1
            if str(r.get("low_complexity", "")).lower() in ("true", "1"):
                download += 1
                continue
            if (as_float(r.get("metagenome_base_pairs"), 0) or 0) < MIN_BASES:
                pouca += 1
                continue
            t = (r.get("study_title") or "").strip()
            out[r["sample"]] = dict(
                amb=environment(r.get("taxon_name"), t),
                est=t or "run " + r["sample"], ab=as_float(r["relative_abundance"], 0),
                org=(r.get("taxon_name") or "").replace(" metagenome", ""),
                lat=as_float(r.get("latitude")), lon=as_float(r.get("longitude")),
                bases=as_float(r["metagenome_base_pairs"]))
    if not out:
        sys.exit(f"ERROR: none corrida util em {c}")
    return out, (tot, download, pouca)


def ler_resumo(c):
    """Denominator: runs per environment, by the declared organism alone."""
    n = Counter()
    with gzip.open(c, "rt", encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            if (as_float(r.get("metagenome_size"), 0) or 0) >= MIN_BASES:
                n[environment(r.get("organism"))] += 1
    return n


def distancia(xa, xb):
    ca, cb = Counter(xa), Counter(xb)
    na, nb = sum(ca.values()), sum(cb.values())
    return 0.5 * sum(abs(ca[k] / na - cb[k] / nb) for k in set(ca) | set(cb))


def median(l):
    l = sorted(l)
    return (l[len(l) // 2] + l[(len(l) - 1) // 2]) / 2 if l else 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DATA_DIR)
    ap.add_argument("--csv", nargs=2, metavar=("CAIWAD01", "UBA4055"))
    a = ap.parse_args()
    if a.base == DATA_DIR and not os.path.isdir(os.path.dirname(DATA_DIR)):
        sys.exit("ERROR: the data directory is not set.")
    out_dir = os.path.join(a.base, "07_niche")
    os.makedirs(out_dir, exist_ok=True)

    print("[1/3] Dados do Sandpiper", flush=True)
    arqs = a.csv or [baixar_filo(NAMES[p], os.path.join(
        out_dir, f"sandpiper_{p}.csv")) for p in (A, B)]
    if not all(arqs):
        sys.exit("ERROR: baixe no site os 'Download CSV (with extras)' e use "
                 "--csv ARQUIVO1 ARQUIVO2")
    D, info = {}, {}
    for p, c in zip((A, B), arqs):
        D[p], info[p] = ler_filo(c)
    res = baixar_resumo(out_dir)
    deep = ler_resumo(res) if res else Counter()

    print("[2/3] Separation by environment", flush=True)
    # unit = study x environment
    U = {p: defaultdict(list) for p in D}
    for p in D:
        for r in D[p].values():
            U[p][r["est"], r["amb"]].append(r["ab"])
    ua, ub = set(U[A]), set(U[B])
    ambos, soA, soB = ua & ub, sorted(ua - ub), sorted(ub - ua)
    e = lambda s: [x[1] for x in s]
    obs = distancia(e(ua), e(ub))
    rng = random.Random(1)
    solo, fixo = soA + soB, e(ambos)
    worst, null_model = 0, []
    for _ in range(N_PERMUTATIONS):
        rng.shuffle(solo)
        d = distancia(fixo + e(solo[:len(soA)]), fixo + e(solo[len(soA):]))
        null_model.append(d)
        worst += d >= obs
    p_val = (worst + 1) / (N_PERMUTATIONS + 1)
    # without the vague environments, to see whether the conclusion depends on them
    vag = "other/unspecified"
    obs2 = distancia([x for x in e(ua) if x != vag],
                     [x for x in e(ub) if x != vag])

    print("[3/3] Tables", flush=True)
    ambs = sorted({x[1] for x in ua | ub},
                  key=lambda k: -(sum(x[1] == k for x in ua)
                                  + sum(x[1] == k for x in ub)))
    ca, cb = Counter(e(ua)), Counter(e(ub))
    ra = Counter(r["amb"] for r in D[A].values())
    rb = Counter(r["amb"] for r in D[B].values())
    juntas = set(D[A]) & set(D[B])
    rj = Counter(D[A][x]["amb"] for x in juntas)
    with open(os.path.join(out_dir, "environment_comparison.tsv"), "w") as f:
        f.write("environment\tstudies_CAIWAD01\tstudies_Delongbacteria\t"
                "studies_both\truns_CAIWAD01\truns_Delongbacteria\truns_both\t"
                "all_public_runs\tmedian_abundance_CAIWAD01\t"
                "median_abundance_Delongbacteria\n")
        for k in ambs:
            f.write("\t".join(map(str, [
                k, ca[k], cb[k], sum(x[1] == k for x in ambos), ra[k], rb[k],
                rj[k], deep[k] or "",
                f"{median([r['ab'] for r in D[A].values() if r['amb'] == k]):.3f}",
                f"{median([r['ab'] for r in D[B].values() if r['amb'] == k]):.3f}"
            ])) + "\n")
    with open(os.path.join(out_dir, "runs.tsv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["run", "environment", "organism", "study", "latitude",
                    "longitude", "gbp", "abundance_CAIWAD01",
                    "abundance_Delongbacteria"])
        for x in sorted(set(D[A]) | set(D[B])):
            r = D[A].get(x) or D[B][x]
            w.writerow([x, r["amb"], r["org"], r["est"], r["lat"], r["lon"],
                        f"{r['bases'] / 1e9:.1f}",
                        D[A][x]["ab"] if x in D[A] else 0,
                        D[B][x]["ab"] if x in D[B] else 0])

    print("\n=== SUMMARY ===")
    for p in (A, B):
        t, bx, po = info[p]
        print(f"{p}: {t} runs; outside {bx} de baixa complexidade e {po} with "
              f"less than 1 Gb; using {len(D[p])}, de "
              f"{len({r['est'] for r in D[p].values()})} estudos; abundancia "
              f"mediana {median([r['ab'] for r in D[p].values()]):.2f}%, "
              f"maxima {max(r['ab'] for r in D[p].values()):.1f}%")
    print(f"\n{'environment':<26}{'estudos A':>11}{'%':>5}{'estudos B':>11}{'%':>5}"
          f"{'os dois':>9}{'ocup. A':>9}{'ocup. B':>9}")
    for k in ambs:
        oc = lambda r: f"{100 * r[k] / deep[k]:.1f}%" if deep[k] else "-"
        print(f"{k:<26}{ca[k]:>11}{100 * ca[k] / len(ua):>5.0f}{cb[k]:>11}"
              f"{100 * cb[k] / len(ub):>5.0f}"
              f"{sum(x[1] == k for x in ambos):>9}{oc(ra):>9}{oc(rb):>9}")
    print(f"A = {A} | B = {B} | occ. = % of the public runs of that "
          "environment where the phylum occurs (approximate)")
    print("\nLargest differences (percentage points of the studies):")
    dif = sorted(((100 * ca[k] / len(ua) - 100 * cb[k] / len(ub), k)
                  for k in ambs), key=lambda z: -abs(z[0]))
    for d, k in dif[:6]:
        print(f"  {k}: {abs(d):.0f} more in {A if d > 0 else B}")
    print(f"\nRuns holding both phyla: {len(juntas)} "
          f"({100 * len(juntas) / len(D[A]):.0f}% of those of {A}, "
          f"{100 * len(juntas) / len(D[B]):.0f}% of those of {B})")
    if juntas:
        m = sum(D[A][x]["ab"] > D[B][x]["ab"] for x in juntas)
        print(f"  nelas, {A} and abundante em {m}, {B} em "
              f"{sum(D[A][x]['ab'] < D[B][x]['ab'] for x in juntas)}")
    for p in (A, B):
        n = sum(r["lat"] is not None and r["lon"] is not None
                and -34 <= r["lat"] <= 5.5 and -74 <= r["lon"] <= -34
                for r in D[p].values())
        print(f"Corridas na regiao do Brasil (retangulo aproximado), {p}: {n}")
    null_model.sort()
    v = ("SEPARAM: nichos diferentes" if obs >= SEPARA and p_val < ALFA else
         "PARTIAL: diferem, mas se sobrepoem" if obs >= PARCIAL
         and p_val < ALFA else "DO NOT SEPARATE: same environment")
    print(f"\nDistance between the two: {obs:.2f} (0 = iguais, 1 = nada em comum)"
          f" | acaso: {median(null_model):.2f}, 95% ate {null_model[int(.95 * N_PERMUTATIONS)]:.2f}"
          f" | p = {p_val:.4f}")
    print(f"Without the vague environments: {obs2:.2f}")
    print(f"Cutoffs: separate >= {SEPARA:.2f} e p < {ALFA}; parcial >= "
          f"{PARCIAL:.2f} e p < {ALFA}.")
    print(f"VERDICT: {v}")
    print(f"\nSaida: {out_dir}")
    print("=== TERMINADO: nicho_sandpiper.py ===")


if __name__ == "__main__":
    main()
