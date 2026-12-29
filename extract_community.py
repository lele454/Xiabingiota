#!/usr/bin/env python3
"""Extract the per-sample community profile from Sandpiper's condensed dump.

WHY THIS EXISTS
No table in the data directory holds a community profile. The sandpiper_*.csv
files carry ONE taxon per file (one row per sample), and per_acc_summary.csv.gz
carries per-sample QC metrics. Testing for partners needs the full profile,
which exists only in the Zenodo dump.

WHAT TO DOWNLOAD (once)
    https://zenodo.org/records/18239013
Take the *.gtdb.csv.gz file (about 2.3 GB). It is the "unfilled SingleM
condensed" table: columns sample, coverage, taxonomy. "Unfilled" means a
taxon's coverage is NOT summed into the levels above it, which is why this
script aggregates to whichever level you choose, summing everything that falls
under the same prefix.

Usage
  python3 scripts/extract_community.py DUMP.csv.gz [--level order] [--out FILE]

Without --out it writes 07_niche/community_by_sample.tsv in the data directory.
The sample list and the environment labels come from 07_niche/runs.tsv.
"""
import gzip
import os
import sys
import time

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

LEVELS = {"domain": 1, "phylum": 2, "class": 3, "order": 4,
          "family": 5, "genus": 6, "species": 7}

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []


def acha_base(args):
    for a in args:                       # an argument that is a directory wins
        if os.path.isdir(a):
            return a
    for p in DATA_DIR_CANDIDATES:
        if os.path.isdir(p):
            return p
    sys.exit("ERROR: data directory not found. Pass its path as an"
             " argumento.")


def main():
    args = [a for a in sys.argv[1:]]
    dump = next((a for a in args if a.endswith((".gz", ".csv", ".tsv"))
                 and os.path.isfile(a)), None)
    if dump is None:
        sys.exit(__doc__.strip() + "\n\nERRO: Pass the path do dump baixado.")
    level = "order"
    if "--nivel" in args:
        level = args[args.index("--nivel") + 1]
    if level not in LEVELS:
        sys.exit("ERROR: --level must be one of: %s" % ", ".join(LEVELS))
    cutoff = LEVELS[level]

    base = acha_base(args)
    runs = os.path.join(base, "07_niche", "runs.tsv")
    if not os.path.isfile(runs):
        sys.exit("ERROR: could not find %s" % runs)

    # samples of interest + environment label
    target = {}
    with open(runs, errors="replace") as f:
        header = [c.strip() for c in f.readline().rstrip("\n").split("\t")]
        i_run = header.index("run") if "run" in header else 0
        i_env = header.index("environment") if "environment" in header else None
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) <= i_run:
                continue
            r = c[i_run].strip()
            if r:
                target[r] = (c[i_env].strip() if i_env is not None
                           and len(c) > i_env else "unlabelled") or "unlabelled"
    print("samples looked for: %d (from runs.tsv)" % len(target))
    if not target:
        sys.exit("ERROR: runs.tsv yielded no sample at all.")

    out_dir = (args[args.index("--out") + 1] if "--out" in args
             else os.path.join(base, "07_niche", "comunidade_por_amostra.tsv"))

    abre = gzip.open if dump.endswith(".gz") else open
    print("lendo %s (%.1f GB comprimido)"
          % (os.path.basename(dump), os.path.getsize(dump) / 1e9))
    print("agregando ao nivel: %s" % level)

    total = {}                    # (sample, trimmed lineage) -> coverage
    achadas = set()
    n = 0
    t0 = time.time()
    with abre(dump, "rt", errors="replace") as f:
        header = f.readline().rstrip("\n")
        sep = max((",", "\t"), key=header.count)
        cols = [c.strip().lstrip("\ufeff") for c in header.split(sep)]
        baixo = [c.lower() for c in cols]

        def idx(*names):
            for nm in names:
                if nm in baixo:
                    return baixo.index(nm)
            for nm in names:
                for k, c in enumerate(baixo):
                    if nm in c:
                        return k
            return None

        i_s = idx("sample", "run", "accession")
        i_c = idx("coverage", "relative_abundance", "abundance")
        i_t = idx("taxonomy", "lineage")
        print("columns in the dump: %s" % ", ".join(cols))
        if None in (i_s, i_c, i_t):
            sys.exit("ERROR: o dump has no sample/coverage/taxonomy. Cabecalho"
                     " above; send it over and it can be adjusted.")
        for ln in f:
            n += 1
            if n % 20_000_000 == 0:
                print("   %d million rows, %d samples found, %.0f s"
                      % (n // 1_000_000, len(achadas), time.time() - t0))
            c = ln.rstrip("\n").split(sep)
            if len(c) <= max(i_s, i_c, i_t):
                continue
            s = c[i_s].strip()
            if s not in target:
                continue
            try:
                v = float(c[i_c])
            except ValueError:
                continue
            lin = c[i_t].strip()
            if not lin:
                continue
            parts = [p.strip() for p in lin.split(";") if p.strip()]
            # the dump carries "Root" as the first element: left in, "Root"
            # counts as one level and everything comes out one rank above
            if parts and parts[0].lower() in ("root", "d__root"):
                parts = parts[1:]
            if len(parts) < cutoff:          # too shallow for this level
                continue
            key = (s, ";".join(parts[:cutoff]))
            total[key] = total.get(key, 0.0) + v
            achadas.add(s)

    print("\nrows read: %d | samples found: %d of %d"
          % (n, len(achadas), len(target)))
    if not total:
        sys.exit("ERROR: no sample from runs.tsv appeared in the dump. Check"
                 " se baixou a versao GTDB e se os acessos batem.")
    faltando = len(target) - len(achadas)
    if faltando:
        print("WARNING: %d samples of runs.tsv are not in the dump." % faltando)

    taxa = {t for _, t in total}
    print("taxa distintos no nivel %s: %d" % (level, len(taxa)))

    os.makedirs(os.path.dirname(out_dir) or ".", exist_ok=True)
    with open(out_dir, "w") as g:
        g.write("sample\ttaxonomy\trelative_abundance\ttaxon_name\n")
        # relative_abundance = fraction of that sample's total coverage
        tot = {}
        for (s, t), v in total.items():
            tot[s] = tot.get(s, 0.0) + v
        for (s, t), v in sorted(total.items()):
            if tot[s] <= 0:
                continue
            g.write("%s\t%s\t%.8f\t%s\n" % (s, t, v / tot[s], target[s]))
    print("\ngravado: %s" % out_dir)
    print("agora: python3 scripts/extract_community.py --data-dir DIR"
          " \"%s\"" % out_dir)
    print("=== TERMINADO: extrai_comunidade.py ===")


if __name__ == "__main__":
    main()
