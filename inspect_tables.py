#!/usr/bin/env python3
"""Look at every table in the data directory and say which of them is the
per-sample community profile.

Analyses nothing: it reads headers and counts. Its purpose is to decide which
file feeds partner_cooccurrence.py.

Usage
  python3 scripts/inspect_tables.py --data-dir DIR
"""
import glob
import gzip
import os
import sys

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

ROW_LIMIT = 3_000_000          # a ceiling, so that a huge file is not scanned whole

BASE_PATTERNS = [str(_DATA)] if _DATA else []
TAXON_NAMES = ("taxonomy", "lineage", "classification", "clade")
ENV_NAMES = ("sample", "run", "acc", "accession")
ABBREV_NAMES = ("relative_abundance", "abundance", "coverage", "fraction",
            "rel_abund", "filled_coverage")


def acha_base():
    for a in sys.argv[1:]:
        if os.path.isdir(a):
            return a
    for p in BASE_PATTERNS:
        if os.path.isdir(p):
            return p
    sys.exit("ERROR: directory not found. Pass the path as an argument.")


def open_maybe_gzip(p):
    return gzip.open(p, "rt", errors="replace") if p.endswith(".gz") \
        else open(p, errors="replace")


def sep_de(line):
    return max(("\t", ",", ";", "|"), key=line.count)


def match_label(cols, names):
    baixo = [c.lower() for c in cols]
    for n in names:
        if n in baixo:
            return baixo.index(n)
    for n in names:
        for i, c in enumerate(baixo):
            if n in c:
                return i
    return None


def olha(path, base):
    rel = os.path.relpath(path, base)
    mb = os.path.getsize(path) / 1e6
    print("\n" + "-" * 84)
    print("%s  (%.1f MB)" % (rel, mb))
    try:
        with open_maybe_gzip(path) as f:
            header = f.readline().rstrip("\n")
            if not header:
                print("   empty")
                return
            sep = sep_de(header)
            cols = [c.strip().lstrip("\ufeff") for c in header.split(sep)]
            print("   separator %r | %d columns" % (sep, len(cols)))
            print("   columns: %s" % ", ".join(cols[:14]))
            if len(cols) > 14:
                print("            ... and %d" % (len(cols) - 14))

            i_tax = match_label(cols, TAXON_NAMES)
            i_am = match_label(cols, ENV_NAMES)
            i_ab = match_label(cols, ABBREV_NAMES)
            # taxon_name in Sandpiper is an environment label, not taxonomy
            if i_tax is not None and cols[i_tax].lower() == "taxon_name":
                i_tax = None
            if i_tax is not None and i_tax in (i_am, i_ab):
                i_tax = None

            # check the content: a column name is not enough. A lineage carries
            # ";" or "d__"/"p__". Without that it is metadata, not taxonomy.
            amostra_vals, pos = [], f.tell() if f.seekable() else None
            for _ in range(60):
                ln = f.readline()
                if not ln:
                    break
                c = ln.rstrip("\n").split(sep)
                if i_tax is not None and len(c) > i_tax:
                    amostra_vals.append(c[i_tax].strip())
            if i_tax is not None and amostra_vals:
                parece = sum(1 for v in amostra_vals
                             if ";" in v or "d__" in v or "p__" in v)
                if parece < max(1, len(amostra_vals) // 2):
                    print("   >> column %s holds no lineages (e.g. %s):"
                          " e metadado" % (cols[i_tax],
                                           ", ".join(amostra_vals[:3])))
                    i_tax = None
            # back to the start of the data
            f.close()
            with open_maybe_gzip(path) as f2:
                f2.readline()
                prim = f2.readline().rstrip("\n").split(sep)
                if prim and prim != [""]:
                    print("   first row: %s"
                          % " | ".join(x[:34] for x in prim[:6]))
                if i_tax is None:
                    print("   >> NO taxonomy column: this is not the community table")
                    return
                print("   >> taxonomy column: %s" % cols[i_tax])
                taxa, samples, n = set(), set(), 0
                cortou = False
                for ln in f2:
                    n += 1
                    if n > ROW_LIMIT:
                        cortou = True
                        break
                    c = ln.rstrip("\n").split(sep)
                    if len(c) <= i_tax:
                        continue
                    taxa.add(c[i_tax].strip())
                    if i_am is not None and len(c) > i_am:
                        samples.add(c[i_am].strip())
                print("   rows read: %d%s"
                      % (n, " (cortado no teto)" if cortou else ""))
                print("   distinct taxa: %d | distinct samples: %d"
                      % (len(taxa), len(samples)))
                for t in sorted(taxa)[:4]:
                    print("      ex.: %s" % t[:70])
                if len(taxa) >= 20 and len(samples) >= 10:
                    print("   >> THIS ONE IS USABLE: pass this path to"
                          " parceiros_coocorrencia.py")
                else:
                    print("   >> too few taxa or samples for co-occurrence")
            return
            prim = f.readline().rstrip("\n").split(sep)
            if prim and prim != [""]:
                print("   first row: %s" % " | ".join(x[:34] for x in prim[:6]))

            if i_tax is None:
                print("   >> NO taxonomy column: this is not the community table")
                return

            print("   >> taxonomy column: %s" % cols[i_tax])
            taxa, samples, n = set(), set(), 0
            cortou = False
            for ln in f:
                n += 1
                if n > ROW_LIMIT:
                    cortou = True
                    break
                c = ln.rstrip("\n").split(sep)
                if len(c) <= i_tax:
                    continue
                taxa.add(c[i_tax].strip())
                if i_am is not None and len(c) > i_am:
                    samples.add(c[i_am].strip())
            print("   rows read: %d%s" % (n, " (cortado no teto)" if cortou else ""))
            print("   distinct taxa: %d | distinct samples: %d"
                  % (len(taxa), len(samples)))
            for t in sorted(taxa)[:4]:
                print("      ex.: %s" % t[:70])
            if len(taxa) >= 20 and len(samples) >= 10:
                print("   >> THIS ONE IS USABLE: pass this path to"
                      " parceiros_coocorrencia.py")
            else:
                print("   >> too few taxa or samples for co-occurrence")
    except OSError as e:
        print("   could not read: %s" % e)


def main():
    base = acha_base()
    print("Directory: %s" % base)
    arqs = []
    for pad in ("**/*.tsv", "**/*.csv", "**/*.tsv.gz", "**/*.csv.gz",
                "**/*.txt"):
        arqs += glob.glob(os.path.join(base, pad), recursive=True)
    arqs = sorted(set(a for a in arqs if os.path.isfile(a)))
    if not arqs:
        sys.exit("ERROR: no table found in %s" % base)
    print("%d tables" % len(arqs))
    for a in arqs:
        olha(a, base)
    print("\n" + "=" * 84)
    print("=== TERMINADO: inspeciona_tabelas.py ===")


if __name__ == "__main__":
    main()
