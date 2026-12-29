#!/usr/bin/env python3
"""The two phyla's 2x2 table WITHIN bands of sequencing depth.

WHY
The test by environment gave a Mantel-Haenszel odds ratio of 14.7, but the runs
holding both phyla are about 2.4 times deeper than those holding only one. A
shallow run misses both at once, which manufactures association. This script
rebuilds the 2x2 stratified by DEPTH, with a real denominator.

WHERE EACH PIECE COMES FROM
  per_acc_summary.csv.gz        depth (metagenome_size) of EVERY public run
  sandpiper_CAIWAD01.csv        which runs hold Xiabingiota
  sandpiper_Delongbacteria.csv  which runs hold Delongbacteria

WHAT THIS TEST CONTROLS AND WHAT IT DOES NOT
It controls depth, with the right denominators. It does NOT control
environment, because per_acc_summary carries no habitat label. The test by
environment (sister_cooccurrence.py) controls the opposite. Together they are a
sensitivity analysis: if the association dies here, it was detection; if it
survives both separately, it is more than an artefact of either. Neither
controls both at once, and the paper has to say so.

Usage
  python3 scripts/depth_2x2.py --data-dir DIR [--bands 6]
"""
import csv
import gzip
import math
import os
import sys

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []


def acha_base():
    for a in sys.argv[1:]:
        if os.path.isdir(a):
            return a
    for p in DATA_DIR_CANDIDATES:
        if os.path.isdir(p):
            return p
    sys.exit("ERROR: data directory not found. Pass it as"
             " argumento.")


def open_maybe_gzip(p):
    return gzip.open(p, "rt", errors="replace") if p.endswith(".gz") \
        else open(p, newline="", errors="replace")


def sep_de(line):
    return max((",", "\t", ";", "|"), key=line.count)


def idx(cols, *names):
    baixo = [c.lower() for c in cols]
    for n in names:
        if n in baixo:
            return baixo.index(n)
    for n in names:
        for k, c in enumerate(baixo):
            if n in c:
                return k
    return None


def amostras_de(path):
    """The set of runs listed in a sandpiper_*.csv (one taxon per file)."""
    with open_maybe_gzip(path) as f:
        header = f.readline().rstrip("\n")
        sep = sep_de(header)
        cols = [c.strip().lstrip("\ufeff") for c in header.split(sep)]
        i_s = idx(cols, "sample", "run", "accession")
        i_v = idx(cols, "relative_abundance", "coverage")
        if i_s is None:
            sys.exit("ERROR: %s has no sample column" % path)
        out = set()
        for r in csv.reader(f, delimiter=sep):
            if len(r) <= i_s:
                continue
            s = r[i_s].strip()
            if not s:
                continue
            if i_v is not None and len(r) > i_v:
                try:
                    if float(r[i_v]) <= 0:
                        continue
                except ValueError:
                    pass
            out.add(s)
    return out


def p_bilateral(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


def main():
    base = acha_base()
    args = sys.argv[1:]
    nf = 6
    if "--faixas" in args:
        nf = int(args[args.index("--faixas") + 1])

    f_sum = os.path.join(base, "07_niche", "per_acc_summary.csv.gz")
    f_a = os.path.join(base, "07_niche", "sandpiper_CAIWAD01.csv")
    f_b = os.path.join(base, "07_niche", "sandpiper_Delongbacteria.csv")
    for p in (f_sum, f_a, f_b):
        if not os.path.isfile(p):
            sys.exit("ERROR: could not find %s" % p)

    A = amostras_de(f_a)
    B = amostras_de(f_b)
    print("runs with Xiabingiota: %d | with Delongbacteria: %d | with both: %d"
          % (len(A), len(B), len(A & B)))

    # depth of every public run
    print("\nlendo per_acc_summary.csv.gz ...")
    prof = {}
    with open_maybe_gzip(f_sum) as f:
        header = f.readline().rstrip("\n")
        sep = sep_de(header)
        cols = [c.strip().lstrip("\ufeff") for c in header.split(sep)]
        i_s = idx(cols, "sample", "run", "accession")
        i_d = idx(cols, "metagenome_size", "bacterial_archaeal_bases", "gbp")
        if None in (i_s, i_d):
            print("columns: %s" % ", ".join(cols))
            sys.exit("ERROR: no sample column or no size column.")
        print("using depth from column: %s" % cols[i_d])
        for r in csv.reader(f, delimiter=sep):
            if len(r) <= max(i_s, i_d):
                continue
            try:
                v = float(r[i_d])
            except ValueError:
                continue
            if v > 0:
                prof[r[i_s].strip()] = v
    print("runs with a known depth: %d" % len(prof))

    semA = len(A - prof.keys())
    semB = len(B - prof.keys())
    if semA or semB:
        print("WARNING: %d Xiabingiota runs and %d Delongbacteria runs are not"
              " in per_acc_summary; they are left out." % (semA, semB))

    # Bands cut at the quantiles of the POSITIVE runs (A or B), not of the archive
    # whole: banding by the archive stacks nearly all the signal into one band, and
    # within it depth becomes uncontrolled again. The denominator
    # this stays as all public runs.
    vals = sorted(prof.values())
    pos = sorted(prof[s] for s in (A | B) if s in prof)
    if len(pos) < nf * 10:
        print("WARNING: too few positive runs for %d bands; banding by the"
              " acervo inteiro." % nf)
        cutoffs = [vals[int(len(vals) * k / nf)] for k in range(1, nf)]
    else:
        cutoffs = [pos[int(len(pos) * k / nf)] for k in range(1, nf)]
        print("bands from the %d positive runs (Gbp): %s"
              % (len(pos), ", ".join("%.1f" % (c / 1e9) for c in cutoffs)))

    def faixa(v):
        for k, c in enumerate(cutoffs):
            if v < c:
                return k
        return nf - 1

    cel = [[0, 0, 0, 0] for _ in range(nf)]       # a=ambos b=soA c=soB d=none
    prof_ambos = [[] for _ in range(nf)]
    prof_um = [[] for _ in range(nf)]
    for s, v in prof.items():
        k = faixa(v)
        ia, ib = s in A, s in B
        j = 0 if (ia and ib) else 1 if ia else 2 if ib else 3
        cel[k][j] += 1
        if j == 0:
            prof_ambos[k].append(v)
        elif j in (1, 2):
            prof_um[k].append(v)

    print("\n" + "=" * 96)
    print("2x2 BY DEPTH BAND (denominator = every public run)")
    print("%-22s %9s %8s %8s %10s %9s %9s"
          % ("faixa (Gbp)", "ambos", "so Xia", "so Del", "none", "esper.", "OR"))
    num_mh = den_mh = soma_a = soma_ea = var_mh = 0.0
    por_faixa = []
    lim = [vals[0]] + cutoffs + [vals[-1]]
    for k in range(nf):
        a, b, c, d = cel[k]
        n = a + b + c + d
        nA, nB = a + b, a + c
        if n < 10 or nA == 0 or nB == 0:
            por_faixa.append(None)
            print("%-22s %9d %8d %8d %10d %9s %9s"
                  % ("%.1f-%.1f" % (lim[k] / 1e9, lim[k + 1] / 1e9),
                     a, b, c, d, "-", "poucos"))
            continue
        esper = nA * nB / n
        orr = ((a * d) / (b * c)) if b > 0 and c > 0 else float("nan")
        por_faixa.append(orr)
        print("%-22s %9d %8d %8d %10d %9.2f %9.2f"
              % ("%.1f-%.1f" % (lim[k] / 1e9, lim[k + 1] / 1e9),
                 a, b, c, d, esper, orr))
        num_mh += a * d / n
        den_mh += b * c / n
        soma_a += a
        soma_ea += esper
        if n > 1:
            var_mh += (nA * nB * (n - nA) * (n - nB)) / (n * n * (n - 1))

    print("-" * 96)
    if den_mh <= 0:
        sys.exit("odds ratio undefined: some cell is zero in every band.")
    or_mh = num_mh / den_mh
    z = (abs(soma_a - soma_ea) - 0.5) / math.sqrt(var_mh) if var_mh > 0 else 0.0
    p = p_bilateral(z) if var_mh > 0 else float("nan")
    print("Mantel-Haenszel odds ratio, DEPTH controlled: %.2f" % or_mh)
    print("observados juntos: %.0f | esperados: %.1f" % (soma_a, soma_ea))
    print("test: z = %.2f, p = %.3g" % (z, p))

    good = [o for k, o in enumerate(por_faixa)
            if o is not None and o == o and cel[k][0] >= 5]
    if len(good) < len([o for o in por_faixa if o is not None]):
        print("(bands with fewer than 5 co-occurrences are left out of the reading of"
              " trend: an odds ratio from 1 or 2 runs tells you nothing)")
    if good:
        print("\nOdds ratio by band, shallowest to deepest: %s"
              % ", ".join("%.1f" % o for o in good))
        if len(good) >= 3 and or_mh > 1.2:
            if good[-1] < good[0] / 2:
                print(">> The odds ratio FALLS with depth: a sign of detection."
                      " In the deep bands, where detection is not limiting, the"
                      " the association is much weaker.")
            elif good[-1] > good[0] * 2:
                print(">> The odds ratio RISES with depth: not detection"
                      " limiting; the deeper, the more associated.")
            else:
                print(">> The odds ratio shows no clear trend with depth:"
                      " the association does not look like detection.")

    if or_mh <= 1.2:
        print(">> With depth controlled, NO association is left"
              " (OR %.2f). The association by environment was detection." % or_mh)
    print("\n" + "=" * 96)
    print("DOES DEPTH STILL SEPARATE THE GROUPS WITHIN EACH BAND?")
    print("If within the band the runs holding both are still deeper, the")
    print("stratum is too broad and the control did not hold there.")

    def med(v):
        t = sorted(v)
        if not t:
            return float("nan")
        n = len(t)
        return t[n // 2] if n % 2 else (t[n // 2 - 1] + t[n // 2]) / 2

    print("%-22s %8s %12s %12s %8s"
          % ("faixa (Gbp)", "ambos", "Gbp ambos", "Gbp so um", "ratio"))
    worst = 0.0
    for k in range(nf):
        if cel[k][0] < 5:
            continue
        ma, mu = med(prof_ambos[k]), med(prof_um[k])
        rz = ma / mu if mu and mu == mu else float("nan")
        if rz == rz:
            worst = max(worst, rz)
        print("%-22s %8d %12.1f %12.1f %8.2f"
              % ("%.1f-%.1f" % (lim[k] / 1e9, lim[k + 1] / 1e9),
                 cel[k][0], ma / 1e9, mu / 1e9, rz))
    if worst > 1.3:
        print("\n>> In some band the runs holding both are still >30%% deeper")
        print("   deeper. Run it again with more bands (--bands 10 or 12).")
    else:
        print("\n>> Within the bands, depth no longer separates the"
              " groups: the control held.")

    print("\n" + "=" * 96)
    print("COMPARE WITH THE OTHER TEST")
    print("sister_cooccurrence.py gave an odds ratio of 14.7 with ENVIRONMENT controlled and")
    print("depth did not. This one gave %.2f with DEPTH controlled and" % or_mh)
    print("environment did not. If both are high, the association survives each")
    print("confounder in turn. If this one is near 1, the 14.7 was detection.")
    print("neither controls both at once: with the files")
    print("locally is impossible, because per_acc_summary carries no habitat label.")
    print("This has to be written into the paper as a limitation.")
    print("=== TERMINADO: profundidade_2x2.py ===")


if __name__ == "__main__":
    main()
