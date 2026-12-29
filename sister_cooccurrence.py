#!/usr/bin/env python3
"""Do the two sister phyla occupy the same samples, or separate environments?

DESIGN
It does not correlate loose abundances. It uses the denominators that exist:
environment_comparison.tsv gives, per environment, how many runs hold each
phylum, how many hold both, and all_public_runs. That closes a 2x2 table with
the cell that is almost always missing ("neither"):

                     Delongbacteria +   Delongbacteria -
    Xiabingiota +           a                  b
    Xiabingiota -           c                  d

Each environment is a stratum, and the strata go into a Mantel-Haenszel odds
ratio, which is exactly the control for environment: two organisms that like
the same habitat turn up together without interacting, and MH discounts that
rather than confusing it with association.

THE CONFOUNDER THAT REMAINS: SEQUENCING DEPTH
Both phyla are of low abundance. A shallow run misses both at once and a deep
one finds both, which manufactures positive association with no ecology in it.
The script measures this from runs.tsv (the gbp column) and says so. If
detection depends on depth, the odds ratio is inflated.

Usage
  python3 scripts/sister_cooccurrence.py --data-dir DIR
"""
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
A_COL, B_COL = "CAIWAD01", "Delongbacteria"


def acha_base():
    for a in sys.argv[1:]:
        if os.path.isdir(a):
            return a
    for p in DATA_DIR_CANDIDATES:
        if os.path.isdir(p):
            return p
    sys.exit("ERROR: data directory not found. Pass it as"
             " argumento.")


def le_tsv(path):
    with open(path, errors="replace") as f:
        header = [c.strip() for c in f.readline().rstrip("\n").split("\t")]
        rows = []
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) >= len(header):
                rows.append(dict(zip(header, c)))
            elif c and c[0].strip():
                d = dict(zip(header, c))
                rows.append({k: d.get(k, "") for k in header})
    return header, rows


def as_float(x, pattern=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return pattern


def p_bilateral(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


def main():
    base = acha_base()
    print("Directory: %s" % base)
    f_env = os.path.join(base, "07_niche", "environment_comparison.tsv")
    f_run = os.path.join(base, "07_niche", "runs.tsv")
    if not os.path.isfile(f_env):
        sys.exit("ERROR: could not find %s" % f_env)

    header, rows = le_tsv(f_env)
    print("environment_comparison.tsv: %d environments" % len(rows))
    need = ["runs_%s" % A_COL, "runs_%s" % B_COL, "runs_both", "all_public_runs"]
    missing = [c for c in need if c not in header]
    if missing:
        print("columns present: %s" % ", ".join(header))
        sys.exit("ERROR: columns missing: %s" % ", ".join(missing))

    # ---------- 2x2 by environment + Mantel-Haenszel ----------
    print("\n" + "=" * 92)
    print("ASSOCIATION BETWEEN THE TWO PHYLA, ENVIRONMENT BY ENVIRONMENT")
    print("%-26s %7s %7s %7s %9s %8s %8s" %
          ("environment", "soA", "soB", "ambos", "total", "esper.", "OR"))
    num_mh = den_mh = 0.0
    soma_a = soma_ea = var_mh = 0.0
    used = ignorados = 0
    for r in rows:
        n = as_float(r.get("all_public_runs"))
        nA = as_float(r.get("runs_%s" % A_COL))
        nB = as_float(r.get("runs_%s" % B_COL))
        ambos = as_float(r.get("runs_both"))
        amb = (r.get("environment") or "?").strip()
        if None in (n, nA, nB, ambos) or n <= 0:
            ignorados += 1
            continue
        a = ambos
        b = nA - ambos
        c = nB - ambos
        d = n - nA - nB + ambos
        if min(a, b, c, d) < 0:
            print("%-26s  >> inconsistent counts (both > one of the phyla?)" % amb[:26])
            ignorados += 1
            continue
        if n < 10 or (a + b) == 0 or (a + c) == 0:
            ignorados += 1
            continue
        esper = nA * nB / n
        orr = ((a * d) / (b * c)) if b > 0 and c > 0 else float("nan")
        print("%-26s %7.0f %7.0f %7.0f %9.0f %8.1f %8.2f"
              % (amb[:26], b, c, a, n, esper, orr))
        num_mh += a * d / n
        den_mh += b * c / n
        # Robins-Breslow-Greenland variance for the test
        soma_a += a
        soma_ea += esper
        var_mh += (nA * nB * (n - nA) * (n - nB)) / (n * n * (n - 1)) \
            if n > 1 else 0.0
        used += 1

    if used == 0:
        sys.exit("ERROR: no environment with usable counts.")
    print("-" * 92)
    if den_mh > 0:
        or_mh = num_mh / den_mh
        print("Mantel-Haenszel odds ratio (environment controlled): %.2f" % or_mh)
    else:
        or_mh = float("nan")
        print("odds ratio de Mantel-Haenszel: indefinido")
    if var_mh > 0:
        z = (abs(soma_a - soma_ea) - 0.5) / math.sqrt(var_mh)
        p = p_bilateral(z)
        print("observados juntos: %.0f | esperados by chance: %.1f"
              % (soma_a, soma_ea))
        print("Mantel-Haenszel test: z = %.2f, p = %.3g" % (z, p))
    else:
        p = float("nan")
        print("zero variance: no test")
    print("%d environments used, %d ignored (too few runs, or one phylum missing)"
          % (used, ignorados))

    # the verdict only comes after the depth control, further below
    if den_mh > 0 and not math.isnan(or_mh) and p == p:
        if or_mh > 1.2 and p < 0.05:
            verdict = "They occur together MORE than the environment explains."
        elif or_mh < 0.83 and p < 0.05:
            verdict = ("They occur together LESS than the environment explains:"
                        " exclusion, not sharing.")
        else:
            verdict = "Within the environment, nothing distinguishes it from independence."
    else:
        verdict = "No verdict: the odds ratio is undefined."
    profundidade_suspeita = None

    # ---------- the depth confounder ----------
    print("\n" + "=" * 92)
    print("CONTROL: DOES DETECTION DEPEND ON DEPTH?")
    if not os.path.isfile(f_run):
        print("runs.tsv not found: the control was not run. The odds ratio above is left without"
              " that check.")
        profundidade_suspeita = "not checked"
    else:
        cabr, runs = le_tsv(f_run)
        ca = next((c for c in cabr if A_COL.lower() in c.lower()
                   and "abund" in c.lower()), None)
        cb = next((c for c in cabr if B_COL.lower() in c.lower()
                   and "abund" in c.lower()), None)
        cg = next((c for c in cabr if c.lower() in ("gbp", "gbases", "bases")),
                  None)
        if None in (ca, cb) or cg is None:
            print("columns of runs.tsv: %s" % ", ".join(cabr))
            print("could not find abundance of both phyla plus depth:"
                  " control not run.")
            profundidade_suspeita = "not checked"
        else:
            prof_a, prof_b, prof_amb, prof_nen = [], [], [], []
            for r in runs:
                g = as_float(r.get(cg))
                va, vb = as_float(r.get(ca), 0.0), as_float(r.get(cb), 0.0)
                if g is None or g <= 0:
                    continue
                if va > 0 and vb > 0:
                    prof_amb.append(g)
                elif va > 0:
                    prof_a.append(g)
                elif vb > 0:
                    prof_b.append(g)
                else:
                    prof_nen.append(g)

            def med(v):
                s = sorted(v)
                n = len(s)
                if n == 0:
                    return float("nan")
                return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2

            print("%-22s %7s %12s" % ("runs with", "n", "Gbp mediano"))
            for rot, v in (("so %s" % A_COL, prof_a), ("so %s" % B_COL, prof_b),
                           ("os dois", prof_amb), ("none", prof_nen)):
                print("%-22s %7d %12.1f" % (rot, len(v), med(v)))
            if prof_amb and (prof_a or prof_b):
                m_amb = med(prof_amb)
                m_um = med(prof_a + prof_b)
                ratio = m_amb / m_um if m_um else float("nan")
                print("\nprofundidade mediana: os dois / so um = %.2f" % ratio)
                if ratio > 1.3:
                    print(">> NOTE: the runs holding both are deeper."
                          " Part of the association may be detection alone.")
                    print("   Before writing about ecological association, redo the"
                          " 2x2 within Gbp bands.")
                    profundidade_suspeita = "yes (ratio %.2f)" % ratio
                else:
                    print(">> Depth does not separate the groups; the odds ratio above"
                          " does not look like a detection artefact.")
                    profundidade_suspeita = "no"
            else:
                print("\nruns.tsv holds no runs without the phyla or without overlap:")
                print("with no negative set here, the control is incomplete.")
                profundidade_suspeita = "not checked"

    print("\n" + "=" * 92)
    print("VERDICT")
    if profundidade_suspeita is None or profundidade_suspeita == "not checked":
        print("%s" % verdict)
        print("BUT the depth control was not run, so this"
              " verdict is missing the check that matters most.")
    elif profundidade_suspeita.startswith("yes"):
        print("The odds ratio came out at %.2f (p = %.3g), but depth separates the"
              " groups: %s" % (or_mh, p, profundidade_suspeita))
        print("So do NOT write about ecological association yet. Redo the 2x2")
        print("within Gbp bands and see whether the odds ratio survives.")
    else:
        print("%s" % verdict)
        print("Depth was checked and does not explain the result.")
    print("")
    print("HOW TO READ")
    print("The Mantel-Haenszel odds ratio already discounts environment: it compares within")
    print("within each environment and sums. Above 1 is sample sharing beyond")
    print("habitat; below 1 it is exclusion. What it does NOT discount is")
    print("sequencing depth, which is why the control above exists.")
    print("And co-occurrence is not interaction, in either direction.")
    print("=== TERMINADO: irmaos_coocorrencia.py ===")


if __name__ == "__main__":
    main()
