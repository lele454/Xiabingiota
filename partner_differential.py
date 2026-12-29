#!/usr/bin/env python3
"""Who follows Xiabingiota AND NOT its sister phylum?

THE PROBLEM THIS SOLVES
The simple test returned 154 of 333 taxa as associated, all of them at the
null's floor: Myxococcota, Planctomycetota, Acidobacteriota, Chloroflexota.
That is the whole sediment assemblage, not a set of partners. The environment
classes are too coarse to absorb that gradient.

THE CONTROL
Delongbacteria lives in the same samples (odds ratio 14.7 with environment
controlled) and has no multi-haem conduit in 9 of 11 genomes. So every taxon
that is merely assemblage follows BOTH and drops out; what is left is specific
to the lineage that carries the wiring.

THE TEST
For each taxon T:  delta = rho(T, Xiabingiota) - rho(T, Delongbacteria),
over abundances residualised (environment plus the CLR's shared term) and then
ranked, so that the two sit on the same scale.

The null is a paired swap: in each sample, with probability one half, the
phylum's and the sister's values are exchanged. Under the hypothesis that T
associates equally with both, swapping changes nothing. That swap is PER
SAMPLE, so it holds everything that belongs to the sample: environment, depth,
study, unmeasured gradient. That is why it answers what stratifying by
environment could not.

THE LIMIT OF THIS NULL
The phylum and the sister do not share prevalence or abundance, so the swap is
exchangeable only after both have been standardised; that is what the script
does (ranks, then z scores). Any residual of that scale difference remains in
the test.

Usage
  python3 scripts/partner_differential.py --data-dir DIR [--perm 5000]
"""
import os
import sys
from collections import defaultdict

import numpy as np

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

TARGET_XIABINGIOTA = ("caiwad01", "xiabingiota")
TARGET_DELONGBACTERIA = ("delongbacteria", "uba4055")
MIN_PREVALENCE = 0.05
DELTA_FLOOR = 0.20

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []

PHYSIOLOGY = (
    ("redutor de metal", ("geobacter", "desulfuromon", "shewanell", "ferrigl",
                          "geothrix", "rhodoferax", "geoalkalibacter")),
    ("redutor de sulfato", ("desulfo", "desulfu", "desulfit", "desulfob",
                            "desulfovibrio", "thermodesulf")),
    ("metanogenico", ("methanob", "methanos", "methanoc", "methanom",
                      "methanoth", "methanoreg", "methanotrix",
                      "methanosaet", "halobacteriota")),
    ("ciclo do N (reducao)", ("nitrosom", "nitrosos", "denitrif")),
    ("ciclo do N (oxidativo)", ("nitrospir", "nitrosopumil", "nitroso")),
    ("oxidante de enxofre", ("thiobac", "sulfuri", "sulfurim", "sulfurov",
                             "thiotrich", "beggiato")),
    ("fermentador/sintrofico", ("syntroph", "smithell", "pelotomac",
                                "clostridi", "bacteroidal")),
)


def label(lin):
    b = lin.lower()
    for name, keys in PHYSIOLOGY:
        if any(k in b for k in keys):
            return name
    return ""


def acha_arquivo():
    for a in sys.argv[1:]:
        if os.path.isfile(a):
            return a
    for base in DATA_DIR_CANDIDATES:
        p = os.path.join(base, "07_niche", "comunidade_por_amostra.tsv")
        if os.path.isfile(p):
            return p
    sys.exit("ERROR: pass community_by_sample.tsv as an argument.")


def postos(v):
    return np.argsort(np.argsort(v, kind="mergesort"),
                      kind="mergesort").astype(float)


def zz(v):
    v = v - v.mean()
    s = v.std()
    return v / s if s > 0 else v


def residualiza(V, Z):
    coef, *_ = np.linalg.lstsq(Z, V, rcond=None)
    return V - Z @ coef


def main():
    path = acha_arquivo()
    B = 5000
    if "--perm" in sys.argv:
        B = int(sys.argv[sys.argv.index("--perm") + 1])
    print("File: %s (%.1f MB)" % (os.path.basename(path),
                                     os.path.getsize(path) / 1e6))

    with open(path, errors="replace") as f:
        header = [c.strip() for c in f.readline().rstrip("\n").split("\t")]
        i_s, i_t = header.index("sample"), header.index("taxonomy")
        i_a = header.index("relative_abundance")
        i_e = header.index("taxon_name") if "taxon_name" in header else None
        dados = defaultdict(dict)
        amb = {}
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) <= max(i_s, i_t, i_a):
                continue
            try:
                v = float(c[i_a])
            except ValueError:
                continue
            dados[c[i_s]][c[i_t]] = dados[c[i_s]].get(c[i_t], 0.0) + v
            if i_e is not None and c[i_s] not in amb and len(c) > i_e:
                amb[c[i_s]] = c[i_e].strip() or "unlabelled"

    samples = sorted(dados)
    taxa = sorted({t for s in dados for t in dados[s]})
    print("samples: %d | taxa: %d" % (len(samples), len(taxa)))

    lin_x = [t for t in taxa if any(k in t.lower() for k in TARGET_XIABINGIOTA)]
    lin_d = [t for t in taxa if any(k in t.lower() for k in TARGET_DELONGBACTERIA)]
    if not lin_x:
        sys.exit("ERROR: could not find Xiabingiota/CAIWAD01.")
    if not lin_d:
        sys.exit("ERROR: could not find Delongbacteria/UBA4055. Without the sister there is no"
                 " control, and this test makes no sense.")
    print("phylum lineage:  %s" % lin_x[0])
    print("sister lineage: %s" % lin_d[0])

    X = np.zeros((len(samples), len(taxa)))
    ix = {t: j for j, t in enumerate(taxa)}
    for i, s in enumerate(samples):
        for t, v in dados[s].items():
            X[i, ix[t]] = v
    tot = X.sum(axis=1, keepdims=True)
    tot[tot == 0] = 1.0
    X = X / tot
    piso = X[X > 0].min() / 2 if (X > 0).any() else 1e-9
    L = np.log(X + piso)
    CLR = L - L.mean(axis=1, keepdims=True)

    jx = [ix[t] for t in lin_x]
    jd = [ix[t] for t in lin_d]
    prev_x = (X[:, jx].sum(axis=1) > 0).mean()
    prev_d = (X[:, jd].sum(axis=1) > 0).mean()
    juntos = ((X[:, jx].sum(axis=1) > 0) & (X[:, jd].sum(axis=1) > 0)).mean()
    print("prevalence: phylum %.0f%% | sister %.0f%% | both %.0f%%"
          % (100 * prev_x, 100 * prev_d, 100 * juntos))
    esperado = prev_x * prev_d
    so_ambos = "--ambos" in sys.argv
    if juntos < 0.6 * esperado:
        print("\n" + "!" * 92)
        print("VIES DE SELECAO DETECTADO")
        print("Expected to hold both under independence: %.0f%%; observed:"
              " %.0f%%." % (100 * esperado, 100 * juntos))
        print("This table holds only runs where at least ONE of the phyla was")
        print("detected. Selecting on the UNION of two outcomes induces")
        print("negative association between them (collider bias), and the samples")
        print("become two nearly disjoint groups. In such a set every taxon")
        print("from one habitat shows a positive rho in one phylum and a negative one in the")
        print("other, and the delta measures HABITAT, not partnership. The sign of that is a")
        print("list in which nearly every row has rhoX and rhoD of opposite sign.")
        print("")
        print("With --both the test runs only on the samples holding BOTH, where")
        print("selection is the same for both.")
        print("!" * 92 + "\n")
        if not so_ambos:
            print(">> Running on the whole set anyway, for comparison."
                  " Do NOT read this as partnership.\n")

    # --environments: only the samples whose label holds one of the given terms.
    # This removes a habitat axis left over within the samples holding
    # the two phyla (e.g. gut/digester against sediment).
    if "--environments" in sys.argv:
        termos = [t.strip().lower()
                  for t in sys.argv[sys.argv.index("--environments") + 1].split(",")
                  if t.strip()]
        fica = np.array([any(t in amb.get(a, "").lower() for t in termos)
                         for a in samples])
        print("--environments %s: %d of %d samples"
              % (",".join(termos), int(fica.sum()), len(samples)))
        if fica.sum() < 40:
            sys.exit("ERROR: only %d samples left." % int(fica.sum()))
        samples = [a for a, t in zip(samples, fica) if t]
        X = X[fica]
        tot = X.sum(axis=1, keepdims=True)
        tot[tot == 0] = 1.0
        X = X / tot
        piso = X[X > 0].min() / 2 if (X > 0).any() else 1e-9
        L = np.log(X + piso)
        CLR = L - L.mean(axis=1, keepdims=True)

    if so_ambos:
        tem = ((X[:, jx].sum(axis=1) > 0) & (X[:, jd].sum(axis=1) > 0))
        if tem.sum() < 40:
            sys.exit("ERROR: only %d samples hold both; too few for the test."
                     % tem.sum())
        print("--both: restricting to the %d samples holding both phyla"
              % tem.sum())
        samples = [a for a, t in zip(samples, tem) if t]
        X = X[tem]
        tot = X.sum(axis=1, keepdims=True)
        tot[tot == 0] = 1.0
        X = X / tot
        piso = X[X > 0].min() / 2 if (X > 0).any() else 1e-9
        L = np.log(X + piso)
        CLR = L - L.mean(axis=1, keepdims=True)

    # environment strata + the CLR's shared term
    estr = defaultdict(list)
    for i, s in enumerate(samples):
        estr[amb.get(s, "unlabelled")].append(i)
    estratos = [np.array(v) for v in estr.values() if len(v) >= 3]
    g = L.mean(axis=1)
    Z = [np.ones(len(samples))]
    for ixs in estratos:
        d = np.zeros(len(samples))
        d[ixs] = 1.0
        Z.append(d)
    Z.append(zz(g))
    Z = np.column_stack(Z)
    print("residualising against %d strata + the log mean" % len(estratos))

    prev = (X > 0).mean(axis=0)
    keep = [j for j in range(len(taxa))
              if prev[j] >= MIN_PREVALENCE and j not in jx and j not in jd]
    print("taxa testados (prevalencia >= %.0f%%): %d" % (100 * MIN_PREVALENCE,
                                                         len(keep)))

    yX = zz(postos(residualiza(CLR[:, jx].sum(axis=1).reshape(-1, 1),
                               Z).ravel()))
    yD = zz(postos(residualiza(CLR[:, jd].sum(axis=1).reshape(-1, 1),
                               Z).ravel()))
    M = np.apply_along_axis(postos, 0, residualiza(CLR[:, keep], Z))
    Mc = M - M.mean(axis=0)
    norm = np.sqrt((Mc * Mc).sum(axis=0))
    norm[norm == 0] = np.nan

    def rhos(y):
        a = y - y.mean()
        return (a @ Mc) / (np.sqrt((a * a).sum()) * norm)

    rx, rd = rhos(yX), rhos(yD)
    obs = rx - rd

    rng = np.random.default_rng(0)
    extremos = np.zeros(len(keep))
    for _ in range(B):
        troca = rng.random(len(samples)) < 0.5
        a = np.where(troca, yD, yX)
        b = np.where(troca, yX, yD)
        extremos += (np.abs(rhos(a) - rhos(b)) >= np.abs(obs))
    p = (extremos + 1.0) / (B + 1.0)
    print("permutations: %d (smallest possible p: %.2g)" % (B, 1.0 / (B + 1.0)))

    m = len(keep)
    order = np.argsort(p)
    q = np.empty(m)
    smallest = 1.0
    for r in range(m - 1, -1, -1):
        k = order[r]
        smallest = min(smallest, p[k] * m / (r + 1))
        q[k] = smallest

    print("\n" + "=" * 104)
    print("SPECIFIC TO XIABINGIOTA (delta > 0: they follow the phylum, not the sister)")
    print("%-54s %7s %7s %7s %8s %6s  %s"
          % ("taxon", "rhoX", "rhoD", "delta", "q", "prev", "fisiologia"))
    sel = [k for k in range(m)
           if q[k] <= 0.05 and obs[k] >= DELTA_FLOOR and obs[k] == obs[k]]
    sel.sort(key=lambda k: -obs[k])
    for k in sel[:25]:
        j = keep[k]
        print("%-54s %7.3f %7.3f %7.3f %8.4f %5.0f%%  %s"
              % (taxa[j][-54:], rx[k], rd[k], obs[k], q[k], 100 * prev[j],
                 label(taxa[j])))
    if not sel:
        print("   (none)")
    print("\ntotal with q <= 0.05 and delta >= %.2f: %d of %d"
          % (DELTA_FLOOR, len(sel), m))

    print("\n" + "-" * 104)
    print("SPECIFIC TO THE SISTER (delta < 0) - a contrast, not candidates")
    sel2 = [k for k in range(m)
            if q[k] <= 0.05 and obs[k] <= -DELTA_FLOOR and obs[k] == obs[k]]
    sel2.sort(key=lambda k: obs[k])
    for k in sel2[:10]:
        j = keep[k]
        print("%-54s %7.3f %7.3f %7.3f %8.4f %5.0f%%  %s"
              % (taxa[j][-54:], rx[k], rd[k], obs[k], q[k], 100 * prev[j],
                 label(taxa[j])))
    if not sel2:
        print("   (none)")
    print("total: %d" % len(sel2))

    print("\n" + "-" * 104)
    print("ASSEMBLAGE (they follow BOTH: habitat, not partnership)")
    ass = [k for k in range(m)
           if rx[k] >= 0.25 and rd[k] >= 0.25 and abs(obs[k]) < DELTA_FLOOR]
    ass.sort(key=lambda k: -(rx[k] + rd[k]))
    for k in ass[:10]:
        j = keep[k]
        print("%-54s %7.3f %7.3f %7.3f %8s %5.0f%%  %s"
              % (taxa[j][-54:], rx[k], rd[k], obs[k], "-", 100 * prev[j],
                 label(taxa[j])))
    print("total in the assemblage: %d  <- these are the ones the simple test"
          " returned as partners" % len(ass))

    if sel:
        opostos = sum(1 for k in sel if rx[k] > 0 > rd[k])
        if opostos >= 0.8 * len(sel) and not so_ambos:
            print("\n>> NOTE: %d of %d candidates have rhoX and rhoD of opposite"
                  " OPOSTOS." % (opostos, len(sel)))
            print("   That is the pattern of two disjoint sample sets,")
            print("   not of partnership. Run with --both.")

    out_dir = os.path.join(os.path.dirname(path) or ".",
                         "parceiros_diferencial.tsv")
    with open(out_dir, "w") as gfile:
        gfile.write("taxon\trho_Xiabingiota\trho_irmao\tdelta\tq\tprev"
                    "\tfisiologia\n")
        for k in np.argsort(-obs):
            j = keep[k]
            gfile.write("%s\t%.4f\t%.4f\t%.4f\t%.5f\t%.4f\t%s\n"
                        % (taxa[j], rx[k], rd[k], obs[k], q[k], prev[j],
                           label(taxa[j])))
    print("\ngravado: %s" % out_dir)

    print("\n" + "=" * 104)
    print("HOW TO READ")
    print("delta > 0 with a low q = the taxon follows the lineage that HAS the")
    print("conduit and not the one that lacks it, in the same samples. Only those are")
    print("candidatos. A previsao termodinamica e redutor de metal ou ciclo")
    print("of N, and NOT a methanogen.")
    print("A lista da assembleia e o diagnostico: se ela for grande e a de")
    print("delta > 0 empty, the simple test's signal was all habitat.")
    print("Co-occurrence is still not interaction: this produces a target for")
    print("FISH or co-culture. The physiology label comes from the group name.")
    print("=== TERMINADO: parceiros_diferencial.py ===")


if __name__ == "__main__":
    main()
