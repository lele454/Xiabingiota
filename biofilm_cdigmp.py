#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Is the sessile-lifestyle apparatus expanded in Xiabingiota relative to its
sister phylum?

The same logic that made the TonB result convincing: it is not enough that the
phylum HAS the genes, because nearly every anaerobe does. What informs is the
contrast with Delongbacteria, which shares the same environment
(co-occurrence odds ratio 14.7).

Three parts:

  1. c-di-GMP and quorum signalling, by Pfam domain across the 22 proteomes.
     GGDEF and EAL are the motile-sessile switch; PilZ are the effectors.
     Counted once per protein and normalised per 1000 predicted proteins.

  2. HD-GYP proper. PF01966 (HD) is a large superfamily: HD-GYP is one subset
     of it, but so are the HD domain of SpoT/RelA in ppGpp turnover and several
     hydrolases unrelated to c-di-GMP. Counting PF01966 does not count HD-GYP.
     Here a protein is called HD-GYP only when the GYP tripeptide falls in the
     window downstream of the HD envelope, and the count is tested against 200
     composition-preserving shuffles of that same window, as the paper already
     does for CXXCK.

  3. Biofilm matrix, free of charge, from exported_degradation.tsv. The
     exclusion list the paper uses when counting hydrolases discards exactly
     "polysaccharide export", "exopolysaccharide", "alginate" and "assembly
     protein". Those genes had already been found and thrown away as
     non-degradative. Here they are the signal, and they now enter the test (in
     the first version the column reached the table but was never compared).

Statistics: two-sided Mann-Whitney by permutation with mid-ranks for ties,
checked against SciPy, Benjamini-Hochberg correction, and the smallest p the
design can reach.

Uses no network. Does not use luxS: LuxS is the S-ribosylhomocysteine lyase of
the activated methyl cycle and is present in plenty of bacteria that do not
signal.

Inputs
  03_proteins/*.faa, Pfam-A.hmm,
  15_functional_profile/exported_degradation.tsv

Outputs
  supplementary/biofilm_domains.tsv, supplementary/biofilm_summary.tsv

Usage
  python3 scripts/biofilm_cdigmp.py --data-dir DIR
"""

import csv
import glob
import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

PANEL = [
    # (category, Pfam accession, expected name)
    ("c-di-GMP synthesis",   "PF00990", "GGDEF"),
    ("c-di-GMP hydrolysis",  "PF00563", "EAL"),
    ("c-di-GMP effector",    "PF07238", "PilZ"),
    ("Quorum sensing (AHL)", "PF00765", "Autoind_synth"),
    ("Quorum sensing (AHL)", "PF00196", "GerE"),
]
# HD sits outside the panel: it counts as HD-GYP only after the motif filter.
DISK_ACCESSION = "PF01966"
DISK_NAME = "HD"
WINDOW = 100     # residues downstream of the HD envelope where GYP may fall
SHUFFLE = 200  # per-window controls

MATRIX = (r"polysaccharide biosynthesis|polysaccharide export|exopolysaccharide|"
          r"polysaccharide transporter|alginate|assembly protein")

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES
             if os.path.isdir(os.path.join(b, "15_functional_profile"))), None)
if DATA_DIR is None:
    DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir\n"
             "      Looked in:\n        " + "\n        ".join(DATA_DIR_CANDIDATES) +
             "\n      Or pass the data directory as an argument.")
print("Base:", DATA_DIR)

SUPP_DIR = os.path.join(DATA_DIR, "supplementary")
os.makedirs(SUPP_DIR, exist_ok=True)
T_GEN = os.path.join(SUPP_DIR, "biofilm_domains.tsv")
T_RES = os.path.join(SUPP_DIR, "biofilm_summary.tsv")

try:
    import numpy as np
except ImportError:
    sys.exit("ERROR: falta o numpy. pip3 install --user numpy")
try:
    from scipy.stats import mannwhitneyu
except ImportError:
    mannwhitneyu = None
    print("WARNING: no scipy; using the permutation test alone.")

if shutil.which("hmmsearch") is None:
    sys.exit("ERROR: hmmsearch is not on PATH. Activate the HMMER environment.")

# --------------------------------------------------------------------------
# 1. Genomes and proteomes
# --------------------------------------------------------------------------
S1 = os.path.join(SUPP_DIR, "Table_S1_genomes.tsv")
if not os.path.exists(S1):
    sys.exit("ERROR: could not find %s" % S1)
GENUS = []
with open(S1, encoding="utf-8") as f:
    for ln in csv.DictReader(f, delimiter="\t"):
        acc = (ln.get("Accession") or "").strip()
        phylum = (ln.get("Phylum") or "").strip()
        if acc and phylum in ("Xiabingiota", "Delongbacteria"):
            GENUS.append((acc, (ln.get("Genome") or "").strip(),
                        (ln.get("Species") or ln.get("Proposed name") or "").strip(),
                        phylum))
print("Genomes in Table_S1: %d (%d Xiabingiota, %d Delongbacteria)"
      % (len(GENUS), sum(1 for g in GENUS if g[3] == "Xiabingiota"),
         sum(1 for g in GENUS if g[3] == "Delongbacteria")))


def acha_faa(acc):
    base = acc.split(".")[0]
    for pad in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc,
                "**/%s*.faa" % base, "**/%s*.faa.gz" % base):
        h = glob.glob(os.path.join(DATA_DIR, pad), recursive=True)
        if h:
            return sorted(h, key=len)[0]
    return None


FAA = {}
for acc, _, _, _ in GENUS:
    p = acha_faa(acc)
    if p:
        FAA[acc] = p
print("Proteomas achados: %d de %d" % (len(FAA), len(GENUS)))
falt = [a for a, _, _, _ in GENUS if a not in FAA]
if falt:
    print("  NO proteome (left out):", ", ".join(falt[:6]),
          "..." if len(falt) > 6 else "")
if len(FAA) < 4:
    sys.exit("ERROR: too few proteomes to compare.")


def le_faa(p):
    """{id: sequence}, id up to the first space."""
    ab = gzip.open(p, "rt", errors="replace") if p.endswith(".gz") else open(p, errors="replace")
    d, k, buf = {}, None, []
    with ab as fh:
        for ln in fh:
            if ln.startswith(">"):
                if k:
                    d[k] = "".join(buf)
                k, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if k:
        d[k] = "".join(buf)
    return d


NPROT = {}
for a, p in FAA.items():
    n = 0
    ab = gzip.open(p, "rt", errors="replace") if p.endswith(".gz") else open(p, errors="replace")
    with ab as fh:
        for ln in fh:
            if ln.startswith(">"):
                n += 1
    NPROT[a] = n

# --------------------------------------------------------------------------
# 2. Extrair o painel do Pfam-A.hmm
# --------------------------------------------------------------------------
def acha_pfam():
    c = []
    for root in (DATA_DIR, os.path.dirname(DATA_DIR), os.path.expanduser("~")):
        if os.path.isdir(root):
            c += glob.glob(os.path.join(root, "**", "Pfam-A.hmm"), recursive=True)
    return sorted(c, key=len)[0] if c else None


PFAM = acha_pfam()
if PFAM is None:
    sys.exit("ERROR: could not find Pfam-A.hmm. Pass the right directory as an argument.")
print("Pfam:", PFAM)

ALL_GENOMES = PANEL + [("HD-GYP (filtered)", DISK_ACCESSION, DISK_NAME)]
WANTED = {a for _, a, _ in ALL_GENOMES}
TMPDIR = tempfile.mkdtemp(prefix="biofilme_")
PANEL = os.path.join(TMPDIR, "panel.hmm")
found = {}
with open(PFAM, errors="replace") as fh, open(PANEL, "w") as out:
    block, acc_b, nome_b = [], None, None
    for ln in fh:
        block.append(ln)
        if ln.startswith("NAME "):
            nome_b = ln.split(None, 1)[1].strip()
        elif ln.startswith("ACC "):
            acc_b = ln.split(None, 1)[1].strip().split(".")[0]
        elif ln.startswith("//"):
            if acc_b in WANTED:
                out.writelines(block)
                found[acc_b] = nome_b
            block, acc_b, nome_b = [], None, None

print("\nPanel checked against Pfam:")
for cat, acc, esperado in ALL_GENOMES:
    got = found.get(acc)
    if got is None:
        print("  %-10s %-16s *** could not find no Pfam ***" % (acc, esperado))
    elif got.upper() != esperado.upper():
        print("  %-10s expected %-16s found %-16s  <-- CHECK" % (acc, esperado, got))
    else:
        print("  %-10s %-16s ok   (%s)" % (acc, got, cat))
if not found:
    sys.exit("ERROR: no profile of the panel was extracted.")

# --------------------------------------------------------------------------
# 3. hmmsearch, with envelopes for the HD-GYP filter
# --------------------------------------------------------------------------
rng = np.random.RandomState(20261229)
print("\nRunning hmmsearch (%d profiles x %d proteomes)..." % (len(found), len(FAA)))
hits = {a: {} for a in found}          # accession -> {genome -> set(proteins)}
hdgyp = {}                               # genome -> set(HD proteins carrying GYP)
hd_obs_tot = hd_emb_tot = 0

for i, (acc, p) in enumerate(sorted(FAA.items()), 1):
    target, descomp = p, None
    if p.endswith(".gz"):
        descomp = os.path.join(TMPDIR, os.path.basename(p)[:-3])
        with gzip.open(p, "rt", errors="replace") as a_, open(descomp, "w") as b_:
            shutil.copyfileobj(a_, b_)
        target = descomp
    dom = os.path.join(TMPDIR, "out.dom")
    r = subprocess.run(["hmmsearch", "--cut_ga", "--noali", "-o", os.devnull,
                        "--domtblout", dom, PANEL, target],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    if r.returncode != 0:
        print("  WARNING: hmmsearch failed em %s (%s)"
              % (acc, r.stderr.decode(errors="replace")[:70]))
        if descomp:
            os.remove(descomp)
        continue

    hd_env = {}   # protein -> [(env_from, env_to), ...]
    with open(dom, errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            c = ln.split()
            if len(c) < 21:
                continue
            protein, qacc = c[0], c[4].split(".")[0]
            if qacc in hits:
                hits[qacc].setdefault(acc, set()).add(protein)
            if qacc == DISK_ACCESSION:
                hd_env.setdefault(protein, []).append((int(c[19]), int(c[20])))

    # GYP motif filter, with the shuffled control
    if hd_env:
        seqs = le_faa(p)
        com_gyp = set()
        for protein, envs in hd_env.items():
            s = seqs.get(protein, "")
            if not s:
                continue
            achou = False
            for a0, a1 in envs:
                jan = s[max(0, a0 - 1):min(len(s), a1 + WINDOW)]
                if "GYP" in jan:
                    achou = True
                arr = np.frombuffer(jan.encode(), dtype="S1")
                emb = 0
                for _ in range(SHUFFLE):
                    if b"GYP" in rng.permutation(arr).tobytes():
                        emb += 1
                hd_emb_tot += emb / float(SHUFFLE)
            if achou:
                com_gyp.add(protein)
        hdgyp[acc] = com_gyp
        hd_obs_tot += len(com_gyp)

    if descomp:
        os.remove(descomp)
    print("  %2d/%d  %s" % (i, len(FAA), acc))

print("\nHD-GYP: %d HD proteins with GYP in the %d aa window; "
      "esperado by chance em janelas embaralhadas: %.1f"
      % (hd_obs_tot, WINDOW, hd_emb_tot))
if hd_obs_tot and hd_emb_tot / max(hd_obs_tot, 1) > 0.3:
    print("  WARNING: chance explains more than 30%% of the cases. Do not report this line.")

# --------------------------------------------------------------------------
# 4. Matriz de biofilme
# --------------------------------------------------------------------------
matriz_n, tem_deg = {}, False
F_DEG = os.path.join(DATA_DIR, "15_functional_profile", "exported_degradation.tsv")
if os.path.exists(F_DEG):
    with open(F_DEG, errors="replace") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        cols = {c.lower(): c for c in (rd.fieldnames or [])}
        cg = cols.get("genome") or cols.get("accession") or cols.get("species")
        cd = cols.get("definition")
        if cg and cd:
            tem_deg = True
            for ln in rd:
                if re.search(MATRIX, str(ln[cd]), re.I):
                    k = str(ln[cg]).strip()
                    matriz_n[k] = matriz_n.get(k, 0) + 1
            print("\nBiofilm matrix: %d genomes with at least one gene" % len(matriz_n))
        else:
            print("\nWARNING: did not recognise the columns of exported_degradation.tsv")
else:
    print("\nWARNING: exported_degradation.tsv not found; part 3 is left out.")

# --------------------------------------------------------------------------
# 5. Per-genome table
# --------------------------------------------------------------------------
CATS = []
for cat, _, _ in PANEL:
    if cat not in CATS:
        CATS.append(cat)

rows = []
for acc, rot, esp, phylum in GENUS:
    if acc not in FAA:
        continue
    n = NPROT[acc]
    d = {"Accession": acc, "Genome": rot, "Species": esp, "Phylum": phylum, "Proteins": n}
    for cat in CATS:
        prots = set()
        for c2, a2, _ in PANEL:
            if c2 == cat:
                prots |= hits.get(a2, {}).get(acc, set())
        d[cat] = len(prots)
        d[cat + " per 1,000"] = round(len(prots) / n * 1000, 3)
    for _, a2, name in PANEL:
        d[name] = len(hits.get(a2, {}).get(acc, set()))
    d["HD (all)"] = len(hits.get(DISK_ACCESSION, {}).get(acc, set()))
    g = len(hdgyp.get(acc, ()))
    d["HD-GYP"] = g
    d["HD-GYP per 1,000"] = round(g / n * 1000, 3)
    if tem_deg:
        m = matriz_n.get(rot, matriz_n.get(acc, 0))
        d["Biofilm matrix"] = m
        d["Biofilm matrix per 1,000"] = round(m / n * 1000, 3)
    rows.append(d)

if rows:
    with open(T_GEN, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

# --------------------------------------------------------------------------
# 6. Testes
# --------------------------------------------------------------------------
def postos_medios(x):
    """Ranks with mid-ranks for ties. argsort(argsort(x)) will NOT do: it would
    give distinct ranks to equal values, and an all-tied vector would come out
    as perfect separation between the two groups, with p near zero."""
    x = np.asarray(x, float)
    order = np.argsort(x, kind="mergesort")
    r = np.empty(len(x), float)
    r[order] = np.arange(1, len(x) + 1, dtype=float)
    xs = x[order]
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[j + 1] == xs[i]:
            j += 1
        if j > i:
            r[order[i:j + 1]] = (i + j + 2) / 2.0
        i = j + 1
    return r


def mw_perm(a, b, reps=20000):
    a, b = np.asarray(a, float), np.asarray(b, float)
    n = len(a)
    postos = postos_medios(np.concatenate([a, b]))
    obs = abs(postos[:n].mean() - postos[n:].mean())
    cnt = 0
    for _ in range(reps):
        p = rng.permutation(postos)
        if abs(p[:n].mean() - p[n:].mean()) >= obs - 1e-12:
            cnt += 1
    return (cnt + 1) / (reps + 1.0)


XIABINGIOTA = [d for d in rows if d["Phylum"] == "Xiabingiota"]
FROM_ = [d for d in rows if d["Phylum"] == "Delongbacteria"]
res = []
if len(XIABINGIOTA) >= 3 and len(FROM_) >= 3:
    teto = mw_perm(list(range(len(XIABINGIOTA))), list(range(len(XIABINGIOTA), len(XIABINGIOTA) + len(FROM_))))
    print("\nSmallest p reachable with %d against %d, perfect separation: %.2g"
          % (len(XIABINGIOTA), len(FROM_), teto))

    targets = [(c + " per 1,000", c) for c in CATS]
    targets.append(("HD-GYP per 1,000", "HD-GYP (filtered)"))
    if tem_deg:
        targets.append(("Biofilm matrix per 1,000", "Biofilm matrix (EPS)"))
    targets += [(n, n + " (domain)") for _, _, n in PANEL]
    targets.append(("HD (all)", "HD all (NOT HD-GYP)"))

    vistos = set()
    for col, label in targets:
        if col in vistos or col not in rows[0]:
            continue
        vistos.add(col)
        a = [d[col] for d in XIABINGIOTA]
        b = [d[col] for d in FROM_]
        if max(a + b) == 0:
            res.append((label, col, 0, 0, None, None, "absent from both phyla"))
            continue
        pp = mw_perm(a, b)
        ps = None
        if mannwhitneyu is not None:
            try:
                ps = float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
            except ValueError:
                ps = None
        res.append((label, col, float(np.median(a)), float(np.median(b)), pp, ps, ""))

    com_p = sorted([(i, r[4]) for i, r in enumerate(res) if r[4] is not None],
                   key=lambda x: x[1])
    m, q, smallest = len(com_p), {}, 1.0
    for rank in range(m - 1, -1, -1):
        i, p = com_p[rank]
        smallest = min(smallest, p * m / (rank + 1))
        q[i] = min(smallest, 1.0)

    with open(T_RES, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Feature", "Xiabingiota median", "Delongbacteria median",
                    "p (permutation)", "p (SciPy)", "q (BH)", "Note"])
        for i, (rot, col, ma, mb, pp, ps, nota) in enumerate(res):
            w.writerow([rot, ma, mb,
                        "" if pp is None else round(pp, 5),
                        "" if ps is None else round(ps, 5),
                        "" if i not in q else round(q[i], 5), nota])

    print("\n%-26s %10s %10s %9s %9s %9s"
          % ("", "Xiabing.", "Delong.", "p perm", "p SciPy", "q BH"))
    discrep = 0
    for i, (rot, col, ma, mb, pp, ps, nota) in enumerate(res):
        if pp is None:
            print("%-26s %10s %10s   %s" % (rot[:26], "-", "-", nota)); continue
        if ps is not None and ps == ps and abs(pp - ps) > 0.05:
            discrep += 1
        print("%-26s %10.3f %10.3f %9.4f %9s %9.4f"
              % (rot[:26], ma, mb, pp,
                 "-" if ps is None or ps != ps else "%.4f" % ps,
                 q.get(i, float("nan"))))
    if discrep:
        print("\nWARNING: %d row(s) where the permutation and SciPy differ by more than "
              "0.05. Report none of them without finding out why." % discrep)

    # genome-by-genome values of the rows with q < 0.05, as raw counts
    sig = [(rot, col) for i, (rot, col, ma, mb, pp, ps, nt) in enumerate(res)
           if i in q and q[i] < 0.05]
    if sig:
        print("\nGenome by genome (raw counts) for the rows with q < 0.05:")
        brutas = []
        for rot, col in sig:
            cru = col.replace(" per 1,000", "")
            if cru in rows[0]:
                brutas.append((rot, cru))
        if brutas:
            print("  %-26s %-14s %s" % ("genome", "phylum",
                                        "  ".join("%-12s" % r[:12] for r, _ in brutas)))
            for d in sorted(rows, key=lambda z: (z["Phylum"], z["Genome"])):
                print("  %-26s %-14s %s"
                      % ((d["Species"] or d["Genome"])[:26], d["Phylum"][:14],
                         "  ".join("%-12s" % d[c] for _, c in brutas)))
else:
    print("\nToo few genomes in one of the phyla to test.")

shutil.rmtree(TMPDIR, ignore_errors=True)
print("\nPer genome : %s" % T_GEN)
if res:
    print("Summary    : %s" % T_RES)
print("\nREAD BEFORE CONCLUDING: a domain count is not a phenotype, and the two")
print("phyla share an environment, so equality between them is a possible result")
print("and does not refute the aggregate model. The 'HD all' row is in the table")
print("only to show that PF01966 does not discriminate: do not report it as c-di-GMP.")
print("\n=== TERMINADO: biofilme_cdigmp.py ===")
