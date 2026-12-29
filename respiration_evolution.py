#!/usr/bin/env python3
"""How has the respiratory chain changed within Xiabingiota (CAIWAD01)?

1. Searches for each complete complex (not a single gene) in the 11 CAIWAD01
   genomes, in the sister phylum UBA4055 and in the other genomes of the tree.
2. Reconstructs gains and losses within the phylum by parsimony, on both trees
   (ribosomal and GTDB) and under two costs (gain = loss; gain = twice a loss).
   A change has a clear direction only when it is the sole solution in all four
   cases.
3. Builds a tree of each changed complex's main enzyme and checks whether it
   agrees: a loss requires a single origin for the copies that remain, a gain
   requires the new copies to form a group of their own.

Cutoffs, fixed before the run:
  only changes seen in 2 or more genomes and confirmed by the enzyme tree
  (UFBoot at or above 95) count. 3 or more: the rewiring is the paper's story;
  1 or 2: a descriptive paper; none: taxonomy and metabolism only.

Usage
  python3 scripts/respiration_evolution.py --data-dir DIR

Safe to interrupt and restart: it resumes where it stopped.
"""
import argparse
import csv
import glob
import json
import os
import re
import signal
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_ROOT = str(_DATA.parent) if _DATA else ""
DATA_DIR = str(_DATA) if _DATA else ""
PHYLUM, SISTER = "CAIWAD01", "UBA4055"
UFB, UFB_ESPECIES, MIN_GENOMAS = 95, 90, 2
STRONG, WEAK = 0.6, 0.4                # fraction of the KOfam threshold
MODEL = "LG+F+R4"
n5 = lambda a, b: ["K%05d" % i for i in range(a, b)]
# name: (subunits, minimum for "present", KOs of the main enzyme, control)
# each subunit is a list of equivalent KOs
TRAITS = {
    "complex I": ([[k] + (["K13378"] if i in (2, 3) else [])
                   + (["K13380"] if i in (1, 2, 3) else [])
                   for i, k in enumerate(n5(330, 344))], 10,
                  ["K00333", "K13378", "K13380"], 0),
    "Rnf complex": ([[k] for k in n5(3612, 3618)], 5, ["K03615"], 0),
    "bd oxidase": ([["K00425"], ["K00426"]], 2, ["K00425"], 0),
    "A/B-type haem-copper oxidase": (
        [["K02274", "K02298", "K02827"], ["K02275", "K02297", "K02826"]], 2,
        ["K02274", "K02298", "K02827"], 0),
    "cbb3 oxidase": ([["K00404", "K15862"], ["K00405", "K15862"]], 2,
                     ["K00404", "K15862"], 0),
    "[FeFe] hydrogenase": ([["K18332", "K00533"]], 1, ["K18332", "K00533"], 0),
    "N2O reductase (nosZ)": ([["K00376"]], 1, ["K00376"], 0),
    "ammonifying nitrite reductase (nrfA)": ([["K03385"]], 1, ["K03385"], 0),
    "cd1 nitrite reductase (nirS)": ([["K15864"]], 1, ["K15864"], 0),
    "Cu nitrite reductase (nirK)": ([["K00368"]], 1, ["K00368"], 0),
    "sulfide:quinone oxidoreductase (sqr)": ([["K17218"]], 1, ["K17218"], 0),
    "thiosulfate/polysulfide reductase (phsA)": ([["K08352"]], 1, ["K08352"], 0),
    "acetate kinase (ackA)": ([["K00925"]], 1, ["K00925"], 0),
    "flagellum (control)": ([["K02400"], ["K02409"]], 2, ["K02400"], 1),
    "RNA polymerase rpoB (control)": ([["K03043"]], 1, ["K03043"], 1)}
# look-alikes that would steal the place if they did not compete
COMPETING_KOS = ("K04561 K00336 K03934 K00123 K00370 K02567 K08351 K00184 K17219 "
          "K03885 K05301").split()


def find_exe(names, teste, pattern=""):
    folders = [d for d in os.environ.get("PATH", "").split(os.pathsep) if d]
    for r in ("~/micromamba", "~/miniconda3", "~/anaconda3", "~/miniforge3",
              "~/mambaforge", "~/.local/share/mamba"):
        r = os.path.expanduser(r)
        folders += sorted(glob.glob(f"{r}/envs/*/bin")) + [f"{r}/bin"]
    for n in names:
        for d in dict.fromkeys(folders):
            c = os.path.join(d, n)
            if not (os.path.isfile(c) and os.access(c, os.X_OK)):
                continue
            try:
                p = subprocess.run([c, teste], stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, timeout=60)
            except (OSError, subprocess.TimeoutExpired):
                continue
            if p.returncode == 0 and re.search(pattern, p.stdout):
                return c
    return None


def run(cmd):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True)
    if p.returncode:
        sys.exit(f"ERROR in {os.path.basename(cmd[0])}: {p.stderr[-400:]}")
    return p.stdout


def find_kofam(dado):
    for c in [dado, "~/db/kofam", "~/db/kofamscan", "~/kofam",
              "~/databases/kofam"]:
        for d in ([os.path.expanduser(c), os.path.join(os.path.expanduser(c),
                                                       "db")] if c else []):
            if os.path.isdir(d + "/profiles") and os.path.exists(d + "/ko_list"):
                return d
    sys.exit("ERROR: KOfam not found. give it with --kofam DIR")


def read_seqs(path):
    """sequencias, in file order"""
    L = []
    with open(path) as f:
        for l in f:
            if l[0] == ">":
                L.append([])
            elif L:
                L[-1].append(l.strip())
    return ["".join(v).replace("*", "").upper() for v in L]


def run_iqtree(cmd, folder, name, end, text):
    """Run IQ-TREE showing its progress; `done_file` exists only when finished."""
    if os.path.exists(os.path.join(folder, end)):
        print(f"    {text}: already done", flush=True)
        return
    t0 = time.time()
    err = os.path.join(folder, name + ".stderr")
    with open(err, "w") as e:
        p = subprocess.Popen(cmd, cwd=folder, stdout=subprocess.DEVNULL, stderr=e)
        try:
            while p.poll() is None:
                time.sleep(5)
                u = ""
                try:
                    with open(os.path.join(folder, name + ".log"),
                              errors="replace") as f:
                        u = ([l.strip() for l in f if l.strip()] or [""])[-1]
                except OSError:
                    pass
                print(f"\r    {text}: {(time.time() - t0) / 60:.0f} min | "
                      f"{u[:55]:<55}", end="", flush=True)
        except KeyboardInterrupt:
            p.terminate()
            p.wait()
            sys.exit("\nInterrompido. run it again to carry on.")
    print()
    if p.returncode or not os.path.exists(os.path.join(folder, end)):
        with open(err) as e:
            m = e.read()[-400:]
        missing = " (faltou memoria?)" if p.returncode < 0 else ""
        sys.exit(f"ERROR in IQ-TREE{missing}: {m}\nVeja {folder}/{name}.log")


def branches(t):
    """(tips, SH-aLRT, UFBoot) of every internal branch."""
    out, stack, i = [], [], 0
    t = t.strip().rstrip(";")
    while i < len(t):
        if t[i] == "(":
            stack.append(set())
            i += 1
            continue
        if t[i] == ",":
            i += 1
            continue
        fecha = t[i] == ")"
        i += fecha
        m = re.match(r"([^,():]*)(:[^,()]*)?", t[i:])
        i += m.end()
        if fecha:
            g = stack.pop()
            s = re.match(r"([\d.]+)/([\d.]+)$", m.group(1))
            out.append((frozenset(g), float(s.group(1)) if s else None,
                        float(s.group(2)) if s else None))
        else:
            g = {m.group(1)}
        if stack:
            stack[-1] |= g
    return out


def search_profiles(kos, lim, kofam, hs, faa, tmp, cpus):
    """Every hit: {protein: [(ratio, ko)]}, best to worst."""
    H = defaultdict(list)

    def one_profile(k):
        tb = os.path.join(tmp, k + ".tbl")
        run([hs, "--cpu", "1", "-E", "1e-5", "--tblout", tb, "-o", os.devnull,
               f"{kofam}/profiles/{k}.hmm", faa])
        L = []
        with open(tb) as f:
            for l in f:
                if l[0] != "#":
                    c = l.split()
                    b = float(c[8] if lim[k][1] == "domain" else c[5])
                    if b / lim[k][0] >= WEAK:
                        L.append((c[0], b / lim[k][0]))
        os.remove(tb)
        return k, L
    with ThreadPoolExecutor(cpus) as ex:
        for i, (k, L) in enumerate(ex.map(one_profile, kos), 1):
            for p, r in L:
                H[p].append([r, k])
            print(f"\r  {i}/{len(kos)} profiles", end="", flush=True)
    print()
    return {p: max(v) for p, v in H.items()}


def build_tree(R, inside):
    """A tree rooted on CAIWAD01 and UBA4055 alone: {node: [children]}. Poorly
    supported branches become polytomies."""
    all_items = max((g for g, _, _ in R), key=len)
    X = frozenset(inside) & all_items
    nos = {X}
    for g, _, u in R:
        for x in (g, all_items - g):
            if x and x <= X and u is not None and u >= UFB_ESPECIES:
                nos.add(x)
    for p in (PHYLUM, SISTER):            # both phyla are monophyletic
        nos.add(frozenset(g for g in X if inside[g] == p))
    nos |= {frozenset([g]) for g in X}
    L = sorted(nos, key=len)
    F = defaultdict(list)
    for i, x in enumerate(L[:-1]):
        F[next(y for y in L[i + 1:] if x < y)].append(x)
    return X, F


def parsimony(root, F, est, gain, loss):
    """The states each node can take across ALL the best solutions."""
    inf = float("inf")
    c = [[0, gain], [loss, 0]]       # c[from][to]
    B, C = {}, {}

    def up_pass(n):
        if n not in F:
            e = est.get(next(iter(n)))
            B[n] = [0 if e in (0, None) else inf, 0 if e in (1, None) else inf]
            return
        for f in F[n]:
            up_pass(f)
        B[n] = [sum(min(c[s][t] + B[f][t] for t in (0, 1)) for f in F[n])
                for s in (0, 1)]

    def down_pass(n):
        for f in F.get(n, []):
            C[f] = [min(c[s][t] + C[n][s] + B[n][s]
                        - min(c[s][u] + B[f][u] for u in (0, 1))
                        for s in (0, 1) if B[n][s] < inf) for t in (0, 1)]
            down_pass(f)
    up_pass(root)
    C[root] = [0, 0]
    down_pass(root)
    m = min(B[root])
    return {n: {t for t in (0, 1) if B[n][t] + C[n][t] <= m + 1e-9} for n in B}


def changes(trees, est):
    """{(group that changed, "gain"/"loss")}, only those unique across all four cases."""
    casos = []
    for X, F in trees:
        for g, p in ((1, 1), (2, 1)):
            S = parsimony(X, F, est, g, p)
            casos.append({(f, "gain" if S[f] == {1} else "loss")
                          for n in F for f in F[n]
                          if len(S[n]) == len(S[f]) == 1 and S[n] != S[f]})
    return set.intersection(*casos), set.union(*casos)


def enzyme_tree(name, kos, seqs, kofam, ha, iq, folder, cpus):
    """Align against the KOfam profile and build the tree."""
    f = "".join(f">{k}\n{s}\n" for k, s in sorted(seqs.items()))
    stamp = MODEL + "\n" + f
    m = os.path.join(folder, name + ".input")
    if not os.path.exists(m) or open(m).read() != stamp:
        for c in glob.glob(glob.escape(os.path.join(folder, name)) + ".*"):
            os.remove(c)
        cru = os.path.join(folder, name + ".faa")
        with open(cru, "w") as o:
            o.write(f)
        al, g = {}, None
        for l in run([ha, "--trim", "--amino", "--outformat", "A2M",
                        f"{kofam}/profiles/{kos[0]}.hmm", cru]).splitlines():
            if l.startswith(">"):
                g = l[1:].split()[0]
                al[g] = ""
            else:
                al[g] += re.sub(r"[a-z.\s]", "", l)
        L = len(next(iter(al.values())))
        col = [i for i in range(L)
               if sum(s[i] in "-X" for s in al.values()) <= 0.5 * len(al)]
        with open(os.path.join(folder, name + ".aln"), "w") as o:
            for k, s in al.items():
                o.write(f">{k}\n{''.join(s[i] for i in col)}\n")
        with open(m, "w") as o:
            o.write(stamp)
    run_iqtree([iq, "-s", name + ".aln", "-m", MODEL, "-B", "1000", "--alrt",
              "1000", "-T", str(cpus), "--seed", "1", "--prefix", name,
              "--quiet"], folder, name, name + ".iqtree", name)
    with open(os.path.join(folder, name + ".treefile")) as o:
        return branches(o.read())


def confirm(R, kind, clade, est, phylum):
    """Does the enzyme tree agree with the change? Returns (yes, explanation)."""
    all_items = max((g for g, _, _ in R), key=len)
    gen = lambda x: {k.split("__")[0] for k in x}
    tem = {g for g, e in est.items() if e == 1 and phylum[g] == PHYLUM}
    target = tem & clade if kind == "gain" else tem
    pode = target if kind == "gain" else tem | {g for g in phylum if phylum[g] == SISTER}
    if len(target) < 2:
        return False, "fewer than 2 copies to test"
    good = [x for g, _, u in R if u is not None and u >= UFB
            for x in (g, all_items - g) if gen(x) <= pode and target <= gen(x)]
    # what sits immediately beside the group
    def side(x):
        c = [y for g, _, u in R if u is not None and u >= UFB
             for y in (g, all_items - g) if x < y]
        if not c:
            return "no supported neighbour"
        v = Counter(phylum[g] for g in gen(min(c, key=len) - x)).most_common(3)
        return "neighbour: " + ", ".join(p for p, _ in v)
    if good:
        return True, "single origin; " + side(min(good, key=len))
    return False, "the copies do not form a supported monophyletic group"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DATA_DIR)
    ap.add_argument("--kofam")
    ap.add_argument("--cpus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    a = ap.parse_args()

    def stop(*_):
        raise KeyboardInterrupt
    for s in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(s, stop)
    fil = os.path.join(a.base, "09_phylogeny")
    for n in ("taxa.tsv", "ribosomal.treefile", "gtdb_bac120.treefile"):
        if not os.path.exists(os.path.join(fil, n)):
            sys.exit(f"ERROR: could not find {fil}/{n} (is the data directory set?)")
    hs, ha = find_exe(["hmmsearch"], "-h"), find_exe(["hmmalign"], "-h")
    iq = find_exe(["iqtree3", "iqtree2", "iqtree"], "--version",
                   r"version [23]\.")
    if not all((hs, ha, iq)):
        sys.exit(f"ERROR: hmmsearch: {hs} | hmmalign: {ha} | iqtree 2 ou 3: {iq}\n"
                 "Instale: micromamba create -y -n arvore_ok -c conda-forge -c "
                 "bioconda iqtree hmmer")
    kofam = find_kofam(a.kofam)
    out_dir = os.path.join(a.base, "14_respiration_evolution")
    folder = os.path.join(out_dir, "gene_trees")
    os.makedirs(folder, exist_ok=True)

    esp, phylum = {}, {}
    with open(os.path.join(fil, "taxa.tsv"), encoding="utf-8") as f:
        for l in csv.DictReader(f, delimiter="\t"):
            phylum[l["tip"]], esp[l["tip"]] = l["phylum"], l["species"]
    # more sister-phylum genomes, from compare_sisters.py (where they exist)
    extra = os.path.join(a.base, "05_sister_comparison", "sister_traits.tsv")
    mais = []
    if os.path.exists(extra):
        with open(extra, encoding="utf-8") as f:
            for l in csv.DictReader(f, delimiter="\t"):
                g = l.get("accession")
                if g and l.get("phylum") == SISTER and g not in phylum:
                    phylum[g], esp[g] = SISTER, l.get("species") or g
                    mais.append(g)
    faa, without = {}, []
    for g in phylum:
        c = next((x for x in (os.path.join(a.base, "03_proteins", g + ".faa"),
                              os.path.join(fil, "proteins", g + ".faa"))
                  if os.path.exists(x)), None)
        if c:
            faa[g] = c
        else:
            without.append(g)
    phylum = {g: p for g, p in phylum.items() if g in faa}
    n = Counter(phylum.values())
    print(f"{len(faa)} genomes: {PHYLUM} {n[PHYLUM]}, {SISTER} {n[SISTER]}, other "
          f"{len(faa) - n[PHYLUM] - n[SISTER]}"
          + (f" | no proteins: {len(without)}" if without else ""), flush=True)
    if n[PHYLUM] < 8 or n[SISTER] < 2:
        sys.exit("ERROR: too few genomes.")

    lim, definitions = {}, {}
    with open(os.path.join(kofam, "ko_list"), encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            definitions[r["knum"]] = r["definition"]
            try:
                if float(r["threshold"]) > 0:
                    lim[r["knum"]] = (float(r["threshold"]), r["score_type"])
            except ValueError:
                pass
    used = list(dict.fromkeys([k for t in TRAITS.values() for s in t[0] for k in s]
                             + COMPETING_KOS))
    missing = [k for k in used if k not in lim
             or not os.path.exists(f"{kofam}/profiles/{k}.hmm")]
    used = [k for k in used if k not in missing]

    print("[1/4] Searching for the complexes (several minutes)", flush=True)
    cache = os.path.join(out_dir, "hits.json")
    key = [sorted(used), sorted(faa), WEAK]
    mel = None
    if os.path.exists(cache):
        with open(cache) as f:
            d = json.load(f)
        if d["key"] == key:
            mel = d["mel"]
            print("  already done")
    seq = {}
    for g, c in faa.items():
        for i, s in enumerate(read_seqs(c)):
            seq[f"{g}__{i}"] = s
    if mel is None:
        with tempfile.TemporaryDirectory(prefix="evolui_",
                                         dir=os.path.expanduser("~")) as tmp:
            tudo = os.path.join(tmp, "all.faa")
            with open(tudo, "w") as f:
                f.writelines(f">{k}\n{s}\n" for k, s in seq.items() if s)
            mel = search_profiles(used, lim, kofam, hs, tudo, tmp, a.cpus)
        with open(cache + ".tmp", "w") as f:
            json.dump({"key": key, "mel": mel}, f)
        os.replace(cache + ".tmp", cache)
    M = defaultdict(lambda: defaultdict(float))
    for p, (r, k) in mel.items():
        g = p.split("__")[0]
        M[g][k] = max(M[g][k], r)

    # state of each complex: 1 present, 0 absent, None uncertain
    E, N = {}, {}
    for t, (sub, minimum, _, _) in TRAITS.items():
        E[t], N[t] = {}, {}
        for g in phylum:
            v = [max([M[g][k] for k in s] or [0]) for s in sub]
            f, w = sum(x >= STRONG for x in v), sum(x >= WEAK for x in v)
            N[t][g] = f"{f}/{len(sub)}"
            metade = len(sub) > 3 and w >= len(sub) / 2
            E[t][g] = (1 if f >= minimum else
                       None if w >= minimum or metade else 0)

    print("[2/4] Ganhos e perdas", flush=True)
    inside = {g: p for g, p in phylum.items() if p in (PHYLUM, SISTER)}
    arv = []
    for k in ("ribosomal", "gtdb_bac120"):
        with open(os.path.join(fil, k + ".treefile")) as f:
            X, F = build_tree(branches(f.read()), inside)
        # sisters outside the tree enter as a polytomy of their own phylum
        new = [g for g in mais if g in phylum and g not in X]
        if new:
            irm = frozenset(g for g in X if inside[g] == SISTER)
            I2 = irm | frozenset(new)
            F[I2] = F.pop(irm, [irm]) + [frozenset([g]) for g in new]
            X2 = X | frozenset(new)
            F[X2] = [I2 if x == irm else x for x in F.pop(X)]
            X = X2
        arv.append((X, dict(F)))
    todoF = frozenset(g for g in arv[0][0] if inside[g] == PHYLUM)
    ev, stem, unclear = [], [], []
    for t in TRAITS:
        certain, all_items = changes(arv, E[t])
        for x, kind in sorted(certain, key=lambda z: -len(z[0])):
            if x == todoF:
                stem.append((t, kind))
            elif x < todoF:
                e = 1 if kind == "gain" else 0
                ev.append(dict(t=t, x=x, kind=kind,
                               n=sum(E[t][g] == e for g in x)))
        certos = {x for x, _ in certain}
        if any(x < todoF and x not in certos for x, _ in all_items):
            unclear.append(t)

    print("[3/4] Trees of the enzymes that changed", flush=True)
    for t in dict.fromkeys(e["t"] for e in ev if e["n"] >= MIN_GENOMAS):
        kos = [k for k in TRAITS[t][2] if k in used]
        by = defaultdict(list)
        for p, (r, k) in mel.items():
            if k in kos and r >= STRONG:
                by[p.split("__")[0]].append((r, p))
        S = {}
        for g, L in by.items():       # in the other phyla, the best copy only
            for _, p in (L if phylum[g] in inside.values() else [max(L)]):
                S[p] = seq[p]
        name = re.sub(r"[^A-Za-z0-9]+", "_", t).strip("_")
        R = (enzyme_tree(name, kos, S, kofam, ha, iq, folder, a.cpus)
             if len(S) >= 8 else None)
        for e in ev:
            if e["t"] == t and e["n"] >= MIN_GENOMAS:
                e["ok"], e["by"] = (confirm(R, e["tipo"], e["x"], E[t], phylum)
                                     if R else (False, f"so {len(S)} copies"))

    print("[4/4] Tables", flush=True)
    order = sorted(todoF, key=lambda g: (
        [-len(x) for x in sorted((x for x in arv[1][1] if g in x), key=len,
                                 reverse=True)], esp[g]))
    order += sorted(g for g in phylum if phylum[g] == SISTER)
    txt = {1: "present", 0: "absent", None: "uncertain"}
    with open(os.path.join(out_dir, "complex_presence.tsv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["genome", "phylum", "species"] + [
            x for t in TRAITS for x in (t, t + " subunits")])
        for g in order:
            w.writerow([g, phylum[g], esp[g]] + [x for t in TRAITS for x in
                                              (txt[E[t][g]], N[t][g])])
    with open(os.path.join(out_dir, "events.tsv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["trait", "change", "genomes_showing_it", "clade_size",
                    "clade", "confirmed_by_enzyme_tree", "detail"])
        for e in ev:
            w.writerow([e["t"], e["tipo"], e["n"], len(e["x"]),
                        ",".join(sorted(e["x"])),
                        {True: "yes", False: "no"}.get(e.get("ok"), "not tested"),
                        e.get("by", "seen in one genome")])

    T = ["=== SUMMARY ===",
         f"{PHYLUM}: {n[PHYLUM]} genomes | {SISTER} (sister): {n[SISTER]} | other: "
         f"{len(faa) - n[PHYLUM] - n[SISTER]}"]
    if missing:
        T.append("Profiles absent from KOfam: " + ", ".join(
            f"{k} ({definitions.get(k, '?')[:40]})" for k in missing))
    T.append(f"\nEstados em {PHYLUM}, in tree order (1 yes, 0 no, ? uncertain):")
    cai = [g for g in order if phylum[g] == PHYLUM]
    for i, g in enumerate(cai, 1):
        T.append(f"  {i:>2} {g} {esp[g]}")
    T.append(f"\n  {'':<41}" + " ".join(f"{i:>2}" for i in range(1, len(cai) + 1))
             + "  sister")
    s = {1: "1", 0: "0", None: "?"}
    for t in TRAITS:
        ir = [E[t][g] for g in phylum if phylum[g] == SISTER]
        T.append(f"  {t:<41}" + " ".join(f"{s[E[t][g]]:>2}" for g in cai)
                 + f"  {ir.count(1)}/{len(ir)}")
    cont = [f"{esp[g]} {N['complex I'][g]}" for g in cai]
    T.append("\nSubunidades do complexo I: " + "; ".join(cont))
    T.append("\nChanges with a clear direction within the phylum:")
    pt = {"gain": "GAIN", "loss": "LOSS"}
    for e in ev:
        q = ", ".join(sorted({esp[g].split()[0] for g in e["x"]}))
        T.append(f"  {pt[e['tipo']]} {e['t']} | {e['n']} genomes of {len(e['x'])} "
                 f"no ramo ({q})")
        T.append("     " + ("one genome only: does not count" if "ok" not in e else
                            ("CONFIRMED: " if e["ok"] else "not confirmed: ")
                            + e["by"]))
    if not ev:
        T.append("  none")
    if stem:
        T.append("At the base of the phylum (these do not count): " + "; ".join(
            f"{pt[x]} {t}" for t, x in stem))
    if unclear:
        T.append("Changed, but with no clear direction on some branches: "
                 + "; ".join(unclear))
    bom = [e for e in ev if e.get("ok") and not TRAITS[e["t"]][3]]
    mau = [e["t"] for e in ev if TRAITS[e["t"]][3]]
    T.append("Controles: " + ("ALERT, mudaram: " + ", ".join(mau) if mau
                              else "no change, as expected"))
    k = len(bom)
    T += [f"\nChanges that count: {k}",
          "VERDICT: " + ("REWIRING IS THE STORY" if k >= 3 else
                          "DESCRIPTIVE PAPER" if k else
                          "TAXONOMY AND METABOLISM ONLY")]
    T = "\n".join(T)
    with open(os.path.join(out_dir, "SUMMARY.txt"), "w", encoding="utf-8") as f:
        f.write(T + "\n")
    print("\n" + T + f"\n\nSaida: {out_dir}\n"
          "=== TERMINADO: evolui_respiracao.py ===")


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        sys.exit("\nInterrompido. run it again to carry on.")
