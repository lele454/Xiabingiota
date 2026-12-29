#!/usr/bin/env python3
"""Final phylogeny of CAIWAD01 and JAJVIF01, under a model that lets each position
of the protein have its own amino-acid preference (LG+C60+F+G, via PMSF).

Uses the two alignments and the two trees that phylogeny_screen.py already
produced (directory 09_phylogeny). Downloads nothing.

Cutoffs, fixed before the run:
  1. a phylum stands if it is monophyletic with UFBoot at or above 95 and
     SH-aLRT at or above 80 in both trees;
  2. the sister phylum enters the text only if it is the same in both, with
     UFBoot at or above 95.

Output
  12_final_phylogeny/*_final.treefile, group_support.tsv, SUMMARY.txt

Note on rooting: the trees are unrooted. No outgroup is specified on the
IQ-TREE command line.

Usage
  python3 scripts/phylogeny_final.py --data-dir DIR

Safe to interrupt and restart: it resumes where it stopped.
"""
import argparse
import csv
import glob
import os
import re
import signal
import subprocess
import sys
import time

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_ROOT = str(_DATA.parent) if _DATA else ""
DATA_DIR = str(_DATA) if _DATA else ""
UFB, ALRT = 95, 80
PHYLA = ["CAIWAD01", "JAJVIF01"]
TREES = {"ribosomal": "ribossomais", "gtdb_bac120": "GTDB bac120"}
# groups the paper names below the phylum (GTDB R232 genera)
GROUPS = {
    "family of Nanshea and Xiabingia": "CAIWAD01 CAYFPS01 CAZMSD01 G963663545 "
                                       "JACKCN01 JAUIFJ01",
    "Enkiduiales": "CAZSPL01 CBDVBS01 CAYGZQ01 CAYLVL01 CBDUUJ01 CBDUXL01 "
                   "DASWIV01 JAPKYR01 JAUWTM01",
    "Enkiduiaceae": "CAYGZQ01 CAYLVL01 CBDUUJ01 CBDUXL01 DASWIV01 JAPKYR01 "
                    "JAUWTM01",
    "Enkiduia": "JAPKYR01",
    "Idupisca": "CAIWAD01"}


def find_iqtree():
    folders = [d for d in os.environ.get("PATH", "").split(os.pathsep) if d]
    for r in ("~/micromamba", "~/miniconda3", "~/anaconda3", "~/miniforge3",
              "~/mambaforge", "~/.local/share/mamba"):
        r = os.path.expanduser(r)
        folders += sorted(glob.glob(f"{r}/envs/*/bin")) + [f"{r}/bin"]
    for n in ("iqtree3", "iqtree2", "iqtree"):
        for d in dict.fromkeys(folders):
            c = os.path.join(d, n)
            if not (os.path.isfile(c) and os.access(c, os.X_OK)):
                continue
            try:
                p = subprocess.run([c, "--version"], stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, timeout=60)
            except (OSError, subprocess.TimeoutExpired):
                continue
            if re.search(r"version [23]\.", p.stdout):
                return c
    return None


def free_memory_gb():
    """GB livres agora"""
    with open("/proc/meminfo") as f:
        for l in f:
            if l.startswith("MemAvailable"):
                return int(l.split()[1]) / 1048576
    return 4.0


def read_fasta(path):
    d, k = {}, None
    with open(path) as f:
        for l in f:
            if l[0] == ">":
                k = l[1:].split()[0]
                d[k] = []
            elif k:
                d[k].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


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
        missing = " (memory? try a smaller --memory)" if p.returncode < 0 else ""
        sys.exit(f"ERROR in IQ-TREE{missing}: {m}\nVeja {folder}/{name}.log")


def build(iq, name, orig, out_dir, cpus, mem, classes):
    """1) a profile for each site, on the old tree; 2) the new tree."""
    al = read_fasta(os.path.join(orig, name + ".faa"))
    modelo = f"LG+C{classes}+F+G"
    # alignment, guide tree or model changed: start from scratch
    with open(os.path.join(orig, name + ".treefile")) as f:
        guia = f.read()
    stamp = (modelo + "\n" + guia + "\n"
             + "".join(f">{k}\n{s}\n" for k, s in al.items()))
    m = os.path.join(out_dir, name + ".input")
    if not os.path.exists(m) or open(m).read() != stamp:
        for c in glob.glob(glob.escape(os.path.join(out_dir, name)) + "[._]*"):
            os.remove(c)
        with open(os.path.join(out_dir, name + ".faa"), "w") as f:
            f.write("".join(f">{k}\n{s}\n" for k, s in al.items()))
        with open(os.path.join(out_dir, name + ".guide.nwk"), "w") as f:
            f.write(guia)
        with open(m, "w") as f:
            f.write(stamp)
    L = len(next(iter(al.values())))
    print(f"  {TREES[name]}: {len(al)} species, {L} posicoes", flush=True)
    com = [iq, "-s", name + ".faa", "-m", modelo, "-T", str(cpus), "--seed", "1",
           "--quiet"]
    # without a limit it would need about species x sites x classes x 4 x 20 x 8 bytes
    precisa = len(al) * L * classes * 640 / 1e9
    lim = ["-mem", f"{mem}G"] if precisa > mem else []
    run_iqtree(com + ["-ft", name + ".guide.nwk", "-n", "0", "--prefix",
                    name + "_profile"] + lim, out_dir, name + "_profile",
             name + "_profile.iqtree", "step 1, profiles")
    run_iqtree(com + ["-fs", name + "_profile.sitefreq", "-B", "1000", "--alrt",
                    "1000", "--prefix", name + "_final"], out_dir, name + "_final",
             name + "_final.iqtree", "step 2, tree")
    with open(os.path.join(out_dir, name + "_final.treefile")) as f:
        t = f.read()
    # sequences whose amino-acid composition is outside the expected
    comp = ""
    with open(os.path.join(out_dir, name + "_final.log"), errors="replace") as f:
        for l in f:
            x = re.search(r"(\d+) sequences failed composition", l)
            if x:
                comp = x.group(1)
    return t, comp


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


def score_clades(R, all_items, P):
    """Is group P monophyletic? with what support? and who is the sister?"""
    P = frozenset(P) & all_items
    r = dict(n=len(P), monophyletic=False, alrt=0, ufb=0, neighbour=None, viz_ufb=0)
    if len(P) < 2:
        r["unico"] = None
        return r
    sides = [(x, a, u) for g, a, u in R for x in (g, all_items - g)
             if a is not None]
    for x, a, u in sides:
        if x == P:
            r.update(monophyletic=True, alrt=a, ufb=u)
            break
    if r["unico"]:
        largest = [(len(x), x, u) for x, a, u in sides if P < x]
        if largest:
            _, x, u = min(largest, key=lambda z: z[0])
            r.update(neighbour=x - P, viz_ufb=u)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DATA_DIR)
    ap.add_argument("--cpus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--memoria", type=int, help="limite em GB (padrao: 70%% da "
                    "memoria livre)")
    ap.add_argument("--classes", type=int, default=60, choices=(10, 20, 40, 60))
    a = ap.parse_args()

    def stop(*_):                     # closing the terminal should stop IQ-TREE too
        raise KeyboardInterrupt
    for s in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(s, stop)
    orig = os.path.join(a.base, "09_phylogeny")
    for n in [k + e for k in TREES for e in (".faa", ".treefile")] + ["taxa.tsv"]:
        if not os.path.exists(os.path.join(orig, n)):
            sys.exit(f"ERROR: could not find {orig}/{n} (is the data directory set?)")
    iq = find_iqtree()
    if not iq:
        sys.exit("ERROR: could not find o iqtree 2 ou 3.\nInstale: micromamba create "
                 "-y -n arvore_ok -c conda-forge -c bioconda iqtree")
    mem = a.memoria or max(2, int(0.7 * free_memory_gb()))
    out_dir = os.path.join(a.base, "12_final_phylogeny")
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(orig, "taxa.tsv"), encoding="utf-8") as f:
        info = {l["tip"]: l for l in csv.DictReader(f, delimiter="\t")}

    print(f"[1/2] Trees under LG+C{a.classes}+F+G (PMSF), {a.cpus} threads, ate "
          f"{mem} GB de memoria. may take many hours.", flush=True)
    R, all_items, comp = {}, {}, {}
    for k in TREES:
        t, comp[k] = build(iq, k, orig, out_dir, a.cpus, mem, a.classes)
        R[k] = branches(t)
        all_items[k] = max((g for g, _, _ in R[k]), key=len)
        x = [g for g in all_items[k] if g not in info]
        if x:
            sys.exit(f"ERROR: species outside taxa.tsv: {x[:5]}")

    print("[2/2] Avaliacao", flush=True)
    target = {p: [g for g in info if info[g]["phylum"] == p] for p in PHYLA}
    for n, gs in GROUPS.items():
        target[n] = [g for g in info if info[g]["phylum"] in PHYLA
                   and info[g]["species"].split()[0] in gs.split()]
    A = {(n, k): score_clades(R[k], all_items[k], target[n]) for n in target for k in TREES}
    rows = [["group", "tree", "n_species", "monophyletic", "SH_aLRT", "UFBoot",
               "sister_phyla", "sister_UFBoot"]]
    neighbour = {}
    for (n, k), r in A.items():
        v = sorted({info[g]["phylum"] for g in r["viz"]}) if r["viz"] else []
        neighbour[n, k] = v
        rows.append([n, k, r["n"], {True: "yes", False: "no", None: "NA"}[
            r["unico"]], r["alrt"], r["ufb"], ",".join(v), r["viz_ufb"]])
    with open(os.path.join(out_dir, "group_support.tsv"), "w", newline="",
              encoding="utf-8") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)

    T = ["=== SUMMARY ===",
         f"Modelo LG+C{a.classes}+F+G by PMSF, 1000 UFBoot, 1000 SH-aLRT"]
    for k in TREES:
        T.append(f"{TREES[k]}: {len(all_items[k])} species | composition outside the "
                 f"esperado: {comp[k] or 'not reported'}")
    ok = []
    for n in target:
        T.append(("\n" if n in PHYLA else "") + n)
        bom = []
        for k in TREES:
            r = A[n, k]
            if r["unico"] is None:
                T.append(f"  {TREES[k]:<12} {r['n']} species: cannot be tested")
                bom.append(False)
                continue
            bom.append(r["unico"] and r["ufb"] >= UFB and r["alrt"] >= ALRT)
            s = (f"  {TREES[k]:<12} {r['n']} species | "
                 + (f"monophyletic | UFBoot {r['ufb']:g} | SH-aLRT {r['alrt']:g}"
                    if r["unico"] else "is not monophyletic"))
            if n in PHYLA and neighbour[n, k]:
                v = neighbour[n, k]
                s += (f" | neighbour: {', '.join(v[:4])}"
                      + (f" and {len(v) - 4}" if len(v) > 4 else "")
                      + f" (UFBoot {r['viz_ufb']:g})")
            T.append(s)
        T.append(f"  -> {'PASSES' if all(bom) else 'does not pass'}")
        if n in PHYLA:
            if all(bom):
                ok.append(n)
            v = [neighbour[n, k] for k in TREES]
            f = v[0] and v[0] == v[1] and all(
                A[n, k]["viz_ufb"] >= UFB for k in TREES)
            T.append("  neighbour: " + (f"{', '.join(v[0])}, pode entrar no texto"
                                      if f else "open"))
    T += [f"\nVEREDITO: {len(ok)} de {len(PHYLA)} phyla pass"
          + (f" ({', '.join(ok)})" if ok else "")]
    T = "\n".join(T)
    with open(os.path.join(out_dir, "SUMMARY.txt"), "w", encoding="utf-8") as f:
        f.write(T + "\n")
    print("\n" + T + f"\n\nSaida: {out_dir}\n=== TERMINADO: arvore_final.py ===")


if __name__ == "__main__":
    main()
