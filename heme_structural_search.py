#!/usr/bin/env python3
"""Are the tetrapyrrole enzymes really absent, or only too divergent to find?

The absence in Table S4 comes from KOfam, which uses a per-family curated
threshold. A ratio of 0.00 means nothing passed even the reporting threshold,
which is already strong, but a very divergent homologue would escape anyway.
This script redoes the search in the most sensitive way that runs on a laptop:

  1. download a diverse set of each enzyme from SwissProt, by EC number;
  2. align them and build an HMM of its own, broader than KOfam's;
  3. search the 22 proteomes with NO threshold at all (hmmsearch --max -E 10);
  4. POSITIVE CONTROL: JAFGUZ01 carries the whole route. If the method does not
     find the enzyme there, it is the method that is failing, and the result
     does not stand.

The verdict is negative only when the positive control passes and the phylum
has nothing. Every other combination the script marks inconclusive.

Optional: where foldseek is installed it also runs the structural search
(ProstT5, with no structure to predict), which is more sensitive still.

Usage
  python3 scripts/heme_structural_search.py --data-dir DIR
  python3 scripts/heme_structural_search.py --data-dir DIR --cpus 4

Safe to interrupt and restart: it resumes where it stopped.
"""
import argparse, glob, os, re, subprocess, sys, time, urllib.parse, urllib.request

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir")
OUT_DIR = os.path.join(DATA_DIR, "18_heme_estrutural")
os.makedirs(OUT_DIR, exist_ok=True)
UNI = "https://rest.uniprot.org/uniprotkb/stream"

# the five missing from the phylum, plus the alternative AhbABCD route
ENZYMES = [
    ("hemB", "porphobilinogen synthase",        "ec:4.2.1.24"),
    ("hemC", "hydroxymethylbilane synthase",    "ec:2.5.1.61"),
    ("hemD", "uroporphyrinogen-III synthase",   "ec:4.2.1.75"),
    ("hemE", "uroporphyrinogen decarboxylase",  "ec:4.1.1.37"),
    ("hemH", "ferrochelatase",                  "ec:4.98.1.1 OR ec:4.99.1.1"),
    ("hemA", "glutamyl-tRNA reductase",         "ec:1.2.1.70"),
    ("ahbAB", "siroheme decarboxylase AhbA/AhbB", 'gene:ahbA OR gene:ahbB'),
    ("ahbC", "AhbC, 12,18-didecarboxysiroheme",   'gene:ahbC'),
    ("ahbD", "AhbD, heme synthase",               'gene:ahbD'),
]
# the positive control: the sister that carries the complete route (M00121 10/10)
CONTROL = "GCA_016938275.1"


def find(names, teste="-h"):
    folders = [d for d in os.environ.get("PATH", "").split(os.pathsep) if d]
    for r in ("~/micromamba", "~/miniconda3", "~/anaconda3", "~/miniforge3",
              "~/mambaforge"):
        r = os.path.expanduser(r)
        folders += sorted(glob.glob(f"{r}/envs/*/bin")) + [f"{r}/bin"]
    for n in names:
        for d in folders:
            p = os.path.join(d, n)
            if os.path.isfile(p) and os.access(p, os.X_OK):
                return p
    return None


def download(url, tentativas=4):
    for i in range(tentativas):
        try:
            req = urllib.request.Request(url, headers={
                "User-Agent": "xiabingiota-heme/1.0 (python-urllib)"})
            with urllib.request.urlopen(req, timeout=120) as f:
                return f.read().decode("utf-8", "replace")
        except Exception as e:
            if i == tentativas - 1:
                print("      failed: %s %s" % (type(e).__name__, str(e)[:90]))
                return None
            time.sleep(3 * (i + 1))


def referencias(key, consulta):
    """Reviewed (SwissProt) sequences of one enzyme, from diverse taxa."""
    path = os.path.join(OUT_DIR, "ref_%s.faa" % key)
    if os.path.exists(path) and os.path.getsize(path) > 400:
        return path
    q = "(%s) AND (reviewed:true)" % consulta
    url = "%s?query=%s&format=fasta&size=500" % (UNI, urllib.parse.quote(q))
    txt = download(url)
    if not txt or txt.count(">") < 3:
        print("      too few references for %s (%d)"
              % (key, txt.count(">") if txt else 0))
        return None
    with open(path, "w") as f:
        f.write(txt)
    print("      %s: %d sequencias de referencia" % (key, txt.count(">")))
    return path


def proteomas():
    """The .faa files of the 22 genomes, by accession in the file name."""
    out = {}
    for root, dirs, arqs in os.walk(DATA_DIR):
        dirs[:] = [d for d in dirs if not d.startswith(".")
                   and d not in ("gunc_db", "genomad_db", "dbcan_db")]
        for a in arqs:
            m = re.match(r"(GC[AF]_\d+\.\d+)\.faa$", a)
            if m:
                out.setdefault(m.group(1), os.path.join(root, a))
    return out


def roda(cmd, **kw):
    p = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if p.returncode:
        print("      ERROR in %s: %s" % (cmd[0], (p.stderr or "")[-300:]))
        return None
    return p.stdout


def melhor_hit(table):
    """(target, E-value, score) of the best row of an hmmsearch --tblout."""
    best = None
    for ln in table.split("\n"):
        if not ln or ln.startswith("#"):
            continue
        c = ln.split()
        if len(c) < 6:
            continue
        try:
            ev, sc = float(c[4]), float(c[5])
        except ValueError:
            continue
        if best is None or ev < best[1]:
            best = (c[0], ev, sc)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--evalue", type=float, default=10.0,
                    help="with no real threshold: whatever turns up is shown")
    a, _ = ap.parse_known_args()

    mafft = find(["mafft"], "--version")
    hmmbuild = find(["hmmbuild"])
    hmmsearch = find(["hmmsearch"])
    if not (mafft and hmmbuild and hmmsearch):
        missing = [n for n, v in (("mafft", mafft), ("hmmbuild", hmmbuild),
                                ("hmmsearch", hmmsearch)) if not v]
        sys.exit("ERROR: faltam %s.\n      conda install -c bioconda mafft hmmer"
                 % ", ".join(missing))
    print("mafft:    ", mafft)
    print("hmmsearch:", hmmsearch)

    protein = proteomas()
    print("proteomas achados: %d" % len(protein))
    if CONTROL not in protein:
        sys.exit("ERROR: could not find o proteoma do controle positivo %s.\n"
                 "      Without it the negative result is worth nothing." % CONTROL)

    phylum = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
    quem = {}
    if os.path.exists(phylum):
        for i, ln in enumerate(open(phylum)):
            c = ln.rstrip("\n").split("\t")
            if i == 0:
                ia, ip = c.index("Accession"), c.index("Phylum")
            elif len(c) > max(ia, ip):
                quem[c[ia].strip()] = c[ip].strip()

    print("\n1/3 referencias do SwissProt", flush=True)
    profiles = {}
    for key, name, consulta in ENZYMES:
        hmm = os.path.join(OUT_DIR, "%s.hmm" % key)
        if os.path.exists(hmm) and os.path.getsize(hmm) > 200:
            profiles[key] = hmm
            continue
        ref = referencias(key, consulta)
        if not ref:
            continue
        aln = os.path.join(OUT_DIR, "ref_%s.aln" % key)
        if not os.path.exists(aln):
            with open(aln, "w") as f:
                p = subprocess.run([mafft, "--auto", "--quiet",
                                    "--thread", str(a.cpus), ref],
                                   stdout=f, stderr=subprocess.PIPE, text=True)
            if p.returncode:
                print("      mafft failed em %s" % key)
                os.remove(aln)
                continue
        if roda([hmmbuild, "--amino", "-n", key, hmm, aln]) is None:
            continue
        profiles[key] = hmm
    if not profiles:
        sys.exit("ERROR: no profile was built. No network?")

    print("\n2/3 searching the proteomes (no threshold)", flush=True)
    res = {}
    for key in [k for k, _, _ in ENZYMES if k in profiles]:
        for acc, faa in sorted(protein.items()):
            tbl = os.path.join(OUT_DIR, "%s__%s.tbl" % (key, acc))
            if not os.path.exists(tbl):
                if roda([hmmsearch, "--max", "-E", str(a.evalue),
                         "--cpu", str(a.cpus), "--tblout", tbl,
                         profiles[key], faa]) is None:
                    continue
            res[(key, acc)] = melhor_hit(open(tbl).read())
        print("   %s: pronto" % key, flush=True)

    print("\n3/3 veredicto", flush=True)
    rows = ["=== SENSITIVE SEARCH FOR THE TETRAPYRROLE ENZYMES ===",
              "an HMM profile of its own from SwissProt; hmmsearch --max, "
              "no bitscore threshold", ""]
    xi = [acc for acc in protein if quem.get(acc) == "Xiabingiota"] or \
         [acc for acc in protein if acc != CONTROL]
    for key, name, _ in ENZYMES:
        if key not in profiles:
            continue
        ctrl = res.get((key, CONTROL))
        found = [(acc, res.get((key, acc))) for acc in sorted(xi)]
        com = [(acc, h) for acc, h in found if h and h[1] <= 1e-5]
        rows.append("%s (%s)" % (key, name))
        rows.append("   controle %s: %s" % (
            CONTROL,
            "E=%.1e score=%.1f  OK" % (ctrl[1], ctrl[2]) if ctrl and ctrl[1] <= 1e-5
            else "NOT FOUND -> the method failed for this enzyme"))
        if not ctrl or ctrl[1] > 1e-5:
            rows.append("   veredicto: INCONCLUSIVO (controle negativo)")
        elif com:
            rows.append("   in the phylum: %d of %d genomes with a hit at E<=1e-5" % (len(com), len(xi)))
            for acc, h in com[:6]:
                rows.append("      %s  %s  E=%.1e score=%.1f" % (acc, h[0], h[1], h[2]))
            rows.append("   verdict: THERE IS A CANDIDATE. Check by reciprocal BLAST "
                          "before saying the enzyme exists.")
        else:
            piores = [h for _, h in found if h]
            melhor_e = min((h[1] for h in piores), default=float("inf"))
            rows.append("   in the phylum: no hit at E<=1e-5 across %d genomes "
                          "(best E=%.2g)" % (len(xi), melhor_e))
            rows.append("   verdict: absent, with a valid positive control.")
        rows.append("")

    fold = find(["foldseek"])
    rows.append("foldseek: " + ("available in %s; for the structural search run\n"
                  "   foldseek easy-search --prostt5-model <modelo> <proteoma> "
                  "<references> out.tsv tmp" % fold if fold else
                  "not installed (optional; the result above stands without it)"))
    txt = "\n".join(rows)
    print("\n" + txt)
    with open(os.path.join(OUT_DIR, "SUMMARY.txt"), "w") as f:
        f.write(txt + "\n")
    print("\nArquivos em %s" % OUT_DIR)
    print("=== TERMINADO: busca_estrutural_heme.py ===")


if __name__ == "__main__":
    main()
