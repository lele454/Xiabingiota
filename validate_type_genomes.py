#!/usr/bin/env python3
"""Do the type genomes of CAIWAD01, CAYTYR01 and JAJVIF01 meet the SeqCode?

It tests the best high-quality genome of each species, so that a replacement is
already in hand if the proposed type falls.

1. Finds the 16S (barrnap) and compares it with GTDB's 16S sequences: is the
   closest match from the same phylum? (the SeqCode requires that the 16S and
   the genome agree)
2. Compares the two halves of the 16S separately (a chimera signal).
3. Does the 16S contig belong to the genome? It checks whether the neighbouring
   genes have relatives in the phylum's other genomes, then does the same
   contig by contig across the whole genome.

tRNAs, 16S length, assembly and reads already came from check_type_genomes.py.

Usage (installs BLAST in a separate environment, then runs):
  micromamba create -y -n blast_ok -c conda-forge -c bioconda blast
  python3 scripts/validate_type_genomes.py --data-dir DIR
"""
import argparse
import csv
import glob
import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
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
PHYLA = ["CAIWAD01", "CAYTYR01", "JAJVIF01"]
URL = ("https://data.gtdb.ecogenomic.org/releases/latest/genomic_files_reps/"
       "bac120_ssu_reps.fna.gz")
# cutoffs fixed before seeing the data
MIN_16S = 0.75 * 1540      # recommended by the SeqCode
MIN_COVERAGE = 70               # % of the 16S covered by the alignment
MARGIN = 3.0                # points of identity needed to call it a conflict
NO_REFERENCE = 88.0             # with no 16S from the phylum: a conflict if another phylum beats this
MIN_GENES = 5              # genes needed to judge a contig
SUSPECT_FRACTION = 0.10            # fraction of the genome in contigs with no relatives in the phylum


def find(prog, teste="-h"):
    candidates = [os.path.join(d, prog) for d in
            os.environ.get("PATH", "").split(os.pathsep) if d]
    for r in ("~/micromamba", "~/miniconda3", "~/anaconda3", "~/miniforge3",
              "~/mambaforge", "~/.local/share/mamba"):
        r = os.path.expanduser(r)
        candidates += sorted(glob.glob(f"{r}/envs/*/bin/{prog}")) + [f"{r}/bin/{prog}"]
    for c in dict.fromkeys(candidates):
        if os.path.isfile(c) and os.access(c, os.X_OK):
            try:
                p = subprocess.run([c, teste], stdout=subprocess.DEVNULL,
                                   stderr=subprocess.DEVNULL, timeout=60,
                                   env=environment(c))
            except (OSError, subprocess.TimeoutExpired):
                continue
            if p.returncode == 0:
                return c
    return None


def environment(prog):
    """Put the program's directory on PATH (barrnap needs nhmmer from there)."""
    e = dict(os.environ)
    e["PATH"] = os.path.dirname(prog) + os.pathsep + e.get("PATH", "")
    return e


def run(cmd, folder=None):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True, env=environment(cmd[0]), cwd=folder)
    if p.returncode:
        sys.exit(f"ERROR in {os.path.basename(cmd[0])}: {p.stderr[-400:]}")
    return p.stdout


def iter_fasta(c):
    n, s = None, []
    with (gzip.open if c.endswith(".gz") else open)(c, "rt") as f:
        for l in f:
            if l[0] == ">":
                if n:
                    yield n, "".join(s)
                n, s = l[1:].strip(), []
            else:
                s.append(l.strip())
    if n:
        yield n, "".join(s)


def key(s):
    m = re.search(r"GC[AF]_(\d{9})", s or "")
    return m.group(1) if m else None


def revcomp(s):
    return s.upper().translate(str.maketrans("ACGTRYKMBVDH", "TGCAYRMKVBHD"))[::-1]


def download(url, dest):
    for i in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(
                    url, headers={"User-Agent": "valida_tipos"}), timeout=600) as r, \
                    open(dest + ".part", "wb") as f:
                shutil.copyfileobj(r, f)
            with gzip.open(dest + ".part") as f:      # confere integridade
                while f.read(1 << 22):
                    pass
            os.replace(dest + ".part", dest)
            return
        except (OSError, EOFError) as e:
            err = e
            time.sleep(8 * (i + 1))
    sys.exit(f"ERROR: could not download {url}: {err}")


def find_16s(barrnap, fna):
    seqs = {n.split()[0]: s for n, s in iter_fasta(fna)}
    out = []
    for l in run([barrnap, "--kingdom", "bac", "--quiet", fna]).splitlines():
        c = l.split("\t")
        if len(c) > 8 and "Name=16S" in c[8]:
            i, f = int(c[3]), int(c[4])
            s = seqs[c[0]][i - 1:f]
            out.append((c[0], i, f, revcomp(s) if c[6] == "-" else s.upper()))
    return out, seqs


def merge_hsps(hs):
    """soma os pedacos do alinhamento de um par -> (identidade, % coberta)"""
    used, ig, tot = [], 0.0, 0
    for _, i, j, ident, n, ql in sorted(hs, reverse=True):
        if all(min(j, y) - max(i, x) < 20 for x, y in used):
            used.append((i, j))
            ig += ident * n
            tot += n
    return ig / tot, 100 * min(1, sum(j - i + 1 for i, j in used) / ql)


def best(ref):
    """ref: {phylum: {genome: identity}} -> the highest identity confirmed by two
    genomes of the same phylum (a single one may be misclassified)."""
    r = [(sorted(g.values())[-2], p) for p, g in ref.items() if len(g) >= 2]
    return max(r) if r else (0.0, "")


def judge(phylum, proprio, outros):
    """-> (verdict, identity same phylum, identity other phylum, other phylum)."""
    s = max(proprio.values(), default=0.0)
    o, p = best(outros)
    if not s:
        return ("conflict" if o >= NO_REFERENCE else "no reference"), s, o, p
    if s >= o:
        return "agrees", s, o, p
    return ("conflict" if o - s > MARGIN else "uncertain"), s, o, p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DATA_DIR)
    ap.add_argument("--ssu", help="bac120_ssu_reps.fna.gz ja baixado")
    ap.add_argument("--cpus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    a = ap.parse_args()
    tab = os.path.join(a.base, "01_type_check", "type_candidates.tsv")
    if not os.path.exists(tab):
        sys.exit(f"ERROR: could not find {tab} (is the data directory set?)")
    bar, bn, mk = find("barrnap", "--version"), find("blastn"), find("makeblastdb")
    dm = find("diamond", "version")
    if not all((bar, bn, mk, dm)):
        sys.exit(f"ERROR: faltam programas. barrnap: {bar} | blastn: {bn} | "
                 f"makeblastdb: {mk} | diamond: {dm}\nBLAST: micromamba create "
                 "-y -n blast_ok -c conda-forge -c bioconda blast\nbarrnap: "
                 "micromamba create -y -n anotacao_tipo -c conda-forge -c "
                 "bioconda barrnap")
    out_dir = os.path.join(a.base, "08_type_validation")
    os.makedirs(out_dir, exist_ok=True)
    # temporarios no disco interno: o banco do BLAST falha em HD externo
    match_label = os.path.expanduser("~")
    if shutil.disk_usage(match_label).free < 2e9:
        sys.exit("ERROR: 2 GB free is needed in the home directory.")
    tmpdir = tempfile.TemporaryDirectory(prefix="valida_tipos_", dir=match_label)
    tmp = tmpdir.name

    all_items, esc = {}, {}
    with open(tab, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            all_items[r["accession"]] = r
            if r["phylum"] in PHYLA:
                esc.setdefault((r["phylum"], r["species"]), r)
    gs = {r["accession"]: r for r in esc.values()}
    fna = {g: os.path.join(a.base, "02_genomes", g + ".fna") for g in gs}
    missing = [g for g in gs if not os.path.exists(fna[g])]
    if missing:
        sys.exit(f"ERROR: genomes missing from 02_genomes: {missing}\nrun it again "
                 "o metabolismo_filos.py")

    print(f"[1/4] 16S de {len(gs)} genomes", flush=True)
    S, seqs = {}, {}
    for i, g in enumerate(gs, 1):
        S[g], seqs[g] = find_16s(bar, fna[g])
        print(f"\r  {i}/{len(gs)}", end="", flush=True)
    print()

    print("[2/4] Comparison with the GTDB 16S set (downloads ~30 MB)", flush=True)
    ssu = a.ssu or os.path.join(out_dir, "bac120_ssu_reps.fna.gz")
    if not os.path.exists(ssu):
        download(URL, ssu)
    ref, n = {}, 0
    com = {p: Counter() for p in PHYLA}
    fo = open(os.path.join(tmp, "others.fna"), "w")
    fp = open(os.path.join(tmp, "phyla.fna"), "w")
    for header, s in iter_fasta(ssu):
        m = re.search(r"p__([^;\]]+)", header)
        e = re.search(r"s__([^;\[\]]+)", header)
        if not m or not key(header):
            continue
        p = m.group(1).strip()
        ref[f"r{n}"] = (key(header), p, e.group(1).strip() if e else "")
        (fp if p in com else fo).write(f">r{n}\n{s}\n")
        if p in com:
            com[p][key(header)] += 1
        n += 1
    fo.close()
    fp.close()
    if n < 1000 and not a.ssu:
        sys.exit("ERROR: unexpected GTDB 16S file.")
    print(f"  {n} sequences; from the phyla: "
          + ", ".join(f"{p} {len(c)}" for p, c in com.items()), flush=True)
    q = os.path.join(tmp, "consulta.fna")
    with open(q, "w") as f:
        for g in gs:
            for i, (_, _, _, s) in enumerate(S[g]):
                if len(s) >= 400:
                    h = len(s) // 2
                    for t, x in (("T", s), ("1", s[:h]), ("2", s[h:])):
                        f.write(f">{g}|{i}|{t}\n{x}\n")
    H = defaultdict(lambda: ({}, defaultdict(dict)))
    for banco in ("phyla", "other"):
        c = os.path.join(tmp, banco + ".fna")
        if not os.path.getsize(c) or not os.path.getsize(q):
            continue
        # run inside the directory (BLAST does not accept a space in the path) and in
        # version 4 (version 5 uses a mapped file, which fails on NTFS/exFAT)
        run([mk, "-in", banco + ".fna", "-dbtype", "nucl", "-out", banco,
               "-blastdb_version", "4"], tmp)
        t = run([bn, "-task", "blastn", "-query", os.path.basename(q),
                   "-db", banco, "-evalue",
                   "1e-10", "-max_target_seqs", "500", "-num_threads",
                   str(a.cpus), "-outfmt",
                   "6 qseqid sseqid pident length qstart qend qlen "
                   "bitscore"], tmp)
        ped = defaultdict(list)
        for l in t.splitlines():
            x, y, ident, n_al, i, j, ql, bits = l.split("\t")
            ped[x, y].append((float(bits), int(i), int(j), float(ident),
                              int(n_al), int(ql)))
        for (x, y), hs in ped.items():
            ident, cob = merge_hsps(hs)
            g = x.split("|")[0]
            k, p, e = ref[y]
            sp = gs[g]["species"].replace("s__", "")
            if cob < MIN_COVERAGE or k == key(g) or e == sp:
                continue
            d = H[x][0] if p == gs[g]["phylum"] else H[x][1][p]
            d[k] = max(d.get(k, 0), ident)

    print("[3/4] Contigs: do the genes have relatives in the phylum?", flush=True)
    faas = {}
    for c in sorted(glob.glob(glob.escape(a.base) + "/**/*.faa", recursive=True)):
        k = key(os.path.basename(c))
        if k and k not in faas:
            faas[k] = c
    # the phylum of each proteome in the database: known for those in the table; the rest
    # (sisters and outgroups) count as "other"
    phylum = {key(g): r["phylum"] for g, r in all_items.items()}
    esp = {key(g): r["species"] for g, r in all_items.items()}
    without = [g for g in gs if key(g) not in faas]
    if without:
        sys.exit(f"ERROR: proteins missing: {without}; run fetch_and_annotate.py")
    db, qp = os.path.join(tmp, "prot.faa"), os.path.join(tmp, "consulta.faa")
    target = {key(g): g for g in gs}
    genes = defaultdict(set)
    with open(db, "w") as f, open(qp, "w") as fq:
        for k, c in faas.items():
            for i, (name, s) in enumerate(iter_fasta(c)):
                s = s.replace("*", "")
                f.write(f">{k}|{i}\n{s}\n")
                if k in target:
                    contig = name.split()[0].rsplit("_", 1)[0]
                    genes[k, contig].add(i)
                    fq.write(f">{k}|{i}|{contig}\n{s}\n")
    print(f"  banco: {len(faas)} proteomas de "
          f"{len({phylum.get(k, 'other') for k in faas})} groups", flush=True)
    run([dm, "makedb", "--in", db, "-d", db[:-4], "--quiet"])
    tsv = os.path.join(tmp, "blastp.tsv")
    run([dm, "blastp", "-q", qp, "-d", db[:-4], "-o", tsv, "-e", "1e-5",
           "--query-cover", "50", "-k", "0", "--max-hsps", "1", "--threads",
           str(a.cpus), "--block-size", "0.5", "--quiet", "--outfmt", "6",
           "qseqid", "sseqid", "bitscore"])
    mel = defaultdict(lambda: [0.0, 0.0])
    with open(tsv) as f:
        for l in f:
            x, y, b = l.split("\t")
            k, i, contig = x.split("|", 2)
            z = y.split("|")[0]
            if z == k or (esp.get(z) and esp.get(z) == esp.get(k)):
                continue
            j = 0 if phylum.get(z) == phylum[k] else 1
            m = mel[k, contig, int(i)]
            m[j] = max(m[j], float(b))
    support = Counter()
    for (k, contig, i), (mesmo, outro) in mel.items():
        support[k, contig] += mesmo > 0 and mesmo >= outro

    print("[4/4] Vereditos", flush=True)
    L = []
    for g, r in gs.items():
        k, p = key(g), r["phylum"]
        tot = sum(len(v) for (x, _), v in genes.items() if x == k)
        med = sum(v for (x, _), v in support.items() if x == k) / max(tot, 1)
        bp = sum(map(len, seqs[g].values()))
        susp = [c for (x, c), v in genes.items() if x == k
                and len(v) >= MIN_GENES and support[k, c] / len(v) < med / 2]
        fs = sum(len(seqs[g].get(c, "")) for c in susp) / bp
        worst, det, largest, princ = None, None, 0, None
        order = ["conflict", "no reference", "uncertain", "agrees"]
        for i, (contig, _, _, s) in enumerate(S[g]):
            if len(s) < 400:
                continue
            v = judge(p, *H[f"{g}|{i}|T"])
            if len(s) > largest:
                largest, princ = len(s), v
            meias = [judge(p, *H[f"{g}|{i}|{t}"])[0] for t in "12"]
            n = len(genes.get((k, contig), ()))
            ct = ("few genes" if n < MIN_GENES else
                  "suspect" if contig in susp else "ok")
            if worst is None or order.index(v[0]) < order.index(worst):
                worst, det = v[0], (v, meias, contig, n, ct)
        prob, duv = [], []
        if worst is None:
            prob.append("no 16S")
        else:
            v, meias, contig, n, ct = det
            if worst == "conflict":
                prob.append(f"16S closest to {v[3]}")
            elif worst != "agrees":
                duv.append(f"16S {worst}")
            if princ[1] - v[1] > 2 * MARGIN:
                duv.append("another 16S copy diverges")
            if largest < MIN_16S:
                duv.append("16S short")
            if worst != "conflict" and "conflict" in meias:
                duv.append("metades do 16S discordam")
            if ct == "suspect":
                duv.append("16S contig with no relatives in the phylum")
            elif ct == "few genes":
                duv.append(f"16S contig with only {n} genes")
        if fs > SUSPECT_FRACTION:
            duv.append(f"{100 * fs:.0f}% of the genome in suspect contigs")
        lei = r["raw_reads_in_SRA"] in ("sample", "source_sample", "project")
        if not lei:
            prob.append("reads not found in the SRA")
        L.append(dict(g=g, r=r, v="FAIL" if prob else "UNCLEAR" if duv else
                      "PASS", mot="; ".join(prob + duv), n16=largest,
                      s=princ[1] if princ else 0,
                      o=princ[2] if princ else 0,
                      op=princ[3] if princ else "", conc=worst or "",
                      ct=det[4] if det else "", group_in=det[3] if det else 0,
                      med=med, fs=fs, copies=len(S[g])))
    ov = ["PASS", "UNCLEAR", "FAIL"]
    as_float = lambda x: float(x) if re.fullmatch(r"[\d.]+", x or "") else 0.0
    L.sort(key=lambda x: (PHYLA.index(x["r"]["phylum"]), ov.index(x["v"]),
                          x["r"]["tier"], -as_float(x["r"]["recommendations_met_of_5"]),
                          -as_float(x["r"]["completeness"])
                          + 5 * as_float(x["r"]["contamination"])))
    with open(os.path.join(out_dir, "type_validation.tsv"), "w",
              encoding="utf-8") as f:
        f.write("phylum\taccession\tspecies\tverdict\tnotes\t16S_length\t"
                "16S_copies\t16S_agreement\tidentity_same_phylum\t"
                "identity_other_phylum\tother_phylum\t16S_contig_status\t"
                "16S_contig_genes\tgenes_supported_by_phylum\t"
                "genome_in_suspect_contigs\tcompleteness\tcontamination\t"
                "tRNA_amino_acids\tcontigs\tenvironment\tsubmitter\n")
        for x in L:
            r = x["r"]
            f.write("\t".join(map(str, [
                r["phylum"], x["g"], r["species"], x["v"], x["mot"], x["n16"],
                x["copies"], x["conc"], f"{x['s']:.1f}", f"{x['o']:.1f}",
                x["op"], x["ct"], x["ng"], f"{x['med']:.2f}", f"{x['fs']:.3f}",
                r["completeness"], r["contamination"], r["tRNA_amino_acids"],
                r["contigs"], r["environment"], r["submitter"]])) + "\n")
    with open(os.path.join(out_dir, "16S_sequences.fna"), "w") as f:
        for g in gs:
            for c, i, j, s in S[g]:
                f.write(f">{g}|{gs[g]['phylum']}|{c}:{i}-{j}\n{s}\n")

    print("\n=== SUMMARY ===")
    print("16S: identity to the closest relative from the same phylum / from another "
          "phylum\nSupport: % of genes whose best relative is from the same phylum\n")
    pronto = 0
    for p in PHYLA:
        T = [x for x in L if x["r"]["phylum"] == p]
        c = Counter(x["v"] for x in T)
        pronto += c["PASS"] > 0
        print(f"{p}: {len(T)} species | passed {c['PASS']} | unclear "
              f"{c['UNCLEAR']} | reprovados {c['FAIL']}")
        prev = next((r["accession"] for (q_, _), r in esc.items() if q_ == p), "")
        for x in T:
            r = x["r"]
            print(f"  {x['v']:<9} {x['g']}{'*' if x['g'] == prev else ' '} "
                  f"{r['species'][:26]:<26} 16S {x['n16']:>4} pb "
                  f"{x['s']:>5.1f}/{x['o']:.1f} | support {100 * x['med']:.0f}% | "
                  f"suspect {100 * x['fs']:.0f}%"
                  + (f" | {x['mot']}" if x["mot"] else ""))
        ap_ = [x for x in T if x["v"] == "PASS"]
        if ap_:
            r = ap_[0]["r"]
            print(f"  -> TIPO: {ap_[0]['g']} | {r['species']} | "
                  f"{as_float(r['completeness']):.1f}/{as_float(r['contamination']):.1f}% "
                  f"| {r['contigs']} contigs | tRNA {r['tRNA_amino_acids']}/20 "
                  f"| {r['environment']} | {r['submitter'][:50]}")
        print()
    print("* tipo previsto na triagem anterior")
    print("Cutoffs: a phylum stands if at least one of its genomes PASSES.")
    v = ("PROCEED: all three phyla have a type genome" if pronto == 3 else
         f"PARTIAL: {pronto} of 3 phyla have a type genome" if pronto else
         "FAIL: no phylum has a type genome")
    print(f"VERDICT: {v}")
    print(f"\nSaida: {out_dir}\n=== TERMINADO: valida_tipos.py ===")


if __name__ == "__main__":
    main()
