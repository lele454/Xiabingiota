#!/usr/bin/env python3
"""Search the TBDTs of both phyla for the FRAP / His / NPNL signature of haem
receptors, with a measured negative control.

Why this signature
------------------
Bracken et al. 1999 (10.1128/jb.181.19.6063-6072) compared haem and haemoglobin
receptors and found two conserved boxes, FRAP and NPNL, with a conserved
histidine between them. The complete domain is described as present in the
receptors that transport haem to the periplasm; siderophore and B12 receptors
either lack it or keep only part of it. Some transferrin and lactoferrin
receptors share the FRAP box and the histidine, so the domain alone does NOT
separate everything.

The evidence is functional, not merely comparative: in HemR of Y.
enterocolitica, H128K, H461L, H461A and the H128A/H461A double mutant lost the
use of haemoglobin, HSA-haem and myoglobin, with free haem use much reduced,
while H192T, H352A, H352K and H192T/H352K stayed functional. All of them
reached the outer membrane and bound haem: the defect is in transport.

The same architecture appears in the structures:
  ShuA (Shigella)   His86 at the plug apex, His420 in loop L7, 9.86 A apart
                    FRAP at Phe406-Pro409, NPNL at Asn434-Leu437
                    Cobessi et al. 2009, 10.1002/prot.22539
  HasR (Serratia)   His189 at the plug apex, His603 in the FRAP/NPNL loop
                    Krieg et al. 2009, 10.1073/pnas.0809406106

Design
------
The exact consensus of each box sits in a figure I could not read, and
inventing a degenerate regular expression is not worth it. So:

  1. fetch from UniProt the characterised HAEM receptors (positives) and the
     SIDEROPHORE and B12 receptors (negatives), by query, printing what was
     found so that you can check it;
  2. align the positives, cut the FRAP-NPNL region using ShuA as the reference,
     and build an HMM of it;
  3. run that HMM against the negatives: this is what MEASURES the specificity
     instead of assuming it;
  4. only then run it against the TBDTs of both phyla, with the cutoff
     calibrated above the best hit among the negatives;
  5. check whether the hits carry a histidine at the expected position.

If the negatives score as high as the positives, the signature does not
discriminate in this set, and the script says so instead of counting.

Usage
  python3 scripts/heme_signature.py --data-dir DIR > signature_out.txt 2>&1
"""

import csv
import gzip
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

RE_SP = re.compile(r"\bsp(\d{6,})\b")
PLUG, BARRIL = "PF07715", "PF00593"

# Characterised receptors. The query goes to reviewed UniProt; the script
# print accession, name and organism of every hit for checking.
POSITIVE = {
    "ShuA":  "accession:P72412",
    "HasR":  "accession:Q79AD2",
    "HemR":  "gene:hemR AND organism_name:\"Yersinia enterocolitica\"",
    "HmuR":  "gene:hmuR AND organism_name:\"Yersinia pestis\"",
    "ChuA":  "gene:chuA AND organism_name:\"Escherichia coli\"",
    "HxuC":  "gene:hxuC AND organism_name:\"Haemophilus influenzae\"",
    "HmbR":  "gene:hmbR AND organism_name:\"Neisseria meningitidis\"",
}
# REACH test: haem receptors outside Proteobacteria. They do not enter
# in the profile (that would dilute it with the very thing being tested).
# They serve only to measure whether the signature travels phylogenetic distance.
# HmuR of P. gingivalis is experimentally characterised: that is the test
# that counts. The one from the name query comes from TrEMBL and may have been annotated BY
# homology, which would make the test circular; it counts as support, not proof.
SPAN = {
    "HmuR_Pg":  'gene:hmuR AND organism_name:"Porphyromonas gingivalis"',
    "Tdr_Bact": '(protein_name:"hemin receptor" OR protein_name:"heme receptor") '
                'AND taxonomy_name:"Bacteroidota" NOT taxonomy_name:"Proteobacteria"',
}

NEGATIVE = {
    "FepA":  "gene:fepA AND organism_name:\"Escherichia coli\"",
    "FhuA":  "gene:fhuA AND organism_name:\"Escherichia coli\"",
    "BtuB":  "gene:btuB AND organism_name:\"Escherichia coli\"",
    "FecA":  "gene:fecA AND organism_name:\"Escherichia coli\"",
    "CirA":  "gene:cirA AND organism_name:\"Escherichia coli\"",
}

# ShuA, numeracao do UniProt P72412 (madura +28): FRAP 434-437, NPNL 462-465
SHUA_FRAP = 406 + 28
SHUA_NPNL_FIM = 437 + 28
SHUA_HIS = 420 + 28
MARGIN = 15   # residues of slack on each side when cutting the region

CANDIDATES = [Path(_DATA)] if _DATA else []


def find_root():
    if len(sys.argv) > 1:
        p = Path(sys.argv[1]).expanduser()
        if p.is_dir():
            return p
        sys.exit(f"Path does not exist: {p}")
    if Path.cwd().name == "filos_sem_nome":
        return Path.cwd()
    for c in CANDIDATES:
        if c.is_dir():
            return c
    for d in Path("/media").glob("*/*/filos_sem_nome"):
        if d.is_dir():
            return d
    return None


def open_maybe_gzip(p):
    if str(p).endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return open(p, encoding="utf-8", errors="replace")


def find(root, name):
    for p in root.rglob(name):
        if p.is_file():
            return p
    return None


def procurar_exe(name):
    """PATH, then the places this project usually keeps binaries."""
    e = shutil.which(name)
    if e:
        return e
    bases = [Path.home() / "anot" / "bin", Path.home() / "bin",
             Path("/usr/local/bin"), Path("/opt/bin")]
    for pattern in ("anaconda3/envs/*/bin", "miniconda3/envs/*/bin",
                   "miniforge3/envs/*/bin", "mambaforge/envs/*/bin",
                   "micromamba/envs/*/bin", ".micromamba/envs/*/bin",
                   "anot/bin"):
        bases += sorted(Path.home().glob(pattern))
    for pattern in ("/opt/conda/bin", "/opt/conda/envs/*/bin"):
        bases += sorted(Path("/").glob(pattern.lstrip("/")))
    conda = os.environ.get("CONDA_PREFIX")
    if conda:
        bases.insert(0, Path(conda) / "bin")
    for b in bases:
        c = b / name
        if c.is_file() and os.access(c, os.X_OK):
            print(f"    ({name} found outside PATH: {c})")
            return str(c)
    return None


def exe(name):
    e = procurar_exe(name)
    if not e:
        sys.exit(f"{name} is not on PATH nor in the places searched.")
    return e


def read_fasta(p):
    name, buf = None, []
    with open_maybe_gzip(p) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].strip().split()[0], []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


# ----------------------------------------------------------------------
# UniProt
# ----------------------------------------------------------------------


def uniprot(consulta, label, cache):
    """The first reviewed hit. Prints what came back, for checking."""
    path = cache / f"{label}.fasta"
    if path.is_file():
        txt = path.read_text()
    else:
        # direct access: no filter on reviewed status (ShuA and HasR are in TrEMBL)
        if consulta.startswith("accession:"):
            urls = [f"https://rest.uniprot.org/uniprotkb/"
                    f"{consulta.split(':', 1)[1].strip()}.fasta"]
        else:
            base = "https://rest.uniprot.org/uniprotkb/search?query="
            urls = [base + urllib.parse.quote(f"({consulta}) AND reviewed:true")
                    + "&format=fasta&size=1",
                    base + urllib.parse.quote(f"({consulta})")
                    + "&format=fasta&size=1"]
        txt = ""
        for url in urls:
            try:
                with urllib.request.urlopen(url, timeout=40) as r:
                    txt = r.read().decode()
            except Exception as e:
                print(f"    {label:6s} DID NOT DOWNLOAD: {e}")
                return None
            if txt.strip():
                break
        if not txt.strip():
            print(f"    {label:6s} query with no hit: {consulta}")
            return None
        path.write_text(txt)
    header = txt.splitlines()[0]
    seq = "".join(l.strip() for l in txt.splitlines()[1:] if not l.startswith(">"))
    print(f"    {label:6s} {header[1:110]}")
    if "(Fragment)" in header:
        print(f"           {len(seq)} aa  -- FRAGMENTO, descartado "
              f"(it would skew the profile)")
        return None
    print(f"           {len(seq)} aa")
    return seq


# ----------------------------------------------------------------------


def ler_genomas(root):
    kp = find(root, "ko_presence.tsv")
    if not kp:
        sys.exit("Could not find ko_presence.tsv")
    with open_maybe_gzip(kp) as fh:
        header = fh.readline().rstrip("\n").split("\t")
    genomes = {}
    for col in header[2:]:
        m = RE_SP.search(col)
        if m:
            genomes[col.strip()] = "GCA_" + m.group(1)
    anot = find(root, "annotation_CAIWAD01.tsv")
    rot_x = set()
    with open_maybe_gzip(anot) as fh:
        leitor = csv.DictReader(fh, delimiter="\t")
        low = {c.strip().lower(): c for c in (leitor.fieldnames or [])}
        for line in leitor:
            v = (line.get(low.get("species")) or "").strip()
            if v:
                rot_x.add(v)
    phylum = {acc: ("Xiabingiota" if rot in rot_x else "Delongbacteria")
            for rot, acc in genomes.items()}
    nx = sum(1 for v in phylum.values() if v == "Xiabingiota")
    print(f"genomes: {len(phylum)}  (Xiab {nx}, Delong {len(phylum)-nx})")
    return phylum


def find_proteomes(root, acessos):
    ext = (".faa", ".faa.gz", ".fasta", ".fa", ".fasta.gz", ".fa.gz")
    all_items = [p for p in root.rglob("*")
             if p.is_file() and str(p).lower().endswith(ext)]
    mapping = {}
    for acc in acessos:
        dig = acc.split("_")[1]
        c = [p for p in all_items if dig in p.name]
        if c:
            mapping[acc] = sorted(c, key=lambda q: (len(q.name), str(q)))[0]
    print(f"proteomas: {len(mapping)}/{len(acessos)}")
    return mapping


def find_pfam():
    for base in (Path.home() / "db" / "pfam", Path.home() / "db",
                 Path.home() / "pfam"):
        if base.is_dir():
            for p in base.rglob("Pfam-A.hmm"):
                if p.is_file():
                    return p
    return None


def extrair(pfam, accs, destino):
    buf, acc, found = [], None, {}
    with open(destino, "w", encoding="utf-8") as out_dir:
        with open(pfam, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                buf.append(line)
                if line.startswith("ACC "):
                    acc = line.split()[1].split(".")[0]
                elif line.startswith("//"):
                    if acc in accs:
                        out_dir.writelines(buf)
                        found[acc] = True
                    buf, acc = [], None
    return found


def tblout(path):
    """{target: best score}"""
    best = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.split()
            if len(c) < 6:
                continue
            try:
                sc = float(c[5])
            except ValueError:
                continue
            if sc > best.get(c[0], float("-inf")):
                best[c[0]] = sc
    return best


# ----------------------------------------------------------------------


def main():
    root = find_root()
    if root is None:
        sys.exit("could not find filos_sem_nome.")
    print(f"raiz: {root}\n")
    phylum = ler_genomas(root)
    mapping = find_proteomes(root, set(phylum))
    pfam = find_pfam()
    if not pfam:
        sys.exit("Could not find Pfam-A.hmm in ~/db/pfam/.")

    cache = root / "seeds_uniprot"
    cache.mkdir(exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix="assin_"))
    try:
        print("\ncharacterised HAEM receptors (positives):")
        pos = {k: s for k, s in
               ((k, uniprot(q, k, cache)) for k, q in POSITIVE.items()) if s}
        print("\nreceptores de SIDEROFORO e B12 (controle negativo):")
        neg = {k: s for k, s in
               ((k, uniprot(q, k, cache)) for k, q in NEGATIVE.items()) if s}
        print("\nREACH test (haem receptors outside Proteobacteria,")
        print("outside the profile, only to measure whether the signature travels):")
        alc = {k: s for k, s in
               ((k, uniprot(q, k, cache)) for k, q in SPAN.items()) if s}
        print("\n  CHECK THE NAMES AND ORGANISMS ABOVE BEFORE CARRYING ON.")
        if "ShuA" not in pos or len(pos) < 4 or len(neg) < 3:
            sys.exit("\nToo few seeds to calibrate. Check the network or the queries.")

        # ---- the positives' FRAP-NPNL region, anchored on ShuA ----
        fa = tmp / "pos.faa"
        with open(fa, "w", encoding="utf-8") as fh:
            for k, s in pos.items():
                fh.write(f">{k}\n{s}\n")

        shua = pos["ShuA"]
        ini_r, fim_r = SHUA_FRAP - 1 - MARGIN, SHUA_NPNL_FIM + MARGIN
        regiao_shua = shua[max(ini_r, 0):fim_r]
        print(f"\nregiao de referencia no ShuA "
              f"({max(ini_r,0)+1}-{fim_r}, {len(regiao_shua)} aa):")
        print(f"  {regiao_shua}")
        for label, achado in (("FRAP", "FRAP" in regiao_shua),
                               ("NPNL", "NPNL" in regiao_shua),
                               ("His da L7", shua[SHUA_HIS - 1] == "H")):
            print(f"    {label}: {'ok' if achado else 'not found'}")
        if not ("FRAP" in regiao_shua and "NPNL" in regiao_shua
                and shua[SHUA_HIS - 1] == "H"):
            sys.exit("The anchors do not agree in ShuA. Do not go on.")

        mafft_exe = procurar_exe("mafft")
        if mafft_exe:
            print("\naligning the positives and building the profile...")
            aln = tmp / "pos.aln"
            with open(aln, "w") as out:
                subprocess.run([mafft_exe, "--quiet", "--auto", str(fa)],
                               stdout=out, check=True)
            ali, name = {}, None
            for line in open(aln):
                if line.startswith(">"):
                    name = line[1:].strip()
                    ali[name] = []
                else:
                    ali[name].append(line.strip())
            ali = {k: "".join(v) for k, v in ali.items()}

            def col(seq, pos_res):
                q = 0
                for i, c in enumerate(seq):
                    if c != "-":
                        q += 1
                        if q == pos_res:
                            return i
                return None

            c_ini = col(ali["ShuA"], max(ini_r, 0) + 1)
            c_fim = col(ali["ShuA"], fim_r)
            c_his = col(ali["ShuA"], SHUA_HIS)
            if None in (c_ini, c_fim, c_his):
                sys.exit("Could not anchor the region in the alignment.")
            print(f"  columns {c_ini}-{c_fim}; His de referencia em {c_his}")
            print("  what each positive has in that region:")
            for k in sorted(ali):
                tr = ali[k][c_ini:c_fim + 1].replace("-", "")
                stamp = "H" if (c_his < len(ali[k]) and ali[k][c_his] == "H") else "."
                print(f"    {k:6s} [{stamp}] {tr[:66]}")
            sto = tmp / "regiao.sto"
            with open(sto, "w", encoding="utf-8") as fh:
                fh.write("# STOCKHOLM 1.0\n")
                for k in sorted(ali):
                    fh.write(f"{k:12s} {ali[k][c_ini:c_fim+1]}\n")
                fh.write("//\n")
            hmm = tmp / "regiao.hmm"
            subprocess.run([exe("hmmbuild"), "-n", "FRAP_NPNL", str(hmm),
                            str(sto)], check=True, capture_output=True)
            modo = f"HMM profile of {len(ali)} haem receptors"

            def search_profiles(target, tbl, cpus=1):
                subprocess.run([exe("hmmsearch"), "--max", "--noali", "-E",
                                "1000", "--cpu", str(cpus), "--tblout",
                                str(tbl), str(hmm), str(target)],
                               check=True, capture_output=True)
        else:
            print("\n  MAFFT not found. Fallback route: search with")
            print("  phmmer using the ShuA region alone as the query.")
            print("  Less sensitive than the profile, because it is a single sequence;")
            print("  if the calibration gap below comes out narrow, install")
            print("  MAFFT and run it again to get the profile.")
            qry = tmp / "query.faa"
            qry.write_text(f">ShuA_FRAP_NPNL\n{regiao_shua}\n")
            modo = "phmmer with the ShuA region (no profile)"

            def search_profiles(target, tbl, cpus=1):
                subprocess.run([exe("phmmer"), "--max", "--noali", "-E", "1000",
                                "--cpu", str(cpus), "--tblout", str(tbl),
                                str(qry), str(target)],
                               check=True, capture_output=True)

        # ---- calibracao nos negativos ----
        fneg = tmp / "neg.faa"
        with open(fneg, "w", encoding="utf-8") as fh:
            for k, s in neg.items():
                fh.write(f">{k}\n{s}\n")
        tneg = tmp / "neg.tbl"
        search_profiles(fneg, tneg)
        s_neg = tblout(tneg)
        tpos = tmp / "pos.tbl"
        search_profiles(fa, tpos)
        s_pos = tblout(tpos)

        print(f"\n{'=' * 74}\nCALIBRACAO: O QUANTO A ASSINATURA DISCRIMINA\n{'=' * 74}")
        print(f"  modo: {modo}")
        print("  positives (haem receptors):")
        for k in sorted(pos):
            print(f"    {k:6s} score {s_pos.get(k, float('nan')):7.1f}")
        print("  negativos (sideroforo, B12):")
        for k in sorted(neg):
            v = s_neg.get(k)
            print(f"    {k:6s} score {v:7.1f}" if v is not None
                  else f"    {k:6s} with no hit")
        if alc:
            falc = tmp / "alc.faa"
            with open(falc, "w", encoding="utf-8") as fh:
                for k, s in alc.items():
                    fh.write(f">{k}\n{s}\n")
            talc = tmp / "alc.tbl"
            search_profiles(falc, talc)
            s_alc = tblout(talc)
            print("  REACH (haem outside Proteobacteria, outside the profile):")
            for k in sorted(alc):
                v = s_alc.get(k)
                print(f"    {k:9s} score {v:7.1f}" if v is not None
                      else f"    {k:9s} with no hit")
        else:
            s_alc = {}
            print("  ALCANCE: none sequencia obtida.")

        pior_pos = min((s_pos[k] for k in pos if k in s_pos), default=None)
        melhor_neg = max(s_neg.values(), default=float("-inf"))
        print(f"\n  pior positivo: {pior_pos:.1f}   best negative: {melhor_neg:.1f}")
        if pior_pos is None or melhor_neg >= pior_pos:
            print("\n  THE TWO GROUPS OVERLAP. In this set the signature")
            print("  does not separate a haem receptor from a siderophore receptor.")
            print("  Count nothing, and do not use this result in the paper.")
            sys.exit(1)
        cutoff = (pior_pos + melhor_neg) / 2
        print(f"  cutoff adopted (midpoint): {cutoff:.1f}")

        print(f"\n{'=' * 74}\nALCANCE DA ASSINATURA\n{'=' * 74}")
        if not s_alc:
            print("  Without reachable sequences, cannot say whether the")
            print("  signature travels. Any zero in the phyla stays ambiguous.")
        else:
            acima = [k for k, v in s_alc.items() if v >= cutoff]
            print(f"  above the cutoff: {len(acima)} de {len(alc)}"
                  + (f"  ({', '.join(sorted(acima))})" if acima else ""))
            print("  What decides it is HmuR_Pg, which is experimentally characterised.")
            print("  The other comes from a TrEMBL annotation, possibly made by")
            print("  homology, so it supports but does not prove.")
            if "HmuR_Pg" in acima:
                print("  -> The signature reaches haem receptors outside")
                print("     Proteobacteria. A zero in the phyla now means")
                print("     absence of the classical type, not blindness of the method.")
            else:
                print("  -> The signature does NOT reach haem receptors outside")
                print("     Proteobacteria. The profile only sees the clade in which")
                print("     it was built. Any zero in both phyla is")
                print("     UNINTERPRETABLE: do not use this result in the paper,")
                print("     and do not write that there is no haem receptor.")

        # ---- the TBDTs of both phyla ----
        all_items = tmp / "all.faa"
        seqs = {}
        with open(all_items, "w", encoding="utf-8") as out_dir:
            for acc, p in sorted(mapping.items()):
                for nm, sq in read_fasta(p):
                    key = f"{acc}|{nm}"
                    seqs[key] = sq
                    out_dir.write(f">{key}\n{sq}\n")
        hm_rec = tmp / "rec.hmm"
        extrair(pfam, {PLUG, BARRIL}, hm_rec)
        t_rec = tmp / "rec.tbl"
        for extra in (["--cut_ga"], ["-E", "1e-5"]):
            r = subprocess.run([exe("hmmsearch"), *extra, "--noali", "--cpu",
                                str(os.cpu_count() or 2), "--tblout", str(t_rec),
                                str(hm_rec), str(all_items)],
                               capture_output=True, text=True)
            if r.returncode == 0:
                break
        recs = {k: k.split("|", 1)[0] for k in tblout(t_rec)}
        print(f"\nTBDTs nos 22 proteomas: {len(recs)}")

        frec = tmp / "rec.faa"
        with open(frec, "w", encoding="utf-8") as fh:
            for k in recs:
                fh.write(f">{k}\n{seqs[k]}\n")
        t_ass = tmp / "ass.tbl"
        search_profiles(frec, t_ass, cpus=os.cpu_count() or 2)
        s_rec = tblout(t_ass)

        print(f"\n{'=' * 74}\nSIGNATURE IN BOTH PHYLA\n{'=' * 74}")
        por_filo = defaultdict(list)
        for g, f in phylum.items():
            if g in mapping:
                por_filo[f].append(g)
        rows = []
        for f in ("Xiabingiota", "Delongbacteria"):
            gs = sorted(por_filo[f])
            tot = sum(1 for k in recs if phylum.get(recs[k]) == f)
            acima = [k for k in recs
                     if phylum.get(recs[k]) == f and s_rec.get(k, -1e9) >= cutoff]
            porg = defaultdict(int)
            for k in acima:
                porg[recs[k]] += 1
            vals = [porg[g] for g in gs]
            frac = 100 * len(acima) / tot if tot else 0
            print(f"  {f:<15} {len(acima):3d} de {tot:3d} TBDTs above the cutoff "
                  f"({frac:4.1f}%) | per genome mediana "
                  f"{statistics.median(vals):.0f}, faixa {min(vals)}-{max(vals)}")
            if acima:
                top = sorted(acima, key=lambda k: -s_rec[k])[:5]
                print(f"      melhores scores: "
                      + ", ".join(f"{s_rec[k]:.0f}" for k in top))
            rows.append((f, gs, porg, acima, tot))

        print(f"\n{'=' * 74}\nCOMO LER\n{'=' * 74}")
        print("The cutoff came from the characterised receptors, before looking at the")
        print("phyla. The Delongbacteria fraction, which makes its own haem and")
        print("does not need importar, e o fundo. Se as duas fracoes forem")
        print("alike, there is no signal.")
        print("Remember that some transferrin and lactoferrin receptors")
        print("also carry the FRAP box and the histidine, so the signature points")
        print("haemoprotein uptake, not free haem specifically.")

        saida_dir = root / "supplementary"
        saida_dir.mkdir(exist_ok=True)
        outside = saida_dir / "frap_npnl_signature.tsv"
        with open(outside, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["Phylum", "Genome", "Protein", "Score", "Above_cutoff",
                        "Cutoff"])
            for k in sorted(recs):
                f = phylum.get(recs[k])
                if not f:
                    continue
                sc = s_rec.get(k)
                w.writerow([f, recs[k], k.split("|", 1)[1],
                            f"{sc:.1f}" if sc is not None else "",
                            "yes" if sc is not None and sc >= cutoff else "no",
                            f"{cutoff:.1f}"])
        print(f"\nescrito: {outside}")
        print(f"seeds guardados em: {cache}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("\n" + "=" * 74 + "\nTERMINOU.\n" + "=" * 74)


if __name__ == "__main__":
    main()
