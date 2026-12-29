#!/usr/bin/env python3
"""Search the PDB and AlphaFold-SwissProt for structural relatives of family A,
the conserved decahaem lipoprotein.

Why structure and not sequence
------------------------------
The earlier attempt, with the FRAP/NPNL signature of haem receptors, failed in
an instructive way: a profile built from six characterised receptors scored
HmuR of Porphyromonas gingivalis, a characterised haem receptor of
Bacteroidetes, at 23.5 - inside the range of siderophore receptors and far from
the 53.5 cutoff. A sequence search does not reach outside the clade the profile
was built from. Structure reaches further, and ProstT5 predicts the 3Di
alphabet straight from sequence, with no solved structure needed.

The control comes before the result
-----------------------------------
MtrA and MtrC of Shewanella go in as QUERIES, not as targets. Both have
structures in the PDB (MtrA in 6R2Q, MtrC in 6QYC). If the pipeline does not
recover their own structures, it is not working and nothing else it returns
means anything. The script stops in that case.

This also answers the topology question the figure left open: MtrA is
periplasmic inside the MtrB barrel, MtrC is surface exposed. If family A
resembles one more than the other, that is a third independent line of
evidence.

Usage
  python3 scripts/family_a_foldseek.py --data-dir DIR > fold_out.txt 2>&1
"""

import csv
import os
import re
import shutil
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

CANDIDATES = [Path(_DATA)] if _DATA else []

# consultas de controle: estrutura conhecida, resposta conhecida
CONTROLS = {
    "MtrA_Shewanella": ('gene:mtrA AND organism_name:"Shewanella oneidensis"',
                        "6r2q", "periplasmic decahaem, inside the MtrB barrel"),
    "MtrC_Shewanella": ('gene:mtrC AND organism_name:"Shewanella oneidensis"',
                        "6qyc", "surface-exposed decahaem"),
    "OmcA_Shewanella": ('gene:omcA AND organism_name:"Shewanella oneidensis"',
                        "4lm8", "surface-exposed decahaem"),
}

# Campos derivados de estrutura (alntmscore, rmsd, lddt e talvez prob)
# require alpha-carbon coordinates, which a query predicted by
# ProstT5 from sequence has none: asking for one makes foldseek
# look for a query_ca that never existed. Try from the most informative to
# the most basic one, and uses the first that passes.
FORMATS = [
    "query,target,fident,alnlen,evalue,bits,prob,qcov,tcov,qlen,tlen",
    "query,target,fident,alnlen,evalue,bits,qcov,tcov,qlen,tlen",
    "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,"
    "evalue,bits",
]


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


def procurar_exe(name):
    e = shutil.which(name)
    if e:
        return e
    bases = [Path.home() / "anot" / "bin", Path.home() / "bin",
             Path.home() / "micromamba" / "bin"]
    for pattern in ("anaconda3/envs/*/bin", "miniconda3/envs/*/bin",
                   "miniconda3/bin", "micromamba/envs/*/bin",
                   "miniforge3/envs/*/bin", "mambaforge/envs/*/bin"):
        bases += sorted(Path.home().glob(pattern))
    conda = os.environ.get("CONDA_PREFIX")
    if conda:
        bases.insert(0, Path(conda) / "bin")
    for b in bases:
        c = b / name
        if c.is_file() and os.access(c, os.X_OK):
            print(f"  ({name}: {c})")
            return str(c)
    return None


def exe(name):
    e = procurar_exe(name)
    if not e:
        sys.exit(f"{name} not found.")
    return e


def read_fasta(p):
    name, buf = None, []
    for line in open(p, encoding="utf-8", errors="replace"):
        if line.startswith(">"):
            if name:
                yield name, "".join(buf)
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def uniprot(consulta, label, cache):
    path = cache / f"{label}.fasta"
    if path.is_file():
        txt = path.read_text()
    else:
        base = "https://rest.uniprot.org/uniprotkb/search?query="
        urls = [base + urllib.parse.quote(f"({consulta}) AND reviewed:true")
                + "&format=fasta&size=1",
                base + urllib.parse.quote(f"({consulta})") + "&format=fasta&size=1"]
        txt = ""
        for url in urls:
            try:
                with urllib.request.urlopen(url, timeout=40) as r:
                    txt = r.read().decode()
            except Exception as e:
                print(f"    {label}: DID NOT DOWNLOAD - {e}")
                return None
            if txt.strip():
                break
        if not txt.strip():
            print(f"    {label}: query with no hit")
            return None
        path.write_text(txt)
    header = txt.splitlines()[0]
    seq = "".join(l.strip() for l in txt.splitlines()[1:] if not l.startswith(">"))
    print(f"    {label:17s} {header[1:105]}")
    print(f"                      {len(seq)} aa")
    return seq


# ----------------------------------------------------------------------
# lipoprotein families, derived by phmmer all against all
# ----------------------------------------------------------------------


def familias(deca, tmp):
    """Cluster by phmmer all-against-all, using the E-value gap."""
    fa = tmp / "deca.faa"
    with open(fa, "w", encoding="utf-8") as fh:
        for n, s in deca.items():
            fh.write(f">{n}\n{s}\n")
    tbl = tmp / "deca.tbl"
    subprocess.run([exe("phmmer"), "--max", "--noali", "-E", "1e-3",
                    "--tblout", str(tbl), str(fa), str(fa)],
                   check=True, capture_output=True)
    pairs = defaultdict(dict)
    for line in open(tbl, encoding="utf-8", errors="replace"):
        if line.startswith("#") or not line.strip():
            continue
        c = line.split()
        if len(c) < 5:
            continue
        target, consulta, ev = c[0], c[2], float(c[4])
        if target != consulta:
            pairs[consulta][target] = min(pairs[consulta].get(target, 1e9), ev)

    # connected components at E <= 1e-50 (the observed gap was
    # 6.9e-99 to 1.5e-06, so any cutoff in between gives the same group)
    CORTE = 1e-50
    groups, visto = [], set()
    for n in deca:
        if n in visto:
            continue
        stack, g = [n], set()
        while stack:
            x = stack.pop()
            if x in g:
                continue
            g.add(x)
            visto.add(x)
            for y, ev in pairs.get(x, {}).items():
                if ev <= CORTE and y not in g:
                    stack.append(y)
        groups.append(sorted(g))
    groups.sort(key=len, reverse=True)
    return groups, pairs


# ----------------------------------------------------------------------


def main():
    root = find_root()
    if root is None:
        sys.exit("could not find filos_sem_nome.")
    print(f"raiz: {root}\n")

    deca_f = root / "lipo_ortologia" / "lipo_deca.faa"
    if not deca_f.is_file():
        achou = list(root.rglob("lipo_deca.faa"))
        if not achou:
            sys.exit("Could not find lipo_deca.faa")
        deca_f = achou[0]
    # phmmer uses only the header's first word as the name, so the
    # keys have to be the first word, not the whole header
    bruto = dict(read_fasta(deca_f))
    deca = {n.split()[0]: s for n, s in bruto.items()}
    header = {n.split()[0]: n for n in bruto}
    if len(deca) != len(bruto):
        sys.exit("Names repeated in the first word of the header of "
                 f"{deca_f}. cannot be clustered unambiguously.")
    print(f"decahaem lipoproteins: {len(deca)}  ({deca_f})")
    for n, s in deca.items():
        print(f"  {header[n][:70]}  {len(s)} aa")

    print("\nferramentas:")
    fs = exe("foldseek")
    exe("phmmer")

    bases = {}
    for b in ("pdb", "afdb-swissprot"):
        p = Path.home() / "db" / "foldseek" / b
        if p.with_suffix(".dbtype").is_file() or p.is_file():
            bases[b] = p
    print(f"\nbases foldseek: {', '.join(bases) or 'none'}")
    if not bases:
        sys.exit("Could not find the databases in ~/db/foldseek/.")
    prostt5 = Path.home() / "db" / "prostt5"
    if not prostt5.is_dir():
        sys.exit("Could not find ~/db/prostt5 (needed to search starting "
                 "from sequence, with no structure).")

    tmp = Path(tempfile.mkdtemp(prefix="fsk_"))
    try:
        groups, pairs = familias(deca, tmp)
        print(f"\n{'=' * 74}\nFAMILIES (phmmer all against all, cutoff 1e-50)\n{'=' * 74}")
        for i, g in enumerate(groups, 1):
            rot = chr(ord("A") + i - 1)
            print(f"  family {rot}: {len(g)} proteins")
            for n in g:
                print(f"    {header.get(n, n)[:72]}")
        famA = groups[0] if groups else []
        if len(famA) < 2:
            print("\n  The largest group holds fewer than two proteins. Check the")
            print("  lipo_deca.faa before carrying on.")
            sys.exit(1)
        print(f"\n  family A = the largest group, {len(famA)} proteins.")
        print("  (the manuscript says 6; if the number differs, say so before")
        print("   before using anything from here)")

        print("\ncontroles (estrutura conhecida, resposta conhecida):")
        cache = root / "seeds_uniprot"
        cache.mkdir(exist_ok=True)
        ctrl = {}
        for rot, (q, pdbid, desc) in CONTROLS.items():
            s = uniprot(q, rot, cache)
            if s:
                ctrl[rot] = s
                print(f"                      espera achar {pdbid.upper()}: {desc}")
        if not ctrl:
            sys.exit("\nSem controles cannot validar o pipeline.")

        # a .fasta extension: foldseek decides from the suffix whether the file is
        # sequence or structure, and may not recognise .faa
        consultas = tmp / "consultas.fasta"
        with open(consultas, "w", encoding="utf-8") as fh:
            for n in famA:
                fh.write(f">famA|{n}\n{deca[n]}\n")
            for rot, s in ctrl.items():
                fh.write(f">ctrl|{rot}\n{s}\n")
        n_cons = len(famA) + len(ctrl)
        print(f"\nconsultas: {n_cons} ({len(famA)} of family A, "
              f"{len(ctrl)} controles)")

        resultados, formatos_usados = {}, {}
        for name, base in bases.items():
            out_dir = tmp / f"hits_{name}.m8"
            nthr = str(os.cpu_count() or 2)
            print(f"\nbuscando em {name} (ProstT5 converte sequencia em 3Di; "
                  f"a primeira vez carrega o modelo e demora)...")
            formato, deu = None, False
            for i, fmt in enumerate(FORMATS, 1):
                tdir = tmp / f"t_{name}_{i}"
                r = subprocess.run(
                    [fs, "easy-search", str(consultas), str(base), str(out_dir),
                     str(tdir), "--prostt5-model", str(prostt5),
                     "--format-output", fmt, "-e", "10",
                     "--max-seqs", "2000", "--threads", nthr],
                    capture_output=True, text=True)
                if r.returncode == 0:
                    formato, deu = fmt, True
                    print(f"  easy-search ok with format {i}")
                    break
                print(f"  easy-search formato {i} failed: "
                      f"{(r.stderr or '').strip()[-220:]}")
            if not deu:
                print("  trying in three steps (createdb, search, convertalis)")
                qdb = tmp / f"q_{name}"
                revcomp = subprocess.run([fs, "createdb", str(consultas), str(qdb),
                                     "--prostt5-model", str(prostt5)],
                                    capture_output=True, text=True)
                if revcomp.returncode != 0:
                    print(f"    createdb failed: {(revcomp.stderr or '')[-300:]}")
                    continue
                gerados = sorted(q.name for q in tmp.glob(f"q_{name}*"))
                print(f"    query database files: {gerados}")
                if not any(g.endswith("_ss") for g in gerados):
                    print("    NO _ss layer: ProstT5 produced no 3Di.")
                    print("    Check the model path and the free disk space.")
                    continue
                res = tmp / f"r_{name}"
                rs = subprocess.run([fs, "search", str(qdb), str(base), str(res),
                                     str(tmp / f"t2_{name}"), "-e", "10",
                                     "--max-seqs", "2000", "--alignment-type",
                                     "2", "--threads", nthr],
                                    capture_output=True, text=True)
                if rs.returncode != 0:
                    print(f"    search failed: {(rs.stderr or '')[-300:]}")
                    continue
                for i, fmt in enumerate(FORMATS, 1):
                    rv = subprocess.run([fs, "convertalis", str(qdb), str(base),
                                         str(res), str(out_dir),
                                         "--format-output", fmt],
                                        capture_output=True, text=True)
                    if rv.returncode == 0:
                        formato, deu = fmt, True
                        print(f"    convertalis ok with format {i}")
                        break
                    print(f"    convertalis formato {i} failed: "
                          f"{(rv.stderr or '').strip()[-220:]}")
                if not deu:
                    continue
            formatos_usados[name] = formato
            ncol = len(formato.split(","))
            hits = defaultdict(list)
            if out_dir.is_file():
                for line in open(out_dir, encoding="utf-8", errors="replace"):
                    c = line.rstrip("\n").split("\t")
                    if len(c) < ncol:
                        continue
                    hits[c[0]].append(c)
            resultados[name] = hits
            print(f"  queries with a hit: {len(hits)}/{n_cons}")

        if not resultados:
            sys.exit("\nNo search completed. See the error above.")

        # the column indices have to hold for every database
        distintos = set(formatos_usados.values())
        if len(distintos) > 1:
            print("\n  NOTE: the databases used different output formats")
            for n, f in formatos_usados.items():
                print(f"    {n}: {f}")
            print("  Keeping only the databases that used the most common format,")
            print("  so that no swapped column is printed.")
            comum = max(distintos, key=lambda f:
                        sum(1 for v in formatos_usados.values() if v == f))
            resultados = {n: h for n, h in resultados.items()
                          if formatos_usados[n] == comum}
            formato = comum
        else:
            formato = distintos.pop()
        campos = formato.split(",")
        i_ev = campos.index("evalue")
        i_bt = campos.index("bits")
        i_prob = campos.index("prob") if "prob" in campos else None
        i_qcov = campos.index("qcov") if "qcov" in campos else None
        print(f"\n  output format in Usage: {formato}")

        # ---- validacao do pipeline ----
        print(f"\n{'=' * 74}\nVALIDACAO: OS CONTROLES ACHAM A PROPRIA ESTRUTURA?\n{'=' * 74}")
        ok = {}
        hits_pdb = resultados.get("pdb", {})
        for rot, (_, pdbid, _) in CONTROLS.items():
            key = f"ctrl|{rot}"
            if rot not in ctrl:
                continue
            items = hits_pdb.get(key, [])
            achou = [h for h in items if h[1].lower().startswith(pdbid)]
            best = items[0] if items else None
            if achou:
                h = achou[0]
                extra = ""
                if i_prob is not None:
                    extra += f" prob={h[i_prob]}"
                if i_qcov is not None:
                    extra += f" qcov={h[i_qcov]}"
                print(f"  {rot:17s} ACHOU {pdbid.upper()}  "
                      f"E={h[i_ev]} bits={h[i_bt]}{extra}")
                ok[rot] = True
            else:
                target = (f"{best[1]} (E={best[i_ev]})" if best
                        else "none acerto")
                print(f"  {rot:17s} did NOT find {pdbid.upper()}; best: {target}")
                ok[rot] = False
        if not any(ok.values()):
            print("\n  none controle recuperou a propria estrutura. O pipeline")
            print("  is not funcionando (modelo ProstT5, base, ou os flags).")
            print("  Interpret nothing below.")
            sys.exit(1)
        print(f"\n  {sum(ok.values())} de {len(ok)} controles validaram. Siga.")

        # ---- family A results ----
        for name, hits in resultados.items():
            print(f"\n{'=' * 74}\nFAMILIA A em {name}\n{'=' * 74}")
            algum = False
            for q in sorted(k for k in hits if k.startswith("famA|")):
                algum = True
                print(f"\n  {q[5:][:68]}")
                for h in hits[q][:8]:
                    extra = ""
                    if i_prob is not None:
                        extra += f" prob={h[i_prob]:>5s}"
                    if i_qcov is not None:
                        extra += f" qcov={h[i_qcov]:>5s}"
                    print(f"    {h[1][:34]:34s} E={h[i_ev]:>9s} "
                          f"bits={h[i_bt]:>6s} id={h[2]:>5s}{extra}")
            if not algum:
                print("  no family A protein had a hit in this database.")
                print("  With the controls validated, this is evidence that the")
                print("  family has no close structural relative here - but")
                print("  remember that afdb-swissprot covers reviewed proteins only,")
                print("  so the coverage is narrow.")

        # ---- MtrA against MtrC: the topology question ----
        print(f"\n{'=' * 74}\nTOPOLOGY: DOES FAMILY A LOOK LIKE MtrA OR MtrC?\n{'=' * 74}")
        targets = {p for _, p, _ in CONTROLS.values()}
        achou_algo = False
        for name, hits in resultados.items():
            for q in sorted(k for k in hits if k.startswith("famA|")):
                for h in hits[q]:
                    if any(h[1].lower().startswith(a) for a in targets):
                        achou_algo = True
                        print(f"  {q[5:][:40]:40s} -> {h[1]:12s} "
                              f"E={h[i_ev]} bits={h[i_bt]}")
        if not achou_algo:
            print("  no family A protein hit MtrA, MtrC or OmcA.")
            print("  A pergunta de topologia continua aberta: a figura deve")
            print("  manter o aglomerado compacto e a interrogacao.")

        # ---- output ----
        saida_dir = root / "supplementary"
        saida_dir.mkdir(exist_ok=True)
        outside = saida_dir / "familiaA_foldseek.tsv"
        with open(outside, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["Database", "Query"] + formato.split(",")[1:])
            for name, hits in resultados.items():
                for q, items in sorted(hits.items()):
                    for h in items[:25]:
                        w.writerow([name, q] + h[1:])
        print(f"\nescrito: {outside}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("\n" + "=" * 74 + "\nTERMINOU.\n" + "=" * 74)


if __name__ == "__main__":
    main()
