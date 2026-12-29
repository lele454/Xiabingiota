#!/usr/bin/env python3
"""The surface gate of Xiabingiota, genome by genome.

Pulls into one table: species, completeness, contamination, cytochrome
inventory, terminal acceptor (NrfA against octahaem) and the decahaem
lipoprotein. It answers two questions:

  1. Are the 3 genomes without the lipoprotein the least complete ones? If they
     are, the absence is an artefact of recovering a single-copy gene, and the
     gate holds for the whole phylum.
  2. Does the presence of the gate track NrfA against the octahaem?

It estimates nothing. Where a column is missing it prints what it found and
stops, naming the file. It writes nothing to disk.

Usage
  python3 scripts/porin_per_genome.py --data-dir DIR
"""

import csv
import os
import re
import statistics
import sys

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

ROOTS = [str(_DATA)] if _DATA else []

LIPOPROTEIN = "LIPO"
KO_NRFA = "K03385"
KO_OCTA = "K10535"
# Decahaem class: the window the known surface gates fall in
# (MtrC, OmcA, MtrA). We count canonical CXXCH only, so a decahaem protein
# with one divergent site comes out as 9.
DECA_MIN, DECA_MAX = 8, 11


def acha_raiz(argv):
    if len(argv) > 1:
        if not os.path.isdir(argv[1]):
            sys.exit(f"ERROR: {argv[1]} is not a directory.")
        return argv[1]
    for r in ROOTS:
        if os.path.isdir(r):
            return r
    sys.exit("ERROR: no known root directory exists. Pass the data directory as an argument.")


def find_first(root, *names):
    for name in names:
        p = os.path.join(root, name)
        if os.path.isfile(p):
            return p
    targets = {os.path.basename(n) for n in names}
    for base, _d, arqs in os.walk(root):
        for a in arqs:
            if a in targets:
                return os.path.join(base, a)
    return None


def acha_todos(root, pattern, exts=(".tsv", ".csv")):
    rx = re.compile(pattern, re.I)
    out = []
    for base, _d, arqs in os.walk(root):
        for a in arqs:
            if a.lower().endswith(exts) and rx.search(a):
                out.append(os.path.join(base, a))
    return sorted(out)


def le_tabela(path):
    with open(path, newline="") as fh:
        sample = fh.read(8192)
        fh.seek(0)
        sep = "\t" if sample.count("\t") >= sample.count(",") else ","
        leitor = csv.DictReader(fh, delimiter=sep)
        return (leitor.fieldnames or []), list(leitor)


def column(header, *patterns):
    for p in patterns:
        rx = re.compile(p, re.I)
        for c in header:
            if rx.search(c):
                return c
    return None


def col_numerica(header, rows, *patterns, teto=None):
    """Match the pattern AND check that the content is numeric. The ceiling
    rejects a column of similar name but the wrong scale (a fraction where a
    percentage is expected)."""
    for p in patterns:
        rx = re.compile(p, re.I)
        for c in header:
            if not rx.search(c):
                continue
            vals = [r.get(c) for r in rows if r.get(c) not in (None, "")]
            if not vals:
                continue
            nums = []
            for v in vals:
                try:
                    nums.append(float(v))
                except (TypeError, ValueError):
                    pass
            if len(nums) < 0.8 * len(vals):
                continue
            if teto is not None and max(nums) > teto:
                continue
            return c
    return None


def norm(g):
    g = str(g).strip().replace("-", "_")
    return re.sub(r"\.\d+$", "", g)


def genoma_de(pid):
    return pid.split("__")[0] if "__" in pid else pid


def le_signalp(path):
    pred = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            campos = line.rstrip("\n").split("\t")
            if len(campos) >= 2:
                pred[campos[0].split()[0]] = campos[1]
    if not pred:
        sys.exit(f"ERROR: {path} yielded no prediction.")
    return pred


def le_hemos(root):
    for p in (acha_todos(root, r"confere_signalp|citocromo|cytochrome|multihem|table_?s3|anatomia")
              + acha_todos(root, r".")):
        try:
            header, rows = le_tabela(p)
        except (OSError, UnicodeDecodeError, csv.Error):
            continue
        if not rows:
            continue
        c_id = column(header, r"^(protein|proteina|id)$")
        if not c_id:
            continue
        am = [str(r.get(c_id) or "") for r in rows[:50]]
        am = [v for v in am if v]
        if not am or sum(1 for v in am if "__" in v) < 0.5 * len(am):
            continue
        c_h = col_numerica(header, rows, r"^(hemos|hemes|n_hemos|n_hemes|motivos)$", r"hemo|heme|motiv")
        if not c_h:
            continue
        m = {}
        for r in rows:
            try:
                m[str(r.get(c_id)).strip()] = int(float(r.get(c_h)))
            except (TypeError, ValueError):
                continue
        if m:
            print(f"  haems: {p}  (id={c_id}, haems={c_h}, n={len(m)})")
            return m
    return {}


def le_s1(root, genomes):
    """{genome: {species, completeness, contamination}} for the genomes asked for."""
    target = set(genomes)
    for p in (acha_todos(root, r"table_?s1|tabela_?s1|metadad|metadata|genomas?|quality")
              + acha_todos(root, r".")):
        try:
            header, rows = le_tabela(p)
        except (OSError, UnicodeDecodeError, csv.Error):
            continue
        if not rows:
            continue
        c_g = column(header, r"^(genoma|genome|accession|assembly)", r"genom|accession|assembly")
        if not c_g:
            continue
        casam = {norm(r.get(c_g)) for r in rows} & target
        if len(casam) < len(target):          # must cover all 11
            continue
        c_comp = col_numerica(header, rows, r"^(completude|completeness)", r"complet", teto=100.0)
        c_cont = col_numerica(header, rows, r"^(contamina|contamination)", r"contamin", teto=100.0)
        c_esp = column(header, r"^(especie|species|nome|name|taxon)$", r"especie|species|organism|taxon")
        if not c_comp:
            continue
        out = {}
        for r in rows:
            g = norm(r.get(c_g))
            if g not in target:
                continue
            try:
                comp = float(r.get(c_comp))
            except (TypeError, ValueError):
                continue
            try:
                cont = float(r.get(c_cont)) if c_cont else float("nan")
            except (TypeError, ValueError):
                cont = float("nan")
            out[g] = {"species": str(r.get(c_esp) or "").strip() if c_esp else "",
                      "completeness": comp, "contamination": cont}
        if len(out) == len(target):
            print(f"  qualidade: {p}  (genome={c_g}, completeness={c_comp}, "
                  f"contamination={c_cont}, species={c_esp})")
            return out
    return {}


def le_aceptor(root, genomes):
    """
    {genome: 'NrfA'|'octa'|'both'|'none'}, by three routes, in this order:
      A) a per-protein table (protein + KO + score_ratio), genome from the id;
      B) a per-genome table with one column per KO;
      C) a transposed matrix: KOs in the rows, genomes in the columns, each
         column named by a label carrying 'sp<digits>' from the accession.
    """
    target = set(genomes)
    cands = (acha_todos(root, r"annot|anota|kofam|kegg|\bko\b|presence|presenca|table_?s[24]")
             + acha_todos(root, r"."))
    vistos = set()
    for p in cands:
        if p in vistos:
            continue
        vistos.add(p)
        try:
            header, rows = le_tabela(p)
        except (OSError, UnicodeDecodeError, csv.Error):
            continue
        if not rows or not header:
            continue

        # guard: the header and the rows must have the same number of fields.
        # DictReader fills what is missing with None and dumps any excess under None.
        bad = sum(1 for r in rows[:200]
                    if None in r or any(v is None for v in r.values()))
        if bad > 0.02 * max(1, len(rows[:200])):
            print(f"  (pulando {os.path.basename(p)}: {bad} rows with a number of "
                  f"campos diferente do cabecalho)")
            continue

        c_ko = column(header, r"^(ko|ko_id|orthology|kegg)$", r"^ko$|\bko\b")

        # ---- route A: per protein -------------------------------------
        c_prot = column(header, r"^(protein|proteina)$")
        if c_ko and c_prot:
            am = [str(r.get(c_prot) or "") for r in rows[:50]]
            am = [v for v in am if v]
            if am and sum(1 for v in am if "__" in v) >= 0.5 * len(am):
                kos = {str(r.get(c_ko) or "").strip() for r in rows}
                if KO_NRFA in kos or KO_OCTA in kos:
                    c_val = col_numerica(header, rows, r"score_ratio|^ratio$|razao|bitscore|score")
                    st = {g: [False, False] for g in target}
                    for r in rows:
                        g = norm(genoma_de(str(r.get(c_prot) or "")))
                        if g not in st:
                            continue
                        ko = str(r.get(c_ko) or "").strip()
                        if ko not in (KO_NRFA, KO_OCTA):
                            continue
                        ok = True
                        if c_val:
                            try:
                                ok = float(r.get(c_val)) >= 1.0
                            except (TypeError, ValueError):
                                ok = False
                        if ok:
                            st[g][0 if ko == KO_NRFA else 1] = True
                    print(f"  acceptor: {p}  (per protein: {c_prot} + {c_ko}, "
                          f"cutoff at {c_val} >= 1.0)")
                    return {g: label(a, b) for g, (a, b) in st.items()}

        c_g = column(header, r"^(genoma|genome|accession|assembly)$", r"genom|accession|assembly")

        # ---- route B: KOs in the columns --------------------------------
        if c_g and len({norm(r.get(c_g)) for r in rows} & target) >= len(target):
            cn = next((c for c in header if KO_NRFA in c), None)
            co = next((c for c in header if KO_OCTA in c), None)
            if cn and co:
                def tem(v):
                    v = str(v or "").strip().lower()
                    if v in ("1", "true", "yes", "yes", "present", "present", "t"):
                        return True
                    try:
                        return float(v) >= 1.0
                    except ValueError:
                        return False
                out = {norm(r.get(c_g)): label(tem(r.get(cn)), tem(r.get(co)))
                       for r in rows if norm(r.get(c_g)) in target}
                if len(out) == len(target):
                    print(f"  acceptor: {p}  (KOs in the columns: {cn} / {co})")
                    return out
            # rota longa per genome
            if c_ko:
                kos = {str(r.get(c_ko) or "").strip() for r in rows}
                if KO_NRFA in kos and KO_OCTA in kos:
                    c_val = col_numerica(header, rows, r"ratio|razao|bitscore|score|presen")
                    st = {g: [False, False] for g in target}
                    for r in rows:
                        g = norm(r.get(c_g))
                        if g not in st:
                            continue
                        ko = str(r.get(c_ko) or "").strip()
                        if ko not in (KO_NRFA, KO_OCTA):
                            continue
                        ok = True
                        if c_val:
                            try:
                                ok = float(r.get(c_val)) >= 1.0
                            except (TypeError, ValueError):
                                ok = False
                        if ok:
                            st[g][0 if ko == KO_NRFA else 1] = True
                    print(f"  acceptor: {p}  (long per genome: {c_ko}, value={c_val})")
                    return {g: label(a, b) for g, (a, b) in st.items()}

        # ---- rota C: matriz transposta ----------------------------------
        if c_ko:
            kos = {str(r.get(c_ko) or "").strip() for r in rows}
            if KO_NRFA not in kos or KO_OCTA not in kos:
                continue
            # every column carrying sp<digits> of one of the target accessions
            mapping = {}
            for c in header:
                for m in re.finditer(r"sp(\d{6,})", str(c)):
                    for g in target:
                        if g.split("_")[-1].lstrip("0") == m.group(1).lstrip("0"):
                            mapping[c] = g
            if len(set(mapping.values())) < len(target):
                print(f"  (pulando {os.path.basename(p)}: columns cover "
                      f"{len(set(mapping.values()))} of the {len(target)} genomes)")
                continue
            st = {g: [False, False] for g in target}
            for r in rows:
                ko = str(r.get(c_ko) or "").strip()
                if ko not in (KO_NRFA, KO_OCTA):
                    continue
                for c, g in mapping.items():
                    v = str(r.get(c) or "").strip()
                    try:
                        ok = float(v) >= 1.0
                    except ValueError:
                        ok = v.lower() in ("yes", "yes", "true", "present", "present")
                    if ok:
                        st[g][0 if ko == KO_NRFA else 1] = True
            print(f"  acceptor: {p}  (matriz transposta: KO em {c_ko}, "
                  f"{len(mapping)} genome columns)")
            return {g: label(a, b) for g, (a, b) in st.items()}
    return {}


def label(nrfa, octa):
    if nrfa and octa:
        return "ambos"
    if nrfa:
        return "NrfA"
    if octa:
        return "octa"
    return "none"


def main():
    root = acha_raiz(sys.argv)
    print(f"Directory: {root}\n")
    print("Files:")

    p_pred = find_first(root, "signalp_out/prediction_results.txt", "prediction_results.txt")
    p_alvos = find_first(root, "signalp_in/targets.tsv", "targets.tsv")
    if not p_pred or not p_alvos:
        sys.exit("ERROR: prediction_results.txt and targets.tsv are both needed.")
    pred = le_signalp(p_pred)
    cab_a, targets = le_tabela(p_alvos)
    print(f"  signalp: {p_pred} ({len(pred)} predicoes)")

    c_id = column(cab_a, r"^(protein|proteina|id)$")
    c_gen = column(cab_a, r"^(accession|genoma|genome)$")
    c_sem = column(cab_a, r"^sem_n_term$")
    c_org = column(cab_a, r"^(origem|origin)$")
    if not c_id:
        sys.exit(f"ERROR: no protein column in {p_alvos}. Columns: {cab_a}")

    haems = le_hemos(root)
    if not haems:
        sys.exit("ERROR: no table of haems per protein found.")

    rx_cito = re.compile(r"citocromo|cytochrome|cito|cyt|multihem", re.I)
    cito = []
    for r in targets:
        pid = str(r.get(c_id) or "").strip()
        if not pid:
            continue
        if c_org and not rx_cito.search(str(r.get(c_org) or "")):
            continue
        h = haems.get(pid)
        t = pred.get(pid)
        if h is None or h < 4 or t is None:
            continue
        if c_sem and str(r.get(c_sem) or "").strip().lower() in ("1", "true", "yes", "yes", "t"):
            continue
        cito.append({"id": pid, "genome": norm(r.get(c_gen) if c_gen else genoma_de(pid)),
                     "haems": h, "tipo": t})

    genomes = sorted({p["genome"] for p in cito})
    if len(genomes) != 11:
        print(f"\nAVISO: {len(genomes)} genomes, expected 11 (the Xiabingiota ones).")
        print("  If both phyla went in, run lipoprotein_per_genome.py first to see.")
    print(f"  usable cytochromes: {len(cito)} em {len(genomes)} genomes")

    s1 = le_s1(root, genomes)
    acc = le_aceptor(root, genomes)

    missing = []
    if not s1:
        missing.append("a quality table covering the 11 genomes, with completeness "
                     "(Table_S1 ou bac120_metadata)")
    if not acc:
        missing.append(f"a KO table with {KO_NRFA} (NrfA) e {KO_OCTA} (octahaem) "
                     "for the 11 genomes")
    if missing:
        print("\n" + "=" * 86)
        print("STOPPING WITH NO VERDICT")
        print("=" * 86)
        for f in missing:
            print(f"  Falta: {f}")
        print("\n  Genomes that have to be covered:")
        for g in genomes:
            print(f"    {g}")
        sys.exit(1)

    # ---- table -------------------------------------------------------------
    rows = []
    for g in genomes:
        ps = [p for p in cito if p["genome"] == g]
        lip = sorted((p["haems"] for p in ps if p["tipo"] == LIPOPROTEIN), reverse=True)
        deca = [h for h in lip if DECA_MIN <= h <= DECA_MAX]
        rows.append({
            "genome": g,
            "species": s1[g]["species"][:26],
            "comp": s1[g]["completeness"],
            "cont": s1[g]["contamination"],
            "cito": len(ps),
            "haems": sum(p["haems"] for p in ps),
            "lipo": lip,
            "deca": deca,
            "acc": acc.get(g, "?"),
        })

    print("\n" + "=" * 86)
    print("per genome")
    print("=" * 86)
    print(f"{'genome':<16}{'species':<27}{'comp':>6}{'cont':>6}{'cito':>5}"
          f"{'haems':>6}  {'acceptor':<8}{'LIPO (haems)':<16}{'porta':>6}")
    print("-" * 86)
    for L in sorted(rows, key=lambda x: (not x["deca"], -x["comp"])):
        lipos = ",".join(str(h) for h in L["lipo"]) or "-"
        print(f"{L['genome']:<16}{L['species']:<27}{L['comp']:>6.1f}{L['cont']:>6.1f}"
              f"{L['cito']:>5}{L['haems']:>6}  {L['acc']:<8}{lipos:<16}"
              f"{('yes' if L['deca'] else 'no'):>6}")

    com = [L for L in rows if L["deca"]]
    without = [L for L in rows if not L["deca"]]

    # ---- question 1: completeness -----------------------------------------
    print("\n" + "=" * 86)
    print(f"1. IS THE ABSENCE OF THE GATE AN ARTEFACT? (gate = LIPO of {DECA_MIN}-{DECA_MAX} haems)")
    print("=" * 86)
    for rot, group in (("with gate", com), ("without gate", without)):
        if not group:
            print(f"  {rot}: none")
            continue
        cps = sorted(L["comp"] for L in group)
        cts = sorted(L["cito"] for L in group)
        print(f"  {rot} (n={len(group)}): median completeness {statistics.median(cps):.1f}"
              f" (min {cps[0]:.1f}, max {cps[-1]:.1f}) | median cytochromes"
              f" {statistics.median(cts):.0f} (min {cts[0]}, max {cts[-1]})")
    if com and without:
        print("\n  Rank of the gateless genomes, least to most complete:")
        ordem_c = sorted(rows, key=lambda x: x["comp"])
        ordem_n = sorted(rows, key=lambda x: x["cito"])
        for L in without:
            print(f"    {L['genome']}: completeness {1 + ordem_c.index(L)}o de {len(rows)}"
                  f" | cytochrome inventory {1 + ordem_n.index(L)}o de {len(rows)}")
        pior_comp = all(L["comp"] <= min(x["comp"] for x in com) for L in without)
        pior_inv = all(L["cito"] <= min(x["cito"] for x in com) for L in without)
        print()
        if pior_comp:
            print("  Every gateless genome sits below every genome with a gate on")
            print("  completeness: the absence is probably a recovery artefact.")
        elif pior_inv:
            print("  Completeness does not separate them, but every gateless genome has the")
            print("  smallest cytochrome inventory: still consistent with loss of a single-copy")
            print("  gene, only the evidence is weaker than low completeness would be.")
        else:
            print("  Neither completeness nor inventory separates gateless from gated genomes:")
            print("  the absence is not explained by recovery, and is to be taken seriously.")

    # ---- pergunta 2: filogenia ---------------------------------------------
    print("\n" + "=" * 86)
    print("2. DOES THE GATE TRACK THE TERMINAL ACCEPTOR?")
    print("=" * 86)
    kinds = sorted({L["acc"] for L in rows})
    print(f"  {'acceptor':<10}{'with gate':>10}{'without gate':>10}")
    print("  " + "-" * 30)
    for t in kinds:
        print(f"  {t:<10}{sum(1 for L in com if L['acc'] == t):>10}"
              f"{sum(1 for L in without if L['acc'] == t):>10}")
    print(f"\n  n = {len(rows)} genomes, {len(without)} without a gate. Any formal test here")
    print("  has no power at all; the table is to look at, not to compute a p from.")

    print("\n" + "=" * 86)
    print("DONE. Nothing was written to disk.")
    print("=" * 86)


if __name__ == "__main__":
    main()
