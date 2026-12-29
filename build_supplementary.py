#!/usr/bin/env python3
"""Assemble ONE workbook holding every supplementary table, one sheet per table.

Output: supplementary/Tables_S1_S9.xlsx (or a single TSV where openpyxl is
missing).

S1 to S6 already exist as TSV files in supplementary/ and are copied as they
are. S7 to S9 are the tables that moved out of the body of the paper, and are
assembled here from the analysis files already in the data directory:

  S7  haem budget, Xiabingiota against Delongbacteria
  S8  cofactor composition against cytochromes of solved structure
  S9  extracellular electron transfer families

THE RULE THIS SCRIPT FOLLOWS: it invents no sheet. Where it cannot find the
source of a table it names the missing file and writes no sheet for it, rather
than filling one with a plausible value.

Usage
  python3 scripts/build_supplementary.py --data-dir DIR
"""
import csv
import glob
import os
import re
import sys

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []

TITLES = {
    "S1": "Genome characteristics",
    "S2": "KEGG module completeness",
    "S3": "Multihaem cytochromes",
    "S4": "Tetrapyrrole biosynthesis genes",
    "S5": "Exported degradative enzymes",
    "S6": "Sandpiper metagenome occurrences",
    "S7": "Haem budget, Xiabingiota against Delongbacteria",
    "S8": "Cofactor composition against reference cytochromes",
    "S9": "Extracellular electron transfer families",
    "S10": "Haem uptake, KEGG orthologue scan",
    "S11": "TonB-dependent receptor copy number",
    "S12": "FRAP/NPNL signature calibration",
    "S13": "Family A, structural search against the PDB",
    "S14": "Multihaem cytochrome families, census",
    "S15": "Multihaem cytochrome families, by protein",
    "S16": "Family A, catalytic site",
    "S17": "Genome provenance and family presence",
}

# file name -> sheet. These come after S9, in the order of this list.
NEW = [
    ("S10", "haem_uptake_KO_scan.tsv"),
    ("S11", "tonb_copy_number.tsv"),
    ("S12", "frap_npnl_signature.tsv"),
    ("S13", "familiaA_foldseek.tsv"),
    ("S14", "censo_familias.tsv"),
    ("S15", "censo_proteinas.tsv"),
    ("S16", "sitio_familiaA.tsv"),
    ("S17", "familia_ambiente.tsv"),
]


# ---------------- translation into English ----------------------------
# The analysis tables were written in Portuguese, but figures and tables
# of the manuscript are in English. The dictionary covers headers and values
# are known; whatever is left over is REPORTED at the end, not guessed at.
DICTIONARY = {
    # cabecalhos de escala_referencia.tsv
    "conjunto": "Set",
    "nome": "Name",
    "acesso_ou_prot": "Accession or protein",
    "aa": "Length (aa)",
    "hemes": "Haems",
    "his_por_heme": "His per haem",
    "met_por_heme": "Met per haem",
    "aa_por_heme": "Residues per haem",
    "nota": "Note",
    # cabecalhos de toolkit_eet.tsv
    "familia": "Family",
    "genomas_no_locus": "Genomes with the family in a cytochrome locus",
    "genomas_xiabingiota": "Xiabingiota genomes",
    "genomas_delongbacteria": "Delongbacteria genomes",
    # headers that appear in other analysis tables
    "genoma": "Genome",
    "especie": "Species",
    "prot": "Protein",
    "proteina": "Protein",
    "filo": "Phylum",
    "contig": "Contig",
    "gene": "Gene",
    "idx": "Index",
    "sinal": "Signal peptide",
    "tmh": "Transmembrane helix",
    "frac_heme": "Haem-bearing fraction",
    "maior_sem_heme": "Largest non-haem stretch",
    "def": "Definition",
    "definicao": "Definition",
    "ko": "KEGG orthologue",
    "grupo": "Cluster",
    "ambiente": "Environment",
    "rotulo": "Label",
    "topologia": "Topology",
    "posicoes": "Positions",
    "ocorrencias": "Occurrences",
    "genomas": "Genomes",
    "total_genomas": "Total genomes",
    "loci_distintos": "Distinct loci",
    "tamanho": "Length",
    "cabecalho": "Header",
    "acesso": "Accession",
    # valores
    "referencia": "reference",
    "flavina (lancadeira)": "Flavin shuttle",
    "flavina": "Flavin shuttle",
    "pilus tipo iv": "Type IV pilus",
    "pilo tipo iv": "Type IV pilus",
    "cytochrome c maturation": "Cytochrome c maturation",
    "outer-membrane porin": "Outer-membrane porin",
    "porina": "Outer-membrane porin",
    "nrfh (desidrogenase de quinol)": "NrfH (quinol dehydrogenase)",
    "redutase de dissulfeto de bacilitiol":
        "Bacillithiol disulfide reductase",
    "oxidase multicobre": "Multicopper oxidase",
    "yes": "yes",
    "no": "no",
    "absent": "absent",
    "present": "present",
    "parcial": "partial",
    "no data": "no data",
}

# Portuguese markers, for the report of what was left untranslated
PT = re.compile(r"[ãõçáéíóúâêôà]|\b(de|do|da|dos|das|no|na|nos|nas|com|sem|"
                r"por|para|cada|citocromo|membrana|externa|quinol|hemo|"
                r"desidrogenase|redutase|lancadeira|ferro|oxido|enxofre|"
                r"nitrato|nitrito|amostra|amostras|genoma|genomas|proteina|"
                r"especie|especies|ambiente|tamanho)\b", re.I)


# headers of the new sheets (S11 to S17): the scripts write the column's
# internal name, while sheets S1-S9 use a written header. Without this the
# os dois estilos.
DICTIONARY.update({
    # S11, TonB copy number
    "proteome_size": "Proteome size (proteins)",
    "per_1000_proteins": "Per 1,000 proteins",
    # S12, assinatura FRAP/NPNL
    "above_cutoff": "Above cutoff",
    "cutoff": "Cutoff",
    # S13, structural search (Foldseek's own names)
    "target": "Target structure",
    "fident": "Fractional identity",
    "alnlen": "Aligned length (aa)",
    "evalue": "E-value",
    "bits": "Bit score",
    "qcov": "Query coverage",
    "tcov": "Target coverage",
    "qlen": "Query length (aa)",
    "tlen": "Target length (aa)",
    # S14, family census
    "family": "Family",
    "n_proteins": "Proteins",
    "n_genomes": "Genomes",
    "density": "Internal density",
    "chained": "Flagged as chained",
    "per_genome": "Proteins per genome",
    "haems_min": "Minimum haems",
    "haems_max": "Maximum haems",
    "haems_median": "Median haems",
    "aa_min": "Minimum length (aa)",
    "aa_max": "Maximum length (aa)",
    "cxxck_total": "CXXCK motifs, total",
    "sister_genomes": "Delongbacteria genomes",
    "flag_reason": "Reason flagged",
    "genomes": "Genomes carrying the family",
    # S15 e S16
    "genome": "Genome",
    "protein": "Protein",
    "cxxch": "CXXCH motifs",
    "cxxck": "CXXCK motifs",
    "cxxck_indep": "CXXCK motifs, independent",
    "hemes_total": "Haems, total",
    # S17, proveniencia
    "environment_category": "Environment category",
    "biosample_text": "BioSample source field",
})
# family_1 ... family_40, so the census needs no entry per family
DICTIONARY.update({"family_%d" % i: "Family %d" % i for i in range(1, 41)})


def traduz(celulas, pendentes, aba):
    out_dir = []
    for c in celulas:
        bruto = str(c).strip()
        key = bruto.lower()
        if key in DICTIONARY:
            out_dir.append(DICTIONARY[key])
            continue
        if bruto and not re.fullmatch(r"[-+0-9.,eE%/ ]+", bruto) \
                and PT.search(bruto):
            pendentes.append((aba, bruto))
        out_dir.append(bruto)
    return out_dir


def acha_base():
    for a in sys.argv[1:]:
        if os.path.isdir(a):
            return a
    for p in DATA_DIR_CANDIDATES:
        if os.path.isdir(p):
            return p
    sys.exit("ERROR: data directory not found. Pass it as"
             " argumento.")


MOJIBAKE = ("\u00e2\u20ac", "\u00c3", "\u00c2")


def conserta_mojibake(s):
    """UTF-8 read as Latin-1 ("Congo a-euro-..."): undone when it closes cleanly."""
    if not isinstance(s, str) or not any(m in s for m in MOJIBAKE):
        return s
    # cp1252 before latin-1: the euro sign, which shows up in this mojibake,
    # does not exist em latin-1, e e justamente a codificacao do Windows/Excel
    # is what mangles UTF-8 bytes read this way.
    for cod in ("cp1252", "latin-1"):
        try:
            r = s.encode(cod).decode("utf-8")
        except (UnicodeEncodeError, UnicodeDecodeError):
            continue
        if "\ufffd" not in r:
            return r
    return s


def le_tsv(path):
    with open(path, newline="", errors="replace") as f:
        header = f.readline().rstrip("\n")
        sep = max(("\t", ",", ";"), key=header.count)
    with open(path, newline="", errors="replace") as f:
        return [[conserta_mojibake(c) for c in r] for r in csv.reader(f, delimiter=sep) if any(c.strip()
                                                               for c in r)]


def median(v):
    s = sorted(v)
    n = len(s)
    if n == 0:
        return None
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


# ---------------- S7: haem budget across both phyla -------------------
def monta_s7(base, warnings):
    """Needs cytochrome and haem counts for all 22 genomes."""
    # count_cxxch.py already writes this table straight from the 22 proteomes;
    # when it is there, there is nothing to search for, and the warning only confused.
    pronta = os.path.join(base, "supplementary", "Table_S7_haem_budget.tsv")
    if os.path.isfile(pronta):
        rows = le_tsv(pronta)
        if rows and len(rows) > 1:
            print("   S7: %s (%d rows)"
                  % (os.path.basename(pronta), len(rows) - 1))
            return rows
    cands = [os.path.join(base, "figures", n) for n in
             ("Figure_1_data.tsv", "Figure_2_data.tsv")]
    cands += glob.glob(os.path.join(base, "**", "*trait*by*genome*.tsv"),
                       recursive=True)
    cands += glob.glob(os.path.join(base, "**", "traits_by_genome.tsv"),
                       recursive=True)
    for c in cands:
        if not os.path.isfile(c):
            continue
        rows = le_tsv(c)
        if not rows:
            continue
        header = [x.strip() for x in rows[0]]
        # needs one column per genome: at least 20 data columns
        if len(header) < 20:
            continue
        # find the multi-haem cytochrome row and the haem row
        def fetch(pattern):
            for r in rows[1:]:
                label = " ".join(r[:2]).lower()
                if re.search(pattern, label):
                    return r
            return None
        r_cit = fetch(r"multi-?h[ae]+m.*cytochrome|cytochrome.*4\+")
        if r_cit is None:
            continue
        # which columns belong to each phylum, by the genome name
        n_fixas = sum(1 for x in header if not re.search(r"sp\d{6,}", x))
        names = header[n_fixas:]
        if len(names) < 20:
            continue
        xi, de = [], []
        for j, name in enumerate(names):
            try:
                v = float(r_cit[n_fixas + j])
            except (ValueError, IndexError):
                continue
            target = xi if re.match(r"(BS150m|CAIWAD01|CAYFPS01|CAZMSD01|"
                                  r"G963663545|JACKCN01|JAUIFJ01)", name) \
                else de
            target.append(v)
        if len(xi) < 8 or len(de) < 8:
            continue
        print("   S7: cytochrome counts read from %s"
              % os.path.relpath(c, base))
        print("       Xiabingiota n=%d, Delongbacteria n=%d" % (len(xi),
                                                                len(de)))
        return [["Measure", "Xiabingiota (n=%d)" % len(xi),
                 "Delongbacteria (n=%d)" % len(de)],
                ["Multihaem cytochromes per genome, median",
                 "%g" % median(xi), "%g" % median(de)],
                ["Multihaem cytochromes per genome, range",
                 "%g-%g" % (min(xi), max(xi)), "%g-%g" % (min(de), max(de))]]
    warnings.append("S7: no table found with cytochrome counts for the"
                  " 22 genomes. Looked in figures/Figure_1_data.tsv,"
                  " figures/Figure_2_data.tsv e */traits_by_genome.tsv."
                  " Tell me which file holds those counts.")
    return None


# ---------------- S8 e S9: copia direta do TSV de analise -------------
def monta_de_arquivo(base, names, label, warnings, exigir=()):
    for name in names:
        for c in glob.glob(os.path.join(base, "**", name), recursive=True):
            rows = le_tsv(c)
            if not rows:
                continue
            header = " ".join(rows[0]).lower()
            if exigir and not all(e in header for e in exigir):
                continue
            print("   %s: read from %s (%d rows)"
                  % (label, os.path.relpath(c, base), len(rows) - 1))
            return rows
    warnings.append("%s: could not find %s no HD." % (label, " ou ".join(names)))
    return None


def main():
    base = acha_base()
    print("Directory: %s" % base)
    sup = os.path.join(base, "supplementary")
    abas, warnings = [], []

    for n in ("S1", "S2", "S3", "S4", "S5", "S6"):
        achou = sorted(glob.glob(os.path.join(sup, "Table_%s_*.tsv" % n)))
        if achou:
            rows = le_tsv(achou[0])
            print("   %s: %s (%d rows)" % (n, os.path.basename(achou[0]),
                                             len(rows) - 1))
            abas.append((n, TITLES[n], rows))
        else:
            warnings.append("%s: could not find supplementary/Table_%s_*.tsv"
                          % (n, n))

    s7 = monta_s7(base, warnings)
    if s7:
        abas.append(("S7", TITLES["S7"], s7))
    s8 = monta_de_arquivo(base, ("escala_referencia.tsv",), "S8", warnings,
                          exigir=("hemes",))
    if s8:
        abas.append(("S8", TITLES["S8"], s8))
    s9 = monta_de_arquivo(base, ("toolkit_eet.tsv",), "S9", warnings)
    if s9:
        abas.append(("S9", TITLES["S9"], s9))

    for n, path in NEW:
        rows = monta_de_arquivo(base, (path,), n, warnings)
        if rows:
            abas.append((n, TITLES[n], rows))

    if not abas:
        sys.exit("ERROR: no table found.")

    pendentes = []
    abas = [(n, t, [traduz(r, pendentes, n) for r in rows])
            for n, t, rows in abas]

    os.makedirs(sup, exist_ok=True)
    last = abas[-1][0]
    target = os.path.join(sup, "Tables_S1_%s.xlsx" % last)
    outros = [os.path.basename(x) for x in
              glob.glob(os.path.join(sup, "Tables_S1_S*.xlsx"))
              if os.path.basename(x) != os.path.basename(target)]
    if outros:
        warnings.append("an old-range workbook sits beside it: %s. Delete it to "
                      "so as not to send the wrong one." % ", ".join(sorted(outros)))
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font
        wb = Workbook()
        wb.remove(wb.active)
        for n, title, rows in abas:
            ws = wb.create_sheet(n)
            ws.append(["Table %s. %s" % (n, title)])
            ws["A1"].font = Font(bold=True)
            ws.append([])
            for r in rows:
                ws.append(r)
            for j, c in enumerate(rows[0][:12], start=1):
                width = max([len(str(c))] +
                           [len(str(r[j - 1])) for r in rows[1:61]
                            if len(r) >= j])
                ws.column_dimensions[ws.cell(row=3, column=j)
                                     .column_letter].width = min(60, width + 2)
            ws.cell(row=3, column=1).font = Font(bold=True)
        wb.save(target)
        print("\ngravado: %s (%d abas)" % (target, len(abas)))
    except ImportError:
        target = os.path.join(sup, "Tables_S1_S9.tsv")
        with open(target, "w") as g:
            for n, title, rows in abas:
                g.write("### Table %s. %s\n" % (n, title))
                for r in rows:
                    g.write("\t".join(str(x) for x in r) + "\n")
                g.write("\n")
        print("\nopenpyxl is not installed, so a single TSV was written:")
        print("written: %s (%d tables)" % (target, len(abas)))
        print("For the .xlsx: conda install openpyxl  (or pip install openpyxl)")

    print("\nabas escritas: %s" % ", ".join(n for n, _, _ in abas))
    missing = [n for n in TITLES if n not in {a[0] for a in abas}]
    if missing:
        print("NOT written: %s" % ", ".join(sorted(missing)))
    for a in warnings:
        print("WARNING: %s" % a)

    if pendentes:
        vistos, items = set(), []
        for aba, text in pendentes:
            if (aba, text) not in vistos:
                vistos.add((aba, text))
                items.append((aba, text))
        print("\n" + "=" * 78)
        print("CELULAS AINDA EM PORTUGUES (%d distintas)" % len(items))
        print("Nothing was guessed at. Send this list over and back comes the")
        print("a complete dictionary for the script.")
        for aba, text in items[:40]:
            print("   [%s] %s" % (aba, text[:70]))
        if len(items) > 40:
            print("   ... %d more" % (len(items) - 40))
    else:
        print("\nnenhuma celula em portugues restante.")
    print("=== TERMINADO: monta_suplementar.py ===")


if __name__ == "__main__":
    main()
