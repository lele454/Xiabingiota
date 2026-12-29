#!/usr/bin/env python3
"""Shared helpers for the Xiabingiota analysis scripts.

Every script here reads from one data directory that is **not** part of this
repository (the assemblies, proteomes and annotation tables are too large to
version). The directory is resolved in this order:

  1. ``--data-dir PATH`` on the command line
  2. the first positional argument, if it names a directory
  3. the ``XIABINGIOTA_DATA`` environment variable
  4. ``./data`` beside the repository root

README.md documents the layout the scripts expect inside it.
"""

import csv
import os
import re
import sys
from pathlib import Path

ENV_VAR = "XIABINGIOTA_DATA"


def data_dir(argv=None, required=("supplementary",), strict=True):
    """Return the data directory as a Path.

    With ``strict`` (the default) an unresolved directory exits with a message
    that names every way of setting it. With ``strict=False`` the function
    returns ``None`` and prints nothing, so a module can resolve the directory
    at import time and still let ``--help`` work where the data are absent.
    """
    argv = list(sys.argv[1:] if argv is None else argv)
    chosen = None
    if "--data-dir" in argv:
        i = argv.index("--data-dir")
        if i + 1 < len(argv):
            chosen = argv[i + 1]
    if chosen is None:
        for a in argv:
            if not a.startswith("-") and os.path.isdir(a):
                chosen = a
                break
    if chosen is None:
        chosen = os.environ.get(ENV_VAR)
    if chosen is None:
        here = Path(__file__).resolve().parent
        for candidate in (here / "data", here.parent / "data"):
            if candidate.is_dir():
                chosen = str(candidate)
                break
    if chosen is None:
        if not strict:
            return None
        sys.exit(
            "ERROR: no data directory found.\n"
            "  Set %s, pass --data-dir PATH, or place the data in ./data\n"
            "  See README.md for the expected layout." % ENV_VAR)
    base = Path(chosen).expanduser().resolve()
    missing = [s for s in required if not (base / s).is_dir()]
    if missing:
        if not strict:
            return None
        sys.exit("ERROR: %s does not look like the data directory: missing %s"
                 % (base, ", ".join(missing)))
    if strict:
        print("Data directory: %s" % base)
    return base


def genome_table(base, phyla=("Xiabingiota", "Delongbacteria")):
    """Read Table S1. Returns {accession: {...}} for the requested phyla."""
    path = base / "supplementary" / "Table_S1_genomes.tsv"
    if not path.is_file():
        sys.exit("ERROR: %s not found" % path)
    out = {}
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            accession = (row.get("Accession") or "").strip()
            phylum = (row.get("Phylum") or "").strip()
            if not accession or (phyla and phylum not in phyla):
                continue
            out[accession] = {
                "phylum": phylum,
                "label": (row.get("Genome") or "").strip(),
                "species": (row.get("Proposed name") or row.get("Species") or "").strip(),
                "proteins": _number(row.get("Protein-coding genes")),
                "completeness": _number(row.get("Completeness (%)")),
            }
    return out


def _number(value):
    try:
        return float(str(value).replace(",", "."))
    except (TypeError, ValueError):
        return None


def column_map(base, genomes):
    """Map the column names used in annotation tables to Table S1 accessions.

    Annotation tables key genomes by their GTDB label, by accession, or by a
    hyphenated short form, and one genome of this set is deposited under two
    accessions. An optional ``supplementary/genome_aliases.tsv`` with columns
    ``alias`` and ``accession`` covers any name the rules below miss.
    """
    mapping = {}
    for accession, info in genomes.items():
        keys = {accession, accession.split(".")[0], info["label"]}
        match = re.match(r"GC[AF]_(\d+)", accession)
        if match:
            digits = match.group(1).lstrip("0")
            keys |= {"GCA-" + digits, "GCA_" + digits}
        for key in keys:
            if key:
                mapping.setdefault(key, accession)
    aliases = base / "supplementary" / "genome_aliases.tsv"
    if aliases.is_file():
        with open(aliases, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                alias = (row.get("alias") or "").strip()
                accession = (row.get("accession") or "").strip()
                if alias and accession in genomes:
                    mapping[alias] = accession
    return mapping


def resolve_columns(header, mapping, skip=()):
    """Map header positions to accessions; return (columns, unmatched names).

    Unmatched names are returned rather than dropped: a genome column that no
    rule matches would otherwise shrink the sample size silently.
    """
    columns, unmatched = {}, []
    for i, name in enumerate(header):
        name = name.strip()
        if not name or name in skip:
            continue
        if name in mapping:
            columns[i] = mapping[name]
        else:
            unmatched.append(name)
    return columns, unmatched
