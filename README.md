# Xiabingiota phyl. nov. — comparative genomics

Analysis and figure code for the manuscript

> An uncultivated bacterial phylum acquires from its environment all the heme
> its respiratory chain requires

Xiabingiota is the phylum labelled `CAIWAD01` in GTDB R232; its sister phylum
Delongbacteria is labelled `UBA4055`. Both are represented by 11 genomes. The
scripts here take those genomes from public archives, annotate them, build the
phylogeny, and produce every figure and supplementary table in the paper.

Nothing in this repository invents a number. Every script reads the files the
earlier stages wrote and prints what it found, including the cases where it
found nothing.

## The data directory

No script carries a path to anyone's disk. Each one resolves its data directory
in this order, and stops at the first that is set:

1. `--data-dir PATH` on the command line
2. the first positional argument
3. the `XIABINGIOTA_DATA` environment variable
4. `./data` relative to the working directory

So either of these works:

```bash
export XIABINGIOTA_DATA=/path/to/filos_sem_nome
python3 scripts/annotate_phylum.py

python3 scripts/annotate_phylum.py --data-dir /path/to/filos_sem_nome
```

If none of the four resolves to a directory, the script exits with a message
that names all four options rather than a traceback.

### Layout inside it

The stages write numbered directories. A script reads the ones before it and
writes its own:

```
<data dir>/
  00_gtdb_metadata/        bac120_metadata.tsv.gz, bac120.tree (downloaded)
  01_type_check/           type_candidates.tsv
  02_genomes/              <accession>.fna
  03_proteins/             <accession>.faa
  05_sister_comparison/    sister_traits.tsv
  07_niche/                environment and co-occurrence tables
  08_type_validation/      type_validation.tsv, 16S_sequences.fna
  09_phylogeny/            taxa.tsv, ribosomal.*, gtdb_bac120.*
  11_octaheme_test/
  12_final_phylogeny/      *_final.treefile, group_support.tsv
  14_respiration_evolution/
  15_functional_profile/   ko_presence.tsv, modules.tsv, annotation_*.tsv
  16_heme/                 heme_genes.tsv
  17_octaheme_xiabingiota/
  18_heme_estrutural/
  figures/                 the PDFs
  supplementary/           the tables
```

The genomes, proteomes and GTDB release files are public downloads of tens of
gigabytes and are not in this repository; `.gitignore` keeps `data/` out.

### Genome accession aliases

One genome of Xiabingiota, *Nanshea lacustris*, appears under two accessions in
the project's own tables (`GCA_903876255.1` in the genome table,
`sp903910645` in the per-genome columns of some outputs). A script that cannot
match a column silently drops that genome and reports a sample of 10 instead of
11. To avoid that, every script that reads per-genome columns loads
`supplementary/genome_aliases.tsv` if it is present:

```
alias	accession
CAIWAD01 sp903910645	GCA_903876255.1
```

and prints a warning naming any column it could not match. Check that warning
before trusting a count.

### Files that are versioned here, not in the data directory

Two small hand-curated tables live in `supplementary/` in this repository,
because they are inputs the scripts cannot derive:

- `genome_aliases.tsv` — the accession aliases above.
- `genome_redox_state.tsv` — the redox state of each Xiabingiota genome's
  environment (anoxic, aerated with anoxic microniches, or not determined),
  read off the sample metadata by hand. Eleven rows, one per genome.

## Installing

```bash
python3 -m pip install -r requirements.txt
```

Python 3.9 or later. `figure_geography.py` additionally needs cartopy, which is
best installed with conda; every other script runs without it.

### External programs

Not Python packages. The scripts search `PATH` and the usual conda prefixes and
exit with an install hint when one is missing.

| Program | Used by |
|---|---|
| HMMER (`hmmsearch`, `hmmalign`, `hmmbuild`, `phmmer`) | annotation, every domain scan |
| IQ-TREE 3 (`iqtree3`) | `phylogeny_screen.py`, `phylogeny_final.py`, gene trees |
| MAFFT (`mafft`) | `receptor_his_signature.py`, `octaheme_test.py` |
| Prodigal (`prodigal`) | gene calling for downloaded reference genomes |
| DIAMOND (`diamond`) | all-against-all protein comparisons |
| BLAST+ (`blastn`, `makeblastdb`) | 16S checks in `validate_type_genomes.py` |
| barrnap (`barrnap`) | rRNA detection |
| Foldseek (`foldseek`) | `family_a_foldseek.py`, `heme_structural_search.py` |

Databases: KOfam profiles with `ko_list` (found under `~/db/kofam` or given with
`--kofam`), `Pfam-A.hmm`, and the GTDB R232 release files.

## Pipeline order

```
screen_orphan_phyla.py         which phyla are unnamed and uncharacterised?
check_type_genomes.py          candidate type genomes          <- see Provenance
fetch_and_annotate.py          genomes and proteomes           <- see Provenance
compare_sisters.py             sister_traits.tsv               <- see Provenance
validate_type_genomes.py       type genomes for the SeqCode protologues
phylogeny_screen.py            do the candidate phyla hold up as phyla?
phylogeny_final.py             final trees (PMSF); writes group_support.tsv
annotate_phylum.py             KofamScan over all 22 proteomes  <- slowest step
heme_pathways.py               the tetrapyrrole question
respiration_direction.py       which way the chain runs
sandpiper_niche.py             environment of every run that carries the phylum
ligand_slope.py                axial-ligand budget
prepare_figures.py             renames the genus and moves the tables
  then, in any order, the 04_heme, 05_cytochromes, 06_respiration,
  07_niche and 08_export scripts
figure_*.py                    the figures
build_supplementary.py         the workbook
```

`annotate_phylum.py` runs the whole prokaryotic KOfam set and takes from half an
hour to several hours. It caches each batch of 200 profiles under
`15_functional_profile/kofam_batches/`, so an interrupted run resumes.

## The scripts

Renamed into English for this repository. The old Portuguese names are kept
here so that a name in the manuscript's methods, or in a lab notebook, can
still be found.

### Candidate screening and names

| Script | Was | What it does |
|---|---|---|
| `check_candidates.py` | `confere_candidatos.py` | Re-check the candidate phyla against the current GTDB release |
| `name_worksheet.py` | `ficha_para_nomes.py` | Collect the etymology fields a SeqCode protologue needs |
| `nomenclature_status.py` | `estado_nomenclatura.py` | Whether each lineage already has a validly published name |
| `screen_orphan_phyla.py` | `triagem_filos_orfaos.py` | Screen GTDB for prokaryotic phyla with no study of their own |
| `write_names.py` | `escreve_nomes.py` | Write the proposed names into the supplementary name table |

### Type genomes

| Script | Was | What it does |
|---|---|---|
| `check_type_genomes.py` | `checa_tipos_seqcode.py` | Which unnamed phyla have a type genome that meets the SeqCode |
| `validate_type_genomes.py` | `valida_tipos.py` | 16S, contig and read checks on the proposed type genomes |

### Phylogeny and genome retrieval

| Script | Was | What it does |
|---|---|---|
| `fetch_and_annotate.py` | `metabolismo_filos.py` | Download the genomes, call genes, first metabolic pass |
| `phylogeny_final.py` | `arvore_final.py` | Final trees under LG+C60+F+G by PMSF |
| `phylogeny_screen.py` | `arvore_filos.py` | Ribosomal and bac120 trees that test phylum monophyly |

### Annotation, sisters and genome size

| Script | Was | What it does |
|---|---|---|
| `annotate_phylum.py` | `funcao_filo.py` | KofamScan over all proteomes; KEGG modules, core and accessory |
| `check_sister_zeros.py` | `confere_zeros_irmao.py` | Tell a missing gene from a missing annotation file |
| `compare_sisters.py` | `compara_irmaos.py` | Find each phylum's sister group and compare their traits |
| `genome_reduction.py` | `reducao_genomica.py` | Genome size, protein count and annotation coverage per phylum |
| `sister_ko_lookup.py` | `acha_ko_irmao.py` | Look up single KOs in the sister phylum |

### Haem: synthesis, uptake and the outer membrane

| Script | Was | What it does |
|---|---|---|
| `barrel_and_neighbours.py` | `barril_e_vizinhos.py` | Genes next to each barrel, to test a porin-cytochrome conduit |
| `heme_budget_sister.py` | `orcamento_hemo_irmao.py` | How much of each proteome is haem cofactor, phylum against sister |
| `heme_pathways.py` | `heme_filo.py` | Every tetrapyrrole route in KEGG map00860, plus uptake and maturation |
| `heme_signature.py` | `assinatura_hemo.py` | CXXCH census and the haem-binding signature per genome |
| `heme_structural_search.py` | `busca_estrutural_heme.py` | Structural search for haem-binding folds the sequence search missed |
| `heme_uptake.py` | `uptake_hemo.py` | Haem transporters and TonB-dependent receptors |
| `porin_orthology.py` | `ortologia_porta.py` | Orthology of the barrels between the two phyla |
| `porin_per_genome.py` | `porta_por_genoma.py` | Outer-membrane barrels per genome |
| `porin_topology.py` | `topologia_porta.py` | Predicted strand topology of the barrels |
| `receptor_his_signature.py` | `his_receptores.py` | The HasR/ShuA histidine pair in the phylum's TBDTs |
| `receptor_substrate.py` | `receptores_substrato.py` | What each TonB-dependent receptor is likely to import |
| `tonb_copy_number.py` | `tonb_copias.py` | TonB, ExbB and ExbD copy number, raw and per 1000 proteins |
| `tonb_heme_entry.py` | `tonb_entrada_hemo.py` | Whether the TonB system is wired to haem rather than iron |

### Multi-haem cytochromes

| Script | Was | What it does |
|---|---|---|
| `axial_ligation.py` | `ligacao_axial.py` | Axial ligands of each haem, read off the sequence |
| `check_active_site.py` | `confere_sitio.py` | Whether the catalytic lysine of the NrfA site is present |
| `check_cx15ch.py` | `confere_cx15ch.py` | Check the long-spacer CX15CH variant by hand |
| `check_synteny.py` | `confere_sintenia.py` | Synteny of the main cytochrome cluster |
| `count_cxxch.py` | `conta_cxxch.py` | Count CXXCH motifs in every protein |
| `cytochrome_anatomy.py` | `anatomia_citocromos.py` | Haem count, length and domain layout of each family |
| `cytochrome_clusters.py` | `clusters_citocromos.py` | Genomic clusters of cytochrome genes |
| `eet_toolkit.py` | `toolkit_eet.py` | Full inventory of extracellular electron transfer components |
| `family_a_boltz.py` | `boltz_familia_a.py` | Structure prediction for a family A representative |
| `family_a_foldseek.py` | `foldseek_familiaA.py` | Foldseek search for family A against the PDB and AFDB |
| `family_a_site.py` | `sitio_familiaA.py` | Active-site residues of family A |
| `family_census.py` | `censo_familias.py` | Cluster the multi-haem proteins into families |
| `ligand_slope.py` | `inclinacao_ligante.py` | Histidines per haem: the slope, not the ratio |
| `multiheme_neighbourhood.py` | `vizinhanca_multiheme.py` | Annotated neighbours of the multi-haem genes |
| `neighbour_conservation.py` | `conservacao_vizinhos.py` | Whether those neighbourhoods are conserved across the phylum |
| `octaheme_diagnostic.py` | `diagnostico_octaheme.py` | Whether the octahaem protein is reductase or oxidase |
| `octaheme_test.py` | `testa_octaheme_xiabingiota.py` | The same test on the Xiabingiota octahaem family |
| `reference_scale.py` | `escala_referencia.py` | Put the cytochrome counts on the scale of cultured references |
| `symmetry_audit.py` | `auditoria_simetria.py` | Audit every phylum-against-sister test for direction and symmetry |

### Respiration

| Script | Was | What it does |
|---|---|---|
| `acceptor_scan.py` | `scan_aceptores.py` | Absence scan for terminal reductases and hydrogenases |
| `biofilm_cdigmp.py` | `biofilme_cdigmp.py` | c-di-GMP signalling and biofilm apparatus |
| `donor_side.py` | `lado_doador.py` | Electron donors the phylum could use, by redox potential |
| `respiration_direction.py` | `direcao_respiracao.py` | Was respiration gained by Xiabingiota or lost by Delongbacteria |
| `respiration_evolution.py` | `evolui_respiracao.py` | Gains and losses of respiratory complexes within the phylum |

### Niche and community

| Script | Was | What it does |
|---|---|---|
| `depth_2x2.py` | `profundidade_2x2.py` | Depth against environment, as a 2x2 test |
| `environment_search.py` | `busca_ambientes.py` | Search public metagenomes for the phylum |
| `extract_community.py` | `extrai_comunidade.py` | Extract the community table around each occurrence |
| `family_by_environment.py` | `familia_ambiente.py` | Which cytochrome families occur in which environment |
| `niche_sandpiper.py` | `nicho_sandpiper.py` | Do the two sister phyla occupy different environments |
| `partner_cooccurrence.py` | `parceiros_coocorrencia.py` | Taxa that co-occur with the phylum |
| `partner_differential.py` | `parceiros_diferencial.py` | Taxa that follow the phylum but not its sister |
| `sandpiper_environments.py` | `ambientes_sandpiper.py` | Environment labels for every genome from Sandpiper |
| `sister_cooccurrence.py` | `irmaos_coocorrencia.py` | Whether the two phyla co-occur more than chance |

### Export and signal peptides

| Script | Was | What it does |
|---|---|---|
| `check_signalp.py` | `confere_signalp.py` | Check the signal-peptide calls against the heuristic |
| `lipoprotein_per_genome.py` | `lipo_por_genoma.py` | Lipoprotein census per genome |
| `prepare_signalp.py` | `prepara_signalp.py` | Prepare the proteomes for SignalP |

### Figures

| Script | Was | What it does |
|---|---|---|
| `figure_conduit.py` | `figura5_conduite.py` | Schematic of the periplasmic wire |
| `figure_geography.py` | `figura5_distribuicao.py` | World map of the phylum's occurrences (needs cartopy) |
| `figure_metabolism.py` | `figura1_metabolismo.py` | Tree, metabolic dot matrix and side bars |
| `figure_multiheme.py` | `figura4_multiheme.py` | Multi-haem families, sizes and haem counts |
| `figure_tetrapyrrole.py` | `figura3_tetrapirrol.py` | The tetrapyrrole gap, step by step |
| `figure_tree.py` | `figura2_arvore.py` | The phylogeny figure with support values and scale bar |
| `prepare_figures.py` | `prepara_figuras.py` | Prepare regeneration of the paper's figures |
| `renumber_figures.py` | `renumera_figuras.py` | Renumber figure files after a figure is dropped |
| `standardise_figures.py` | `padroniza_figuras.py` | Apply one style to every figure |

### Supplementary tables

| Script | Was | What it does |
|---|---|---|
| `build_supplementary.py` | `monta_suplementar.py` | Assemble the supplementary workbook |
| `build_table_s7.py` | `monta_s7.py` | Build Table S7 separately |
| `finalise_supplementary.py` | `fecha_suplementar.py` | Final consistency pass over the workbook |
| `inspect_tables.py` | `inspeciona_tabelas.py` | Print what each supplementary table holds |
| `supplementary_tables.py` | `tabelas_suplementares.py` | Build the individual supplementary tables |

## Figures are named by content

The figures are named for what they show, not for the number they carry in the
manuscript. Numbers moved several times while the paper was written, and a
`renumber_figures.py` had to exist to chase them. The content names do not
move:

| Script | Shows | Currently writes |
|---|---|---|
| `figure_tree.py` | phylogeny of the two phyla | `Figure_1.pdf` |
| `figure_metabolism.py` | metabolic dot matrix with the tree | `Figure_2.pdf` |
| `figure_tetrapyrrole.py` | the tetrapyrrole gap, step by step | `Figure_3.pdf` |
| `figure_multiheme.py` | multi-haem families | `Figure_3.pdf` |
| `figure_conduit.py` | the periplasmic wire | `Figure_4.pdf` |
| `figure_geography.py` | world map of occurrences; not in the paper | `Figure_5.pdf` |

**`figure_tetrapyrrole.py` and `figure_multiheme.py` both write
`Figure_3.pdf`.** Whichever runs second overwrites the first. This is a
leftover from the renumbering and is the reason the scripts are named by
content here. Fix the output name in one of them before running both.

## Known limitations

- **Provenance.** Four upstream scripts (`screen_orphan_phyla.py`,
  `check_type_genomes.py`, `fetch_and_annotate.py`, `compare_sisters.py`) are
  reconstructions. They produce `01_type_check/`, `02_genomes/`, `03_proteins/`
  and `05_sister_comparison/sister_traits.tsv`, and they reproduce those
  outputs, but they are not byte-identical to the files that generated the data
  used in the paper, which were not retained. Everything downstream of
  `validate_type_genomes.py` is the original code.
- Thirteen strings in `build_supplementary.py` are deliberately in Portuguese:
  they are the keys of the dictionary that translates the analysis tables'
  column headers into English.
- `figure_geography.py` is kept for completeness. It is not a figure in the
  paper, and it is the only script that needs cartopy.
- `renumber_figures.py` exists because the figure numbering changed during
  writing. It is a convenience, not part of the analysis.
- The KofamScan threshold used throughout is bitscore / profile threshold
  >= 1.0 for a call of "present", and >= 0.5 or 0.6 for "weak", depending on
  the script; each script states its own cutoffs in its docstring.
- `ko_presence.tsv` lists only KOs with at least one hit across the 22 genomes.
  A KO absent from that file has zero hits everywhere; it is not missing data.
  Scripts that read it check for this and say so.
- Several scripts fix their cutoffs in the docstring before the analysis runs,
  and print whether the cutoff was met. Those cutoffs were set before the data
  were seen and were not changed afterwards.

## Citation

Sousa LP et al. An uncultivated bacterial phylum acquires from its environment
all the heme its respiratory chain requires. *Manuscript in preparation.*

## License

MIT — see `LICENSE`.
