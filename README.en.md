# FunEvoGenome

[简体中文](README.md) | English

FunEvoGenome is a [Nextflow DSL2](https://www.nextflow.io/docs/latest/) pipeline for comparative genomics in bacteria and archaea. Select a [GTDB](https://gtdb.ecogenomic.org/) taxon to analyze its GTDB representative genomes, optionally including your own genomes.

The pipeline produces a rooted species tree, genome trait and gene annotation tables, and phylogenetic figures. It also reconciles gene trees with the species tree to infer gene family evolution.

[Quick start](#quick-start) · [Inputs and databases](#inputs-and-databases) · [Running the pipeline](#running-the-pipeline) · [Running individual stages](#running-individual-stages) · [Outputs and interpretation](#outputs-and-interpretation) · [Troubleshooting](#troubleshooting)

## Workflow overview

Stage 1 prepares shared inputs. Stages 2–5 each receive the files they need and can run independently once those inputs are available. Throughout this guide, **OG** means an OrthoFinder orthogroup, which may contain multiple gene copies from the same genome.

| Stage | Main analyses | Main outputs |
| --- | --- | --- |
| [stage1](subworkflows/local/stage_1.nf) | Select GTDB representatives, process optional user genomes, and use IQ-TREE, Pyrodigal, and OrthoFinder for tree inference, gene prediction, and orthogroup inference | Representative genomes, rooted species tree, gene and protein sequences, OG alignments, and OG membership mapping |
| [stage2](subworkflows/local/stage_2.nf) | Predict traits with GenomeSPOT, integrate genome quality and taxonomy, and reconstruct ancestral traits | Genome feature table and phylogenetic figures |
| [stage3](subworkflows/local/stage_3.nf) | Analyze gene clusters and defense systems with dbCAN, antiSMASH, BiG-SCAPE, DefenseFinder, and CRISPRCasTyper | Per-sample annotations and gene cluster families across samples |
| [stage4](subworkflows/local/stage_4.nf) | Combine annotations of OG representative proteins from Bakta, Baktafold, eggNOG-mapper, dbCAN, CARD, VFDB, and MEROPS | Gene annotation table expanded to individual sequence IDs |
| [stage5](subworkflows/local/stage_5.nf) | Infer gene trees with IQ-TREE and reconcile them against a fixed species tree with ALErax | Bootstrap gene tree samples and gene family reconciliation results |

## Quick start

Download or clone this repository, then run the commands below from the project root containing [main.nf](main.nf). The examples select `p__Halobacteriota` from GTDB and choose representatives at the family level.

### 1. Check prerequisites

- Linux, Bash, GNU `getopt`, `awk`, and standard Unix utilities. When including user genomes.
- [Nextflow](https://www.nextflow.io/docs/latest/install.html) and a compatible Java installation. The project enables `nf-cgroup-metrics@1.0.1`. The first run requires access to download this plugin, or a previously populated plugin cache for offline use.
- [SingularityCE](https://docs.sylabs.io/guides/latest/user-guide/) and access to the required container images. Singularity is enabled by default. Image versions and database bind mounts are defined in [conf/modules.config](conf/modules.config).

```bash
java -version
nextflow -version
singularity --version
```

### 2. Preview the full workflow

```bash
nextflow run main.nf -preview -with-dag workflow.dot \
    --taxon p__Halobacteriota --level family --outdir results
```

`-preview` generates the task dependency graph without executing analysis tasks. It does not validate database contents or check whether the containers can run.

### 3. Run the first stage

Prepare `site.config` and `databases.yml` as described under [Inputs and databases](#inputs-and-databases). For a GTDB-only stage 1 run, only the first three database entries are needed.

```bash
nextflow -c site.config run main.nf -profile local,singularity \
    -params-file databases.yml \
    --taxon p__Halobacteriota --level family --outdir results \
    --run_stage stage1
```

After completion, review the representative list in `results/FunEvoGenome/gtdb_rep_genomes/representative_genome.tsv`, followed by `species_rooted.nwk` and `OGfilter/`. These outputs can be reused by subsequent stages.

## Inputs and databases

### Select genomes

| Parameter | Default | Description |
| --- | --- | --- |
| `--taxon` | Required | Taxon to match within GTDB taxonomy strings. Include the rank prefix, for example `p__Halobacteriota` |
| `--level` | Required | Taxonomic rank for selecting GTDB representatives and grouping tips in figures. Supports `phylum`, `class`, `order`, `family`, `genus`, and `species` |
| `--outdir` | Required | Directory for published results, for example `results` |
| `--input` | Unset | Directory of user genomes, for example `./genomes`. Omit to use only GTDB representatives |
| `--genome_extension` | `fna` | Genome filename extension, without the leading dot |
| `--min_completeness` | `80` | Minimum completeness (%) for user genomes, inclusive |
| `--max_contamination` | `5` | Maximum contamination (%) for user genomes, inclusive |

**GTDB representatives** are ranked by `completeness − 5 × contamination`. The highest-scoring candidate is retained for each taxon at the selected rank. Choose a rank below the target taxon to obtain multiple representatives. OG filtering requires at least 4 genomes, so a small sample set may leave no eligible OGs.

**User genomes** should be placed in a single directory, with one uncompressed nucleotide FASTA file per sample, for example `genomes/sample_A.fna` and `genomes/sample_B.fna`. Pass the directory path to `--input`. Avoid spaces in paths and filenames, and avoid double underscores `__` in sample names. The pipeline uses `__` to separate genome IDs from sequence IDs.

User genomes undergo CheckM2 quality filtering, skDER dereplication at 95% ANI, and GTDB-Tk classification. Samples matching the target taxon are retained. Separate runs are recommended for bacterial and archaeal genomes because the current user-genome filtering module expects a single GTDB-Tk classification table and its corresponding alignment file.

### Configure the execution environment

The absolute paths and Slurm partitions in the [default configuration](nextflow.config) belong to the original execution environment. Create `site.config` in the project root and specify a writable image cache directory. On a cluster, the submission and compute nodes must have access to the same project, work, cache, and database paths.

```groovy
singularity.cacheDir = "${launchDir}/.singularity-cache"

// For Slurm, uncomment and set your cluster's partition
// process.queue = 'your_partition'
```

Review the [general resource settings](conf/base.config) and [per-task resource requests](conf/modules.config) before running the pipeline. For example, the first OrthoFinder attempt requests 20 CPUs and 120 GB of memory, while GTDB-Tk requests 14 CPUs and 120 GB.

### Configure databases

Databases are not included in the repository, please prepare the required databases and models, save the following as `databases.yml`, and replace the example absolute paths with your own. Supply database parameters using `-params-file databases.yml` so container bind mounts and task inputs use consistent paths.

```yaml
# GTDB references for stage1. Stage2 also reads the metadata.
gtdb_auxillary_metadata: /data/db/gtdb/metadata_r232.tsv
gtdbtk_genome: /data/db/gtdb/genomic_fasta_reps
gtdb_tree_db: /data/db/gtdb/trees

# Required when stage1 includes user genomes
checkm2_db: /data/db/checkm2/uniref100.KO.1.dmnd
gtdbtk_db: /data/db/gtdb/release232

# stage2
genomespot_db: /data/db/genomespot/models

# Shared by stage3 and stage4
dbcan_db: /data/db/dbcan

# stage3
antismash_db: /data/db/antismash
pfam_db: /data/db/pfam
macsyfinder_models: /data/db/macsyfinder/models
cctyper_db: /data/db/cc_typer/data

# stage4
bakta_db: /data/db/bakta/db-light
eggNOG_db: /data/db/eggnog
card_db: /data/db/card
vf_db: /data/db/vfdb/VFDB_setA_pro.dmnd
merops_db: /data/db/merops/pepunit.dmnd
```

`pfam_db` and `card_db` point to directories containing `Pfam-A.hmm` and `card.json`, respectively. The three values ending in `.dmnd` point directly to files.

<details>
<summary>Check the GTDB R232 file layout and metadata column order</summary>

The [species tree module](modules/local/gtdb_tree.nf) reads fixed R232 filenames according to domain, using `bac120` for bacteria and `ar53` for archaea. Ensure that assembly versions, tree tip IDs, alignment sequence IDs, and metadata are consistent across your [GTDB reference data](https://data.gtdb.ecogenomic.org/releases/).

```text
/data/db/gtdb/
├── metadata_r232.tsv
├── genomic_fasta_reps/
│   ├── GCA/007/GCA_007122875.1_genomic.fna.gz
│   └── GCF/039/GCF_039641995.1_genomic.fna.gz
└── trees/
    ├── ar53_r232.tree
    ├── ar53_msa_reps_r232.faa.gz
    ├── bac120_r232.tree
    └── bac120_msa_reps_r232.faa.gz
```

For example, the [representative selection script](bin/fetch_rep_genome.sh) maps `GB_GCA_007122875.1` to the `GCA/007/` path shown above. This script and the [genome summary script](bin/genome_summary.sh) read a headered TSV using fixed column positions. Check the column order before using metadata from another source.

| Column positions (1-based) | Fields read by the scripts |
| --- | --- |
| 1, 3, 4 | Accession, completeness, contamination |
| 13, 16, 17 | Coding density, GC content, genome size (bp) |
| 18, 19, 20 | GTDB representative genome ID, representative flag (`t`), GTDB taxonomy |
| 66 | NCBI organism name |

</details>

## Running the pipeline

Once the required databases are ready, omit `--run_stage` to run all five stages. If stage 1 has already completed, retain the original work directory and add `-resume`. Nextflow will attempt to reuse cached tasks whose inputs and configuration still match.

**Use only GTDB representatives**

```bash
nextflow -c site.config run main.nf -profile local,singularity \
    -params-file databases.yml \
    --taxon p__Halobacteriota --level family --outdir results \
    -resume
```

**Include user genomes and reconstruct optimum temperature**

```bash
nextflow -c site.config run main.nf -profile local,singularity \
    -params-file databases.yml \
    --taxon p__Halobacteriota --level family --outdir results_mixed \
    --input ./genomes --continuous_trait temperature_optimum
```

On a Slurm cluster, replace `-profile local,singularity` with `-profile slurm,singularity` and specify the partition in `site.config`. Nextflow execution options use a single hyphen, while pipeline parameters use two. See [nextflow_schema.json](nextflow_schema.json) for the full parameter list.

## Running individual stages

`--run_stage` accepts one value from `stage1` through `stage5`. Every entry point requires `--taxon`, `--level`, and `--outdir`. Individual runs of stages 2–5 also require existing input files.

> [!IMPORTANT]
> Default input paths for individual stages start at `./FunEvoGenome/` relative to the launch directory. Changing `--outdir` only changes where new outputs are published. The examples below reuse stage 1 outputs from `results/FunEvoGenome/`.

### Shared inputs for stages 2 and 3

Files in the four input directories are matched by sample ID in their filenames. For sample `A`, the required files are `A.fna`, `A.faa`, `A.gff`, and `A.genes.fa`. Samples missing any of these files are excluded from downstream tasks.

```bash
base=results/FunEvoGenome
nextflow -c site.config run main.nf -profile local,singularity \
    -params-file databases.yml \
    --run_stage stage2 --taxon p__Halobacteriota --level family --outdir traits \
    --species_root_tree "$base/species_rooted.nwk" \
    --genome_dir "$base/rep_genomes" \
    --proteins_dir "$base/pyrodigal/proteins" \
    --gff_dir "$base/pyrodigal/gff" \
    --genes_dir "$base/pyrodigal/genes"
```

- **Stage 2** looks for `checkm2/quality_report.tsv` and `gtdbtk/*.summary.tsv` under the parent of `--genome_dir`. If both are absent, the run is treated as GTDB-only. If only one is found, the workflow reports an error. Add `--plot_genome_features false` to predict and summarize traits without plotting. The tree file can then be omitted.
- **Stage 3** uses the same four input directories. Replace `stage2` with `stage3` in the example and remove the `--species_root_tree` option.

### Stage 4 with existing OG representative proteins

```bash
nextflow -c site.config run main.nf -profile local,singularity \
    -params-file databases.yml \
    --run_stage stage4 --taxon p__Halobacteriota --level family --outdir annotations \
    --clean_og results/FunEvoGenome/OG.fa
```

By default, the workflow reads `OG_seq_map.tsv` from the same directory as `OG.fa`. Use `--og_seq_map` if the mapping table is elsewhere. The table has two tab-separated columns headed `OG` and `SeqID`. Representative protein FASTA IDs must match entries in `SeqID`.

### Stage 5 with existing OG alignments and a rooted species tree

The following example uses GTDB-only inputs and passes the empty CheckM2 report supplied with the repository. If stage 1 included user genomes, point `base` to the corresponding results and use `"$base/checkm2/quality_report.tsv"` as the report.

```bash
base=results/FunEvoGenome
nextflow -c site.config run main.nf -profile local,singularity \
    --run_stage stage5 --taxon p__Halobacteriota --level family --outdir evolution \
    --filtered_og_dir "$base/OGfilter" \
    --species_root_tree "$base/species_rooted.nwk" \
    --gtdb_rep_genomes_file "$base/gtdb_rep_genomes/representative_genome.tsv" \
    --checkm2_report_file assets/empty_checkm2_report.tsv
```

## Outputs and interpretation

The full workflow publishes two directories under `--outdir`. The main outputs below assume the default continuous trait `gc_percentage` and the taxonomic rank `family`.

```text
results/
├── FunEvoGenome/
│   ├── gtdb_rep_genomes/representative_genome.tsv
│   ├── rep_genomes/
│   ├── species_rooted.nwk
│   ├── pyrodigal/
│   ├── orthofinder/
│   ├── OGfilter/
│   ├── OG.fa
│   ├── OG_seq_map.tsv
│   ├── genomespot/
│   ├── summary/
│   │   ├── genome.feature.summary.tsv
│   │   └── gene.annotation.summary.tsv
│   ├── figure/
│   │   ├── fig3_genome_feature.pdf
│   │   ├── fig3_tree_oxygen_family.pdf
│   │   └── fig3_tree_gc_percentage_family.pdf
│   ├── iqtree_og/
│   └── alerax/
└── GeneCluster_Annotations/
    ├── cgcfinder/
    ├── antismash/
    ├── bigscape/
    ├── defensefinder/
    └── crisprcastyper/
```

> [!WARNING]
> The two tables in `summary/` and the three PDFs in `figure/` are published as file copies. Most other outputs are symbolic links into `work/`. Before deleting the work directory, copy any results you need to preserve as regular files. Resuming also requires retaining `.nextflow/cache/`.

### Summary tables

| File | One row represents | Interpretation |
| --- | --- | --- |
| `genome.feature.summary.tsv` | A source record with a corresponding GenomeSPOT prediction file | Contains 18 columns covering `accession`, organism name, quality, taxonomy, and predicted temperature, salinity, pH, and oxygen tolerance. GTDB and CheckM2 records with the same accession are retained separately. Missing taxonomy is filled from GTDB-Tk. |
| `gene.annotation.summary.tsv` | A unique `seq_id` mapped to a retained OG | `is_representative=yes` identifies sequences from `OG.fa`. Other members of the same OG share the representative protein's annotations. Missing values are written as `-`. |

See the [genome summary script](bin/genome_summary.sh) and [gene annotation summary script](bin/gene_summary.sh) for implementation details.

To join these tables by genome, extract the portion of `seq_id` before the first `__` and match it to `accession`. Decide how to handle duplicate accessions before joining to avoid double counting.

### Trait figures and ancestral reconstruction

All three figures use the same tip order and GTDB taxonomic background colors. When an `accession` appears more than once, plotting uses the first row by default. GTDB records take precedence when both sources contain the same accession.

- The [genome feature figure](bin/plot_genome_features.R) shows genome size (Mb), completeness, GC content, and coding density. Each heatmap column has its own color scale.
- The [oxygen tolerance figure](bin/plot_discrete_trait.R) uses the equal-rates model in `ape::ace()`. Matched tips must include both `tolerant` and `not tolerant` observations.
- The [continuous trait figure](bin/plot_continuous_trait.R) displays one `--continuous_trait` per run. With complete, nonconstant observations, it preferentially uses `phytools::fastAnc()`. If observations are missing or `phytools` is unavailable, it uses the script's built-in Brownian motion model.

<details>
<summary>Available continuous traits and a standalone plotting example</summary>

| Category | Available column names |
| --- | --- |
| Composition and quality | `gc_percentage` (default), `genome_size`, `coding_density`, `checkm2_completeness`, `checkm2_contamination` |
| Temperature | `temperature_optimum`, `temperature_min`, `temperature_max` |
| Salinity | `salinity_optimum`, `salinity_min`, `salinity_max` |
| pH | `ph_optimum`, `ph_min`, `ph_max` |

With an existing tree and feature table, you can regenerate figures directly using R with `ape` and `phytools`. The standalone continuous trait script uses `--trait` to select a numeric variable. All three scripts support `--duplicates first`, `--duplicates last`, and `--duplicates error`.

```bash
base=results/FunEvoGenome
Rscript --vanilla bin/plot_continuous_trait.R \
    --tree "$base/species_rooted.nwk" \
    --data "$base/summary/genome.feature.summary.tsv" \
    --level family --trait temperature_optimum \
    --out "$base/figure/fig3_tree_temperature_optimum_family.pdf"
```

By default, Nextflow runs both summary tasks and the plotting task in `quay.io/mahoon/toolkit:0.0.2`. If you have built `containers/toolkit.sif` from [toolkit.def](containers/toolkit.def), you can additionally load [containers/plot.config](containers/plot.config) to override the plotting container.

</details>

### OG filtering and evolutionary events

The species tree is inferred from GTDB marker alignments, with its topology constrained by a GTDB subtree. The pipeline uses the smaller side of the reference subtree's root split as the rooting group. Check that this rooting is appropriate for your study before interpreting evolutionary results.

The [OG processing module](modules/local/og_process.nf) retains only OGs present in **at least 4 genomes** with **no more than 10 copies in any genome**. Both thresholds are fixed in the module and affect stages 4 and 5.

- `OGfilter/*.fa` contains the retained multiple sequence alignments. `OG.fa` contains one representative protein per OG with alignment gaps removed. Representative sampling uses the fixed seed `11`.
- [IQ-TREE](modules/local/iqtree_og.nf) skips alignments with fewer than 4 distinct sequences and requests 1,000 ultrafast bootstrap replicates for each remaining OG. Only OGs with a matching `.ufboot` file proceed to [ALErax](modules/local/alerax.nf).
- ALErax keeps the species tree fixed and places family origin at the lowest common ancestor (LCA). Duplications, transfers, and losses are model-based inferences for the retained families. Report the OG filtering criteria when summarizing these events.

## Troubleshooting

**Why were the three figures not generated?**  
All three figures are produced in one task. Check that the species tree is rooted and fully bifurcating, with finite, positive branch lengths. Tip IDs must match `accession` values, oxygen tolerance must include both states, and the selected continuous trait must have at least two valid observations. Use `--plot_genome_features false` if you only need the table.

**Why are some samples missing?**  
Check that GTDB representative genome files exist and that filename prefixes match across genome, protein, GFF, and gene sequence inputs. If you see `No GenomeSPOT predictions to summarize`, first check the four input directories and filename extensions supplied for the individual stage.

**How do I resume after a task fails?**  
Read `.nextflow.log` in the launch directory, then inspect `.command.sh`, `.command.err`, and `.command.out` in the failed task's work directory. After resolving the issue, rerun the original command from the same launch directory with `-resume`.

## Project structure

| Path | Purpose |
| --- | --- |
| [main.nf](main.nf) | Full workflow and the five individual stage entry points |
| [subworkflows/local/](subworkflows/local/) | Connections between tasks within each stage |
| [modules/local/](modules/local/) | Individual analysis tasks, including inputs, outputs, and commands |
| [bin/](bin/) | Genome selection, OG filtering, summary, and plotting scripts |
| [conf/](conf/) | Resource, container, and database mount configuration |
| [containers/](containers/) | Toolkit image definition and optional plotting configuration |
| [assets/](assets/) | Empty reports and alignment files for GTDB-only runs |
| [nextflow_schema.json](nextflow_schema.json) | Parameter types, defaults, and descriptions |

## Feedback and citation

When opening a GitHub Issue, include the workflow stage, Nextflow and Singularity versions, your command with sensitive paths removed, and the first relevant error. For research use, record the repository commit, GTDB release, database versions, and filtering parameters. Cite the software and databases used in your analysis.

The project directory organization was informed by the [nf-core/ampliseq project structure](https://github.com/nf-core/ampliseq/tree/d56f90c396036a0f3850b28cf5ed8c2943b90918).
