include { GTDB_SELECT_REP  } from '../../modules/local/gtdb_select_rep'
include { CHECKM2          } from '../../modules/local/checkm2'
include { FILTER_GENOMES   } from '../../modules/local/filter_genomes'
include { SKDER            } from '../../modules/local/skder'
include { PREP_REP_GENOMES } from '../../modules/local/prep_rep_genomes'
include { GTDBTK           } from '../../modules/local/gtdbtk'
include { FILTER_GENOME2   } from '../../modules/local/filter_genome2'
include { GTDB_TREE        } from '../../modules/local/gtdb_tree'
include { PYRODIGAL        } from '../../modules/local/pyrodigal'
include { ORTHOFINDER      } from '../../modules/local/orthofinder'
include { OG_PROCESS       } from '../../modules/local/og_process'

workflow stage_1 {
    take:
    genomes_ch

    main:
    GTDB_SELECT_REP(file("${projectDir}/bin/fetch_rep_genome.sh"))

    if (params.input) {
        CHECKM2(genomes_ch)
        FILTER_GENOMES(CHECKM2.out.checkm2_dir, genomes_ch)
        SKDER(FILTER_GENOMES.out.genomes_dir)
        GTDBTK(SKDER.out.drep_genomes)
        FILTER_GENOME2(
            GTDBTK.out.summary_tsv,
            GTDBTK.out.user_msa,
            CHECKM2.out.quality_report,
            SKDER.out.drep_genomes_dir,
        )

        all_genomes_ch = GTDB_SELECT_REP.out.gtdb_genomes.mix(FILTER_GENOME2.out.usr_rep_genomes)
        user_msa = FILTER_GENOME2.out.usr_rep_msa
        checkm2_report = CHECKM2.out.quality_report
        gtdbtk_summaries = GTDBTK.out.summary_tsv
    }
    else {
        all_genomes_ch = GTDB_SELECT_REP.out.gtdb_genomes
        user_msa = file("${projectDir}/assets/empty_user_msa.fasta")
        checkm2_report = file("${projectDir}/assets/empty_checkm2_report.tsv")
        gtdbtk_summaries = file("${projectDir}/assets/empty_gtdbtk.summary.tsv")
    }

    PREP_REP_GENOMES(all_genomes_ch.flatten())
    GTDB_TREE(user_msa, GTDB_SELECT_REP.out.gtdb_rep_genomes_list)

    rep_genome_ch = PREP_REP_GENOMES.out.rep_genome
        .flatten()
        .map { genome -> tuple(genome.baseName, genome) }

    PYRODIGAL(rep_genome_ch)

    protein_ch = PYRODIGAL.out.protein_file.map { faa -> tuple(faa.baseName, faa) }
    gff_ch = PYRODIGAL.out.gff_file.map { gff -> tuple(gff.baseName, gff) }
    gene_ch = PYRODIGAL.out.gene_file.map { gene -> tuple(gene.name.replaceFirst(/\.genes\.fa$/, ''), gene) }

    // Keep this tuple in the same order as the inputs in stages 2 and 3.
    assets_ch = rep_genome_ch
        .join(protein_ch)
        .join(gff_ch)
        .join(gene_ch)

    ORTHOFINDER(
        PYRODIGAL.out.protein_file.collect(),
        GTDB_TREE.out.species_tree,
    )
    OG_PROCESS(
        ORTHOFINDER.out.og_dir,
        ORTHOFINDER.out.gene_trees,
        ORTHOFINDER.out.gene_count,
    )

    filtered_og_ch = OG_PROCESS.out.filtered_OG
        .flatten()
        .map { OG -> tuple(OG.baseName, OG) }

    emit:
    assets_ch             = assets_ch
    clean_OG              = OG_PROCESS.out.clean_OG
    og_seq_map            = OG_PROCESS.out.og_seq_map
    filtered_og_ch        = filtered_og_ch
    checkm2_report        = checkm2_report
    gtdbtk_summaries      = gtdbtk_summaries
    gtdb_rep_genomes_list = GTDB_SELECT_REP.out.gtdb_rep_genomes_list
    species_root_tree     = GTDB_TREE.out.species_tree
}
