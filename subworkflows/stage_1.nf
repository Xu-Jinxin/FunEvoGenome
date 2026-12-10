#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { GTDB_SELECT_REP } from '../modules/gtdb_select_representative'
include { CHECKM2 } from '../modules/checkm2'
include { FILTER_GENOMES } from '../modules/checkm2'
include { SKDER } from '../modules/skder'
include { PREP_REP_GENOMES } from '../modules/prep_rep_genomes'
include { GTDBTK } from '../modules/gtdbtk'
include { FILTER_GENOME2 } from '../modules/gtdb_tree'
include { GTDB_TREE } from '../modules/gtdb_tree'
include { PYRODIGAL } from '../modules/pyrodigal'
include { ORTHOFINDER } from '../modules/orthofinder'
include { OG_PROCESS } from '../modules/orthofinder'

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
        FILTER_GENOME2(file("${projectDir}/bin/fetch_usr_rep_genome.sh"),
                       GTDBTK.out.summary_tsv,
                       GTDBTK.out.user_msa,
                       CHECKM2.out.quality_report,
                       SKDER.out.drep_genomes_dir)

        all_genomes_ch = GTDB_SELECT_REP.out.gtdb_genomes
            .mix(FILTER_GENOME2.out.usr_rep_genomes)
            .collect()
            
        PREP_REP_GENOMES(all_genomes_ch.flatten())
        GTDB_TREE(file("${projectDir}/bin/split_bipartition.sh"), 
                  FILTER_GENOME2.out.usr_rep_msa, 
                  GTDB_SELECT_REP.out.gtdb_rep_genomes_list)         

        user_reps_ch = FILTER_GENOME2.out.usr_rep_genomes
        checkm2_report = CHECKM2.out.quality_report

    } else {

        all_genomes_ch = GTDB_SELECT_REP.out.gtdb_genomes

        PREP_REP_GENOMES(all_genomes_ch.flatten())
        user_msa_ch = Channel.fromPath("${projectDir}/assets/empty_user_msa.fasta")
        GTDB_TREE(file("${projectDir}/bin/split_bipartition.sh"), user_msa_ch, GTDB_SELECT_REP.out.gtdb_rep_genomes_list)

        user_reps_ch = Channel.empty()
        checkm2_report = file("${projectDir}/assets/empty_checkm2_report.tsv")
    }

    rep_genome_ch = PREP_REP_GENOMES.out.rep_genome
        .collect()
        .flatten()
        .map { genome -> tuple(genome.baseName, genome) }

    PYRODIGAL(rep_genome_ch)

    protein_ch = PYRODIGAL.out.protein_file
        .map { faa -> tuple(faa.name.replaceFirst(/\.faa$/, ''), faa) }
    gff_ch = PYRODIGAL.out.gff_file
        .map { gff -> tuple(gff.name.replaceFirst(/\.gff$/, ''), gff) }
    gene_ch = PYRODIGAL.out.gene_file
        .map { gene -> tuple(gene.name.replaceFirst(/\.genes\.fa$/, ''), gene) }

    assets_ch = rep_genome_ch
        .join(protein_ch)
        .join(gff_ch)
        .join(gene_ch)
    
    ORTHOFINDER(PYRODIGAL.out.protein_file.collect(), GTDB_TREE.out.species_tree)  
    OG_PROCESS(ORTHOFINDER.out.og_dir, ORTHOFINDER.out.gene_trees)

    filtered_og_ch = OG_PROCESS.out.filtered_OG
        .flatten()
        .map { OG -> tuple(OG.baseName, OG) }   

    emit:
    assets_ch = assets_ch
    clean_OG = OG_PROCESS.out.clean_OG
    filtered_og_ch = filtered_og_ch
    checkm2_report = checkm2_report
    gtdb_rep_genomes_list = GTDB_SELECT_REP.out.gtdb_rep_genomes_list
    species_root_tree = GTDB_TREE.out.species_tree
    
}
