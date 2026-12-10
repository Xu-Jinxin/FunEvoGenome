#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// if (!params.input || !params.outdir) {
//     exit 1, "Error ！\nUsage : nextflow run main.nf --input /path/to/genomes_dir --outdir /path/to/output\n"
// }

// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ //
// import subworkflow
// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ //

include { stage_1 } from './subworkflows/stage_1'
include { stage_2 } from './subworkflows/stage_2'
include { stage_3 } from './subworkflows/stage_3'
include { stage_4 } from './subworkflows/stage_4'
include { stage_5 } from './subworkflows/stage_5'

// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ //
// run main workflow
// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ //

workflow {

    if (!params.taxon) {
            error """Missing required parameter --taxon (e.g. --taxon 'p__Halobacteriota' --level family)
                  The pipeline needs a GTDB taxon and a representative rank to fetch the GTDB representatives."""
        }
    if (!params.level) {
        error """Missing required parameter --level (phylum|class|order|family|genus|species)
                --level must be deeper than the rank of --taxon, e.g. --taxon p__Halobacteriota --level family"""
    }

    if (!params.outdir) {
        error "Missing required parameter --outdir"
    }
    
    log.info "GTDB taxon        : ${params.taxon}"
    log.info "Representative    : ${params.level}"
    log.info "User genomes      : ${params.input ? params.input : 'none (GTDB representatives only)'}"
    log.info "Publish directory : ${params.outdir}"
    
    if (params.run_stage == null) {
        
        genomes_ch = params.input ? Channel.fromPath(params.input) : Channel.empty()

        stage_1(genomes_ch)
        stage_2(stage_1.out.assets_ch)
        stage_3(stage_1.out.assets_ch)
        stage_4(stage_1.out.clean_OG)
        stage_5(stage_1.out.filtered_og_ch, 
                stage_1.out.species_root_tree, 
                stage_1.out.gtdb_rep_genomes_list, 
                stage_1.out.checkm2_report)

    } else if (params.run_stage == 'stage1'){
        stage_1_only()
    } else if (params.run_stage == 'stage2'){
        stage_2_only()
    } else if (params.run_stage == 'stage3') {
        stage_3_only()
    } else if (params.run_stage == 'stage4') {
        stage_4_only()
    } else if (params.run_stage == 'stage5'){
        stage_5_only()
    } else {
        error "Unknown --run_stage '${params.run_stage}' (supported: stage1, stage2, stage3, stage4, stage5)"
    }
}

workflow stage_1_only {
    genomes_ch = params.input ? Channel.fromPath(params.input) : Channel.empty()
    stage_1(genomes_ch)
}

workflow stage_2_only {
    genome_ch = Channel.fromPath("${params.genome_dir}/*.${params.genome_extension}")
        .map { genome -> tuple(genome.baseName, genome) }
    protein_ch = Channel.fromPath("${params.proteins_dir}/*.faa")
        .map { faa -> tuple(faa.name.replaceFirst(/\.faa$/, ''), faa) }
    gff_ch = Channel.fromPath("${params.gff_dir}/*.gff")
        .map { gff -> tuple(gff.name.replaceFirst(/\.gff$/, ''), gff) }
    gene_ch = Channel.fromPath("${params.genes_dir}/*.genes.fa")
        .map { gene -> tuple(gene.name.replaceFirst(/\.genes\.fa$/, ''), gene) }

    assets_ch = genome_ch
        .join(protein_ch)
        .join(gff_ch)
        .join(gene_ch)

    stage_2(assets_ch)
}

workflow stage_3_only {
    genome_ch = Channel.fromPath("${params.genome_dir}/*.${params.genome_extension}")
        .map { genome -> tuple(genome.baseName, genome) }
    protein_ch = Channel.fromPath("${params.proteins_dir}/*.faa")
        .map { faa -> tuple(faa.name.replaceFirst(/\.faa$/, ''), faa) }
    gff_ch = Channel.fromPath("${params.gff_dir}/*.gff")
        .map { gff -> tuple(gff.name.replaceFirst(/\.gff$/, ''), gff) }
    gene_ch = Channel.fromPath("${params.genes_dir}/*.genes.fa")
        .map { gene -> tuple(gene.name.replaceFirst(/\.genes\.fa$/, ''), gene) }

    assets_ch = genome_ch
        .join(protein_ch)
        .join(gff_ch)
        .join(gene_ch)

    stage_3(assets_ch)
}

workflow stage_4_only {
    clean_OG = Channel.fromPath(params.clean_og)
    stage_4(clean_OG)
}

workflow stage_5_only {
    filtered_og_ch = Channel.fromPath("${params.filtered_og_dir}/*.fa")
        .map { og -> tuple(og.baseName, og) } 
    species_root_tree = Channel.fromPath("${params.species_root_tree}")
    gtdb_rep_genomes_list = Channel.fromPath("${params.gtdb_rep_genomes_file}")
    checkm2_report = Channel.fromPath("${params.checkm2_report_file}")

    stage_5(filtered_og_ch, species_root_tree, gtdb_rep_genomes_list, checkm2_report)
}
