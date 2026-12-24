#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// Local subworkflows
include { stage_1 } from './subworkflows/local/stage_1'
include { stage_2; plottingEnabled } from './subworkflows/local/stage_2'
include { stage_3 } from './subworkflows/local/stage_3'
include { stage_4 } from './subworkflows/local/stage_4'
include { stage_5 } from './subworkflows/local/stage_5'

// Stage 2 and stage 3 can reuse the same set of files from stage 1.
def existingAssets() {
    def genome_ch = channel.fromPath("${params.genome_dir}/*.${params.genome_extension}")
        .map { genome -> tuple(genome.baseName, genome) }
    def protein_ch = channel.fromPath("${params.proteins_dir}/*.faa")
        .map { faa -> tuple(faa.baseName, faa) }
    def gff_ch = channel.fromPath("${params.gff_dir}/*.gff")
        .map { gff -> tuple(gff.baseName, gff) }
    def gene_ch = channel.fromPath("${params.genes_dir}/*.genes.fa")
        .map { gene -> tuple(gene.name.replaceFirst(/\.genes\.fa$/, ''), gene) }

    return genome_ch
        .join(protein_ch)
        .join(gff_ch)
        .join(gene_ch)
}

workflow stage_2_only {
    root = file(params.genome_dir).parent
    tree_path = params.getOrDefault('species_root_tree', root.resolve('species_rooted.nwk'))
    species_tree = file(tree_path, checkIfExists: plottingEnabled())

    checkm2_report = root.resolve('checkm2/quality_report.tsv')
    gtdbtk_summaries = files("${root}/gtdbtk/*.summary.tsv")
    if (!checkm2_report.exists() && !gtdbtk_summaries) {
        checkm2_report = file("${projectDir}/assets/empty_checkm2_report.tsv")
        gtdbtk_summaries = [file("${projectDir}/assets/empty_gtdbtk.summary.tsv")]
    }
    else if (!checkm2_report.exists() || !gtdbtk_summaries) {
        error("Expected both checkm2/quality_report.tsv and gtdbtk/*.summary.tsv under ${root} for a run with user genomes")
    }

    stage_2(existingAssets(), checkm2_report, gtdbtk_summaries, species_tree)
}

workflow stage_4_only {
    clean_OG = file(params.clean_og, checkIfExists: true)
    map_path = params.getOrDefault('og_seq_map', null)
    og_seq_map = file(map_path ?: "${clean_OG.parent}/OG_seq_map.tsv", checkIfExists: true)
    stage_4(clean_OG, og_seq_map)
}

workflow stage_5_only {
    filtered_og_ch = channel.fromPath("${params.filtered_og_dir}/*.fa", checkIfExists: true)
        .map { og -> tuple(og.baseName, og) }
    species_root_tree = file(params.species_root_tree, checkIfExists: true)
    gtdb_rep_genomes_list = file(params.gtdb_rep_genomes_file, checkIfExists: true)
    checkm2_report = file(params.checkm2_report_file, checkIfExists: true)
    genome_table = file (params.genome_table,  checkIfExists: true)
    stage_5(filtered_og_ch, species_root_tree, gtdb_rep_genomes_list, checkm2_report, genome_table)
}

workflow {
    if (params.run_stage != null && !(params.run_stage in ['stage1', 'stage2', 'stage3', 'stage4', 'stage5'])) {
        error("Unknown --run_stage '${params.run_stage}'. Choose stage1, stage2, stage3, stage4 or stage5.")
    }
    if (!params.taxon) error("Missing required parameter --taxon (e.g. 'p__Halobacteriota')")
    if (!params.level) error("Missing required parameter --level (e.g. family)")
    if (!params.outdir) error("Missing required parameter --outdir")

    if (params.run_stage in [null, 'stage2'] && plottingEnabled()) {
        if (!(params.level in ['phylum', 'class', 'order', 'family', 'genus', 'species'])) {
            error('Choose --level from phylum, class, order, family, genus or species.')
        }
        def numeric_traits = [
            'gc_percentage', 'genome_size', 'coding_density', 'checkm2_completeness', 'checkm2_contamination',
            'temperature_optimum', 'temperature_min', 'temperature_max',
            'salinity_optimum', 'salinity_min', 'salinity_max', 'ph_optimum', 'ph_min', 'ph_max',
        ]
        if (params.containsKey('continuous_trait') && !(params.continuous_trait in numeric_traits)) {
            error("Choose --continuous_trait from ${numeric_traits.join(', ')}.")
        }
    }

    log.info("GTDB taxon        : ${params.taxon}")
    log.info("Representative    : ${params.level}")
    log.info("Publish directory : ${params.outdir}")

    if (params.run_stage in [null, 'stage1']) {
        log.info("User genomes      : ${params.input ? params.input : 'none (GTDB representatives only)'}")
        genomes_ch = params.input ? channel.fromPath(params.input) : channel.empty()
        stage_1(genomes_ch)
    }
    if (params.run_stage == null) {
        stage_2(
            stage_1.out.assets_ch,
            stage_1.out.checkm2_report,
            stage_1.out.gtdbtk_summaries,
            stage_1.out.species_root_tree,
        )
        stage_3(stage_1.out.assets_ch)
        stage_4(stage_1.out.clean_OG, stage_1.out.og_seq_map)
        stage_5(
            stage_1.out.filtered_og_ch,
            stage_1.out.species_root_tree,
            stage_1.out.gtdb_rep_genomes_list,
            stage_1.out.checkm2_report,
            stage_2.out.genome_table
        )
    }
    else if (params.run_stage == 'stage2') {
        stage_2_only()
    }
    else if (params.run_stage == 'stage3') {
        stage_3(existingAssets())
    }
    else if (params.run_stage == 'stage4') {
        stage_4_only()
    }
    else if (params.run_stage == 'stage5') {
        stage_5_only()
    }
}
