include { GENOMESPOT } from '../../modules/local/genomespot'
include { GENOME_SUMMARY } from '../../modules/local/genome_summary'
include { PLOT_GENOME_FEATURES } from '../../modules/local/plot_genome_features'

// CLI values may arrive as strings even when the config default is boolean.
def plottingEnabled() {
    def flag = params.getOrDefault('plot_genome_features', true).toString().toLowerCase()
    if (!(flag in ['true', 'false'])) error('Use --plot_genome_features true or false.')
    return flag == 'true'
}

workflow stage_2 {
    take:
    genome_assets_ch
    checkm2_report
    gtdbtk_summaries
    species_tree

    main:
    GENOMESPOT(genome_assets_ch)
    prediction_files = GENOMESPOT.out.prediction
        .collect(sort: true)
        .ifEmpty { error('No GenomeSPOT predictions to summarize') }

    GENOME_SUMMARY(
        file("${projectDir}/bin/genome_summary.sh"),
        prediction_files,
        file(params.gtdb_auxillary_metadata),
        checkm2_report,
        gtdbtk_summaries,
    )


    PLOT_GENOME_FEATURES(
        file("${projectDir}/bin/plot_genome_features.R"),
        file("${projectDir}/bin/plot_discrete_trait.R"),
        file("${projectDir}/bin/plot_continuous_trait.R"),
        species_tree,
        GENOME_SUMMARY.out.table
    )


    emit:
    predictions  = GENOMESPOT.out.prediction
    genome_table = GENOME_SUMMARY.out.table
}
