process PLOT_RECONCILIATION {
    tag "plot"
    label 'plot_reconciliation'

    publishDir "${params.outdir}/FunEvoGenome/figure", mode: 'copy'

    input:
    path plot_script, stageAs: 'plot_reconciliation.R'
    path alerax_filter_script, stageAs: 'alerax_filter.sh'
    path feature_table, stageAs: 'genome.feature.summary.tsv'
    path starting_species_tree, stageAs: 'starting_species_tree.newick'
    path alerax_summaries, stageAs: 'summaries'

    output:
    path "reconciliation.pdf", emit: reconciliation_figure

    script:
    """
    bash ${alerax_filter_script} 

    Rscript --vanilla ${plot_script} \\
        --tree starting_species_tree.newick \\
        --events totalSpeciesEventCounts_filter_0.3.txt \\
        --data genome.feature.summary.tsv \\
        --out reconciliation.pdf
    """

    stub:
    """
    touch reconciliation.pdf
    """
}