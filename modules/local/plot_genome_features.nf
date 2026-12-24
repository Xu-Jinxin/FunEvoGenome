process PLOT_GENOME_FEATURES {
    tag "plot"
    label 'genome_figure'

    publishDir "${params.outdir}/FunEvoGenome/figure", mode: 'copy'

    input:
    path plot_script, stageAs: 'plot_genome_features.R'
    path discrete_script, stageAs: 'plot_discrete_trait.R'
    path continuous_script, stageAs: 'plot_continuous_trait.R'
    path species_tree, stageAs: 'species_rooted.nwk'
    path feature_table, stageAs: 'genome.feature.summary.tsv'

    output:
    path "genome_feature_${params.plot_level}.pdf", emit: feature_figure
    path "tree_oxygen_${params.plot_level}.pdf", emit: oxygen_figure
    path "tree_gc_percentage_${params.plot_level}.pdf", emit: gc_figure
    path "tree_temperature_optimum_${params.plot_level}.pdf", emit: temperature_figure
    path "tree_salinity_optimum_${params.plot_level}.pdf", emit: salinity_optimum_figure
    path "tree_ph_optimum_${params.plot_level}.pdf", emit: ph_optimum_figure

    script:
    """
    Rscript --vanilla ${plot_script} --tree ${species_tree} \\
        --data ${feature_table} \\
        --level ${params.plot_level} \\
        --out genome_feature_${params.plot_level}.pdf

    Rscript --vanilla ${discrete_script} --tree ${species_tree} \\
        --data ${feature_table} \\
        --level ${params.plot_level} \\
        --out tree_oxygen_${params.plot_level}.pdf

    for feature in gc_percentage temperature_optimum salinity_optimum ph_optimum; do 
        Rscript --vanilla ${continuous_script} --tree ${species_tree} \\
            --data ${feature_table} \\
            --level ${params.plot_level} \\
            --trait \${feature} \\
            --out tree_\${feature}_${params.plot_level}.pdf
    done
    """

    stub:
    """
    touch genome_feature_${params.plot_level}.pdf \\
          tree_oxygen_${params.plot_level}.pdf \\
          tree_temperature_figure_${params.plot_level}.pdf
    """
}
