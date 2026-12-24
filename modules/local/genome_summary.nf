process GENOME_SUMMARY {
    tag "summary"
    label 'genome_summary'

    publishDir "${params.outdir}/FunEvoGenome/summary", mode: 'copy'

    input:
    path summary_script, stageAs: 'genome_summary.sh'
    path predictions, stageAs: 'genomespot/*'
    path metadata, stageAs: 'metadata.tsv'
    path checkm2_report, stageAs: 'quality_report.tsv'
    path gtdbtk_summaries, stageAs: 'gtdbtk/*'

    output:
    path 'genome.feature.summary.tsv', emit: table

    script:
    '''
    bash genome_summary.sh \\
        -g genomespot \\
        -m metadata.tsv \\
        -c quality_report.tsv \\
        -t gtdbtk \\
        -o genome.feature.summary.tsv
    '''

    stub:
    '''
    touch genome.feature.summary.tsv
    '''
}
