process FILTER_GENOMES {
    tag "filter_genomes"
    label "filter_genomes"

    publishDir "${params.outdir}/FunEvoGenome/Genome_Prep", mode: 'symlink'

    input:
    path checkm2_dir
    path genomes_dir

    output:
    path "high_quality_genomes", emit: genomes_dir

    script:
    """
    mkdir -p high_quality_genomes
    awk -F '\t' '(\$2 >= ${params.min_completeness} && \$3 <= ${params.max_contamination})' \
        ${checkm2_dir}/quality_report.tsv | cut -f1 | while read genome; do
        cp ${genomes_dir}/\${genome}.${params.genome_extension} high_quality_genomes/
    done
    """

    stub:
    """
    mkdir -p high_quality_genomes
    """
}
