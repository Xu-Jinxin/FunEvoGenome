process CHECKM2 {
    tag "checkm2"
    label "checkm2"

    publishDir "${params.outdir}/FunEvoGenome/Genome_Prep", mode: 'symlink'

    input:
    path genomes_dir

    output:
    path "checkm2", emit: checkm2_dir
    path "checkm2/quality_report.tsv", emit: quality_report

    script:
    def container_db_path = '/opt/checkm2_db/uniref100.KO.1.dmnd'
    """
    checkm2 predict \
        --input ${genomes_dir} \
        --output-directory checkm2 \
        --database_path ${container_db_path} \
        --threads ${task.cpus} \
        -x ${params.genome_extension} \
        --force
    """

    stub:
    """
    mkdir -p checkm2
    touch checkm2/quality_report.tsv
    """
}
