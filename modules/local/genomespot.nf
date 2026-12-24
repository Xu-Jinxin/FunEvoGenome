process GENOMESPOT {
    tag "genomespot"
    label "genomespot"

    publishDir "${params.outdir}/FunEvoGenome/Genome_Trait", mode: 'symlink'

    input:
    tuple val(id), path(genome), path(faa), path(gff), path(gene)

    output:
    // Each task has its own directory. Publish the files so their names stay unique.
    path "genomespot/*", emit: result_files
    path "genomespot/${id}.predictions.tsv", emit: prediction

    script:
    def container_db_path = '/opt/genomespot_db'

    """
    mkdir -p genomespot
    python -m genome_spot.genome_spot \
        --models ${container_db_path} \
        --contigs  ${genome} \
        --proteins  ${faa} \
        --output genomespot/${id}

    """

    stub:
    """
    mkdir -p genomespot; touch genomespot/${id}.predictions.tsv
    """
}
