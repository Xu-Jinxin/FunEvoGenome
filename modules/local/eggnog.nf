process EGGNOG {
    tag "eggNOG"
    label "eggNOG"

    publishDir "${params.outdir}/FunEvoGenome/Gene_Annotations", mode: 'symlink'

    input:
    path clean_OG

    output:
    path "eggNOG/OG.emapper.annotations", emit: annotations

    script:
    def container_db_path = '/opt/eggNOG_db'
    """
    mkdir -p eggNOG
    emapper.py -i ${clean_OG} \
        -o eggNOG/OG \
        --data_dir ${container_db_path} \
        --cpu ${task.cpus}
    """

    stub:
    """
    mkdir -p eggNOG
    touch eggNOG/OG.emapper.annotations
    """
}
