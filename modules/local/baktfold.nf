process BAKTFOLD {
    tag "baktfold"
    label "baktfold_gpu"
    errorStrategy "ignore"

    publishDir "${params.outdir}/FunEvoGenome/Gene_Annotations", mode: 'symlink'

    input:
    path bakta_json

    output:
    path "baktfold", emit: baktfold_dir, optional: true
    path "baktfold/baktfold.tsv", emit: baktfold_tsv, optional: true

    script:
    def container_db_path = '/opt/baktfold_db'
    """
    baktfold proteins     \
        --input ${bakta_json} \
        --output baktfold \
        --threads ${task.cpus} \
        --database ${container_db_path} \
        --foldseek-gpu \
        --fast

    """

    stub:
    """
    mkdir -p baktfold
    """
}
