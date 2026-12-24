process BAKTA {
    tag "bakta"
    label "bakta"

    publishDir "${params.outdir}/FunEvoGenome/Gene_Annotations", mode: 'symlink'

    input:
    path clean_OG, stageAs: 'OG.fa'

    output:
    path "bakta/OG.tsv", emit: bakta_tsv
    path "bakta/OG.json", emit: bakta_json

    script:
    def container_db_path = '/opt/bakta_db'
    """
    bakta_proteins \
        --db ${container_db_path} \
        --output bakta \
        "${clean_OG}"
    """

    stub:
    """
    mkdir -p bakta
    touch bakta/OG.tsv bakta/OG.json
    """
}
