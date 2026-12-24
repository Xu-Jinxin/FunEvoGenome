process CARD {
    tag "card"
    label "card"

    publishDir "${params.outdir}/FunEvoGenome/Gene_Annotations", mode: 'symlink'

    input:
    path clean_OG

    output:
    path "card.txt", emit: card

    script:
    def container_db_path = "/opt/card_db"

    """
    rgi load --card_json ${container_db_path}/card.json --local

    rgi main --input_type protein  \
        --input_sequence ${clean_OG} \
        --output_file card \
        --alignment_tool DIAMOND \
        --threads ${task.cpus} \
        --clean 
    """

    stub:
    """
    touch card.txt
    """
}
