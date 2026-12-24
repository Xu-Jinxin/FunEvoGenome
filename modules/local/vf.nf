process VF {
    tag "vf"
    label "vf"

    publishDir "${params.outdir}/FunEvoGenome//Gene_Annotations", mode: 'symlink'

    input:
    path clean_OG

    output:
    path "vf/VFDB.tsv", emit: vfdb_tsv

    script:
    def container_db_path = '/opt/vf_db'

    """
    mkdir -p vf

    diamond blastp --db ${container_db_path} \
        --query ${clean_OG} \
        --out vf/VFDB.tsv \
        --outfmt 6 \
        --max-target-seqs 1 \
        --threads ${task.cpus} \
    """

    stub:
    """
    mkdir -p vf
    touch vf/VFDB.tsv
    """
}
