process GENE_SUMMARY {
    tag "summary"
    label 'gene_summary'

    publishDir "${params.outdir}/FunEvoGenome/summary", mode: 'copy'

    input:
    path summary_script, stageAs: 'gene_summary.sh'
    path og_map, stageAs: 'OG_seq_map.tsv'
    path representatives, stageAs: 'OG.fa'
    path bakta
    path emapper
    path merops
    path vfdb
    path card
    path dbcan
    path baktfold

    output:
    path 'gene.annotation.summary.tsv', emit: table

    script:
    """
    bash "${summary_script}" \\
        --map "${og_map}" \\
        --representatives "${representatives}" \\
        --bakta "${bakta}" \\
        --emapper "${emapper}" \\
        --merops "${merops}" \\
        --vfdb "${vfdb}" \\
        --card "${card}" \\
        --dbcan "${dbcan}" \\
        --baktfold "${baktfold}" \\
        --out gene.annotation.summary.tsv
    """

    stub:
    '''
    touch gene.annotation.summary.tsv
    '''
}
