process OG_PROCESS {
    tag "OG_process"
    label "OG_process"

    publishDir "${params.outdir}/FunEvoGenome/Genome_Prep", mode: 'symlink'

    input:
    path "MultipleSequenceAlignments"
    path "Resolved_Gene_Trees.tsv"
    path "Orthogroups.GeneCount.tsv"

    output:
    path "OGfilter/*.fa", emit: filtered_OG
    path "OG.fa", emit: clean_OG
    path "OG_seq_map.tsv", emit: og_seq_map

    script:
    """
    rm -rf OG.fa
    printf "OG\tSeqID\n" > OG_seq_map.tsv

    python ${projectDir}/bin/OGFilter.py \
        -g  Orthogroups.GeneCount.tsv\
        -s MultipleSequenceAlignments \
        -o OGfilter \
        -max_copies 10 \
        -min_species 4

    ls OGfilter | while read file ; do
        OG=\$(basename \${file} .fa)
            seqkit shuffle -s 11 "OGfilter/\${OG}.fa" | \
                seqkit head -n 1 | \
                seqkit seq --remove-gaps >> OG.fa

            seqkit seq -n -i "OGfilter/\${OG}.fa" | \
                awk -v og="\${OG}" 'BEGIN{OFS="\t"}{print og, \$0}' >> OG_seq_map.tsv
        done

    """

    stub:
    """
    mkdir -p OGfilter; touch OGfilter/OG{001..010}.fa
    touch OG.fa OG_seq_map.tsv
    mkdir -p gene_trees; touch gene_trees/OG{001..010}.tre

    """
}
