process ORTHOFINDER {
    tag "orthofinder"
    label "orthofinder"

    publishDir "${params.outdir}/FunEvoGenome/Genome_Prep", mode: 'symlink'

    input:
    path "input_proteins/*"
    path "species_tree.nwk"

    output:
    path "orthofinder/Results_*/MultipleSequenceAlignments", emit: og_dir
    path "orthofinder/Results_*/Orthogroups/Orthogroups.GeneCount.tsv", emit: gene_count
    path "orthofinder/Results_*/Resolved_Gene_Trees/Resolved_Gene_Trees.txt", emit: gene_trees

    script:
    """
    orthofinder \
        -f input_proteins \
        -M msa -S mmseqs -A mafft -T fasttree_fastest \
        -t ${task.cpus} \
        -X \
        -s species_tree.nwk \
        -o orthofinder
    """

    stub:
    """
    mkdir -p orthofinder/Results_date/{MultipleSequenceAlignments,Orthogroups,Resolved_Gene_Trees}
    touch orthofinder/Results_date/MultipleSequenceAlignments/OG{0000000..0000010}.fa
    touch orthofinder/Results_date/Orthogroups/Orthogroups.GeneCount.tsv
    touch orthofinder/Results_date/Resolved_Gene_Trees/Resolved_Gene_Trees.txt

    """
}
