process FILTER_GENOME2 {
    tag "filter_genome2"
    label "filter_genome2"

    publishDir "${params.outdir}/FunEvoGenome/", mode: 'symlink'

    input:
    path fetch_script,  stageAs: 'fetch_usr_rep_genome.sh'
    path gtdb_summary,  stageAs: 'gtdbtk.summary.tsv'
    path gtdb_msa,      stageAs: 'gtdbtk.user_msa.fasta.gz'
    path checkm_report, stageAs: 'quality_report.tsv'
    path genome_dir,    stageAs: 'genome_dir'

    output:
    path "usr_rep_genomes/usr_rep_msa.fasta.gz", emit: usr_rep_msa
    path "usr_rep_genomes/genomes/*", emit: usr_rep_genomes

    script:

    """
    bash fetch_usr_rep_genome.sh \
        -g gtdbtk.summary.tsv \
        -m gtdbtk.user_msa.fasta.gz \
        -c quality_report.tsv \
        -t "${params.taxon}" \
        -r "${params.level}" \
        -f genome_dir \
        -e "${params.genome_extension}" \
        -o usr_rep_genomes
        
    """

    stub:
    """
    mkdir -p usr_rep_genomes/genomes
    touch usr_rep_genomes/usr_rep_msa.fasta.gz
    touch usr_rep_genomes/genomes/genome1.fna
    """

}


process GTDB_TREE {
    tag "gtdb_tree"
    label "gtdb_tree"

    publishDir "${params.outdir}/FunEvoGenome/", mode: 'symlink'

    input:
    path split_bipartition_script, stageAs: 'split_bipartition.sh'
    path user_msa
    path gtdb_rep_genomes_list

    output:
    path "species_rooted.nwk", emit: species_tree

    script:
    def container_db_path = '/opt/gtdb_tree_db'

    """
    lineage=\$(head -n1 "${gtdb_rep_genomes_list}" | cut -f2)

    domain=\${lineage%%;*}
    case "\$domain" in
        d__Bacteria) marker=bac120 ;;
        d__Archaea)  marker=ar53   ;;
        *) echo "Error: cannot determine domain from '\${lineage}'" >&2; exit 1 ;;
    
    esac

    cut -f1 "${gtdb_rep_genomes_list}" > node.temp
    nw_prune -v "${container_db_path}/\${marker}_r232.tree" -f node.temp  > subtree.nwk
    outgroup=\$(bash ./split_bipartition.sh subtree.nwk)

    seqkit grep -f node.temp "${container_db_path}/\${marker}_msa_reps_r232.faa.gz" -o gtdbtk.\${marker}.msa.fasta.gz
    cat ${user_msa} gtdbtk.\${marker}.msa.fasta.gz > gtdbtk.\${marker}.whole.user.msa.fasta.gz

    iqtree \
        -s gtdbtk.\${marker}.whole.user.msa.fasta.gz \
        -g subtree.nwk \
        -m LG+I+G \
        -B 1000 \
        -T ${task.cpus} \
        --prefix species
    
    nw_reroot species.treefile \${outgroup} > species_rooted.nwk

    """

    stub:
    """
    touch species_rooted.nwk
    """

}


