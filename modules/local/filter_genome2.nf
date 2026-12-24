process FILTER_GENOME2 {
    tag "filter_genome2"
    label "filter_genome2"

    publishDir "${params.outdir}/FunEvoGenome/Genome_Prep", mode: 'symlink'

    input:
    path gtdb_summary, stageAs: 'gtdbtk.summary.tsv'
    path gtdb_msa, stageAs: 'gtdbtk.user_msa.fasta.gz'
    path checkm_report, stageAs: 'quality_report.tsv'
    path genome_dir, stageAs: 'genome_dir'

    output:
    path "usr_rep_genomes/usr_rep_msa.fasta.gz", emit: usr_rep_msa
    path "usr_rep_genomes/genomes/*", emit: usr_rep_genomes

    script:

    """
    bash ${projectDir}/bin/fetch_usr_rep_genome.sh \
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
