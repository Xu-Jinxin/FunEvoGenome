include { IQTREE_OG }           from '../../modules/local/iqtree_og'
include { ALERAX    }           from '../../modules/local/alerax'
include { PLOT_RECONCILIATION } from '../../modules/local/plot_reconciliation'

workflow stage_5 {
    take:
    filtered_og_ch
    species_root_tree
    gtdb_rep_genomes_list
    checkm2_report
    genome_table
    main:
    IQTREE_OG(filtered_og_ch)

    families_ch = filtered_og_ch
        .join(
            IQTREE_OG.out.iqtree_og_tree.map { tree -> tuple(tree.baseName, tree) }
        )
        .toList()
        .map { items -> tuple(items.collect { item -> item[1] }, items.collect { item -> item[2] }) }

    ALERAX(
        families_ch,
        species_root_tree,
        gtdb_rep_genomes_list,
        checkm2_report,
    )

    PLOT_RECONCILIATION(
        file("${projectDir}/bin/plot_reconciliation.R"),
        file("${projectDir}/bin/alerax_filter.sh"),
        genome_table,
        ALERAX.out.species_tree,
        ALERAX.out.alerax_summaries,
    )

}
