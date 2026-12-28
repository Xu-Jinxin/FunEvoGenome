include { BAKTA    } from '../../modules/local/bakta'
include { BAKTFOLD } from '../../modules/local/baktfold'
include { EGGNOG   } from '../../modules/local/eggnog'
include { CAZYME   } from '../../modules/local/cazyme'
include { CARD     } from '../../modules/local/card'
include { VF       } from '../../modules/local/vf'
include { MEROPS   } from '../../modules/local/merops'
include { GENE_SUMMARY } from '../../modules/local/gene_summary'

workflow stage_4 {
    take:
    clean_OG
    og_seq_map

    main:
    BAKTA(clean_OG)
    BAKTFOLD(BAKTA.out.bakta_json)
    EGGNOG(clean_OG)
    CAZYME(clean_OG)
    CARD(clean_OG)
    VF(clean_OG)
    MEROPS(clean_OG)

    GENE_SUMMARY(
        file("${projectDir}/bin/gene_summary.sh"),
        og_seq_map,
        clean_OG,
        BAKTA.out.bakta_tsv,
        EGGNOG.out.annotations,
        MEROPS.out.merops_tsv,
        VF.out.vfdb_tsv,
        CARD.out.card,
        CAZYME.out.overview,
        BAKTFOLD.out.baktfold_tsv
    )

    emit:
    bakta      = BAKTA.out.bakta_tsv
    baktafold  = BAKTFOLD.out.baktfold_tsv
    emapper    = EGGNOG.out.annotations
    merops     = MEROPS.out.merops_tsv
    vfdb       = VF.out.vfdb_tsv
    card       = CARD.out.card
    dbcan      = CAZYME.out.overview
    gene_table = GENE_SUMMARY.out.table
}
