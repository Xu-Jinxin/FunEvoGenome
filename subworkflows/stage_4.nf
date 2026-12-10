#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { BAKTA } from '../modules/bakta'
include { BAKTFOLD} from '../modules/baktfold'
include { EGGNOG } from '../modules/eggNOG'
include { CAZYME } from '../modules/cazyme'
include { CARD } from '../modules/card'
include { VF } from '../modules/vf'
include { MEROPS } from '../modules/merops'

workflow stage_4 {
    take:
    clean_OG

    main:
    BAKTA(clean_OG)
    // BAKTFOLD(BAKTA.out.bakta_json)
    EGGNOG(clean_OG)
    CAZYME(clean_OG)
    CARD(clean_OG)
    VF(clean_OG)
    MEROPS(clean_OG)
}