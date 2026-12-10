#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { GENOMESPOT } from '../modules/genomespot'

workflow stage_2 {
    take:
    genome_assets_ch

    main:
    GENOMESPOT(genome_assets_ch)

}