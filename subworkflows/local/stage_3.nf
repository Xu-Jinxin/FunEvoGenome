include { CGCFINDER     } from '../../modules/local/cgcfinder'
include { ANTISMASH     } from '../../modules/local/antismash'
include { BIGSCAPE      } from '../../modules/local/bigscape'
include { DEFENSEFINDER } from '../../modules/local/defensefinder'
include { CCTYPER       } from '../../modules/local/cctyper'

workflow stage_3 {
    take:
    genome_assets_ch

    main:
    CGCFINDER(genome_assets_ch)
    ANTISMASH(genome_assets_ch)
    BIGSCAPE(ANTISMASH.out.antismash_dir.collect())
    DEFENSEFINDER(genome_assets_ch)
    CCTYPER(genome_assets_ch)
}
