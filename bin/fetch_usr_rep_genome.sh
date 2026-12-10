#!/bin/bash
set -euo pipefail

usage() {
    echo "Usage: $0 -g <gtdbtk_summary> -m <gtdb_msa> -c <checkm2_report> -t <taxon> -r <rank>  -f <fasta_dir> -e <extension> -o <outpath>"
    echo "  -g, --gtdb-summary          GTDBtk summary TSV (e.g., gtdbtk.ar53.summary.tsv)"
    echo "  -m, --usr-msa               GTDBtk usr msa file (e.g., gtdbtk.ar53.user_msa.fasta.gz)"
    echo "  -c, --checkm2-report        CheckM2 quality report TSV (e.g., quality_report.tsv)"
    echo "  -t, --taxon                 Target taxon (e.g., p__Halobacteriota)"
    echo "  -r, --rank                  Rank to deduplicate (one of: phylum class order family genus species)"
    echo "  -f, --genome-dir            Genome dir"
    echo "  -e, --extension             Genome extension (e.g., fna)"
    echo "  -o, --outpath               Output directory"
    exit 1
}

# 默认参数（可根据需要修改）
gtdb_summary="PhyloFunctionLens/gtdbtk/gtdbtk.ar53.summary.tsv"
usr_msa="PhyloFunctionLens/gtdbtk/gtdbtk.ar53.user_msa.fasta.gz"
checkm2_report="PhyloFunctionLens/checkm2/quality_report.tsv"
taxon="p__Halobacteriota"
rank="family"
outpath="test"
genome_dir="PhyloFunctionLens/skder/Dereplicated_Representative_Genomes"
extension="fna"

OPTS=$(getopt -o g:m:c:t:r:f:e:o:h -l gtdb-summary:,usr-msa:,checkm2-report:,taxon:,rank:,genome-dir:,extension:,outpath:,help -n "$0" -- "$@") || usage
eval set -- "$OPTS"

while [[ $# -gt 0 ]]; do
    case "$1" in
        -g|--gtdb-summary)          gtdb_summary="$2"; shift 2 ;;
        -m|--usr-msa)               usr_msa="$2"; shift 2 ;;
        -c|--checkm2-report)        checkm2_report="$2"; shift 2 ;;
        -t|--taxon)                 taxon="$2"; shift 2 ;;
        -r|--rank)                  rank="$2"; shift 2 ;;
        -f|--genome-dir)            genome_dir="$2"; shift 2 ;;
        -e|--extension)             extension="$2"; shift 2 ;;
        -o|--outpath)               outpath="$2"; shift 2 ;;
        -h|--help)                  usage ;;
        --) shift; break ;;
         *)  echo "Internal error: $1" >&2; exit 1 ;;
    esac
done

[[ -n "$gtdb_summary" && -n "$checkm2_report" && -n "$taxon" && -n "$rank" && -n "$outpath" ]] || usage
[[ -f "$gtdb_summary" ]] || { echo "Error: GTDB summary not found: $gtdb_summary" >&2; exit 1; }
[[ -f "$checkm2_report" ]] || { echo "Error: CheckM2 report not found: $checkm2_report" >&2; exit 1; }

if [ ! -d "${outpath}" ]; then
    mkdir -p "${outpath}/genomes"
fi


# 定义分类等级前缀
declare -A levels=([phylum]="p__" [class]="c__" [order]="o__"
                   [family]="f__" [genus]="g__" [species]="s__") 
                   
rank_prefix="${levels[$rank]:-g__}"

# 1. 合并两表，过滤并打分
filter_and_score() {
    local gtdb="$1" checkm2="$2" target="$3" rank_prefix="$4"
    awk -v target="$target" -v rank_prefix="$rank_prefix" '
        BEGIN { FS = OFS = "\t" }
        NR==FNR {
            if (FNR > 1) {
                comp[$1] = $2
                cont[$1] = $3
                score[$1] = $2 - 5 * $3
            }
            next
        }
        {
            genome = $1
            taxonomy = $2 
            if (index(taxonomy, target) > 0 && genome in score) {
                    print genome, score[genome], taxonomy
            }
        }
    ' "$checkm2" "$gtdb"
}

filter_and_score "$gtdb_summary" "$checkm2_report" "$taxon" "$rank_prefix" \
    | sort -t$'\t' -k3,3 -k2,2nr  > ${outpath}/usr_rep_genome.tsv
    
cut -f1 ${outpath}/usr_rep_genome.tsv | while read genome; do
    cp ${genome_dir}/${genome}.${extension} ${outpath}/genomes
done

seqkit grep -f <(cut -f1 ${outpath}/usr_rep_genome.tsv) ${usr_msa} -o ${outpath}/usr_rep_msa.fasta.gz