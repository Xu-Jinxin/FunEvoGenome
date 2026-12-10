#!/usr/bin/env bash
# Build a per-genome feature table with genomespot predictions.
#   Step 1-4: merge GTDB metadata + CheckM2 into a 7-column table (in workdir)
#   Step 5:   join genomespot predictions -> 11-column final output
# Only the final *.with_genomespot.tsv is kept; everything else is cleaned up.
set -euo pipefail
shopt -s nullglob

usage() {
    cat <<EOF
Usage: $(basename "$0") [options]

Options:
  -g genomespot_dir   dir with *.predictions.tsv
                      (default: PhyloFunctionLens/genomespot)
  -m gtdb_metadata    GTDB metadata_r232.tsv
                      (default: /share/data01/project/xujinxin/database/gtdb_r232/auxillary_files/metadata_r232.tsv)
  -c checkm2_report   CheckM2 quality_report.tsv
                      (default: PhyloFunctionLens/checkm2/quality_report.tsv)
  -o out_tsv          final 11-column output
                      (default: genome.feature.summary.tsv)
  -h                  show this help
EOF
}

die() { echo "Error: $*" >&2; exit 1; }

genomespot_dir=PhyloFunctionLens/genomespot
gtdb_metadata=/share/data01/project/xujinxin/database/gtdb_r232/auxillary_files/metadata_r232.tsv
checkm2_report=PhyloFunctionLens/checkm2/quality_report.tsv
out_tsv=genome.feature.summary.tsv

while getopts ":g:m:c:o:h" opt; do
    case "$opt" in
        g) genomespot_dir=$OPTARG ;;
        m) gtdb_metadata=$OPTARG ;;
        c) checkm2_report=$OPTARG ;;
        o) out_tsv=$OPTARG ;;
        h) usage; exit 0 ;;
        \?) die "invalid option: -$OPTARG (try -h)" ;;
        :)  die "option -$OPTARG requires an argument" ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -eq 0 ]] || die "unexpected argument: $1 (try -h)"

[[ -d "$genomespot_dir" ]] || die "directory not found: $genomespot_dir"
[[ -f "$gtdb_metadata"  ]] || die "file not found: $gtdb_metadata"
[[ -f "$checkm2_report" ]] || die "file not found: $checkm2_report"

files=("$genomespot_dir"/*.predictions.tsv)
(( ${#files[@]} > 0 )) || die "no *.predictions.tsv in $genomespot_dir"

workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT

# ---------- 1) genome.list from genomespot ----------
list="$workdir/genome.list"
> "$list"
for f in "${files[@]}"; do
    b=$(basename "$f")
    printf '%s\n' "${b%.predictions.tsv}" >> "$list"
done
sort -u "$list" -o "$list"
echo "[1/5] genome.list: $(wc -l < "$list") genomes"

# ---------- 2) GTDB metadata (filtered by genome.list) ----------
gtdb_tsv="$workdir/gtdb_matched.tsv"
awk -F'\t' 'BEGIN{OFS="\t"}
    NR==FNR {a[$1]=1; next}
    FNR==1  {print "accession","ncbi_organism_name","checkm2_completeness","checkm2_contamination","coding_density","gc_percentage","genome_size"; next}
    ($1 in a) {print $1,$66,$3,$4,$13,$16,$17}
' "$list" "$gtdb_metadata" > "$gtdb_tsv"
echo "[2/5] GTDB matched: $(( $(wc -l < "$gtdb_tsv") - 1 )) rows"

# ---------- 3) CheckM2 (filtered by genome.list) ----------
ck_tsv="$workdir/checkm2_matched.tsv"
awk -F'\t' 'BEGIN{OFS="\t"}
    NR==FNR {a[$1]=1; next}
    FNR==1  {
        for(i=1;i<=NF;i++) h[$i]=i
        print "accession","ncbi_organism_name","checkm2_completeness","checkm2_contamination","coding_density","gc_percentage","genome_size"
        next
    }
    {
        n=$h["Name"]; sub(/.*\//,"",n)
        if(n in a)
            print n,"NA",$h["Completeness"],$h["Contamination"],$h["Coding_Density"]*100,$h["GC_Content"]*100,$h["Genome_Size"]
    }
' "$list" "$checkm2_report" > "$ck_tsv"
echo "[3/5] CheckM2 matched: $(( $(wc -l < "$ck_tsv") - 1 )) rows"

# ---------- 4) vertical merge (single header, kept in workdir) ----------
merged_tsv="$workdir/merged.tsv"
{
    head -n 1 "$gtdb_tsv"
    tail -n +2 "$gtdb_tsv"
    tail -n +2 "$ck_tsv"
} > "$merged_tsv"
echo "[4/5] merged 7-column table: $(( $(wc -l < "$merged_tsv") - 1 )) rows"

# ---------- 5) join genomespot predictions -> final output ----------
nfiles=$(( ${#files[@]} + 1 ))   # N predictions files + 1 merged table

awk -F'\t' -v OFS='\t' -v nfiles="$nfiles" '
    function na(x) { return x == "" ? "NA" : x }

    FNR == 1 { fileidx++ }

    fileidx < nfiles {
        if (FNR == 1) {
            genome = FILENAME
            sub(/.*\//, "", genome)
            sub(/\.predictions\.tsv$/, "", genome)
            seen[genome] = 1
        }
        if ($1 == "temperature_optimum") temp[genome] = $2
        if ($1 == "oxygen")              oxy[genome]  = $2
        if ($1 == "salinity_optimum")    sal[genome]  = $2
        if ($1 == "ph_optimum")          ph[genome]   = $2
        next
    }

    FNR == 1 {
        print $0, "temperature_optimum", "oxygen", "salinity_optimum", "ph_optimum"
        next
    }
    {
        acc = $1
        used[acc] = 1
        if (acc in seen)
            print $0, na(temp[acc]), na(oxy[acc]), na(sal[acc]), na(ph[acc])
        else {
            notfound = notfound "\n  " acc
            print $0, "NA", "NA", "NA", "NA"
        }
    }

    END {
        if (notfound != "")
            printf "Warning: no genomespot result for these accessions, filled with NA:%s\n", notfound > "/dev/stderr"
        for (g in seen)
            if (!(g in used))
                printf "Note: %s not found in merged table, skipped\n", g > "/dev/stderr"
    }
' "${files[@]}" "$merged_tsv" > "$out_tsv"

echo "[5/5] final output: $out_tsv ($(( $(wc -l < "$out_tsv") - 1 )) data rows, 11 columns)"