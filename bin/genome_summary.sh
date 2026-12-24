#!/usr/bin/env bash
# Build a per-genome feature table with genomespot predictions.
#   Step 1: genome.list from genomespot
#   Step 2: GTDB metadata filtered by genome.list (incl. gtdb_taxonomy, col 20)
#   Step 3: CheckM2 filtered by genome.list
#   Step 4: GTDB-Tk summary filtered by genome.list
#   Step 5: vertical merge metadata+CheckM2 into an 8-col table (in workdir)
#   Step 6: join genomespot predictions -> 18-col output
#           Each source keeps its own rows. Missing taxonomy is filled from GTDB-Tk.
set -euo pipefail
shopt -s nullglob

usage() {
    cat <<EOF
Usage: $(basename "$0") [options]

Options:
  -g genomespot_dir   dir with *.predictions.tsv
                      (default: FunEvoGenome/genomespot)
  -m gtdb_metadata    GTDB metadata_r232.tsv
                      (default: $gtdb_metadata)
  -c checkm2_report   CheckM2 quality_report.tsv
                      (default: FunEvoGenome/checkm2/quality_report.tsv)
  -t gtdbtk_summary   GTDB-Tk summary.tsv or directory containing summary files
                      (default: FunEvoGenome/gtdbtk, searched for *.summary.tsv)
  -o out_tsv          genome feature summary table
  -h                  show this help
EOF
}

die() { echo "Error: $*" >&2; exit 1; }

genomespot_dir=FunEvoGenome/genomespot
gtdb_metadata=/share/data01/project/xujinxin/database/gtdb_r232/auxillary_files/metadata_r232.tsv
checkm2_report=FunEvoGenome/checkm2/quality_report.tsv
gtdbtk_summary=FunEvoGenome/gtdbtk
out_tsv=genome.feature.summary.tsv

while getopts ":g:m:c:t:o:h" opt; do
    case "$opt" in
        g) genomespot_dir=$OPTARG ;;
        m) gtdb_metadata=$OPTARG ;;
        c) checkm2_report=$OPTARG ;;
        t) gtdbtk_summary=$OPTARG ;;
        o) out_tsv=$OPTARG ;;
        h) usage; exit 0 ;;
        \?) die "invalid option: -$OPTARG (try -h)" ;;
        :)  die "option -$OPTARG requires an argument" ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -eq 0 ]] || die "unexpected argument: $1 (try -h)"

[[ -d "$genomespot_dir" ]] || die "directory not found: $genomespot_dir"
[[ -f "$gtdb_metadata" && -s "$gtdb_metadata" ]] || die "missing or empty file: $gtdb_metadata"
[[ -f "$checkm2_report" ]] || die "file not found: $checkm2_report"
if [[ -d "$gtdbtk_summary" ]]; then
    gtdbtk_files=("$gtdbtk_summary"/*.summary.tsv)
    (( ${#gtdbtk_files[@]} > 0 )) || die "no *.summary.tsv in $gtdbtk_summary"
else
    [[ -f "$gtdbtk_summary" ]] || die "file not found: $gtdbtk_summary"
    gtdbtk_files=("$gtdbtk_summary")
fi

files=("$genomespot_dir"/*.predictions.tsv)
(( ${#files[@]} > 0 )) || die "no *.predictions.tsv in $genomespot_dir"

workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT

# ---------- 1) genome.list from genomespot ----------
list="$workdir/genome.list"
> "$list"
for f in "${files[@]}"; do
    b=${f##*/}
    printf '%s\n' "${b%.predictions.tsv}" >> "$list"
done
sort -u "$list" -o "$list"
echo "[1/6] genome.list: $(wc -l < "$list") genomes"

# ---------- 2) GTDB metadata (filtered, + gtdb_taxonomy col20) ----------
gtdb_tsv="$workdir/gtdb_matched.tsv"
awk -F'\t' 'BEGIN{OFS="\t"}
    NR==FNR {a[$1]=1; next}
    FNR==1  {print "accession","ncbi_organism_name","checkm2_completeness","checkm2_contamination","coding_density","gc_percentage","genome_size","gtdb_taxonomy"; next}
    ($1 in a) {print $1,$66,$3,$4,$13,$16,$17,$20}
' "$list" "$gtdb_metadata" > "$gtdb_tsv"
echo "[2/6] GTDB matched: $(( $(wc -l < "$gtdb_tsv") - 1 )) rows"

# ---------- 3) CheckM2 (filtered, + NA placeholder for gtdb_taxonomy) ----------
ck_tsv="$workdir/checkm2_matched.tsv"
awk -F'\t' '
    BEGIN {
        OFS="\t"
        print "accession","ncbi_organism_name","checkm2_completeness","checkm2_contamination","coding_density","gc_percentage","genome_size","gtdb_taxonomy"
    }
    NR==FNR {a[$1]=1; next}
    FNR==1  {
        sub(/\r$/, "")
        for(i=1;i<=NF;i++) h[$i]=i
        if (!("Name" in h && "Completeness" in h && "Contamination" in h &&
              "Coding_Density" in h && "GC_Content" in h && "Genome_Size" in h)) {
            print "Invalid CheckM2 header in " FILENAME > "/dev/stderr"
            exit 1
        }
        next
    }
    {
        n=$h["Name"]; sub(/.*\//,"",n)
        if(n in a)
            print n,"NA",$h["Completeness"],$h["Contamination"],$h["Coding_Density"]*100,$h["GC_Content"]*100,$h["Genome_Size"],"NA"
    }
' "$list" "$checkm2_report" > "$ck_tsv"
echo "[3/6] CheckM2 matched: $(( $(wc -l < "$ck_tsv") - 1 )) rows"

# ---------- 4) GTDB-Tk summary (filtered) ----------
gtdbtk_tsv="$workdir/gtdbtk_matched.tsv"
awk -F'\t' 'BEGIN{OFS="\t"; print "accession","gtdbtk_taxonomy"}
    NR==FNR {a[$1]=1; next}
    {sub(/\r$/, "")}
    FNR==1  {
        delete h
        for(i=1;i<=NF;i++) h[$i]=i
        if (!("user_genome" in h && "classification" in h)) {
            print "Invalid GTDB-Tk header in " FILENAME > "/dev/stderr"
            exit 1
        }
        next
    }
    {
        n=$h["user_genome"]; sub(/.*\//,"",n)
        if(n in a) print n, $h["classification"]
    }
' "$list" "${gtdbtk_files[@]}" > "$gtdbtk_tsv"
echo "[4/6] GTDB-Tk matched: $(( $(wc -l < "$gtdbtk_tsv") - 1 )) rows"

# ---------- 5) vertical merge (single header, 8 columns) ----------
# Keep metadata and CheckM2 records as separate source rows. An accession
# present in both inputs intentionally appears twice in the merged table.
merged_tsv="$workdir/merged.tsv"
{
    head -n 1 "$gtdb_tsv"
    tail -n +2 "$gtdb_tsv"
    tail -n +2 "$ck_tsv"
} > "$merged_tsv"
echo "[5/6] merged 8-column table: $(( $(wc -l < "$merged_tsv") - 1 )) rows"

# ---------- 6) join genomespot predictions -> final 18-column output ----------
awk -F'\t' -v OFS='\t' '
    function na(x) { return x == "" ? "NA" : x }

    # ---- genomespot predictions (target value error units is_novel warning) ----
    source == "predictions" {
        if (FNR == 1) {
            genome = FILENAME
            sub(/.*\//, "", genome)
            sub(/\.predictions\.tsv$/, "", genome)
            seen[genome] = 1
        }
        # skip header row of each predictions file
        if ($1 == "target") next

        if ($1 == "temperature_optimum") tempopt[genome] = $2
        if ($1 == "temperature_min")     tempmin[genome] = $2
        if ($1 == "temperature_max")     tempmax[genome] = $2
        if ($1 == "oxygen")              oxy[genome]     = $2
        if ($1 == "salinity_optimum")    salopt[genome]  = $2
        if ($1 == "salinity_min")        salmin[genome]  = $2
        if ($1 == "salinity_max")        salmax[genome]  = $2
        if ($1 == "ph_optimum")          phopt[genome]   = $2
        if ($1 == "ph_min")              phmin[genome]   = $2
        if ($1 == "ph_max")              phmax[genome]   = $2
        next
    }

    # ---- gtdbtk (fallback for rows with missing taxonomy) ----
    source == "taxonomy" {
        if (FNR == 1) next
        gt[$1] = $2
        next
    }

    # ---- merged metadata (8 cols, col8 = gtdb_taxonomy from metadata) ----
    FNR == 1 {
        print $0, \
              "temperature_optimum","temperature_min","temperature_max", \
              "oxygen", \
              "salinity_optimum","salinity_min","salinity_max", \
              "ph_optimum","ph_min","ph_max"
        next
    }
    {
        acc = $1
        used[acc] = 1

        # 每条记录独立补齐分类，保留两个来源中同名的 accession。
        tax = $8
        if (tax == "" || tax == "NA") tax = na(gt[acc])

        if (acc in seen)
            print $1,$2,$3,$4,$5,$6,$7,tax, \
                  na(tempopt[acc]), na(tempmin[acc]), na(tempmax[acc]), \
                  na(oxy[acc]), \
                  na(salopt[acc]),  na(salmin[acc]),  na(salmax[acc]), \
                  na(phopt[acc]),   na(phmin[acc]),   na(phmax[acc])
        else {
            notfound = notfound "\n  " acc
            print $1,$2,$3,$4,$5,$6,$7,tax, "NA","NA","NA","NA","NA","NA","NA","NA","NA","NA"
        }
    }

    END {
        if (notfound != "")
            printf "Warning: no genomespot result for these accessions, filled with NA:%s\n", notfound > "/dev/stderr"
        for (g in seen)
            if (!(g in used))
                printf "Note: %s not found in merged table, skipped\n", g > "/dev/stderr"
    }
' source=predictions "${files[@]}" source=taxonomy "$gtdbtk_tsv" source=metadata "$merged_tsv" > "$out_tsv"

echo "[6/6] final output: $out_tsv ($(( $(wc -l < "$out_tsv") - 1 )) data rows, 18 columns)"
