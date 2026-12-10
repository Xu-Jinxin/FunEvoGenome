awk -F', *' '
FNR==1 {
    if (header=="") header=$0
    if (NF>maxNF) maxNF=NF
    next
}
{
    key=$1
    species[key]=1
    for (i=2; i<=NF; i++) {
        v = $i + 0
        if (v < 0.3) v = 0
        s[key SUBSEP i] += v
    }
}
END {
    print header
    for (key in species) {
        printf "%s", key
        for (i=2; i<=maxNF; i++) printf ", %s", s[key SUBSEP i]
        printf "\n"
    }
}' alerax/reconciliations/summaries/OG*_meanSpeciesEventCounts.txt \
  | { IFS= read -r h; printf "%s\n" "$h"; LC_ALL=C sort; } \
  > ALL_meanSpeciesEventCounts_filtered_sum.txt