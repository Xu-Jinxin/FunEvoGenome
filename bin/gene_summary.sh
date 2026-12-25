#!/usr/bin/env bash
# Merge annotations from multiple sources, including Baktfold, onto OG-mapped sequences
# Run with --help for input formats.

set -euo pipefail

PROG=${0##*/}
VERSION="2.2"

usage() {
    cat <<EOF
Usage: $PROG -m MAP [--representatives FASTA] --bakta FILE [--baktfold FILE] --emapper FILE --merops FILE --vfdb FILE --card FILE --dbcan FILE -o OUT

Required:
  -m, --map FILE       OG-to-sequence mapping (TSV, optional OG/SeqID header)
  --bakta FILE         Bakta annotation table
  --emapper FILE       eggNOG-mapper annotations
  --merops FILE        MEROPS DIAMOND results
  --vfdb FILE          VFDB DIAMOND results
  --card FILE          RGI/CARD results
  --dbcan FILE         dbCAN overview
  -o, --out FILE       Output file

Options:
  --baktfold FILE      Baktfold TSV (default: ./baktfold.tsv)
  -r, --representatives FASTA
                       Read representative IDs from OG.fa. Without this file,
                       infer them from matched annotations (legacy behavior).
  -d, --debug          Enable debug mode
  -v, --version        Show version
  -h, --help           Show help
EOF
}

die()  { printf '[ERROR] %s\n' "$*" >&2; exit 1; }
warn() { printf '[WARN] %s\n' "$*" >&2; }
info() { printf '[INFO] %s\n' "$*" >&2; }

MAP_FILE=""
REP_FILE=""
OUT=""
BAKTFOLD_FILE="baktfold.tsv"
DEBUG=0
declare -A SRC=()

# Parse arguments
while (( $# > 0 )); do
    case $1 in
        -m|--map)      [[ $# -ge 2 ]] || die "Missing value for $1"; MAP_FILE=$2; shift 2 ;;
        -r|--representatives) [[ $# -ge 2 ]] || die "Missing value for $1"; REP_FILE=$2; shift 2 ;;
        -o|--out)      [[ $# -ge 2 ]] || die "Missing value for $1"; OUT=$2; shift 2 ;;
        --bakta)       [[ $# -ge 2 ]] || die "Missing value for $1"; SRC[Bakta]=$2; shift 2 ;;
        --baktfold)    [[ $# -ge 2 ]] || die "Missing value for $1"; BAKTFOLD_FILE=$2; shift 2 ;;
        --emapper)     [[ $# -ge 2 ]] || die "Missing value for $1"; SRC[emapper]=$2; shift 2 ;;
        --merops)      [[ $# -ge 2 ]] || die "Missing value for $1"; SRC[MEROPS]=$2; shift 2 ;;
        --vfdb)        [[ $# -ge 2 ]] || die "Missing value for $1"; SRC[VFDB]=$2; shift 2 ;;
        --card)        [[ $# -ge 2 ]] || die "Missing value for $1"; SRC[CARD]=$2; shift 2 ;;
        --dbcan)       [[ $# -ge 2 ]] || die "Missing value for $1"; SRC[dbCAN]=$2; shift 2 ;;
        -d|--debug)    DEBUG=1; shift ;;
        -v|--version)  echo "$PROG version $VERSION"; exit 0 ;;
        -h|--help)     usage; exit 0 ;;
        *)             die "Unknown option: $1" ;;
    esac
done

# Validate inputs
[[ -n $MAP_FILE ]] || die "Missing required: -m/--map"
[[ -n $OUT ]] || die "Missing required: -o/--out"
[[ -f $MAP_FILE ]] || die "Map file not found: $MAP_FILE"
[[ -z $REP_FILE || -f $REP_FILE ]] || die "Representative FASTA not found: $REP_FILE"
[[ -f $BAKTFOLD_FILE ]] || die "Baktfold file not found: $BAKTFOLD_FILE"

for lab in Bakta emapper MEROPS VFDB CARD dbCAN; do
    [[ -n ${SRC[$lab]:-} ]] || die "Missing required: --${lab,,}"
    [[ -f ${SRC[$lab]} ]] || die "File not found: ${SRC[$lab]}"
done

OUT_DIR=$(dirname "$OUT")
[[ -d $OUT_DIR ]] || die "Output directory not found: $OUT_DIR"
[[ -w $OUT_DIR ]] || die "Output directory not writable: $OUT_DIR"
[[ -f $OUT ]] && warn "Output file will be overwritten: $OUT"

# Export for AWK
export MAP_FILE REP_FILE OUT_FILE="$OUT" DEBUG
export SRC_BAKTA=${SRC[Bakta]}
export SRC_BAKTFOLD="$BAKTFOLD_FILE"
export SRC_EMAPPER=${SRC[emapper]}
export SRC_MEROPS=${SRC[MEROPS]}
export SRC_VFDB=${SRC[VFDB]}
export SRC_CARD=${SRC[CARD]}
export SRC_DBCAN=${SRC[dbCAN]}

info "Merging annotations (version $VERSION)"
[[ $DEBUG -eq 1 ]] && info "Debug mode enabled"

LC_ALL=C awk '
BEGIN {
    # Configuration
    OFS = "\t"; MISSING = "-"; SEP = "\034"; SUBSEP = "\034"
    POSINF = 1e300; NEGINF = -1e300
    DEBUG = (ENVIRON["DEBUG"] == "1")

    # Define columns to extract from each source
    COMPACT["Bakta"] = "Gene Product"
    COMPACT["Baktfold"] = "Product Swissprot PDB CATH"
    COMPACT["emapper"] = "COG_category Preferred_name GOs EC KEGG_ko KEGG_Pathway KEGG_Module KEGG_Reaction KEGG_rclass BRITE KEGG_TC CAZy BiGG_Reaction PFAMs"
    COMPACT["MEROPS"] = "hit"
    COMPACT["VFDB"] = "hit"
    COMPACT["CARD"] = "Best_Hit_ARO ARO Drug_Class Resistance_Mechanism AMR_Gene_Family Antibiotic"
    COMPACT["dbCAN"] = "EC# dbCAN_hmm dbCAN_sub DIAMOND Recommend_Results Substrate"

    # Default columns for DIAMOND output (when no header)
    DEF["MEROPS"] = "hit|pident|alnlen|mismatch|gapopen|qstart|qend|sstart|send|evalue|bitscore"
    DEF["VFDB"] = "hit|pident|alnlen|mismatch|gapopen|qstart|qend|sstart|send|evalue|bitscore"

    # Initialize counters
    map_n = map_og_n = map_dup = map_conf = bakta_n = 0

    # Setup source paths
    split("Bakta Baktfold emapper MEROPS VFDB CARD dbCAN", ORDER, " ")
    nsrc = 7
    for (i = 1; i <= nsrc; i++) {
        lab = ORDER[i]
        SRCS[i] = lab
        SPATH[lab] = ENVIRON["SRC_" toupper(lab)]
    }

    # Read mapping file
    read_map(ENVIRON["MAP_FILE"])
    if (map_n == 0) { err("No valid rows in map file"); exit 1 }
    if (ENVIRON["REP_FILE"] != "") read_representatives(ENVIRON["REP_FILE"])
    info("Map: " map_og_n " OGs, " map_n " sequences")
    if (map_dup > 0) warn("Map: " map_dup " duplicate sequences ignored")
    if (map_conf > 0) warn("Map: " map_conf " sequences with conflicting OG assignments")

    # Process each annotation source
    for (s = 1; s <= nsrc; s++) {
        lab = SRCS[s]
        info("Processing " lab "...")

        if (lab == "Bakta")        read_bakta(SPATH[lab], lab)
        else if (lab == "Baktfold") read_baktfold(SPATH[lab], lab)
        else if (lab == "emapper") read_emapper(SPATH[lab], lab)
        else if (lab == "MEROPS" || lab == "VFDB") read_diamond(SPATH[lab], lab)
        else if (lab == "CARD")    read_card(SPATH[lab], lab)
        else if (lab == "dbCAN")   read_dbcan(SPATH[lab], lab)

        info(lab ": " (src_nrec[lab]+0) " records, " (og_ann_n[lab]+0) " OGs annotated, " nsel[lab] " columns")
        if (src_unmapped[lab] > 0) warn(lab ": " src_unmapped[lab] " records not in map")
    }

    # Write output
    write_output()
    info("Complete: " map_n " sequences × " total_cols " columns")
}

# === Logging ===
function info(msg)  { print "[INFO] " msg > "/dev/stderr" }
function warn(msg)  { print "[WARN] " msg > "/dev/stderr" }
function err(msg)   { print "[ERROR] " msg > "/dev/stderr" }
function debug(msg) { if (DEBUG) print "[DEBUG] " msg > "/dev/stderr" }

# === Utilities ===
function trim(s) { sub(/^[ \t]+/, "", s); sub(/[ \t]+$/, "", s); return s }
function is_blank(line) { return line ~ /^[ \t]*$/ }

function clean_name(s) {
    gsub(/\r/, "", s); sub(/^\357\273\277/, "", s)
    s = trim(s); gsub(/[ \t]+/, "_", s)
    return (s == "") ? "col" : s
}

function clean_value(v) {
    gsub(/\r/, "", v); gsub(/\n/, " ", v)
    v = trim(v)
    return (v == "") ? MISSING : v
}

function to_float(v, dflt) {
    if (v == "" || v == MISSING) return dflt
    if (v ~ /^[-+]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][-+]?[0-9]+)?$/) return v + 0
    return dflt
}

# === Column Management ===
function build_columns(lab, f, from, nf,    i, base, name, k) {
    ncol[lab] = 0
    for (i = from; i <= nf; i++) {
        base = clean_name(f[i]); name = base; k = 2
        while ((lab SUBSEP name) in col_used) { name = base "_" k; k++ }
        col_used[lab SUBSEP name] = 1
        ncol[lab]++
        col_name[lab, ncol[lab]] = name
        col_index[lab SUBSEP name] = ncol[lab]
    }
    debug(lab ": built " ncol[lab] " columns")
}

function build_defaults(lab,    parts, n, i) {
    ncol[lab] = 0
    n = split(DEF[lab], parts, "|")
    for (i = 1; i <= n; i++) {
        ncol[lab]++
        col_name[lab, ncol[lab]] = clean_name(parts[i])
        col_index[lab SUBSEP col_name[lab, ncol[lab]]] = ncol[lab]
    }
}

function select_columns(lab,    n, want, k, name, missing) {
    nsel[lab] = 0
    n = split(COMPACT[lab], want, " ")
    missing = ""
    for (k = 1; k <= n; k++) {
        name = want[k]
        if (!((lab SUBSEP name) in col_index)) {
            missing = missing (missing == "" ? "" : ", ") name
            continue
        }
        nsel[lab]++
        sel_name[lab, nsel[lab]] = name
        sel_ord[lab, nsel[lab]] = col_index[lab SUBSEP name]
    }
    if (missing != "") warn(lab ": columns not found: " missing)
    debug(lab ": selected " nsel[lab] " columns")
}

function col_value(lab, f, nf, name,    ord, idx) {
    if (!((lab SUBSEP name) in col_index)) return MISSING
    ord = col_index[lab SUBSEP name]; idx = ord + 1
    return (idx <= nf) ? f[idx] : MISSING
}

function join_selected(lab, f, nf,    i, idx, out, v) {
    out = ""
    for (i = 1; i <= nsel[lab]; i++) {
        idx = sel_ord[lab, i] + 1
        v = (idx <= nf) ? f[idx] : MISSING
        out = (i == 1) ? v : out SEP v
    }
    return out
}

# === Read Mapping ===
function read_map(path,    line, nf, f, i, og, seq) {
    while ((getline line < path) > 0) {
        sub(/\r$/, "", line)
        sub(/^\357\273\277/, "", line)
        if (is_blank(line) || line ~ /^[ \t]*#/) continue

        nf = split(line, f, "\t")
        if (nf < 2) continue

        for (i = 1; i <= nf; i++) f[i] = clean_value(f[i])
        og = f[1]; seq = f[2]
        # OG_PROCESS writes this header before the mapping records.
        if (tolower(og) ~ /^(og|og_id)$/ && tolower(seq) ~ /^(seqid|seq_id|sequence_id)$/) continue
        if (og == MISSING || seq == MISSING) continue

        if (seq in seq2og) {
            map_dup++
            if (seq2og[seq] != og) map_conf++
            continue
        }

        seq2og[seq] = og
        if (!(og in og2nseq)) { og2nseq[og] = 0; map_og_n++ }
        og2nseq[og]++
        map_n++
        map_og[map_n] = og
        map_seq[map_n] = seq
    }
    close(path)
}

function read_representatives(path,    line, id, n, missing, og, represented, groups) {
    while ((getline line < path) > 0) {
        sub(/\r$/, "", line)
        if (line !~ /^>/) continue
        sub(/^>[ \t]*/, "", line)
        id = line
        sub(/[ \t].*$/, "", id)
        if (id == "") continue
        if (!(id in seq2og)) {
            missing++
            continue
        }
        if (id in rep) continue
        rep[id] = 1
        n++
        og = seq2og[id]
        if (!(og in represented)) groups++
        represented[og]++
    }
    close(path)
    if (n == 0) { err("Representative FASTA has no IDs present in the map"); exit 1 }
    info("Representative FASTA: " n " mapped IDs in " groups " OGs")
    if (missing > 0) warn("Representative FASTA: " missing " IDs not found in map")
    if (groups != map_og_n) warn("Map: " (map_og_n - groups) " OGs without a representative in FASTA")
    if (n > groups) warn("Representative FASTA: multiple representatives in at least one OG")
}

# === Record Assignment ===
function assign_record(lab, key, val,    og, ak) {
    if (!(key in seq2og)) { src_unmapped[lab]++; return }

    og = seq2og[key]
    if (ENVIRON["REP_FILE"] == "") rep[key] = 1
    ak = lab SUBSEP og

    if (!(ak in ann)) {
        ann[ak] = val
        og_ann_n[lab]++
    }
}

function process_simple(lab, f, nf,    key, k) {
    key = f[1]; k = lab SUBSEP key
    if (k in seen_key) return
    seen_key[k] = 1
    src_nrec[lab]++
    assign_record(lab, key, join_selected(lab, f, nf))
}

# === Source Readers ===
function read_bakta(path, lab,    line, nf, f, i, header, comment, has_column) {
    header = 0
    while ((getline line < path) > 0) {
        sub(/\r$/, "", line)
        if (is_blank(line)) continue

        # Protein and genome tables can have different first column names.
        comment = sub(/^#+[ \t]*/, "", line)
        if (header && comment) continue
        nf = split(line, f, "\t")
        if (!header) {
            has_column = 0
            for (i = 2; i <= nf; i++)
                if (clean_name(f[i]) ~ /^(Gene|Product)$/) has_column = 1
            if (!has_column && comment) continue
            if (!has_column) { err("Bakta: expected a TSV header with Gene or Product"); exit 1 }
            header = 1
            build_columns(lab, f, 2, nf)
            select_columns(lab)
            continue
        }

        for (i = 1; i <= nf; i++) f[i] = clean_value(f[i])
        remember_bakta_key(f[1])
        process_simple(lab, f, nf)
    }
    close(path)
    if (!header) { err("Bakta: no header found"); exit 1 }
}

function read_baktfold(path, lab,    line, nf, f, i, header) {
    header = 0
    while ((getline line < path) > 0) {
        sub(/\r$/, "", line)
        sub(/^\357\273\277/, "", line)
        if (is_blank(line) || line ~ /^[ \t]*#/) continue

        nf = split(line, f, "\t")
        if (!header) {
            if (nf < 2 || clean_name(f[1]) != "ID") {
                err("Baktfold: expected a TSV header beginning with ID")
                exit 1
            }
            header = 1
            build_columns(lab, f, 2, nf)
            select_columns(lab)
            continue
        }

        for (i = 1; i <= nf; i++) f[i] = clean_value(f[i])
        process_simple(lab, f, nf)
    }
    close(path)
    if (!header) { err("Baktfold: no TSV header found"); exit 1 }
}

function read_emapper(path, lab,    line, nf, f, i, header, h) {
    header = 0
    while ((getline line < path) > 0) {
        sub(/\r$/, "", line)
        if (is_blank(line)) continue
        if (line ~ /^##/) continue

        if (line ~ /^#/) {
            h = line; sub(/^#+[ \t]*/, "", h)
            nf = split(h, f, "\t")
            if (!header && f[1] == "query") {
                build_columns(lab, f, 2, nf)
                select_columns(lab)
                header = 1
            }
            continue
        }

        if (!header) { err("emapper: no #query header found"); exit 1 }
        nf = split(line, f, "\t")
        for (i = 1; i <= nf; i++) f[i] = clean_value(f[i])
        process_simple(lab, f, nf)
    }
    close(path)
    if (!header) { err("emapper: no #query header found"); exit 1 }
}

function read_diamond(path, lab,    line, nf, f, i, first, key, k, e, b, better) {
    first = 1
    while ((getline line < path) > 0) {
        sub(/\r$/, "", line)
        if (is_blank(line)) continue

        nf = split(line, f, "\t")
        if (first) {
            first = 0
            if (nf >= 2 && f[1] == "qseqid") {
                build_columns(lab, f, 2, nf)
                select_columns(lab)
                continue
            }
            build_defaults(lab)
            select_columns(lab)
        }

        for (i = 1; i <= nf; i++) f[i] = clean_value(f[i])
        key = f[1]; k = lab SUBSEP key
        e = to_float(col_value(lab, f, nf, "evalue"), POSINF)
        b = to_float(col_value(lab, f, nf, "bitscore"), NEGINF)

        if (!(k in best_seen)) {
            best_seen[k] = 1; best_e[k] = e; best_b[k] = b
            best_val[k] = join_selected(lab, f, nf)
            order_n[lab]++; order_arr[lab, order_n[lab]] = key
            src_nrec[lab]++
        } else {
            better = (e != best_e[k]) ? (e < best_e[k]) : (b > best_b[k])
            if (better) {
                best_e[k] = e; best_b[k] = b
                best_val[k] = join_selected(lab, f, nf)
            }
        }
    }
    close(path)

    if (first) { build_defaults(lab); select_columns(lab) }
    for (i = 1; i <= order_n[lab]; i++) {
        key = order_arr[lab, i]
        assign_record(lab, key, best_val[lab SUBSEP key])
    }
}

function read_card(path, lab,    line, nf, f, i, first, key, k, e, b, better, seq, unresolved) {
    first = 1; unresolved = 0
    while ((getline line < path) > 0) {
        sub(/\r$/, "", line)
        if (is_blank(line)) continue

        nf = split(line, f, "\t")
        if (first) {
            first = 0
            build_columns(lab, f, 2, nf)
            select_columns(lab)
            continue
        }

        for (i = 1; i <= nf; i++) f[i] = clean_value(f[i])
        key = f[1]; k = lab SUBSEP key
        e = to_float(col_value(lab, f, nf, "Pass_Bitscore"), NEGINF)
        b = to_float(col_value(lab, f, nf, "Best_Hit_Bitscore"), NEGINF)

        if (!(k in best_seen)) {
            best_seen[k] = 1; best_e[k] = e; best_b[k] = b
            best_val[k] = join_selected(lab, f, nf)
            best_contig[k] = col_value(lab, f, nf, "Contig")
            order_n[lab]++; order_arr[lab, order_n[lab]] = key
            src_nrec[lab]++
        } else {
            better = (e != best_e[k]) ? (e > best_e[k]) : (b > best_b[k])
            if (better) {
                best_e[k] = e; best_b[k] = b
                best_val[k] = join_selected(lab, f, nf)
                best_contig[k] = col_value(lab, f, nf, "Contig")
            }
        }
    }
    close(path)
    if (first) { err("CARD: empty file"); exit 1 }

    for (i = 1; i <= order_n[lab]; i++) {
        key = order_arr[lab, i]
        k = lab SUBSEP key
        seq = card_resolve(key, best_contig[k])

        if (seq == "") {
            src_unmapped[lab]++; unresolved++
            if (DEBUG || unresolved <= 5) debug("CARD: unresolved ID: " key)
            continue
        }
        assign_record(lab, seq, best_val[k])
    }

    if (unresolved > 5 && !DEBUG) {
        warn("CARD: " unresolved " unresolved IDs (use --debug to see all)")
    }
}

function read_dbcan(path, lab,    line, nf, f, i, first) {
    first = 1
    while ((getline line < path) > 0) {
        sub(/\r$/, "", line)
        if (is_blank(line)) continue

        nf = split(line, f, "\t")
        if (first) {
            first = 0
            build_columns(lab, f, 2, nf)
            select_columns(lab)
            continue
        }

        for (i = 1; i <= nf; i++) f[i] = clean_value(f[i])
        process_simple(lab, f, nf)
    }
    close(path)
    if (first) { err("dbCAN: empty file"); exit 1 }
}

# === CARD ID Resolution ===
function remember_bakta_key(key,    k) {
    k = "B" SUBSEP key
    if (k in bakta_seen) return
    bakta_seen[k] = 1
    bakta_n++
    bakta_key[bakta_n] = key
}

function split_at(key, sep,    p) {
    p = index(key, sep)
    return (p == 0) ? "" : trim(substr(key, 1, p - 1))
}

function card_resolve(key, contig,    cand, i, c, best, bestlen) {
    # Try exact match
    if (key in seq2og) return key

    # Try contig column
    if (contig != "" && contig != MISSING && (contig in seq2og)) return contig

    # Try splitting at common delimiters
    cand = split_at(key, " # "); if (cand != "" && (cand in seq2og)) return cand
    cand = split_at(key, " #");  if (cand != "" && (cand in seq2og)) return cand
    cand = split_at(key, "#");   if (cand != "" && (cand in seq2og)) return cand
    cand = split_at(key, " ");   if (cand != "" && (cand in seq2og)) return cand

    # Try longest prefix match
    best = ""; bestlen = 0
    if (bakta_n > 0) {
        for (i = 1; i <= bakta_n; i++) {
            c = bakta_key[i]
            if (length(c) > bestlen && index(key, c) == 1) {
                best = c; bestlen = length(c)
            }
        }
    } else {
        for (c in seq2og) {
            if (length(c) > bestlen && index(key, c) == 1) {
                best = c; bestlen = length(c)
            }
        }
    }
    return best
}

# === Output ===
function write_output(    out, i, s, lab, j, n, hdr, line, ak, vals) {
    out = ENVIRON["OUT_FILE"]

    # Build header
    total_cols = 3
    hdr = "seq_id" OFS "OG" OFS "is_representative"
    for (s = 1; s <= nsrc; s++) {
        lab = SRCS[s]
        for (j = 1; j <= nsel[lab]; j++) {
            hdr = hdr OFS lab "_" sel_name[lab, j]
            total_cols++
        }
    }
    printf "%s\n", hdr > out

    # Write data rows
    for (i = 1; i <= map_n; i++) {
        line = map_seq[i] OFS map_og[i] OFS ((map_seq[i] in rep) ? "yes" : "no")

        for (s = 1; s <= nsrc; s++) {
            lab = SRCS[s]
            ak = lab SUBSEP map_og[i]

            if (ak in ann) {
                n = split(ann[ak], vals, SEP)
                for (j = 1; j <= nsel[lab]; j++)
                    line = line OFS (j <= n ? vals[j] : MISSING)
            } else {
                for (j = 1; j <= nsel[lab]; j++)
                    line = line OFS MISSING
            }
        }
        print line > out
    }
    close(out)
}
' </dev/null

[[ $? -eq 0 ]] && info "Success" || die "Failed"
