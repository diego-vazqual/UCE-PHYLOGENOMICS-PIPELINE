#!/bin/bash
# ============================================================
# single_gene_trees.sh
#
# Infer one maximum likelihood gene tree per alignment with RAxML
# (GTRGAMMA, rapid bootstrap with 100 replicates + best ML tree,
# -f a), running several alignments in parallel with GNU parallel.
# The RAxML output files are sorted into one subfolder per type
# (RAxML_bipartitions, RAxML_bestTree, RAxML_bootstrap, ...).
#
# Usage (from the working directory):
#   bash single_gene_trees.sh \
#       --alignments mafft-phylip-trimmed-gblocks-clean-noempty \
#       --output gene_trees \
#       --cores 24 \
#       --threads-per-job 6
#
# Arguments:
#   --alignments       folder with the alignments in PHYLIP format (.phylip)
#   --output           folder for the gene trees
#   --cores            total number of threads to use (default: 24)
#   --threads-per-job  threads per RAxML run (default: 6); the number of
#                      alignments run at the same time is cores / threads-per-job
#   --raxml            RAxML executable (default: /home/intern/miniconda3/bin/raxmlHPC-PTHREADS,
#                      the path in the group server; use --raxml raxmlHPC-PTHREADS if RAxML
#                      is in the PATH, or give the full path to your executable)
#
# Requirements: RAxML (PTHREADS version), GNU parallel
# ============================================================

ALIGNMENTS=""
OUTPUT=""
CORES=24
THREADS_PER_JOB=6
RAXML_BIN=""/home/intern/miniconda3/bin/raxmlHPC-PTHREADS""

while [ $# -gt 0 ]; do
    case "$1" in
        --alignments)      ALIGNMENTS="$2"; shift 2 ;;
        --output)          OUTPUT="$2"; shift 2 ;;
        --cores)           CORES="$2"; shift 2 ;;
        --threads-per-job) THREADS_PER_JOB="$2"; shift 2 ;;
        --raxml)           RAXML_BIN="$2"; shift 2 ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done

if [ -z "$ALIGNMENTS" ] || [ -z "$OUTPUT" ]; then
    echo "Usage: bash single_gene_trees.sh --alignments <dir> --output <dir> [--cores N] [--threads-per-job N] [--raxml path]"
    exit 1
fi

MAX_JOBS=$((CORES / THREADS_PER_JOB))
[ "$MAX_JOBS" -lt 1 ] && MAX_JOBS=1
mkdir -p "$OUTPUT"
OUTPUT=$(cd "$OUTPUT" && pwd)          # RAxML needs an absolute path for -w
export THREADS_PER_JOB OUTPUT RAXML_BIN

ls "$ALIGNMENTS"/*.phylip | parallel -j "$MAX_JOBS" --eta '
    base=$(basename {} .phylip)
    "$RAXML_BIN" -T "$THREADS_PER_JOB" -s {} -n "$base" -m GTRGAMMA \
                 -p 12345 -x 12345 -# 100 -f a -w "$OUTPUT" > /dev/null
    echo "Tree generated for $base"
'

# Sort the RAxML output files into one subfolder per type
for type in RAxML_bipartitions RAxML_bipartitionsBranchLabels RAxML_bestTree RAxML_bootstrap RAxML_info; do
    mkdir -p "$OUTPUT/$type"
    find "$OUTPUT" -maxdepth 1 -type f -name "$type.*" -exec mv {} "$OUTPUT/$type/" \;
done

echo "Gene trees with support values: $OUTPUT/RAxML_bipartitions"
