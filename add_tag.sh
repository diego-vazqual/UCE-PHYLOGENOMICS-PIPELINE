#!/bin/bash
# ============================================================
# add_tag.sh
#
# Add the locus name (taken from the file name) at the beginning of
# every sequence header of each FASTA alignment, e.g. in uce-1000.fasta
# ">Acteon_sp" becomes ">uce-1000_Acteon_sp". This is the header format
# expected by phyluce_assembly_explode_get_fastas_file --by-taxon.
# The files are modified in place.
#
# Usage:
#   bash add_tag.sh --alignments <folder with .fasta alignments>
# ============================================================

ALIGNMENTS=""
while [ $# -gt 0 ]; do
    case "$1" in
        --alignments) ALIGNMENTS="$2"; shift 2 ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done

if [ -z "$ALIGNMENTS" ]; then
    echo "Usage: bash add_tag.sh --alignments <folder with .fasta alignments>"; exit 1
fi

for i in "$ALIGNMENTS"/*.fasta; do
    uce=$(basename "$i" .fasta)
    sed -i "s/^>/>${uce}_/" "$i"
done
echo "Locus names added to the headers of $(ls "$ALIGNMENTS"/*.fasta | wc -l) alignments"
