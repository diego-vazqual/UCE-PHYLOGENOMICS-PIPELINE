#!/usr/bin/env python3
# ============================================================
# rename_taxa.py
#
# Replace the short taxon codes (e.g. Taxa1) in a folder of tree
# files by the original taxon names, using the same mapping file
# as alignment_phylip_format.py. The files are overwritten.
#
# Usage (from the working directory):
#   python3 rename_taxa.py \
#       --trees gene_trees/RAxML_bipartitions \
#       --prefix RAxML_bipartitions. \
#       --taxa-map taxa_map.txt
#
# Arguments:
#   --trees     folder with the tree files
#   --prefix    only files whose name starts with this prefix are
#               renamed (e.g. RAxML_bipartitions. or RAxML_bestTree.)
#   --taxa-map  two whitespace-separated columns: original taxon name
#               and short code (e.g. Acteon_sp  Taxa1)
# ============================================================

import os
import re
import sys
import argparse

parser = argparse.ArgumentParser(
    description="Replace short taxon codes in tree files by the original taxon names.")
parser.add_argument("--trees", required=True, help="Folder with the tree files")
parser.add_argument("--prefix", required=True,
                    help="Prefix of the tree files to rename (e.g. RAxML_bipartitions.)")
parser.add_argument("--taxa-map", required=True,
                    help="Mapping file: original taxon name <whitespace> short code")
args = parser.parse_args()

code_to_name = {}
with open(args.taxa_map) as f:
    for line in f:
        parts = line.split()
        if len(parts) == 2:
            code_to_name[parts[1]] = parts[0]

# A single regular expression replaces every whole code at once
pattern = re.compile(r"\b(" + "|".join(map(re.escape, code_to_name)) + r")\b")

files = sorted(f for f in os.listdir(args.trees) if f.startswith(args.prefix))
if not files:
    sys.exit(f"ERROR: no files starting with '{args.prefix}' found in {args.trees}")

for fn in files:
    path = os.path.join(args.trees, fn)
    with open(path) as f:
        tree = f.read()
    with open(path, "w") as f:
        f.write(pattern.sub(lambda m: code_to_name[m.group(1)], tree))

print(f"Renamed taxa in {len(files)} tree files in {args.trees}")
