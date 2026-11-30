#!/usr/bin/env python3
# ============================================================
# alignment_phylip_format.py
#
# Convert NEXUS alignments to PHYLIP format, replacing each taxon
# name by a short code (e.g. Taxa1, Taxa2...) from a mapping file,
# so that names are compatible with the strict PHYLIP format
# (max. 10 characters).
#
# Usage (from the working directory):
#   python3 alignment_phylip_format.py \
#       --alignments mafft-nexus-trimmed-gblocks-clean-noempty \
#       --output mafft-phylip-trimmed-gblocks-clean-noempty \
#       --taxa-map taxa_map.txt
#
# Arguments:
#   --alignments  folder with the alignments in NEXUS format (.nexus)
#   --output      folder for the PHYLIP alignments (.phylip, same names)
#   --taxa-map    two whitespace-separated columns: original taxon name
#                 and short code (e.g. Acteon_sp  Taxa1)
#
# If a taxon of the alignments is missing from the mapping file, or a
# code is longer than 10 characters, the script stops without writing
# anything and lists the problems.
#
# Requirements: Biopython
# ============================================================

import os
import sys
import argparse
from Bio.Nexus import Nexus

parser = argparse.ArgumentParser(
    description="Convert NEXUS alignments to PHYLIP, renaming taxa with short codes.")
parser.add_argument("--alignments", required=True, help="Folder with the NEXUS alignments (.nexus)")
parser.add_argument("--output", required=True, help="Folder for the PHYLIP alignments")
parser.add_argument("--taxa-map", required=True,
                    help="Mapping file: original taxon name <whitespace> short code (max. 10 characters)")
args = parser.parse_args()

# Read the mapping file
name_to_code = {}
with open(args.taxa_map) as f:
    for line in f:
        parts = line.split()
        if len(parts) == 2:
            name_to_code[parts[0].replace("-", "_")] = parts[1]

too_long = [c for c in name_to_code.values() if len(c) > 10]
if too_long:
    sys.exit(f"ERROR: codes longer than 10 characters in {args.taxa_map}: {', '.join(too_long[:10])}")

nexus_files = sorted(f for f in os.listdir(args.alignments) if f.endswith(".nexus"))
if not nexus_files:
    sys.exit(f"ERROR: no .nexus files found in {args.alignments}")

# Read all alignments and check the names before writing anything
alignments = {}
missing = set()
for fn in nexus_files:
    nx = Nexus.Nexus()
    nx.read(os.path.join(args.alignments, fn))
    alignments[fn] = nx
    missing.update(t for t in nx.matrix if t.replace("-", "_") not in name_to_code)

if missing:
    print(f"ERROR: {len(missing)} taxa of the alignments are not in {args.taxa_map}:")
    for t in sorted(missing):
        print(f"   {t}")
    sys.exit("No files have been written. Add these taxa to the mapping file.")

os.makedirs(args.output, exist_ok=True)
for fn, nx in alignments.items():
    out_path = os.path.join(args.output, fn.replace(".nexus", ".phylip"))
    with open(out_path, "w") as out:
        nchar = len(next(iter(nx.matrix.values())))
        out.write(f"{len(nx.matrix)} {nchar}\n")
        for taxon, seq in nx.matrix.items():
            code = name_to_code[taxon.replace("-", "_")]
            out.write(f"{code:<10} {seq}\n")

print(f"Converted {len(alignments)} alignments to PHYLIP in {args.output}")
