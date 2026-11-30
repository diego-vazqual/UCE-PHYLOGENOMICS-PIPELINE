#!/usr/bin/env python3
# ============================================================
# remove_long_branches.py
#
# Detect and remove abnormally long terminal branches from the
# gene trees and the corresponding alignments, following the
# dual criterion of Fedosov et al. (2024). A terminal is removed
# from a locus when its branch length exceeds BOTH:
#   - mean + LOCUS_SD_THRESHOLD * SD of all terminal branches of
#     that gene tree (per-locus criterion), and
#   - mean + TAXON_*SD_THRESHOLD * SD of the branches of that taxon
#     across all gene trees (per-taxon criterion). The per-taxon
#     distribution is computed separately for the trees in which
#     the taxon is the only member of its group (singleton, S) and
#     those in which other members of its group are present (M).
#
# Usage (from the working directory):
#   python3 remove_long_branches.py \
#       --gene-trees gene_trees/RAxML_bipartitions \
#       --alignments mafft-nexus-trimmed-gblocks-clean-noempty \
#       --output removeLB-mafft-nexus-trimmed-gblocks-clean-noempty \
#       --taxon-groups spms_info.txt
#
# Arguments:
#   --gene-trees    gene trees (RAxML_bipartitions.<locus>) with the
#                   original taxon names
#   --alignments    alignments (.nexus) used to build the gene trees
#                   (NOT already filtered)
#   --output        folder for the filtered alignments (same file names)
#   --taxon-groups  group of each taxon (two tab-separated columns with
#                   header: Bigtaxon<TAB>Taxon)
#
# The thresholds are set in the FILTERING PARAMETERS section.
#
# Outputs (working directory): long_branch_discards.tsv,
#   filtered_nexus_log.tsv, taxon_stats.tsv, summary_report.txt and
#   the pruned gene trees in clean_gene_trees/
#
# Requirements: Biopython, NumPy
# ============================================================

import os
import sys
import argparse
import numpy as np
from collections import defaultdict, Counter
from Bio import Phylo
from Bio.Nexus import Nexus

# ===============================
# ARGUMENTS
# ===============================
parser = argparse.ArgumentParser(
    description="Remove abnormally long terminal branches from gene trees and alignments "
                "(dual per-locus and per-taxon criterion; Fedosov et al., 2024).")
parser.add_argument("--gene-trees", required=True,
                    help="Folder with the gene trees (RAxML_bipartitions.<locus>) with the original taxon names")
parser.add_argument("--alignments", required=True,
                    help="Folder with the alignments (.nexus) used to build the gene trees (NOT already filtered)")
parser.add_argument("--output", required=True,
                    help="Folder for the filtered alignments (same file names as the input)")
parser.add_argument("--taxon-groups", required=True,
                    help="Tab-separated file with header 'Bigtaxon<TAB>Taxon' giving the group of each taxon")
args = parser.parse_args()

TREE_DIR = args.gene_trees
NEXUS_DIR = args.alignments
OUTPUT_NEXUS = args.output
TAXON_FILE = args.taxon_groups

# ===============================
# FILTERING PARAMETERS
# ===============================
TAXON_SSD_THRESHOLD = 2.7
TAXON_MSD_THRESHOLD = 2.7
LOCUS_SD_THRESHOLD = 2.7

# Minimum number of trees needed to compute reliable per-taxon statistics.
# Taxa below this value (as singletons or as non-singletons) are reported
# with a warning; the filtering itself is not changed.
MIN_TAXON_OBS = 5

# ===============================
# OUTPUT FILES
# ===============================
OUTPUT_TREES = "clean_gene_trees"
DISCARDS_LOG = "long_branch_discards.tsv"
SUMMARY_LOG = "summary_report.txt"
NEXUS_LOG = "filtered_nexus_log.tsv"
TAXON_STATS_LOG = "taxon_stats.tsv"

# ===============================
# LOAD TAXA
# ===============================
taxon_to_group = {}
with open(TAXON_FILE) as f:
    next(f)
    for line in f:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) != 2:
            continue
        group, taxon = parts
        taxon_to_group.setdefault(taxon, group)

all_taxa = set(taxon_to_group.keys())

# ===============================
# SUPPORT FUNCTIONS
# ===============================
def get_branch_lengths(tree, taxa):
    """Terminal branch length of each taxon present in the tree."""
    lengths = {}
    for terminal in tree.get_terminals():
        if terminal.name in taxa:
            lengths[terminal.name] = terminal.branch_length or 0.0
    return lengths


def singleton_status(brlens):
    """Return {taxon: True/False}: True if the taxon is the only member of its
    group among the taxa present in this tree (singleton), False otherwise."""
    local_counts = Counter(taxon_to_group[t] for t in brlens)
    return {t: local_counts[taxon_to_group[t]] == 1 for t in brlens}

# ===============================
# READ TREES (once)
# ===============================
for d in [OUTPUT_TREES, OUTPUT_NEXUS]:
    os.makedirs(d, exist_ok=True)

print("Reading trees...")
tree_files = sorted(f for f in os.listdir(TREE_DIR) if f.startswith("RAxML_bipartitions."))

locus_data = {}   # locus -> (brlens dict, singleton status dict)
not_in_taxon_file = set()
taxon_branch_lengths_s = defaultdict(list)
taxon_branch_lengths_m = defaultdict(list)

for tree_file in tree_files:
    locus = tree_file.split(".")[1]
    tree = Phylo.read(os.path.join(TREE_DIR, tree_file), "newick")
    not_in_taxon_file.update(t.name for t in tree.get_terminals() if t.name not in all_taxa)
    brlens = get_branch_lengths(tree, all_taxa)
    status = singleton_status(brlens)
    locus_data[locus] = (brlens, status)

    for taxon, brlen in brlens.items():
        if status[taxon]:
            taxon_branch_lengths_s[taxon].append(brlen)
        else:
            taxon_branch_lengths_m[taxon].append(brlen)

# Taxa of the trees that are not in the taxon file are never evaluated
if not_in_taxon_file:
    print("\n" + "!" * 70)
    print(f"ERROR: {len(not_in_taxon_file)} taxa of the gene trees are not in {TAXON_FILE}:")
    for t in sorted(not_in_taxon_file)[:10]:
        print(f"   {t}")
    print("Their branches would not be evaluated, and they would also be ignored when")
    print("deciding which taxa are singletons. Correct the names in the taxon file.")
    print("No alignments or trees have been written.")
    print("!" * 70 + "\n")
    sys.exit(1)

if not tree_files:
    sys.exit(f"ERROR: no RAxML_bipartitions.* trees found in {TREE_DIR}")

# Per-taxon statistics, separately for singleton and non-singleton trees
taxon_stats_s = {t: (np.mean(v), np.std(v)) for t, v in taxon_branch_lengths_s.items()}
taxon_stats_m = {t: (np.mean(v), np.std(v)) for t, v in taxon_branch_lengths_m.items()}

with open(TAXON_STATS_LOG, "w") as out:
    out.write("Taxon\tGroup\tN_singleton\tMean_s\tSD_s\tN_nonsingleton\tMean_m\tSD_m\n")
    for t in sorted(set(taxon_stats_s) | set(taxon_stats_m)):
        ns = len(taxon_branch_lengths_s.get(t, []))
        nm = len(taxon_branch_lengths_m.get(t, []))
        ms, ss = taxon_stats_s.get(t, (float("nan"), float("nan")))
        mm, sm = taxon_stats_m.get(t, (float("nan"), float("nan")))
        out.write(f"{t}\t{taxon_to_group[t]}\t{ns}\t{ms:.6g}\t{ss:.6g}\t{nm}\t{mm:.6g}\t{sm:.6g}\n")

# Warn about taxa with few observations in a category: with N = 1 the SD is 0
# and with very few trees the threshold is unstable
low_obs = []
for t in sorted(set(taxon_branch_lengths_s) | set(taxon_branch_lengths_m)):
    for label, d in (("singleton", taxon_branch_lengths_s), ("non-singleton", taxon_branch_lengths_m)):
        n = len(d.get(t, []))
        if 0 < n < MIN_TAXON_OBS:
            low_obs.append((t, label, n))

if low_obs:
    print(f"\nWARNING: {len(low_obs)} taxon/category combinations have fewer than "
          f"{MIN_TAXON_OBS} trees.")
    print("Their per-taxon threshold is unreliable (with 1 tree the SD is 0 and the")
    print("branch can never be discarded). Details in " + TAXON_STATS_LOG + " and " + SUMMARY_LOG + ":")
    for t, label, n in low_obs[:10]:
        print(f"   {t}\t{label}\tN={n}")
    if len(low_obs) > 10:
        print(f"   ... and {len(low_obs) - 10} more")
    print()

# ===============================
# DETECT LONG BRANCHES PER LOCUS
# ===============================
print("Detecting long branches...")
discarded_by_locus = defaultdict(list)   # locus -> [(taxon, "S"/"M")]
all_discards = []

for locus, (brlens, status) in locus_data.items():
    values = list(brlens.values())
    if len(values) < 2:
        continue
    locus_mean = np.mean(values)
    locus_sd = np.std(values)
    locus_cut = locus_mean + LOCUS_SD_THRESHOLD * locus_sd

    for taxon, brlen in brlens.items():
        if status[taxon]:
            mean_t, sd_t = taxon_stats_s[taxon]
            taxon_cut = mean_t + TAXON_SSD_THRESHOLD * sd_t
            label = "S"
        else:
            mean_t, sd_t = taxon_stats_m[taxon]
            taxon_cut = mean_t + TAXON_MSD_THRESHOLD * sd_t
            label = "M"

        if brlen > locus_cut and brlen > taxon_cut:
            discarded_by_locus[locus].append((taxon, label))
            all_discards.append(taxon)

# ===============================
# WRITE DISCARDS OUTPUT
# ===============================
print("Writing discard file...")
with open(DISCARDS_LOG, "w") as out:
    out.write("Locus\tNum_Discarded\tTaxa\tStatus(S=singleton,M=non-singleton)\n")
    for locus in sorted(discarded_by_locus):
        entries = discarded_by_locus[locus]
        out.write(f"{locus}\t{len(entries)}\t"
                  f"{','.join(t for t, _ in entries)}\t"
                  f"{','.join(s for _, s in entries)}\n")

discard_sets = {locus: {t for t, _ in v} for locus, v in discarded_by_locus.items()}

# ===============================
# FILTER NEXUS ALIGNMENTS
# ===============================
print("Filtering NEXUS alignments...")
nexus_files = sorted(f for f in os.listdir(NEXUS_DIR) if f.endswith(".nexus"))

# Read all alignments first and check them BEFORE writing anything
alignments = {}
already_filtered = []
for nx_file in nexus_files:
    locus = nx_file.replace(".nexus", "")
    nx = Nexus.Nexus()
    nx.read(os.path.join(NEXUS_DIR, nx_file))
    alignments[nx_file] = nx

    # Every tip of the gene tree must be in the alignment. If not, the
    # alignments were probably already filtered by a previous run.
    if locus in locus_data:
        missing = set(locus_data[locus][0]) - set(nx.matrix.keys())
        if missing:
            already_filtered.append((locus, sorted(missing)))

if already_filtered:
    print("\n" + "!" * 70)
    print(f"ERROR: in {len(already_filtered)} loci the gene tree contains taxa that are")
    print(f"missing from the alignment in '{NEXUS_DIR}'. Examples:")
    for locus, miss in already_filtered[:5]:
        print(f"   {locus}: {', '.join(miss)}")
    print("These alignments look ALREADY FILTERED. Use the unfiltered alignments")
    print("(the same ones used to build the gene trees) as NEXUS_DIR.")
    print("No alignments or trees have been written.")
    print("!" * 70 + "\n")
    sys.exit(1)

with open(NEXUS_LOG, "w") as log:
    log.write("Locus\tOriginal\tKept\tRemoved\n")
    for nx_file, nx in alignments.items():
        locus = nx_file.replace(".nexus", "")
        to_discard = discard_sets.get(locus, set())
        taxa_in_file = list(nx.matrix.keys())
        delete = [t for t in taxa_in_file if t in to_discard]
        kept = len(taxa_in_file) - len(delete)
        log.write(f"{locus}\t{len(taxa_in_file)}\t{kept}\t{len(delete)}\n")

        # Same file name as the input: phyluce uses it as the locus name
        output_path = os.path.join(OUTPUT_NEXUS, nx_file)
        nx.write_nexus_data(filename=output_path, delete=delete)

# ===============================
# FILTER TREES
# ===============================
print("Filtering trees...")
for tree_file in tree_files:
    locus = tree_file.split(".")[1]
    tree = Phylo.read(os.path.join(TREE_DIR, tree_file), "newick")
    to_discard = discard_sets.get(locus, set())
    for node in [t for t in tree.get_terminals() if t.name in to_discard]:
        tree.prune(node)
    Phylo.write(tree, os.path.join(OUTPUT_TREES, f"{tree_file}_filtered"), "newick")

# ===============================
# SUMMARY
# ===============================
print("Generating summary...")
discard_counts = Counter(all_discards)
n_s = sum(1 for v in discarded_by_locus.values() for _, s in v if s == "S")
n_m = sum(1 for v in discarded_by_locus.values() for _, s in v if s == "M")

with open(SUMMARY_LOG, "w") as f:
    f.write(f"Total loci analysed: {len(locus_data)}\n")
    f.write(f"Total loci with discards: {len(discarded_by_locus)}\n")
    f.write(f"Total individual discards: {len(all_discards)} "
            f"(singleton: {n_s}, non-singleton: {n_m})\n\n")
    if low_obs:
        f.write(f"WARNING: taxon/category combinations with fewer than {MIN_TAXON_OBS} trees "
                f"(unreliable per-taxon threshold):\n")
        f.write("Taxon\tCategory\tN_trees\n")
        for t, label, n in low_obs:
            f.write(f"{t}\t{label}\t{n}\n")
        f.write("\n")
    f.write("Taxa discarded in total:\n")
    f.write("Taxon\t# discards\n")
    for taxon, count in discard_counts.most_common():
        f.write(f"{taxon}\t{count}\n")

print("Process completed.")
