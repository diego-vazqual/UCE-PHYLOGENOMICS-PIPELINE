# Guide for UCE Phylogenomic Analysis

![Ultra Conserved Elements](ultraconserved-header.png)

## INDEX

1. [Requirements](#1-requirements)
2. [Clean reads](#2-clean-reads)
3. [Contig assembly](#3-contig-assembly)
4. [Target enrichment](#4-target-enrichment)
5. [Alignment](#5-alignment)
   - [5.1 Aligning UCE loci](#51-aligning-uce-loci)
   - [5.2 Gblocks](#52-gblocks)
   - [5.3 Alignment cleaning](#53-alignment-cleaning)
   - [5.4 Remove long terminal branches](#54-remove-long-terminal-branches)
   - [5.5 Final data matrices](#55-final-data-matrices)
6. [Phylogenomic analyses](#6-phylogenomic-analyses)
   - [6.1 Concatenation-based analyses](#61-concatenation-based-analyses)
   - [6.2 Coalescent-based analyses](#62-coalescent-based-analyses)
7. [References](#7-references)

---

## 1. REQUIREMENTS

* ASTRAL-III v5.7.8 (https://github.com/smirarab/ASTRAL) and Java
* Biopython and NumPy (Python 3), for the Python scripts of this repository
* CD-HIT-DUP (https://sites.google.com/view/cd-hit)
* ExaBayes v1.5 (https://cme.h-its.org/exelixis/web/software/exabayes/)
* Fastp (https://github.com/OpenGene/fastp)
* GNU parallel v20210822 (https://www.gnu.org/software/parallel/)
* IQ-TREE v2.2.5 (https://iqtree.github.io/)
* OpenMPI 4.1.0-10 (https://www.open-mpi.org)
* Phyluce v1.7.2 (https://phyluce.readthedocs.io/en/latest/), which includes SPAdes, MAFFT and Gblocks
* RAxML v8.2.12 (https://github.com/stamatak/standard-RAxML)
* wASTRAL v1.25.3.8, from the ASTER package (https://github.com/chaoszhang/ASTER)
---

## 2. Clean reads

### 2.1 Counting the read data

Before cleaning, check that the R1 and R2 files of each sample contain the same number of reads. The command below expects one folder per sample containing its R1 and R2 files, and prints the sample name followed by the number of reads in R1 and in R2.

```
for r1 in */*_R1*.fastq.gz; do
    r2=${r1/_R1/_R2}
    echo -e "$(dirname $r1)\t$(( $(zcat $r1 | wc -l) / 4 ))\t$(( $(zcat $r2 | wc -l) / 4 ))"
done
```

⚠️ Important: If R1 and R2 have a different number of reads, the files are probably truncated or corrupted. Download or copy them again before continuing.

### 2.2 FASTP

Quality filtering (removal of low-quality bases and reads), adapter trimming, trimming of poly-G tails and base correction in overlapping read pairs are performed with fastp (Chen et al., 2018), using the script `fastp.sh`. The script takes as input a folder with one subfolder per sample, each containing its R1 and R2 files (`*_R1*.fastq.gz`, `*_R2*.fastq.gz`), and writes the cleaned reads (`<sample>-READ1.fastq`, `<sample>-READ2.fastq`) and the fastp quality reports (HTML and JSON) to one subfolder per sample in the output directory.

Activate the environment where fastp is installed before running the script:

```
conda activate phyluce-1.7.2
```

```
bash fastp.sh data/fastq data/clean_reads_fastq
```

☁️ Check the HTML report of each sample to confirm that adapters have been removed and that read quality is acceptable after filtering.

### 2.3 CD-HIT-DUP

Duplicate read pairs are removed with CD-HIT-DUP (Fu et al., 2012) before assembling the contigs with SPAdes. The script `cd-hit-dup.sh` takes as input the output folder of `fastp.sh` and writes the deduplicated reads, compressed (`<sample>-READ1.fastq.gz`, `<sample>-READ2.fastq.gz`), to one subfolder per sample in the output directory. For each read pair, CD-HIT-DUP joins the first 30 bases of both reads (`-u 30`), and pairs that are identical or nearly identical in this region are considered duplicates, regardless of the total length of the reads (`-m false`).

```
bash cd-hit-dup.sh data/clean_reads_fastq data/clean_reads_cdhitdup
```

## 3. Contig assembly

### 3.1 SPAdes

Clean reads are assembled into contigs with SPAdes (Bankevich et al., 2012), as implemented in Phyluce (Faircloth, 2016). Phyluce requires a configuration file (`assembly.conf`) with a `[samples]` header followed by one line per sample with the sample name and the absolute path to the folder containing its clean reads, separated by a colon.

From the working directory, create the configuration file from the output folder of section 2.3. First, write the header:

```
echo "[samples]" > assembly.conf
```

Then, add one line per sample with its name and the path to its clean reads:

```
for i in data/clean_reads_cdhitdup/*/; do
    s=$(basename "$i")
    echo "$s:$(pwd)/data/clean_reads_cdhitdup/$s"
done >> assembly.conf
```

✏️ Example `assembly.conf`:

```
[samples]
Acteon_sp:/home/user/work_directory/data/clean_reads_cdhitdup/Acteon_sp
Acteon_tornatilis:/home/user/work_directory/data/clean_reads_cdhitdup/Acteon_tornatilis
Akera_bullata:/home/user/work_directory/data/clean_reads_cdhitdup/Akera_bullata
```

⚠️ Important:

- Phyluce looks for read files ending in `-READ1.fastq.gz` and `-READ2.fastq.gz`. The scripts in section 2 already name the files this way.
- Sample names should not contain spaces or hyphens (`-`). These names are carried to the contigs, alignments and trees, and can cause errors in later steps.

Activate the environment where Phyluce is installed and run the assembly from the working directory (the folder containing `assembly.conf`):

```
conda activate phyluce-1.7.2
```

```
phyluce_assembly_assemblo_spades \
    --conf assembly.conf \
    --output data/spades_assemblies \
    --cores 24
```

📌 Adjust `--cores` to the available resources and the number of samples.

The assembled contigs of each sample are written to `data/spades_assemblies/<sample>.contigs.fasta`. These files are the input for the next step.

☁️ To check the quality of the assemblies (number of contigs, total length, mean, median and maximum contig length per sample), first create the header of the statistics file:

```
echo "Sample,contigs,total bp,mean length,95 CI length,min length,max length,median length,contigs >1kb" > assembly_stats.csv
```

And calculate the statistics for each sample:

```
for i in data/spades_assemblies/*.contigs.fasta; do
    phyluce_assembly_get_fasta_lengths --input "$i" --csv >> assembly_stats.csv
done
```

## 4. Target enrichment

### 4.1 Finding UCE loci

After assembling the contigs, the next step is to identify which contigs correspond to UCE loci and to exclude non-target sequences. To do this, the contigs of each sample are compared with the probe set used for target enrichment (in this example, `Probeset-70nt.fasta`).

From this point on, all commands are run from the working directory, which contains the probe file and the `data/` folder. Keeping a clean and consistent folder structure is especially important from here on to avoid errors.

Create a folder to store the log files of the Phyluce commands:

```
mkdir -p log
```

Then, search for the UCE loci in the contigs of each sample:

```
phyluce_assembly_match_contigs_to_probes \
    --contigs data/spades_assemblies \
    --probes Probeset-70nt.fasta \
    --output uce-search-results \
    --keep-duplicates duplicates.txt \
    --csv uce_search_results.csv
```

By default, `phyluce_assembly_match_contigs_to_probes` removes two types of duplicates from each sample:

- **Probes hitting multiple contigs:** the probes of a single UCE locus match more than one contig.
- **Contigs hitting multiple probes:** a single contig is matched by probes designed for different UCE loci.

Both cases suggest that the locus is problematic, either because of assembly errors or because of biological events such as gene duplication (potential paralogs), so the affected loci and contigs are discarded for that sample. The option `--keep-duplicates` saves the list of duplicates detected in each sample to `duplicates.txt`, which is used in section 4.2.2 to recover part of these loci.

☁️ The search results (number of contigs, number of UCE loci recovered and number of duplicates removed per sample) are printed to the terminal and, with the option `--csv`, also saved to `uce_search_results.csv`.

### 4.2 Extracting UCE loci

Next, define the set of taxa to be included in the analysis in a configuration file (`taxon-set.conf`). The first line contains the name of the taxon set in square brackets (e.g. `[taxon_set1]`), followed by the names of the taxa, one per line.

⚠️ Important: The taxon names must exactly match the sample names used in the assembly. To include all assembled samples and avoid typing errors, create the file directly from the contig files. First, write the name of the taxon set:

```
echo "[taxon_set1]" > taxon-set.conf
```

Then, add the names of all assembled samples:

```
for f in data/spades_assemblies/*.contigs.fasta; do basename "$f" .contigs.fasta; done >> taxon-set.conf
```

To exclude some samples, delete their lines from the file (e.g. with `nano`).

✏️ Example `taxon-set.conf`:

```
[taxon_set1]
Acteon_sp
Acteon_tornatilis
Akera_bullata
```

💡 Several taxon sets can be defined in the same file, each under its own header (e.g. `[taxon_set2]`), and selected with the option `--taxon-group`.

Then, generate the list of UCE loci recovered for each taxon of the set:

```
phyluce_assembly_get_match_counts \
    --locus-db uce-search-results/probe.matches.sqlite \
    --taxon-list-config taxon-set.conf \
    --taxon-group 'taxon_set1' \
    --incomplete-matrix \
    --output taxon_set1-taxa-incomplete.conf
```

And extract the corresponding sequences in FASTA format:

```
phyluce_assembly_get_fastas_from_match_counts \
    --contigs data/spades_assemblies \
    --locus-db uce-search-results/probe.matches.sqlite \
    --match-count-output taxon_set1-taxa-incomplete.conf \
    --output taxon_set1-taxa-incomplete.fasta \
    --incomplete-matrix taxon_set1-taxa-incomplete.incomplete \
    --log-path log
```

The option `--incomplete-matrix` keeps loci that are missing in some taxa. Loci are filtered by occupancy later, when building the final data matrices (section 5.5).

#### 4.2.1 Statistics per taxon

☁️ To obtain the number and length of the UCE loci recovered for each taxon, first split `taxon_set1-taxa-incomplete.fasta` into one FASTA file per taxon:

```
phyluce_assembly_explode_get_fastas_file \
    --input taxon_set1-taxa-incomplete.fasta \
    --output exploded-fastas \
    --by-taxon
```

Create the header of the statistics file:

```
echo "Sample,UCE loci,total bp,mean length,95 CI length,min length,max length,median length,contigs >1kb" > exploded_fastas.csv
```

And calculate the statistics for each taxon:

```
for i in exploded-fastas/*.fasta; do
    phyluce_assembly_get_fasta_lengths --input "$i" --csv >> exploded_fastas.csv
done
```

✏️ Example `exploded_fastas.csv`:

```
Sample,UCE loci,total bp,mean length,95 CI length,min length,max length,median length,contigs >1kb
Acteon-sp.unaligned.fasta,1395,756820,542.5,3.8,208,1245,560.0,12
Acteon-tornatilis.unaligned.fasta,1455,776310,533.5,4.6,201,1189,548.0,9
```

#### 4.2.2 Recovering duplicate UCE loci

The loci removed as duplicates in section 4.1 are lost for the affected taxa. To recover part of them, we use the script `phyluce_assembly_parse_duplicates_file.py` (Faircloth, 2016). The script extracts from the assemblies the contigs of the loci listed under **probes hitting multiple contigs** in `duplicates.txt`. Contigs hitting multiple probes are not recovered.

First, create a folder for the recovery of duplicates:

```
mkdir -p duplicates
```

Move the list of duplicates generated in section 4.1 into this folder:

```
mv duplicates.txt duplicates/
```

Run the script `phyluce_assembly_parse_duplicates_file.py` within the Phyluce environment to extract the duplicate contigs in FASTA format:

```
python3 phyluce_assembly_parse_duplicates_file.py \
    --contigs data/spades_assemblies \
    --duplicates-file duplicates/duplicates.txt \
    --output duplicates/duplicates.fasta
```

For each duplicated locus and taxon, the script labels the contigs as `_DUPE1`, `_DUPE2`, etc., following their order in the assembly file. Because SPAdes writes the contigs sorted by decreasing length, `DUPE1` is always the longest contig of each duplicated locus. We keep only this contig, as it is the most complete copy of the locus.

Keep only the `DUPE1` contigs and remove the `_DUPE1` label, so that the headers have the same format as the rest of the loci:

```
awk '/^>/ {keep = ($1 ~ /_DUPE1$/)} keep' duplicates/duplicates.fasta | sed 's/_DUPE1//' > duplicates/duplicates_DUPE1.fasta
```

☁️ Count the number of recovered loci (all taxa):

```
grep -c '^>' duplicates/duplicates_DUPE1.fasta
```

⚠️ Important:

- `duplicates.txt` includes all the samples searched in section 4.1. If `taxon-set.conf` does not include all of them, remove the sequences of the excluded taxa from `duplicates_DUPE1.fasta` before the next step.
- A recovered locus may still be a paralog. Paralogous sequences can produce abnormally long terminal branches in the gene trees (Mai & Mirarab, 2018), so some of them are removed by the long-branch filter (section 5.4). However, this filter does not detect all paralogs (e.g. those from recent duplications).

Finally, add the recovered loci to the rest of the UCE loci:

```
cat taxon_set1-taxa-incomplete.fasta duplicates/duplicates_DUPE1.fasta > final-taxon_set1-taxa-incomplete.fasta
```

☁️ To check how many loci have been recovered per taxon, repeat the statistics of section 4.2.1 on the final file and compare them with `exploded_fastas.csv`. First, split the final file by taxon:

```
phyluce_assembly_explode_get_fastas_file \
    --input final-taxon_set1-taxa-incomplete.fasta \
    --output exploded-fastas-final \
    --by-taxon
```

Create the header of the statistics file:

```
echo "Sample,UCE loci,total bp,mean length,95 CI length,min length,max length,median length,contigs >1kb" > exploded_fastas_final.csv
```

And calculate the statistics for each taxon:

```
for i in exploded-fastas-final/*.fasta; do
    phyluce_assembly_get_fasta_lengths --input "$i" --csv >> exploded_fastas_final.csv
done
```

## 5. Alignment

### 5.1 Aligning UCE loci

The UCE loci are aligned with MAFFT (Katoh & Standley, 2013) using `phyluce_align_seqcap_align`. The option `--taxa` requires the number of taxa in the dataset, which can be obtained by counting the taxa listed in `taxon-set.conf` (all lines except the header):

```
grep -vc '^\[' taxon-set.conf
```

Then, align the loci:

```
phyluce_align_seqcap_align \
    --input final-taxon_set1-taxa-incomplete.fasta \
    --output mafft-fasta-untrimmed \
    --taxa 145 \
    --aligner mafft \
    --cores 24 \
    --incomplete-matrix \
    --output-format fasta \
    --no-trim \
    --log-path log
```

- `--incomplete-matrix`: keeps loci that are missing in some taxa (see section 4.2).
- `--no-trim`: by default, Phyluce trims the ragged ends of the alignments. This option disables that trimming, because the alignments are trimmed afterwards with Gblocks (section 5.2).
- `--output-format fasta`: the alignments are written in FASTA format, which is the input format required by the Gblocks step.

📌 Adjust `--cores` to the available resources.

### 5.2 Gblocks

Poorly aligned positions and highly divergent regions of the alignments are removed with Gblocks (Castresana, 2000), which keeps only the blocks of positions that are reliably aligned. Phyluce includes a command to run Gblocks on all the alignments:

```
phyluce_align_get_gblocks_trimmed_alignments_from_untrimmed \
    --alignments mafft-fasta-untrimmed \
    --output mafft-nexus-trimmed-gblocks \
    --b1 0.5 \
    --b2 0.85 \
    --b3 4 \
    --b4 8 \
    --cores 24 \
    --log-path log
```

📌 Adjust `--cores` to the available resources.

The trimmed alignments are written in NEXUS format. The four Gblocks parameters control how strict the trimming is:

- `--b1`: minimum proportion of sequences required for a position to be considered conserved.
- `--b2`: minimum proportion of sequences required for a position at the flanks of a block.
- `--b3`: maximum number of contiguous non-conserved positions allowed within a block.
- `--b4`: minimum length of a block.

Three commonly used configurations, from most to least stringent, are shown below. The command above uses configuration 1:

- **Configuration 1** (`--b1 0.5 --b2 0.85 --b3 4 --b4 8`): most stringent (removes the most positions).

- **Configuration 2** (`--b1 0.5 --b2 0.5 --b3 6 --b4 6`): intermediate.

- **Configuration 3** (`--b1 0.5 --b2 0.5 --b3 10 --b4 4`): least stringent (keeps the most positions, but also more poorly aligned regions).

### 5.3 Alignment cleaning

#### 5.3.1 Remove locus names

After alignment and trimming, the name of each sequence includes both the locus and the taxon name (e.g. `'uce-1000_Acteon_sp'`). As each alignment corresponds to a single locus, the locus name is removed so that each sequence is identified only by its taxon name (e.g. `Acteon_sp`). This is required to concatenate the loci and to compare taxa across alignments in the following steps:

```
phyluce_align_remove_locus_name_from_files \
    --alignments mafft-nexus-trimmed-gblocks \
    --output mafft-nexus-trimmed-gblocks-clean \
    --cores 24 \
    --log-path log
```

📌 Adjust `--cores` to the available resources.

#### 5.3.2 Remove empty sequences

After Gblocks, some alignments may contain sequences made only of gaps or missing data (`-`, `?`, `N`). This happens when a taxon only had sequence in the columns removed by Gblocks. These empty sequences cause two problems:

- RAxML refuses to build a gene tree from an alignment that contains them (`ERROR: Sequence ... consists entirely of undetermined values`). As a result, those loci have no gene tree for the long-branch filter (section 5.4) or for the coalescent analyses (ASTRAL), and pass the long-branch filter without being checked.
- Phyluce counts them as present taxa when building the occupancy matrices (see Final data matrices), so the occupancy of those loci is overestimated.

To remove them, we use the script `remove_empty_sequences.py`, which takes as input the folder with the cleaned alignments in NEXUS format and writes the alignments without empty sequences, with the same file names, to a new folder:

```
python3 remove_empty_sequences.py \
    --alignments mafft-nexus-trimmed-gblocks-clean \
    --output mafft-nexus-trimmed-gblocks-clean-noempty
```

☁️ The script reports how many alignments contained empty sequences and how many sequences were removed, and saves the details (locus, number of taxa before and after, and removed taxa) in `empty_sequences_removed.tsv`.

⚠️ Important: From this step on, use the folder `mafft-nexus-trimmed-gblocks-clean-noempty` as input for the long-branch filter.

### 5.4 Remove long terminal branches

Even after cleaning, the alignments may contain atypical sequences, such as contaminants, chimeras or non-homologous sequences (e.g. paralogs). These sequences can produce abnormally long terminal branches in the gene trees (Mai & Mirarab, 2018) and cause artefacts in the phylogenetic inference, such as long-branch attraction. To detect and remove them, we build a gene tree for each locus and apply the dual filtering criterion of Fedosov et al. (2024), implemented in the script `remove_long_branches.py`.

#### 5.4.1 Taxon name mapping

RAxML (used here to build the gene trees) works with the strict PHYLIP format, which allows taxon names of at most 10 characters. The taxon names are therefore replaced by short codes (`Taxa1`, `Taxa2`, etc.) using a mapping file, `taxa_map.txt`, with the original name in the first column and the code in the second, separated by a tab. Create it from `taxon-set.conf` (section 4.2):

```
awk 'NR>1 && NF {n++; print $1"\tTaxa"n}' taxon-set.conf > taxa_map.txt
```

✏️ Example `taxa_map.txt`:

```
Acteon_sp	Taxa1
Acteon_tornatilis	Taxa2
Akera_bullata	Taxa3
```

#### 5.4.2 Taxon groups

To evaluate the terminal branches, the script `remove_long_branches.py` calculates two sets of statistics: (i) the distribution of terminal branch lengths within each gene tree (per locus), and (ii) the distribution of branch lengths of each taxon across all the gene trees in which it is present (per taxon). For the per-taxon distribution, the trees are separated into two categories, because a taxon that is the only representative of its group in a tree (singleton; e.g. the only member of its family) is expected to have a longer terminal branch than when other members of its group are present (non-singleton). The group of each taxon is given in the file `spms_info.txt`, with two columns separated by a tab and the headers `Bigtaxon` (group) and `Taxon` (original taxon name):

✏️ Example `spms_info.txt`:

```
Bigtaxon	Taxon
Acteonidae	Acteon_sp
Acteonidae	Acteon_tornatilis
Aplysiida	Akera_bullata
```

⚠️ Important: The taxon names in `spms_info.txt` must exactly match those in the alignments. Check that both files contain the same names (the command must not print anything):

```
comm -3 <(cut -f1 taxa_map.txt | sort) <(tail -n +2 spms_info.txt | cut -f2 | sort)
```

#### 5.4.3 Gene trees

Convert the alignments to PHYLIP format, replacing the taxon names by the codes of `taxa_map.txt`, with the script `alignment_phylip_format.py`:

```
python3 alignment_phylip_format.py \
    --alignments mafft-nexus-trimmed-gblocks-clean-noempty \
    --output mafft-phylip-trimmed-gblocks-clean-noempty \
    --taxa-map taxa_map.txt
```

Build one gene tree per locus with RAxML (GTRGAMMA model, best maximum likelihood tree and 100 rapid bootstrap replicates) using the script `single_gene_trees.sh`, which runs several loci in parallel with GNU parallel and sorts the RAxML output files into one subfolder per file type:

```
bash single_gene_trees.sh \
    --alignments mafft-phylip-trimmed-gblocks-clean-noempty \
    --output gene_trees \
    --cores 24 \
    --threads-per-job 6
```

📌 `--cores` is the total number of threads and `--threads-per-job` the number of threads of each RAxML run; the number of loci analysed at the same time is `--cores` / `--threads-per-job`.

💡 By default, the scripts `single_gene_trees.sh` and `coalescents_gene_trees.sh` (section 6.2.1) use the RAxML executable of the group server (`/home/intern/miniconda3/bin/raxmlHPC-PTHREADS`). On another computer, give the path to your RAxML executable with the option `--raxml` (or `--raxml raxmlHPC-PTHREADS` if RAxML is in the PATH).

Restore the original taxon names in the gene trees used by the filter (`RAxML_bipartitions`) with the script `rename_taxa.py`:

```
python3 rename_taxa.py \
    --trees gene_trees/RAxML_bipartitions \
    --prefix RAxML_bipartitions. \
    --taxa-map taxa_map.txt
```

#### 5.4.4 Long-branch filter

A terminal branch is removed from a locus when its length exceeds both:

- **Per-locus criterion:** the mean + 2.7 standard deviations of the per-locus distribution (i), i.e. of all the terminal branches of that gene tree.
- **Per-taxon criterion:** the mean + 2.7 standard deviations of the per-taxon distribution (ii) of that taxon, in the category (singleton or non-singleton) that corresponds to it in that gene tree.

The threshold of 2.7 standard deviations follows Fedosov et al. (2024). It can be changed in the **FILTERING PARAMETERS** section of the script (higher values remove fewer branches).

```
python3 remove_long_branches.py \
    --gene-trees gene_trees/RAxML_bipartitions \
    --alignments mafft-nexus-trimmed-gblocks-clean-noempty \
    --output removeLB-mafft-nexus-trimmed-gblocks-clean-noempty \
    --taxon-groups spms_info.txt
```

The script writes the filtered alignments, with the same file names, to the output folder, and the pruned gene trees to `clean_gene_trees/`. The original alignments are not modified.

⚠️ Important: The script stops without writing anything if a taxon of the gene trees is missing from `spms_info.txt`, or if the alignments seem to have been already filtered.

☁️ The script also writes:

- `long_branch_discards.tsv`: taxa removed from each locus, and whether they were singletons (S) or not (M).
- `filtered_nexus_log.tsv`: number of taxa per alignment before and after the filter.
- `taxon_stats.tsv`: mean and standard deviation of the branch lengths of each taxon (singleton and non-singleton).
- `summary_report.txt`: number of loci with removed taxa, number of removed terminals per taxon, and taxa with too few trees (< 5) to compute a reliable per-taxon threshold.

#### 5.4.5 Statistics per taxon after the filter

☁️ To check how many loci each taxon has after the filter, repeat the statistics of section 4.2.1 on the filtered alignments. First, convert them to FASTA format:

```
phyluce_align_convert_one_align_to_another \
    --alignments removeLB-mafft-nexus-trimmed-gblocks-clean-noempty \
    --output removeLB-mafft-fasta-trimmed-gblocks-clean-noempty \
    --input-format nexus \
    --output-format fasta \
    --cores 24 \
    --log-path log
```

Add the locus name to the sequence headers with the script `add_tag.sh` (e.g. `>Acteon_sp` becomes `>uce-1000_Acteon_sp`), as required to split the sequences by taxon:

```
bash add_tag.sh --alignments removeLB-mafft-fasta-trimmed-gblocks-clean-noempty
```

Join all the loci in a single file:

```
cat removeLB-mafft-fasta-trimmed-gblocks-clean-noempty/*.fasta > all-fastas-removeLB.fasta
```

Split it by taxon:

```
phyluce_assembly_explode_get_fastas_file \
    --input all-fastas-removeLB.fasta \
    --output exploded-fastas-removeLB \
    --by-taxon
```

Create the header of the statistics file:

```
echo "Sample,UCE loci,total bp,mean length,95 CI length,min length,max length,median length,contigs >1kb" > exploded_fastas_removeLB.csv
```

And calculate the statistics for each taxon:

```
for i in exploded-fastas-removeLB/*.fasta; do
    phyluce_assembly_get_fasta_lengths --input "$i" --csv >> exploded_fastas_removeLB.csv
done
```

### 5.5 Final data matrices

To reduce the amount of missing data, loci are filtered by occupancy, i.e. by the minimum proportion of taxa in which each locus must be present. Several matrices with different occupancy thresholds can be built (e.g. 50 %, 60 % and 75 %), so that the robustness of the results to missing data can be assessed. The commands below build the 60 % occupancy matrix as an example; to build other matrices, change the threshold and the folder names accordingly.

#### 5.5.1 Alignment summary

☁️ Before filtering, obtain a summary of the alignments (number of loci, alignment length, number of taxa per locus and number of loci that would be retained at different occupancy thresholds):

```
phyluce_align_get_align_summary_data \
    --alignments removeLB-mafft-nexus-trimmed-gblocks-clean-noempty \
    --cores 24 \
    --log-path log
```

#### 5.5.2 Occupancy matrices

Keep only the loci present in at least a given proportion of taxa:

```
phyluce_align_get_only_loci_with_min_taxa \
    --alignments removeLB-mafft-nexus-trimmed-gblocks-clean-noempty \
    --taxa 145 \
    --percent 0.60 \
    --output removeLB-mafft-nexus-trimmed-gblocks-clean-noempty-60p \
    --cores 24 \
    --log-path log
```

- `--taxa`: total number of taxa in the dataset (section 5.1).
- `--percent`: occupancy threshold, i.e. the minimum proportion of taxa in which a locus must be present (e.g. 0.50 = 50 %, 0.60 = 60 %, 0.75 = 75 %). Higher thresholds produce matrices with fewer loci but less missing data.

☁️ To check how many loci each taxon keeps in the matrix, repeat the steps of section 5.4.5 using the folder of the matrix (`removeLB-mafft-nexus-trimmed-gblocks-clean-noempty-60p`) as input.

#### 5.5.3 Concatenation

The loci of the matrix are concatenated into a single alignment in PHYLIP format, which is the input of the concatenated analyses (IQ-TREE and ExaBayes). The command also writes a `.charsets` file with the position of each locus in the concatenated alignment, which is used to build the partition file for the partitioned analyses:

```
phyluce_align_concatenate_alignments \
    --alignments removeLB-mafft-nexus-trimmed-gblocks-clean-noempty-60p \
    --output removeLB-mafft-nexus-trimmed-gblocks-clean-noempty-60p-IQTree \
    --phylip \
    --log-path log
```

## 6. Phylogenomic analyses

The commands in this and the following sections use the 60 % occupancy matrix as an example (section 5.5). To analyse other matrices (e.g. 50 % or 75 %), change the input files and the prefixes of the outputs accordingly (e.g. `-60p` → `-75p`). Analysing several matrices allows assessing the robustness of the results to missing data.

### 6.1 Concatenation-based analyses

The concatenated alignments (section 5.5.3) are analysed with maximum likelihood (IQ-TREE 2) and Bayesian inference (ExaBayes).

The commands of this section are run from within the folder of the concatenated alignment (e.g. `removeLB-mafft-nexus-trimmed-gblocks-clean-noempty-60p-IQTree/`), which contains the `.phylip` and `.charsets` files.

#### 6.1.1 Maximum likelihood with the GHOST model

To infer the maximum likelihood tree, we use IQ-TREE 2 (Minh et al., 2020) with the GHOST model (Crotty et al., 2020). Deep phylogenies are prone to heterotachy, i.e. changes in the evolutionary rate of a site across lineages, and GHOST accounts for it by combining several classes of sites, each with its own set of branch lengths, under a common topology. Here we use the GTR substitution model with 4 GHOST classes (`GTR+FO*H4`), and estimate node support with 1,500 ultrafast bootstrap replicates (Hoang et al., 2018):

```
iqtree2 \
    -s removeLB-mafft-nexus-trimmed-gblocks-clean-noempty-60p-IQTree.phylip \
    --seqtype DNA \
    -m 'GTR+FO*H4' \
    --ninit 100 \
    -B 1500 \
    --bnni \
    --prefix iqtree-GHOST-60p \
    -T 24 \
    --safe \
    --wbtl
```

- `-m 'GTR+FO*H4'`: GTR model with optimised base frequencies (`FO`) and 4 GHOST classes (`*H4`). The model must be written in quotes, because the shell would interpret the asterisk.
- `--ninit 100`: number of initial parsimony trees for the tree search.
- `-B 1500`: number of ultrafast bootstrap replicates.
- `--bnni`: optimises each bootstrap tree with a nearest neighbour interchange search, which reduces the overestimation of the ultrafast bootstrap support.
- `--safe`: uses a numerically safer likelihood calculation, recommended for large datasets.
- `--wbtl`: writes all the bootstrap trees (with branch lengths) to a `.ufboot` file, e.g. to identify rogue taxa.

📌 The model (`-m`), the number of bootstrap replicates (`-B`) and the number of threads (`-T`) can be adjusted to the data and the available resources.

☁️ IQ-TREE summarises the concatenated alignment at the beginning of the `.log` file. To see the number of sequences, sites and distinct site patterns, and the number of parsimony-informative, singleton and constant sites:

```
grep -E 'Alignment has|parsimony-informative' iqtree-GHOST-60p.log
```

To see the overall percentage of missing data (gaps and ambiguous characters) in the concatenated alignment:

```
grep 'TOTAL' iqtree-GHOST-60p.log
```

✏️ Example output:

```
****  TOTAL                                     23.70%  135 sequences failed composition chi2 test (p-value<5%; df=3)
```

The `.log` file also lists, for each sequence, its percentage of gaps and ambiguous characters. To see the sequences with more missing data, sorted from highest to lowest:

```
grep -E '^ *[0-9]+ +\S+ +[0-9.]+%' iqtree-GHOST-60p.log | sort -k3 -rn | head -20
```

✏️ Example output (sequence number, taxon, percentage of gaps and ambiguous characters, result and p-value of the composition test):

```
 112  Graphis_sp_MNHN201934906                  96.47%    failed      0.08%
 145  Diaphana_inflata_ZSM20051110              93.96%    failed      0.03%
 141  Murchisonella_cf_anabathron_YK3174        89.21%    failed      0.00%
```

⚠️ Important: Under the GHOST model, the `.treefile` contains several trees: the first one is the final tree, and the following ones are the trees of each class. In addition, the branch lengths of each class are written in brackets, also in the consensus tree (`.contree`). Before using the trees in other programs (e.g. FigTree, concordance factors or topology tests), keep only the first tree and remove the brackets. For the maximum likelihood tree:

```
sed 's/\[[^]]*\]//g' iqtree-GHOST-60p.treefile | head -1 > iqtree-GHOST-60p_clean.tre
```

For the bootstrap consensus tree:

```
sed 's/\[[^]]*\]//g' iqtree-GHOST-60p.contree | head -1 > iqtree-GHOST-60p_contree_clean.tre
```

The original files are not modified.

💡 The `.treefile` is the maximum likelihood tree, with the bootstrap support mapped onto its nodes, whereas the `.contree` is the majority-rule consensus of the bootstrap trees. Both usually have the same topology, but they can differ in poorly supported nodes. Downstream analyses should use the maximum likelihood tree (`.treefile`).

💡 The number of GHOST classes can be chosen with the Bayesian information criterion (BIC), which balances the fit of the model to the data (log-likelihood) against its number of parameters: BIC = −2 lnL + k ln(n), where k is the number of parameters and n the number of sites. Adding classes always improves the likelihood, but each class also adds a full set of branch lengths, so the BIC only favours an extra class if the improvement in fit outweighs the added parameters. The model with the lowest BIC is the best fit.

To save time, the models are compared on a fixed topology. The loop below runs, one after another, the GHOST models with 2 to 8 classes and a model without heterotachy as a reference (`GTR+FO+G4`, with a gamma distribution of rates across sites); add or remove models as needed:

```
for model in 'GTR+FO*H2' 'GTR+FO*H3' 'GTR+FO*H4' 'GTR+FO*H5' 'GTR+FO*H6' 'GTR+FO*H7' 'GTR+FO*H8' 'GTR+FO+G4'; do
    tag=$(echo "$model" | tr -d '+*')
    iqtree2 \
        -s removeLB-mafft-nexus-trimmed-gblocks-clean-noempty-60p-IQTree.phylip \
        -m "$model" \
        -te iqtree-GHOST-60p_clean.tre \
        --prefix GHOST_${tag} \
        -T 24 \
        --safe
done
```

- `-te`: input tree with the fixed topology, here the cleaned maximum likelihood tree obtained above (`iqtree-GHOST-60p_clean.tre`). IQ-TREE does not search for the tree, but only optimises the model parameters and branch lengths on this topology, so that all the models are compared on the same tree and much faster than with a full tree search.
- `tag`: removes the `+` and `*` from the model name to build the prefix of each analysis (e.g. `GHOST_GTRFOH4`).

Then compare the BIC values of all the models:

```
grep 'Bayesian information criterion' GHOST_*.iqtree
```

#### 6.1.2 Maximum likelihood with a partitioned model

Alternatively, the concatenated alignment can be analysed with a partitioned model, in which each locus (or group of loci) has its own substitution model. The best partitioning scheme and the model of each partition are selected with ModelFinder (Kalyaanamoorthy et al., 2017), merging loci with similar evolutionary patterns (`MFP+MERGE`).

First, create the partition file in NEXUS format from the `.charsets` file written by Phyluce during the concatenation (section 5.5.3). Write the header:

```
echo -e '#nexus\nbegin sets;' > partitions_60p.nex
```

Add one line per locus, removing the quotes and the `.nexus` extension from the locus names:

```
grep -E '^\s*charset' *.charsets | sed -E "s/'//g; s/\.nexus//" >> partitions_60p.nex
```

Close the block:

```
echo 'end;' >> partitions_60p.nex
```

✏️ Example `partitions_60p.nex`:

```
#nexus
begin sets;
charset uce-1013 = 1-252;
charset uce-1015 = 253-841;
end;
```

Then run IQ-TREE with the partition file:

```
iqtree2 \
    -s removeLB-mafft-nexus-trimmed-gblocks-clean-noempty-60p-IQTree.phylip \
    -p partitions_60p.nex \
    -m MFP+MERGE \
    --rcluster 10 \
    --mrate G,R,E \
    --ninit 100 \
    -B 1500 \
    --bnni \
    --prefix iqtree-partitioned-60p \
    -T 24 \
    --safe \
    --wbtl
```

- `-p`: partition file; all partitions share the same topology, with proportional branch lengths.
- `-m MFP+MERGE`: selects the best model for each partition and merges partitions with similar models.
- `--rcluster 10`: to save time, only the top 10 % of the possible merges are evaluated at each step (relaxed clustering algorithm).
- `--mrate G,R,E`: rate heterogeneity models considered for each partition (gamma, FreeRate and equal rates).

The other options are the same as in section 6.1.1.

#### 6.1.3 Bayesian inference

The Bayesian tree is inferred with ExaBayes (Aberer et al., 2014) on the concatenated alignment, under a single GTR+Γ model for the whole alignment (unpartitioned). ExaBayes is slow and requires a lot of memory, so it is run in parallel (MPI) on a high-performance computing (HPC) cluster managed with Slurm.

The analysis consists of four independent runs, each with four Metropolis-coupled chains (one cold and three heated). Comparing the independent runs is what allows assessing convergence.

##### Configuration file

The parameters of the analysis are set in the configuration file `config.nex`:

```
begin run;
  [run parameters]
  numRuns 1
  numGen 5000000
  diagFreq 5000
  samplingFreq 500
  printFreq 500
  parsimonyStart true
  [Metropolis-coupled MCMC]
  numCoupledChains 4
  [convergence]
  sdsfConvergence 0.01
  burninProportion 0.25
end;
```

- `numRuns 1`: each execution of ExaBayes runs a single chain; the four independent runs are launched as separate processes by the script `exabayes.sh`.
- `numGen`: number of generations of each run.
- `samplingFreq`: a tree and the parameter values are saved every 500 generations.
- `parsimonyStart true`: each run starts from a different parsimony tree.
- `numCoupledChains 4`: number of Metropolis-coupled chains per run.
- `burninProportion 0.25`: proportion of the samples discarded as burn-in.

##### Running ExaBayes

The script `exabayes.sh` launches the four runs (`run1` to `run4`) at the same time, each with its own random seed. Edit the Slurm options (number of tasks, threads, memory, time and partition) and the modules to load according to your cluster, and the name of the alignment. Then submit the job:

```
sbatch exabayes.sh
```

📌 Each run uses 4 MPI processes (`mpirun -np 4`), so the four runs need 16 tasks (`--ntasks=16`). `--no-requeue` prevents Slurm from restarting the job automatically after a node failure, which would fail because the output files of the runs already exist.

☁️ To follow the progress of the runs (last generation reached by each one):

```
for i in 1 2 3 4; do tail -1 ExaBayes_info.run$i; done
```

⚠️ Important: Comments in `config.nex` must be written in square brackets (`[ ... ]`). ExaBayes does not recognise `#` as a comment: it reads the words of the comment as options and values, and the options that follow are silently ignored and replaced by their default values (e.g. `numGen` defaults to 1,000,000). Check that the configuration file has been read correctly in the first minute of the analysis: the error file of the job must not contain the warning `ignoring unknown value`:

```
grep -c 'ignoring unknown' BI_60p_*.err
```

##### Assessing convergence

1. Average standard deviation of split frequencies (ASDSF) between the four runs, which measures whether they sample the same trees. Values below 1 % indicate good convergence (below 5 % is acceptable). In `sdsf`, the relative burn-in is set with `-r` (the option `-b` sets an absolute number of samples):

```
sdsf -f ExaBayes_topologies.run-0.run1 ExaBayes_topologies.run-0.run2 ExaBayes_topologies.run-0.run3 ExaBayes_topologies.run-0.run4 -r 0.25
```

2. Effective sample size (ESS) and potential scale reduction factor (PSRF) of the model parameters. The ESS should be above 200 for all parameters, and the PSRF close to 1 (below 1.02). In `postProcParam`, the relative burn-in is set with `-b`:

```
postProcParam -n params_60p -f ExaBayes_parameters.run-0.run1 ExaBayes_parameters.run-0.run2 ExaBayes_parameters.run-0.run3 ExaBayes_parameters.run-0.run4 -b 0.25
```

The results are written to `ExaBayes_parameterStatistics.params_60p`.

3. Stationarity of the log-likelihood. The four runs should reach the same plateau of log-likelihood well before the end of the burn-in, and oscillate around it without trend. To print the log-likelihood (third column of the parameter files) every 100,000 generations:

```
for i in 1 2 3 4; do
    echo "== run$i"
    awk 'NR>2 && $1 % 100000 == 0 {printf "%8d  %.1f\n", $1, $3}' ExaBayes_parameters.run-0.run$i
done
```

💡 The parameter files can also be loaded in Tracer (Rambaut et al., 2018) to inspect the traces visually.

##### Consensus tree

Once convergence has been confirmed, build the extended majority-rule consensus tree with the posterior probabilities of the nodes:

```
consense -f ExaBayes_topologies.run-0.run1 ExaBayes_topologies.run-0.run2 ExaBayes_topologies.run-0.run3 ExaBayes_topologies.run-0.run4 -b 0.25 -n BI_60p
```

The consensus tree is written in Newick (`ExaBayes_ConsensusExtendedMajorityRuleNewick.BI_60p`) and NEXUS (`ExaBayes_ConsensusExtendedMajorityRuleNexus.BI_60p`) format.

### 6.2 Coalescent-based analyses

The species tree is also estimated with summary coalescent methods, which combine the gene trees of the individual loci and account for gene tree discordance caused by incomplete lineage sorting.

#### 6.2.1 Gene trees

One unrooted gene tree is inferred for each locus of the largest matrix (e.g. the 50 % occupancy matrix), from the alignments filtered for long branches (section 5.4). The loci of the matrices with higher occupancy (e.g. 60 % and 75 %) are a subset of those of the 50 % matrix, so their gene trees do not need to be inferred again.

Convert the alignments of the matrix to PHYLIP format with the taxon codes of `taxa_map.txt` (section 5.4.1):

```
python3 alignment_phylip_format.py \
    --alignments removeLB-mafft-nexus-trimmed-gblocks-clean-noempty-50p \
    --output removeLB-mafft-phylip-trimmed-gblocks-clean-noempty-50p \
    --taxa-map taxa_map.txt
```

Infer the gene trees with RAxML (Stamatakis, 2014) using the script `coalescents_gene_trees.sh`, which runs several loci in parallel and sorts the RAxML output files into one subfolder per file type (as in section 5.4.3):

```
bash coalescents_gene_trees.sh \
    --alignments removeLB-mafft-phylip-trimmed-gblocks-clean-noempty-50p \
    --output coalescents_gene_trees_50p \
    --cores 24 \
    --threads-per-job 6
```

The script runs RAxML with the following options (`-f a -m GTRGAMMA -k -x 271828 -N 100 -p 31415`):

- `-f a`: rapid bootstrap analysis and search for the best-scoring maximum likelihood tree in a single run.
- `-m GTRGAMMA`: GTR substitution model with gamma-distributed rate heterogeneity across sites.
- `-N 100`: number of bootstrap replicates.
- `-k`: writes the bootstrap trees with branch lengths.
- `-x 271828`: random seed for the rapid bootstrap.
- `-p 31415`: random seed for the parsimony starting trees.

Restore the original taxon names in the best-scoring trees, used by ASTRAL:

```
python3 rename_taxa.py \
    --trees coalescents_gene_trees_50p/RAxML_bestTree \
    --prefix RAxML_bestTree. \
    --taxa-map taxa_map.txt
```

And in the trees with branch lengths and bootstrap support, used by wASTRAL:

```
python3 rename_taxa.py \
    --trees coalescents_gene_trees_50p/RAxML_bipartitions \
    --prefix RAxML_bipartitions. \
    --taxa-map taxa_map.txt
```

⚠️ Important: Check that there is one gene tree per alignment. Both numbers must be the same:

```
ls removeLB-mafft-phylip-trimmed-gblocks-clean-noempty-50p/*.phylip | wc -l
```

```
ls coalescents_gene_trees_50p/RAxML_bestTree | wc -l
```

If some trees are missing, check the end of the RAxML log of those loci in `coalescents_gene_trees_50p/RAxML_info/`. A common cause is a sequence made only of gaps (see section 5.3.2).

#### 6.2.2 Gene tree files for each matrix

ASTRAL and wASTRAL take as input a single file with one gene tree per line. Create it for each matrix, selecting the trees of the loci present in that matrix. For the best-scoring trees (ASTRAL):

```
for f in removeLB-mafft-nexus-trimmed-gblocks-clean-noempty-60p/*.nexus; do
    cat coalescents_gene_trees_50p/RAxML_bestTree/RAxML_bestTree.$(basename "$f" .nexus)
done > bestTrees_60p.tre
```

For the trees with branch lengths and bootstrap support (wASTRAL):

```
for f in removeLB-mafft-nexus-trimmed-gblocks-clean-noempty-60p/*.nexus; do
    cat coalescents_gene_trees_50p/RAxML_bipartitions/RAxML_bipartitions.$(basename "$f" .nexus)
done > bipartitions_60p.tre
```

☁️ The number of lines of each file must be the number of loci of the matrix:

```
wc -l bestTrees_60p.tre bipartitions_60p.tre
```

#### 6.2.3 ASTRAL-III

ASTRAL (Mirarab et al., 2014; Zhang et al., 2018) estimates the species tree that agrees with the largest number of quartets of taxa induced by the gene trees. Branch support is assessed with local posterior probabilities (Sayyari & Mirarab, 2016). The analysis is run with default parameters:

```
java -jar astral.5.7.8.jar \
    -i bestTrees_60p.tre \
    -o astral_60p.tre \
    2> astral_60p.log
```

⚠️ Important: In ASTRAL-III, the option `-t` does not set the number of threads, but the type of branch annotation (e.g. `-t 2` writes the quartet support of the three alternative topologies of each branch).

☁️ The normalized quartet score (proportion of the quartets of the gene trees that agree with the species tree) is written in the log file:

```
grep -i 'normalized quartet score' astral_60p.log
```

#### 6.2.4 Weighted ASTRAL (wASTRAL)

Weighted ASTRAL (wASTRAL; Zhang & Mirarab, 2022), from the ASTER package, weights each quartet of the gene trees by the support and length of its branches (hybrid weighting, the default), so that uncertain parts of the gene trees contribute less to the species tree. Branch support is assessed with local posterior probabilities:

wASTRAL is installed in a separate environment (`aster` in this example). Activate it before running the analysis:

```
conda activate aster
```

Then run wASTRAL:

```
wastral -S -t 24 \
    -i bipartitions_60p.tre \
    -o wastral_60p.tre \
    2> wastral_60p.log
```

- `-S`: the support values of the gene trees are bootstrap values on a 0–100 scale.
- `-t`: number of threads (unlike in ASTRAL-III).

💡 The species trees of ASTRAL and wASTRAL are rooted on an arbitrary taxon. Root them on the outgroup before comparing or drawing them (e.g. in FigTree).

## 7. References

• Aberer, A. J., Kobert, K., & Stamatakis, A. (2014). ExaBayes: massively parallel Bayesian tree inference for the whole-genome era. Molecular Biology and Evolution, 31(10), 2553–2556. https://doi.org/10.1093/molbev/msu236

• Bankevich, A., Nurk, S., Antipov, D., Gurevich, A. A., Dvorkin, M., Kulikov, A. S., Lesin, V. M., Nikolenko, S. I., Pham, S., Prjibelski, A. D., Pyshkin, A. V., Sirotkin, A. V., Vyahhi, N., Tesler, G., Alekseyev, M. A., & Pevzner, P. A. (2012). SPAdes: A new genome assembly algorithm and its applications to single-cell sequencing. Journal of Computational Biology, 19(5), 455–477. https://doi.org/10.1089/cmb.2012.0021

• Castresana, J. (2000). Selection of conserved blocks from multiple alignments for their use in phylogenetic analysis. Molecular Biology and Evolution, 17(4), 540–552. https://doi.org/10.1093/oxfordjournals.molbev.a026334

• Chen, S., Zhou, Y., Chen, Y., & Gu, J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics, 34(17), i884–i890. https://doi.org/10.1093/bioinformatics/bty560

• Crotty, S. M., Minh, B. Q., Bean, N. G., Holland, B. R., Tuke, J., Jermiin, L. S., & von Haeseler, A. (2020). GHOST: recovering historical signal from heterotachously evolved sequence alignments. Systematic Biology, 69(2), 249–264. https://doi.org/10.1093/sysbio/syz051

• Cunha, T. J., & Giribet, G. (2019). A congruent topology for deep gastropod relationships. Proceedings of the Royal Society B: Biological Sciences, 286(1898), 20182776. https://doi.org/10.1098/rspb.2018.2776

• Faircloth, B. C. (2016). PHYLUCE is a software package for the analysis of conserved genomic loci. Bioinformatics, 32(5), 786–788. https://doi.org/10.1093/bioinformatics/btv646

• Fedosov, A. E., Zaharias, P., Lemarcis, T., Modica, M. V., Holford, M., Oliverio, M., Kantor, Y. I., & Puillandre, N. (2024). Phylogenomics of Neogastropoda: the backbone hidden in the bush. Systematic Biology, 73(3), 521–531. https://doi.org/10.1093/sysbio/syae010

• Fu, L., Niu, B., Zhu, Z., Wu, S., & Li, W. (2012). CD-HIT: Accelerated for clustering the next-generation sequencing data. Bioinformatics, 28(23), 3150–3152. https://doi.org/10.1093/bioinformatics/bts565

• Hoang, D. T., Chernomor, O., Von Haeseler, A., Minh, B. Q., & Vinh, L. S. (2018). UFBoot2: improving the ultrafast bootstrap approximation. Molecular Biology and Evolution, 35(2), 518–522. https://doi.org/10.1093/molbev/msx281

• Kalyaanamoorthy, S., Minh, B. Q., Wong, T. K. F., von Haeseler, A., & Jermiin, L. S. (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. Nature Methods, 14(6), 587–589. https://doi.org/10.1038/nmeth.4285

• Katoh, K., & Standley, D. M. (2013). MAFFT Multiple Sequence Alignment software version 7: Improvements in performance and usability. Molecular Biology and Evolution, 30(4), 772–780. https://doi.org/10.1093/molbev/mst010

• Mai, U., & Mirarab, S. (2018). TreeShrink: fast and accurate detection of outlier long branches in collections of phylogenetic trees. BMC Genomics, 19(Suppl 5), 272. https://doi.org/10.1186/s12864-018-4620-2

• Minh, B. Q., Schmidt, H. A., Chernomor, O., Schrempf, D., Woodhams, M. D., Von Haeseler, A., & Lanfear, R. (2020). IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. Molecular Biology and Evolution, 37(5), 1530–1534. https://doi.org/10.1093/molbev/msaa015

• Mirarab, S., Reaz, R., Bayzid, M. S., Zimmermann, T., Swenson, M. S., & Warnow, T. (2014). ASTRAL: genome-scale coalescent-based species tree estimation. Bioinformatics, 30(17), i541–i548. https://doi.org/10.1093/bioinformatics/btu462

• Rambaut, A., Drummond, A. J., Xie, D., Baele, G., & Suchard, M. A. (2018). Posterior summarization in Bayesian phylogenetics using Tracer 1.7. Systematic Biology, 67(5), 901–904. https://doi.org/10.1093/sysbio/syy032

• Sayyari, E., & Mirarab, S. (2016). Fast coalescent-based computation of local branch support from quartet frequencies. Molecular Biology and Evolution, 33(7), 1654–1668. https://doi.org/10.1093/molbev/msw079

• Stamatakis, A. (2006). RAxML-VI-HPC: maximum likelihood-based phylogenetic analyses with thousands of taxa and mixed models. Bioinformatics, 22(21), 2688–2690. https://doi.org/10.1093/bioinformatics/btl446

• Stamatakis, A. (2014). RAxML version 8: a tool for phylogenetic analysis and post-analysis of large phylogenies. Bioinformatics, 30(9), 1312–1313. https://doi.org/10.1093/bioinformatics/btu033

• Zhang, C., & Mirarab, S. (2022). Weighting by gene tree uncertainty improves accuracy of quartet-based species trees. Molecular Biology and Evolution, 39(12), msac215. https://doi.org/10.1093/molbev/msac215

• Zhang, C., Rabiee, M., Sayyari, E., & Mirarab, S. (2018). ASTRAL-III: polynomial time species tree reconstruction from partially resolved gene trees. BMC Bioinformatics, 19(Suppl 6), 153. https://doi.org/10.1186/s12859-018-2129-y

• For this work we have used the seqs2occupancy.py (https://github.com/tauanajc/phylo_scripts/blob/master/seqs2occupancy.py) script created by Dr. Tauana Cunha and Dr. Bruno Medeiros.

• We have also used the scripts and commands available in the PHYLUCE tutorial (https://phyluce.readthedocs.io/en/latest/tutorials/tutorial-1.html).
