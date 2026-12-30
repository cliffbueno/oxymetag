# OxyMetaG

Oxygen metabolism profiling from metagenomic data using Pfam domains. OxyMetaG predicts oxygen levels, on a scale from 0% (completely anoxic) to 100% (completely oxic), from the bacterial reads in a metagenome. The prediction is based on the abundance ratio of aerobic to anaerobic indicator genes, using a set of 20 Pfams (13 aerobic, 7 anaerobic). It is recommended to use a HPC cluster or server rather than laptop to run OxyMetaG due to memory requirements, particularly for the step of extracting bacterial reads. If you already have bacterial reads, the "profile" and "predict" functions will run quickly on a laptop.

If you are working with modern metagenomes, we recommend first quality filtering the raw reads with your method of choice and standard practices, and then extracting bacterial reads with Kraken2 and KrakenTools, which is performed with the OxyMetaG extract function. For profiling modern metagenomes, use DIAMOND blastx with the default `-m diamond` mode for the profile step. You can also use `-m custom` in the predict step to test different hit cutoffs.

If you are working with ancient metagenomes, we recommend first quality filtering the raw reads with your method of choice and standard practices, and then extracting bacterial reads with a workflow optimized for ancient DNA, such as the read mapping approach employed by De Sanctis et al. (2025). For profiling ancient metagenomes, use MMseqs2 with `-m mmseqs2 --database ancient` for the profile step and `-m ancient` for the predict step. The ancient mode uses parameters optimized for ancient DNA along with 97 decoy Pfams to reduce instances of false positives. It uses 19 of the 20 Pfams (PF17910 is excluded) and its own GAM, which was trained on simulated metagenomes with short, damaged reads.

## Installation

First clone the repository.

```bash
git clone https://github.com/cliffbueno/oxymetag.git
cd oxymetag
```

### Using Conda (Recommended)

```bash
# Create environment with dependencies
conda env create -f environment.yml
conda activate oxymetag

# Install OxyMetaG
pip install -e .

# Index the MMseqs2 databases (one-time setup, ~5-10 minutes each)
mmseqs createindex oxymetag/data/oxymetag_pfams_n116_db tmp  # ancient
mmseqs createindex oxymetag/data/oxymetag_pfams_n117_db tmp  # modern
```

**Note:** The MMseqs2 database indexing is optional but highly recommended for faster searches.

### Using Pip

First install external dependencies:
- Kraken2
- DIAMOND
- MMseqs2
- KrakenTools
- R with mgcv, dplyr, tidyr, and rlang packages

Then install OxyMetaG:
```bash
pip install oxymetag
```

## Quick Start

### Modern DNA workflow

```bash
# 1. Setup Kraken2 database (one-time)
oxymetag setup

# 2. Extract bacterial reads
oxymetag extract -R1 sample1_R1.fastq.gz -R2 sample1_R2.fastq.gz -o BactReads -t 48

# 3. Profile samples with DIAMOND
oxymetag profile -i BactReads -o diamond_output -m diamond -t 8

# 4. Predict oxygen levels
oxymetag predict -i diamond_output -o oxymetag_predictions.tsv -m modern
```

### Ancient DNA workflow

```bash
# 1. Extract bacterial reads with an ancient DNA-optimized workflow (not currently provided by OxyMetaG)

# 2. Profile samples with MMseqs2
oxymetag profile -i BactReads -o mmseqs_output -m mmseqs2 --database ancient -t 8

# 3. Predict oxygen levels with ancient mode
oxymetag predict -i mmseqs_output -o oxymetag_predictions.tsv -m ancient
```

### Custom parameters

```bash
oxymetag predict -i diamond_output -o oxymetag_predictions.tsv -m custom --idcut 50 --bitcut 30 --ecut 0.01
```

## Commands

### oxymetag setup
**Function:** Sets up the standard Kraken2 database for taxonomic classification.

**What it does:** Downloads and builds the standard Kraken2 database containing bacterial, archaeal, and viral genomes. This database is used by the `extract` command to identify bacterial sequences from metagenomic samples.

**Time:** Depends on internet speed and system performance, but will likely take several hours (4-20 hours typical). 

**Output:** Creates a `kraken2_db/` directory with the standard database (~90 GB).

Make sure you run oxymetag setup from the directory where you want the database to live, or plan to always specify the --kraken-db path when running extract. The database is quite large, so choose a location with sufficient storage.

---

### oxymetag extract
**Function:** Extracts bacterial reads from metagenomic samples using taxonomic classification.

**What it does:** 
1. Runs Kraken2 to classify all reads in your metagenomic samples
2. Uses KrakenTools to extract only the reads classified as bacterial
3. Outputs cleaned bacterial-only FASTQ files for downstream analysis

**Input:** Quality filtered metagenomic read FASTQ files (paired-end or merged)  
**Output:** Bacterial-only FASTQ files in `BactReads/` directory

**Arguments:**
- `-R1, --read1`: R1 FASTQ files (required). For single-end reads, provide your single-end files here. For paired-end reads, provide the R1 files.
- `-R2, --read2`: R2 FASTQ files (optional, for paired-end reads only). Must have the same number of files as -R1 in the same order.
- `-o, --output`: Output directory (default: BactReads)
- `-t, --threads`: Number of threads (default: 48)
- `--kraken-db`: Kraken2 database path (default: kraken2_db)

---

### oxymetag profile
**Function:** Profiles bacterial reads against oxygen metabolism protein domains using DIAMOND or MMseqs2.

**What it does:**
1. Takes bacterial-only reads from the `extract` step
2. Uses DIAMOND blastx (for modern DNA) or MMseqs2 (for ancient DNA) to search against a curated database of Pfam domains related to oxygen metabolism
   - DIAMOND mode: 20 target Pfams
   - MMseqs2 mode, `--database modern`: 20 target Pfams + 97 decoy Pfams (117 total) to reduce false positives
   - MMseqs2 mode, `--database ancient`: 19 target Pfams (without PF17910) + 97 decoy Pfams (116 total)
3. Identifies protein-coding sequences and their functional annotations
4. Creates detailed hit tables for each sample

**Input:** Bacterial FASTQ or FASTA files, gzipped or not (uses R1 or merged reads only). File names must follow the `extract` output, e.g. `sample1_R1_bacterial.fastq.gz` or `sample1_bacterial.fastq.gz`  
**Output:** Alignment files (TSV format) in `diamond_output/` or `mmseqs_output/` directory

**Arguments:**
- `-i, --input`: Input directory with bacterial reads (default: BactReads)
- `-o, --output`: Output directory (default: diamond_output or mmseqs_output depending on method)
- `-t, --threads`: Number of threads (default: 4)
- `-m, --method`: Profiling method - 'diamond' or 'mmseqs2' (default: diamond)
- `-d, --database`: MMseqs2 database - 'modern' or 'ancient' (default: modern). 'ancient' requires `-m mmseqs2`
- `--diamond-db`: Custom DIAMOND database path (optional, for diamond method)
- `--mmseqs-db`: Custom MMseqs2 database path (optional, for mmseqs2 method)

---

### oxymetag predict
**Function:** Predicts oxygen levels from protein domain profiles.

**What it does:**
1. Reads the DIAMOND or MMseqs2 output files and selects the top hit per read based on bitscore
2. For MMseqs2 output: filters out reads whose top hit is a decoy Pfam (and, in ancient mode, PF17910)
3. Applies the identity, bitscore, and e-value cutoffs for the selected mode
4. Normalizes protein domain counts by gene length (reads per kilobase)
5. Calculates aerobic/anaerobic domain ratios for each sample  
6. Applies a trained GAM (Generalized Additive Model) to predict the oxygen level. Ancient mode uses its own GAM; modern and custom modes use the modern GAM. Ratios above the range of the training data are set to 100% (above 30.4 in ancient mode, above 35 in modern and custom modes)
7. Outputs a table with the sample ID, ratio, number of Pfams detected, and predicted oxygen level

**Input:** DIAMOND or MMseqs2 output directory from `profile` step  
**Output:** Tab-separated file with the predicted oxygen level for each sample

**Mode determines input type:**
- `-m modern`: Uses DIAMOND output (default input: diamond_output/)
- `-m ancient`: Uses MMseqs2 output (default input: mmseqs_output/)
- `-m custom`: Auto-detects DIAMOND or MMseqs2 files in the input directory (default input: diamond_output/)

**Arguments:**
- `-i, --input`: Directory with profiling output (default: diamond_output for modern and custom, mmseqs_output for ancient)
- `-o, --output`: Output file (default: oxymetag_predictions.tsv)
- `-t, --threads`: Accepted but not currently used; predict runs on a single thread
- `-m, --mode`: Filtering mode - 'modern', 'ancient', or 'custom' (default: modern)
- `--idcut`: Custom identity cutoff (for custom mode)
- `--bitcut`: Custom bitscore cutoff (for custom mode)  
- `--ecut`: Custom e-value cutoff (for custom mode)

## Filtering Modes

OxyMetaG includes two pre-configured filtering modes, optimized for modern and ancient DNA, and a custom mode. In any case, it is always recommended to try several different parameters (using -m custom) to check how sensitive the results are to the cutoffs.

### Modern DNA (default)
**Best for:** Modern environmental metagenomes  
**Method:** DIAMOND blastx  
**Filters:**
- Identity ≥ 60%
- Bitscore ≥ 50
- E-value < 0.001

**Usage:**
```bash
oxymetag profile -m diamond
oxymetag predict -m modern
```

### Ancient DNA
**Best for:** Archaeological samples, paleogenomic data, degraded environmental DNA  
**Method:** MMseqs2 with decoy Pfams  
**Filters:**
- Identity ≥ 86%
- Bitscore ≥ 50
- E-value < 0.001

**Note:** The ancient mode uses stricter identity cutoffs but employs 97 decoy Pfams to reduce false positives from damaged DNA. Reads matching decoys better than target Pfams are filtered out.

**Usage:**
```bash
oxymetag profile -m mmseqs2 --database ancient
oxymetag predict -m ancient
```

### Custom
**Best for:** Specialized applications or when you want to optimize parameters
- Specify your own `--idcut`, `--bitcut`, and `--ecut` values (all three are required)
- Auto-detects whether input is from DIAMOND or MMseqs2
- Always uses all 20 Pfams and the modern GAM, including for MMseqs2 input
- For MMseqs2 input, `--idcut` below 86 has no effect because the profile step only reports hits with at least 86% identity
- Useful for method development or unusual sample types

**Usage:**
```bash
oxymetag predict -i diamond_output -m custom --idcut 50 --bitcut 30 --ecut 0.01
```

## Output

The final output (`oxymetag_predictions.tsv`) contains:
- `SampleID`: Sample identifier extracted from filenames
- `ratio`: Aerobic/anaerobic domain ratio
- `aerobe_pfams`: Number of aerobic Pfam domains detected (13 target Pfams)
- `anaerobe_pfams`: Number of anaerobic Pfam domains detected (7 target Pfams, or 6 in ancient mode)
- `Oxygen_level`: **Predicted oxygen level (0-100%)**

`ratio` and `Oxygen_level` are `NA` if no aerobic or no anaerobic Pfams were detected in a sample.

## Biological Interpretation

The `Oxygen_level` value represents the predicted oxygen level of your sample, inferred from the oxygen preferences of its bacterial community, from 0% (completely anoxic) to 100% (completely oxic). It is not strictly the percentage of aerobic bacteria, because facultative taxa lead to intermediate values. As a general guide:

- **0-20%**: Predominantly anaerobic community (e.g., sediments, anoxic environments)
- **20-40%**: Mixed anaerobic community with some aerobic components
- **40-60%**: Balanced aerobic/anaerobic community
- **60-80%**: Predominantly aerobic community
- **80-100%**: Highly aerobic community (e.g., surface soils, oxic water)

## Citation

If you use OxyMetaG in your research, please cite:

```
Bueno de Mesquita, C.P., Stallard-Olivera, E., Fierer, N. Predicting oxygen 
levels in microbial habitats using a metagenome-based approach. mSystems 11, 
e00545-26 (2026). 
https://doi.org/10.1128/msystems.00545-26
```

### Additional citations

If you use the **extract** function, also cite Kraken2 and KrakenTools:
```
Lu, J., Rincon, N., Wood, D.E. et al. Metagenome analysis using the Kraken 
software suite. Nat Protoc 17, 2815–2839 (2022). 
https://doi.org/10.1038/s41596-022-00738-y
```

If you use the **profile** function with DIAMOND (`-m diamond`), also cite:
```
Buchfink, B., Xie, C. & Huson, D. Fast and sensitive protein alignment using 
DIAMOND. Nat Methods 12, 59–60 (2015). 
https://doi.org/10.1038/nmeth.3176
```

If you use the **profile** function with MMseqs2 (`-m mmseqs2`), also cite:
```
Steinegger, M., Söding, J. MMseqs2 enables sensitive protein sequence 
searching for the analysis of massive data sets. Nat Biotechnol 35, 
1026–1028 (2017). 
https://doi.org/10.1038/nbt.3988
```

## License

GPL-3.0 License

## Support

For questions, bug reports, or feature requests, please open an issue on GitHub:
https://github.com/cliffbueno/oxymetag/issues
