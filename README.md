# Gene Ontology (GO) Enrichment Analysis

## Objective

The goal of this project is to map genes to their biological functions to determine which specific genes are regulated by the NRF1 transcription factor.

This is achieved by:

1. Checking whether the **NRF1 binding motif** exists within gene promoter regions.
2. Performing a **Gene Ontology (GO) enrichment analysis** on the identified target genes.

---

# 1. Environment Setup

To isolate the bioinformatics tools and dependencies, we use a Conda virtual environment.

## Clone the Repository

```bash
git clone https://github.com/satyanarayan-rao/CBB-Projects
cd CBB-Projects/gene_ontology
```

## Create and Activate Conda Environment

```bash
conda create -n go_enrichment python=3.12
conda activate go_enrichment
```

## Install Required Tools

```bash
conda install -c bioconda emboss bedtools
```

Required packages:

- **EMBOSS** → motif searching (`dreg`)
- **BEDTools** → genomic interval processing

---

# 2. Data Acquisition & Extraction

Download the required human genome datasets and chromosome size information.

> The chromosome sizes file is essential to prevent coordinate underflow errors during promoter region expansion.

## Download Files

```bash
wget https://hgdownload.soe.ucsc.edu/goldenpath/hg38/bigZips/hg38.chrom.sizes

wget https://hgdownload.soe.ucsc.edu/goldenpath/hg38/bigZips/hg38.fa.gz
```

## Extract Datasets

```bash
gunzip hg38.fa.gz
gunzip human_gene_annotation.tsv.gz
```

---

# 3. Task 1: Data Preprocessing & Formatting

The raw annotation dataset contains:

- Non-standard chromosomes
- Unformatted coordinate data

To process the large dataset efficiently without exhausting system memory, we use **stdin streaming pipelines** with custom Python scripts.

---

## Step 1: Create `filter.py`

This script removes unwanted chromosomes and retains only:

- Chromosomes `1–22`
- `X`
- `Y`

```python
# filter.py

import sys

valid_chromosomes = {f"chr{i}" for i in range(1, 23)}
valid_chromosomes.update(["chrX", "chrY"])

for line in sys.stdin:
    cols = line.strip().split("\t")

    if cols[0] in valid_chromosomes:
        print(line.strip())
```

---

## Step 2: Create `transform.py`

This script converts the TSV annotation format into standard BED format.

```python
# transform.py

import sys

for line in sys.stdin:
    cols = line.strip().split("\t")

    chrom = cols[0]
    start = cols[1]
    end = cols[2]
    gene = cols[3]
    strand = cols[4]

    print(f"{chrom}\t{start}\t{end}\t{gene}\t0\t{strand}")
```

---

## Step 3: Execute the Streaming Pipeline

### Filter Invalid Chromosomes

```bash
cat human_gene_annotation.tsv | python filter.py > filtered.tsv
```

### Convert to BED Format

```bash
cat filtered.tsv | python transform.py > output.bed
```

---

# 4. Task 2: Promoter Extraction & Motif Search

Transcription factors typically bind upstream of genes.

To identify promoter regions:

- Extend gene coordinates **500 bases upstream**
- Perform strand-aware shifting

---

## Step 1: Generate Promoter Regions

```bash
bedtools slop \
    -l 500 \
    -r 0 \
    -s \
    -g hg38.chrom.sizes \
    < output.bed > promoters.bed
```

### Explanation

| Option | Meaning |
|---|---|
| `-l 500` | Extend 500 bases to the left |
| `-r 0` | No extension to the right |
| `-s` | Strand-aware processing |
| `-g` | Chromosome size reference |

---

## Step 2: Extract Promoter DNA Sequences

Extract FASTA sequences corresponding to promoter coordinates.

```bash
bedtools getfasta \
    -fi hg38.fa \
    -bed promoters.bed \
    -fo promoterSeq.fa \
    -name
```

### Output

`promoterSeq.fa` contains promoter DNA sequences in FASTA format.

---

## Step 3: Search for NRF1 Binding Motif

Use **DREG** from the EMBOSS suite to scan promoter sequences for the NRF1 motif:

```text
GCGC..GCGC
```

Run motif search:

```bash
dreg \
    -sequence promoterSeq.fa \
    -pattern "GCGC..GCGC" \
    -outfile dreg_hits.txt
```

---

# Final Output

The generated file:

```text
dreg_hits.txt
```

contains the list of promoter regions (and associated genes) containing the NRF1 binding motif.

These genes can now be used for downstream:

- Gene Ontology (GO) enrichment analysis
- Functional annotation
- Regulatory pathway analysis

---

# Workflow Summary

```text
Raw Annotation TSV
        ↓
filter.py
        ↓
transform.py
        ↓
output.bed
        ↓
bedtools slop
        ↓
promoters.bed
        ↓
bedtools getfasta
        ↓
promoterSeq.fa
        ↓
dreg motif search
        ↓
dreg_hits.txt
        ↓
GO Enrichment Analysis
```