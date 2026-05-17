# Gene Ontology (GO) Enrichment Analysis

## Objective

This project identifies genes regulated by the NRF1 transcription factor by:

1. Searching promoter regions for the NRF1 motif (`GCGC..GCGC`)
2. Extracting target genes
3. Performing GO enrichment analysis

---

# 1. Environment Setup

## Clone Repository

```bash
git clone https://github.com/satyanarayan-rao/CBB-Projects
cd CBB-Projects/gene_ontology
```

## Create Environment & Install Tools

```bash
conda create -n go_enrichment python=3.12
conda activate go_enrichment

conda install -c conda-forge -c bioconda \
bedtools emboss r-base \
bioconductor-clusterprofiler \
bioconductor-org.hs.eg.db
```

---

# 2. Download & Extract Data

## Download Files

```bash
wget https://hgdownload.soe.ucsc.edu/goldenpath/hg38/bigZips/hg38.chrom.sizes

wget https://hgdownload.soe.ucsc.edu/goldenpath/hg38/bigZips/hg38.fa.gz
```

> Ensure `human_gene_annotation.tsv.gz` is present.

## Extract Files

```bash
gunzip hg38.fa.gz
gunzip human_gene_annotation.tsv.gz
```

---

# 3. Data Preprocessing

## `filter.py`

```python
import sys

valid={f"chr{i}" for i in range(1,23)}|{"chrX","chrY"}

for line in sys.stdin:
    if line.split("\t")[0] in valid:
        print(line.strip())
```

---

## `transform.py`

```python
import sys

for line in sys.stdin:
    c=line.strip().split("\t")
    print(f"{c[0]}\t{c[1]}\t{c[2]}\t{c[3]}\t0\t{c[4]}")
```

---

## Run Pipeline

```bash
cat human_gene_annotation.tsv | python filter.py > filtered.tsv

cat filtered.tsv | python transform.py > output.bed
```

---

# 4. Promoter Extraction

## Generate Promoters

```bash
bedtools slop -l 500 -r 0 -s -g hg38.chrom.sizes \
< output.bed > promoters.bed
```

## Extract FASTA Sequences

```bash
bedtools getfasta -fi hg38.fa \
-bed promoters.bed \
-fo promoterSeq.fa -name
```

---

# 5. Motif Search & Gene Extraction

## `find_NRF1.py`

```python
import re

motif=re.compile(r"GCGC[ACGT]{2}GCGC",re.I)
genes=set()

with open("promoterSeq.fa") as f:
    for line in f:
        line=line.strip()

        if line.startswith(">"):
            try:g=line.split("|")[1].split("::")[0]
            except:g=None

        elif g and motif.search(line):
            genes.add(g)

with open("NRF1_target_genes.txt","w") as o:
    o.write("\n".join(sorted(genes)))

print("Found",len(genes),"genes")
```

---

## Run Script

```bash
python find_NRF1.py
```

---

# 6. GO Enrichment Analysis

## `go_enrichment.R`

```r
library(clusterProfiler)
library(org.Hs.eg.db)

g=read.table("NRF1_target_genes.txt",
header=F,stringsAsFactors=F)$V1

ego=enrichGO(
gene=g,
OrgDb=org.Hs.eg.db,
keyType="SYMBOL",
ont="BP",
pAdjustMethod="BH",
qvalueCutoff=0.01
)

write.csv(as.data.frame(ego),
"GO_annotation_results.csv")

pdf("dotplot.pdf",8,8)
print(dotplot(ego,showCategory=20))
dev.off()

pdf("barplot.pdf",8,8)
print(barplot(ego,showCategory=20))
dev.off()
```

---

## Run GO Analysis

```bash
Rscript go_enrichment.R
```

---

# Final Output

| File | Description |
|---|---|
| `NRF1_target_genes.txt` | NRF1 regulated genes |
| `GO_annotation_results.csv` | GO enrichment results |
| `dotplot.pdf` | Dotplot visualization |
| `barplot.pdf` | Barplot visualization |
| `cinetplot.pdf` | cinetplot visualization |

---

# Workflow Summary

```text
TSV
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
find_NRF1.py
 ↓
NRF1_target_genes.txt
 ↓
go_enrichment.R
 ↓
dotplot.pdf & barplot.pdf & cnetplot.pdf
```