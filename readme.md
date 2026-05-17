# GO Enrichment Analysis

BEE-102 assignment - finding genes with NRF1 binding motif in promoter regions and doing GO enrichment.

## Setup

Need miniforge with a conda environment:
```
mamba create -n go_enrichment python=3.12
mamba activate go_enrichment
mamba install bioconda::emboss bioconda::bedtools
mamba install bioconda::bioconductor-clusterprofiler bioconda::bioconductor-org.hs.eg.db
```

Also need:
- `human_gene_annotation.tsv` (from course data)
- `hg38.fa` and `hg38.chrom.sizes` (UCSC)

## Steps

### 1. Convert annotation to BED format
```bash
cat human_gene_annotation.tsv | python filter.py > filtered.tsv
cat filtered.tsv | python transform.py > hg38_tss.bed
```

### 2. Add chr prefix and extend promoters
```bash
awk 'BEGIN{FS="\t"; OFS="\t"} {$1 = "chr"$1; print $0}' hg38_tss.bed > hg38_tss_chr.bed
bedtools slop -i hg38_tss_chr.bed -g hg38.chrom.sizes -l 500 -r 0 -s > promoters.bed
```

### 3. Get promoter sequences
```bash
bedtools getfasta -fi hg38.fa -bed promoters.bed -fo promoters.fa -name
```

### 4. Search for NRF1 motif
```bash
dreg -sequence promoters.fa -pattern "GCGC..GCGC" -outfile motif_hits.txt
```

### 5. Extract gene list and run GO analysis
```bash
Rscript go_analysis.R
```

## Output
- CSV with enriched GO terms
- Dotplot PDF showing top enriched biological processes
