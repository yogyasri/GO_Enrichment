# ==========================================
# GO Enrichment Analysis Script
# ==========================================
# Usage: Rscript go_analysis.R
# Requires: clusterProfiler, org.Hs.eg.db (install via Conda)

# 1. Load the libraries safely
if (!requireNamespace("clusterProfiler", quietly = TRUE) || 
    !requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop("Missing required R packages. Please ensure your Conda environment is set up correctly.")
}

library(clusterProfiler)
library(org.Hs.eg.db)

# ==========================================
# 2. Read the target gene list
# ==========================================
gene_file <- "hg38_GCGC_target_genes.tsv"

if (!file.exists(gene_file)) {
    stop(paste("Error: Input file", gene_file, "not found in the current directory!"))
}

genes <- read.table(gene_file, sep = "\t", header = FALSE, stringsAsFactors = FALSE)$V1
cat("Loaded", length(genes), "genes for analysis.\n")

# ==========================================
# 3. Perform GO Enrichment Analysis (BP)
# ==========================================
cat("Running GO Enrichment Analysis...\n")
ego <- enrichGO(gene          = genes,
                OrgDb         = org.Hs.eg.db,
                keyType       = "SYMBOL", 
                ont           = "BP",     
                pAdjustMethod = "BH",     
                qvalueCutoff  = 0.01)

# ==========================================
# 4. Save results and generate plot
# ==========================================
if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
    warning("No significantly enriched GO terms found with the current thresholds.")
    write.csv(data.frame(Message="No significant results"), "hg38_GCGC_GO_results.csv")
} else {
    # Save the CSV
    write.csv(as.data.frame(ego), "hg38_GCGC_GO_results.csv")
    cat("Results saved to 'hg38_GCGC_GO_results.csv'.\n")

    # Generate the PDF Plot
    pdf("hg38_GCGC_GO_dotplot.pdf", height = 8, width = 8)
    print(dotplot(ego, showCategory = 20, font.size = 6))
    dev.off()
    cat("Plot saved to 'hg38_GCGC_GO_dotplot.pdf'.\n")
}
