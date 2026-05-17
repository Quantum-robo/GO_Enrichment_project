library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot) # Required for the cnetplot

cat("Reading gene list...\n")
genes_df = read.table("NRF1_target_genes.txt", header = FALSE, stringsAsFactors = FALSE)
genes = genes_df$V1
genes = genes[genes != ""] # Remove any empty strings

cat("Found", length(genes), "genes. Running enrichment analysis...\n")

ego <- enrichGO(gene         = genes,
                OrgDb        = org.Hs.eg.db,
                keyType      = "SYMBOL",
                ont          = "BP",
                pAdjustMethod = "BH",
                qvalueCutoff = 0.01)

write.csv(as.data.frame(ego), "GO_annotation_results.csv")
cat("Results saved to GO_annotation_results.csv\n")

cat("Generating plots...\n")

# 1. Dotplot
pdf("dotplot.pdf", height = 8, width = 8)
print(dotplot(ego, showCategory = 20, font.size = 6, title = "GO Biological Process - NRF1 Target Genes"))
dev.off()

# 2. Barplot
pdf("barplot.pdf", height = 8, width = 8)
print(barplot(ego, showCategory = 20, font.size = 6, title = "GO Enrichment - NRF1 Target Genes"))
dev.off()

# 3. Cnetplot (The network plot!)
# We make the height and width larger (12x16) because these network plots need lots of room for the gene names.
pdf("cnetplot.pdf", height = 12, width = 16) 
print(cnetplot(ego, showCategory = 5))
dev.off()

cat("Analysis complete! Check dotplot.pdf, barplot.pdf, and cnetplot.pdf\n")