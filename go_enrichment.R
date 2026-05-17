# Libraries ONLY. Conda handles our installations now.
library(clusterProfiler)
library(org.Hs.eg.db)

cat("Reading gene list...\n")
genes_df = read.table("NRF1_target_genes.txt", header = FALSE, stringsAsFactors = FALSE)
genes = genes_df$V1

# Ensure we don't pass any empty strings
genes = genes[genes != ""]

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
pdf("dotplot.pdf", height = 8, width = 8)
print(dotplot(ego, showCategory = 20, font.size = 6, title = "GO Biological Process - NRF1 Target Genes"))
dev.off()

pdf("barplot.pdf", height = 8, width = 8)
print(barplot(ego, showCategory = 20, font.size = 6, title = "GO Enrichment - NRF1 Target Genes"))
dev.off()

cat("Analysis complete! Check dotplot.pdf and barplot.pdf\n")