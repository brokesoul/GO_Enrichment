library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)

# Read gene symbols from file
gene_list <- readLines("nrf1_genes.txt")
gene_list <- gene_list[gene_list != "" & !is.na(gene_list)]

cat("Total genes loaded:", length(gene_list), "\n")

# Convert gene symbols into Entrez identifiers
mapped_ids <- bitr(
  gene_list,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

cat("Successfully mapped:", nrow(mapped_ids), "genes\n")

# Perform GO enrichment analysis (Biological Process)
go_data <- enrichGO(
  gene = mapped_ids$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

cat("Enriched GO terms found:", nrow(as.data.frame(go_data)), "\n")

# Export enrichment table
write.csv(as.data.frame(go_data), "go_results.csv", row.names = FALSE)
cat("Saved: go_results.csv\n")

# Generate dotplot
png(
  filename = "go_dotplot.png",
  width = 1400,
  height = 900,
  res = 130
)
print(
  dotplot(
    go_data,
    showCategory = 20,
    title = "GO Biological Process — NRF1 Target Genes"
  )
)
dev.off()
cat("Saved: go_dotplot.png\n")

# Generate barplot
png(
  filename = "go_barplot.png",
  width = 1400,
  height = 900,
  res = 130
)
print(
  barplot(
    go_data,
    showCategory = 20,
    title = "GO Enrichment — NRF1 Target Genes"
  )
)
dev.off()
cat("Saved: go_barplot.png\n")

# Create gene-concept interaction network
png(
  filename = "go_cnetplot.png",
  width = 1600,
  height = 1200,
  res = 130
)
print(cnetplot(go_data, showCategory = 10))
dev.off()
cat("Saved: go_cnetplot.png\n")

cat("\n✓ Analysis completed successfully!\n")