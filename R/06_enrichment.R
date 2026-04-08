library(clusterProfiler)
library(org.Hs.eg.db)

cat("FUNCTIONAL ENRICHMENT ANALYSIS\n")

hub <- read.csv("results/hub_genes_annotated.csv")

genes <- hub$symbol
genes <- genes[!is.na(genes)]

# Convert to Entrez IDs
gene_ids <- bitr(genes,
                 fromType="SYMBOL",
                 toType="ENTREZID",
                 OrgDb=org.Hs.eg.db)

# GO enrichment
ego <- enrichGO(gene         = gene_ids$ENTREZID,
                OrgDb        = org.Hs.eg.db,
                ont          = "BP",
                pAdjustMethod= "BH",
                pvalueCutoff = 0.05)

# KEGG enrichment
ekegg <- enrichKEGG(gene = gene_ids$ENTREZID,
                    organism = "hsa")

# Save
write.csv(as.data.frame(ego),
          "results/go_enrichment.csv")
write.csv(as.data.frame(ekegg),
          "results/kegg_enrichment.csv")

cat("Enrichment analysis complete\n")
