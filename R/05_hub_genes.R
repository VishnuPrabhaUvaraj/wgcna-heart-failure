# R/05_hub_genes.R
library(WGCNA)
library(GEOquery)

options(stringsAsFactors = FALSE)

cat("HUB GENE IDENTIFICATION (FINAL)\n")

# ── Load data ─────────────────────────────────────
data    <- readRDS("results/wgcna_data.rds")
mt_data <- readRDS("results/module_trait_data.rds")

expr    <- data$expr
MEs     <- mt_data$MEs
traits  <- mt_data$traits
moduleColors <- data$moduleColors

# ── Get top modules (SAFE) ─────────────────────────
top_modules <- mt_data$top_modules

if (is.null(top_modules) || length(top_modules) == 0) {
    cat("WARNING: top_modules missing → using fallback\n")
    top_modules <- c("greenyellow", "red", "purple")
}

cat("Top modules:", top_modules, "\n")

nSamples <- nrow(expr)

# ── Compute Module Membership (MM) ────────────────
modNames <- substring(names(MEs), 3)

geneModuleMembership <- as.data.frame(
    cor(expr, MEs, use = "p")
)

names(geneModuleMembership) <-
    paste("MM", modNames, sep = "")

# ── Compute Gene Significance (GS) ────────────────
GS_HF <- as.numeric(
    cor(expr, traits$HF_status, use = "p")
)

# ── Identify Hub Genes ────────────────────────────
all_hubs <- data.frame()

for (mod in top_modules) {

    cat("\nProcessing module:", mod, "\n")

    inModule  <- (moduleColors == mod)
    modGenes  <- colnames(expr)[inModule]
    modMM_col <- paste("MM", mod, sep = "")

    if (!(modMM_col %in% names(geneModuleMembership))) {
        cat("Skipping module:", mod, "(not found in MM)\n")
        next
    }

    hub_df <- data.frame(
        gene   = modGenes,
        MM     = geneModuleMembership[inModule, modMM_col],
        GS_HF  = GS_HF[inModule],
        module = mod
    )

    hub_df <- hub_df[complete.cases(hub_df), ]

    # ✅ BALANCED FILTER (important)
    hub_genes <- hub_df[
        abs(hub_df$MM) > 0.7 &
        abs(hub_df$GS_HF) > 0.2, ]

    cat("Hub genes found:", nrow(hub_genes), "\n")

    all_hubs <- rbind(all_hubs, hub_genes)
}

cat("\nTotal hub genes:", nrow(all_hubs), "\n")

# ── Annotation (ROBUST) ───────────────────────────
cat("\nMapping probe IDs to gene symbols...\n")

gpl <- getGEO("GPL11532", AnnotGPL = TRUE)
gpl_table <- Table(gpl)

# detect ID column
id_col <- "ID"
if (!id_col %in% colnames(gpl_table)) {
    id_col <- colnames(gpl_table)[1]
}

# detect symbol column
symbol_col <- grep("symbol", colnames(gpl_table),
                   ignore.case = TRUE, value = TRUE)[1]

if (is.na(symbol_col)) {
    stop("Gene symbol column not found in GPL")
}

annot <- gpl_table[, c(id_col, symbol_col)]
colnames(annot) <- c("gene", "symbol")

# merge
hub_annot <- merge(all_hubs, annot, by = "gene", all.x = TRUE)

# clean symbols
hub_annot$symbol <- sapply(
    strsplit(as.character(hub_annot$symbol), "///"),
    `[`, 1
)

# remove NA / empty
hub_annot <- hub_annot[
    !is.na(hub_annot$symbol) &
    hub_annot$symbol != "", ]

cat("Annotated hub genes:", nrow(hub_annot), "\n")

# ── Save outputs ──────────────────────────────────
write.csv(all_hubs,
          "results/hub_genes_refined.csv",
          row.names = FALSE)

write.csv(hub_annot,
          "results/hub_genes_annotated.csv",
          row.names = FALSE)

cat("Saved: results/hub_genes_refined.csv\n")
cat("Saved: results/hub_genes_annotated.csv\n")

# ── Plot ──────────────────────────────────────────
png("figures/mm_gs_scatter_refined.png",
    width = 800, height = 700)

plot(hub_annot$MM, hub_annot$GS_HF,
     xlab = "Module Membership (MM)",
     ylab = "Gene Significance (HF)",
     main = "Hub Genes (Refined)",
     pch = 16, col = "darkred")

abline(v = 0.7, col = "blue", lty = 2)
abline(h = 0.2, col = "green", lty = 2)

# label top 10
top_n <- min(10, nrow(hub_annot))
text(hub_annot$MM[1:top_n],
     hub_annot$GS_HF[1:top_n],
     labels = hub_annot$symbol[1:top_n],
     cex = 0.7, pos = 3)

dev.off()

cat("Saved: figures/mm_gs_scatter_refined.png\n")
cat("Hub gene analysis complete!\n")
