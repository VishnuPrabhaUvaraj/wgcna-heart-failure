# R/04_module_trait.R

library(WGCNA)
library(ggplot2)

cat("MODULE-TRAIT CORRELATION ANALYSIS\n")

# ── Load data ───────────────────────────────────
data         <- readRDS("results/wgcna_data.rds")
net          <- readRDS("results/wgcna_network.rds")

expr         <- data$expr        # samples x genes
pdata        <- data$pdata
moduleColors <- data$moduleColors

# Align samples (safety)
common_samples <- intersect(rownames(expr), rownames(pdata))
expr  <- expr[common_samples, ]
pdata <- pdata[common_samples, ]

cat("Expression matrix:", dim(expr), "\n")

# ── Step 1: Module eigengenes ───────────────────
MEs <- moduleEigengenes(expr, moduleColors)$eigengenes
MEs <- orderMEs(MEs)

cat("Module eigengenes computed:", ncol(MEs), "\n")

# ── Step 2: Trait matrix ────────────────────────
pdata$HF_status <- as.numeric(pdata$group == "HeartFailure")

trait_cols <- c("HF_status")

# Add numeric traits (robust)
for (col in colnames(pdata)) {
    vals <- suppressWarnings(as.numeric(pdata[, col]))
    
    if (sum(!is.na(vals)) > nrow(expr) * 0.5) {
        pdata[, col] <- vals
        
        if (!col %in% c("HF_status", "geo_accession")) {
            trait_cols <- c(trait_cols, col)
        }
    }
}

trait_cols <- unique(trait_cols)
traits <- pdata[, trait_cols, drop=FALSE]

cat("Traits used:\n")
print(trait_cols)

# ── Step 3: Correlation ─────────────────────────
nSamples <- nrow(expr)

moduleTraitCor <- cor(MEs, traits, use="p")
moduleTraitPvalue <- corPvalueStudent(
    moduleTraitCor, nSamples)

cat("\nModule-trait correlations computed\n")

# ── Step 4: Heatmap ─────────────────────────────
dir.create("figures", showWarnings=FALSE)

png("figures/module_trait_heatmap.png",
    width=max(800, ncol(traits)*200),
    height=max(800, nrow(moduleTraitCor)*40))

textMatrix <- paste(
    signif(moduleTraitCor, 2), "\n(",
    signif(moduleTraitPvalue, 1), ")",
    sep="")
dim(textMatrix) <- dim(moduleTraitCor)

par(mar=c(6,8.5,3,3))

labeledHeatmap(
    Matrix = moduleTraitCor,
    xLabels = colnames(traits),
    yLabels = names(MEs),
    ySymbols = names(MEs),
    colorLabels = FALSE,
    colors = blueWhiteRed(50),
    textMatrix = textMatrix,
    setStdMargins = FALSE,
    cex.text = 0.5,
    zlim = c(-1,1),
    main = "Module-trait relationships"
)

dev.off()

cat("Saved: figures/module_trait_heatmap.png\n")

# ── Step 5: Significant modules ──────────────────
sig_modules <- data.frame(
    module  = rownames(moduleTraitCor),
    cor_HF  = moduleTraitCor[, "HF_status"],
    pval_HF = moduleTraitPvalue[, "HF_status"]
)

sig_modules <- sig_modules[
    order(abs(sig_modules$cor_HF), decreasing=TRUE), ]

sig_modules$significant <- sig_modules$pval_HF < 0.05

cat("\nTop 5 modules correlated with Heart Failure:\n")
print(head(sig_modules, 5))

# Save results
dir.create("results", showWarnings=FALSE)

write.csv(sig_modules,
          "results/module_trait_correlations.csv",
          row.names=FALSE)

# Extract top module
top_module <- sub("ME", "", sig_modules$module[1])

cat("\nTop module:", top_module, "\n")

saveRDS(list(
    MEs = MEs,
    traits = traits,
    sig_modules = sig_modules,
    top_module = top_module
), "results/module_trait_data.rds")

cat("Module-trait analysis complete!\n")
