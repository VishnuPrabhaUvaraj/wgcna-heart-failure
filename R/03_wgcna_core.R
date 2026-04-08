# R/03_wgcna_core.R

library(WGCNA)
options(stringsAsFactors=FALSE)
allowWGCNAThreads(nThreads=4)

# Header
cat(paste(rep("=",50), collapse=""), "\n")
cat("WGCNA CORE ANALYSIS\n")
cat(paste(rep("=",50), collapse=""), "\n")

# Create folders
dir.create("figures", showWarnings=FALSE)
dir.create("results", showWarnings=FALSE)

# ── Load preprocessed data ───────────────────────
data    <- readRDS("data/processed/preprocessed.rds")
expr    <- t(data$expr)   # IMPORTANT: samples as rows
pdata   <- data$pdata

cat("Expression matrix:", dim(expr), "\n")

# ── Step 1: Soft-threshold selection ─────────────
cat("\nStep 1: Choosing soft-thresholding power...\n")

powers <- c(1:20)

sft <- pickSoftThreshold(
    expr,
    powerVector = powers,
    verbose = 5,
    networkType = "signed"
)

# Plot
png("figures/soft_threshold.png", width=1200, height=600)
par(mfrow=c(1,2))

# Scale-free topology
plot(sft$fitIndices[,1],
     -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
     xlab="Soft Threshold (power)",
     ylab="Scale Free Topology Model Fit (R^2)",
     main="Scale independence",
     type="n")

text(sft$fitIndices[,1],
     -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
     labels=powers, col="red")

abline(h=0.85, col="red")

# Mean connectivity
plot(sft$fitIndices[,1],
     sft$fitIndices[,5],
     xlab="Soft Threshold (power)",
     ylab="Mean Connectivity",
     main="Mean connectivity",
     type="n")

text(sft$fitIndices[,1],
     sft$fitIndices[,5],
     labels=powers, col="red")

dev.off()

cat("Saved: figures/soft_threshold.png\n")

# Select power
softPower <- sft$powerEstimate
if (is.na(softPower)) softPower <- 9

cat("Selected soft power:", softPower, "\n")

# ── Step 2: Network construction ─────────────────
cat("\nStep 2: Building co-expression network...\n")
cat("This may take 10–30 minutes...\n")

net <- blockwiseModules(
    expr,
    power = softPower,
    networkType = "signed",
    TOMType = "signed",
    minModuleSize = 30,
    mergeCutHeight = 0.25,
    numericLabels = TRUE,
    pamRespectsDendro = FALSE,
    saveTOMs = TRUE,
    saveTOMFileBase = "data/processed/TOM",
    verbose = 3,
    maxBlockSize = 5000
)

cat("\nModule summary:\n")
cat("Number of modules:",
    length(unique(net$colors)) - 1, "\n")

print(table(net$colors))

# ── Step 3: Module dendrogram ────────────────────
moduleColors <- labels2colors(net$colors)

png("figures/module_dendrogram.png", width=1200, height=800)

plotDendroAndColors(
    net$dendrograms[[1]],
    moduleColors[net$blockGenes[[1]]],
    "Module colors",
    dendroLabels = FALSE,
    hang = 0.03,
    addGuide = TRUE,
    guideHang = 0.05,
    main = "Gene dendrogram and module colors"
)

dev.off()

cat("Saved: figures/module_dendrogram.png\n")

# ── Step 4: Save results ─────────────────────────
module_df <- data.frame(
    gene = colnames(expr),
    module_num = net$colors,
    module_color = moduleColors
)

write.csv(module_df,
          "results/gene_modules.csv",
          row.names=FALSE)

saveRDS(net, "results/wgcna_network.rds")

saveRDS(list(
    softPower = softPower,
    moduleColors = moduleColors,
    expr = expr,
    pdata = pdata
), "results/wgcna_data.rds")

cat("\nModules saved to results/gene_modules.csv\n")
cat("WGCNA core analysis complete!\n")
