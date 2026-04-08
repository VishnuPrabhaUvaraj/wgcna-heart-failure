# R/02_preprocessing.R

library(limma)
library(WGCNA)

cat(paste(rep("=",50), collapse=""), "\n")
cat("PREPROCESSING\n")

# Load data
expr   <- read.csv("data/raw/expression_raw.csv", row.names=1)
pdata  <- read.csv("data/raw/clinical_raw.csv", row.names=1)

cat("Raw expression:", dim(expr), "\n")

# ── Align samples (CRITICAL) ─────────────────────
common_samples <- intersect(colnames(expr), rownames(pdata))
expr  <- expr[, common_samples]
pdata <- pdata[common_samples, ]


status_col <- grep("heart.*fail",
                   colnames(pdata),
                   ignore.case=TRUE,
                   value=TRUE)[1]

cat("Detected status column:", status_col, "\n")

cat("Unique values:\n")
print(table(pdata[, status_col]))

pdata$group <- ifelse(
    tolower(pdata[, status_col]) == "yes",
    "HeartFailure",
    "Normal"
)

cat("Group distribution:\n")
print(table(pdata$group))
# ── Step 2: Remove low-expression genes ──────────
expr_mat <- as.matrix(expr)
keep      <- rowMeans(expr_mat) > log2(10)
expr_filt <- expr_mat[keep, ]

cat("After expression filter:", dim(expr_filt), "\n")

# ── Step 3: Normalisation ────────────────────────
if (max(expr_filt) > 30) {
    cat("Log2 transforming...\n")
    expr_filt <- log2(expr_filt + 1)
}

expr_norm <- normalizeBetweenArrays(expr_filt, method="quantile")

cat("After normalisation:", dim(expr_norm), "\n")

# ── Step 4: Outlier detection ────────────────────
cat("Checking for outlier samples...\n")

sampleTree <- hclust(dist(t(expr_norm)), method="average")

png("figures/sample_clustering.png", width=1200, height=600)
plot(sampleTree, main="Sample clustering", sub="", xlab="")
abline(h=200, col="red")
dev.off()

cat("Saved: figures/sample_clustering.png\n")

cutHeight  <- 200
clust      <- cutreeStatic(sampleTree, cutHeight=cutHeight, minSize=10)
keepSamples <- (clust==1)

expr_clean  <- expr_norm[, keepSamples]
pdata_clean <- pdata[keepSamples, ]

cat("Samples after outlier removal:", ncol(expr_clean), "\n")

# ── Step 5: Select top variable genes ────────────
gene_var   <- apply(expr_clean, 1, var)
top_genes  <- names(sort(gene_var, decreasing=TRUE))[1:5000]

expr_final <- expr_clean[top_genes, ]

cat("Top variable genes selected:", nrow(expr_final), "\n")

# ── Step 6: Save ─────────────────────────────────
dir.create("data/processed", recursive=TRUE, showWarnings=FALSE)

write.csv(expr_final, "data/processed/expression_processed.csv")
write.csv(pdata_clean, "data/processed/clinical_processed.csv")

saveRDS(list(expr=expr_final, pdata=pdata_clean),
        "data/processed/preprocessed.rds")

cat("\nSaved processed data\n")
cat("Final expression:", dim(expr_final), "\n")
cat("Preprocessing complete!\n")
