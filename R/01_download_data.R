# R/01_download_data.R

library(GEOquery)
library(limma)

cat("Downloading GSE57338 - Heart Failure dataset\n")
cat("313 samples: 177 HF + 136 normal\n")

# Download GEO dataset
gse <- getGEO("GSE57338",
              GSEMatrix = TRUE,
              getGPL = FALSE)

# Extract data
eset <- gse[[1]]
expr  <- exprs(eset)
pdata <- pData(eset)

cat("Expression matrix:", dim(expr), "\n")
cat("Samples:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")

# Show clinical columns
cat("\nAvailable clinical columns:\n")
print(colnames(pdata))

# Create directory
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)

# Save files
write.csv(expr, "data/raw/expression_raw.csv")
write.csv(pdata, "data/raw/clinical_raw.csv")

cat("\nSaved expression_raw.csv\n")
cat("Saved clinical_raw.csv\n")
cat("Download complete!\n")
