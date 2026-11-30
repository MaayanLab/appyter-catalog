if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("limma")
BiocManager::install("edgeR")
BiocManager::install("DESeq2")

# verify (fail the build if anything is missing)
for (p in c("limma", "edgeR", "DESeq2")) library(p, character.only = TRUE)
