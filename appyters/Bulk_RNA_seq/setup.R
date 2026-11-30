if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(ask = FALSE)

BiocManager::install("limma")

install.packages('locfit')
BiocManager::install("edgeR")

BiocManager::install("DESeq2")

install.packages("statmod")

# verify
library(limma)
library(edgeR)
library(DESeq2)
