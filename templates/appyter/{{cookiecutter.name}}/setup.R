# R packages, installed when the image is built (see Dockerfile)
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(ask = FALSE)

# e.g.
# BiocManager::install(c("limma", "edgeR"), ask = FALSE)
