library(tidyr)
library(dplyr)
library(pheatmap)

#Files are not available for public at the moment
infile <- "/Users/nikita/Desktop/Project_PRO-seq/KSHV_mTx_aggregated__groupsInRows_against_NT.txt"
outDir <- dirname(infile)

aggFile <- read.table(infile, header = TRUE)

conditions <- c("Herpes_30min", "Herpes_8h",
                "Herpes_24h", "Herpes_36h", "Herpes_72h")


#Choose one transcript per gene: the first one listed in the input file
aggFile_unique <- aggFile %>%
  distinct(geneName, .keep_all = TRUE)

#Keep only rows for the chosen transcripts and the selected timepoints
selected <- aggFile %>%
  semi_join(aggFile_unique,
            by = c("geneName", "chr", "start", "end", "strand")) %>%
  filter(condition %in% conditions)

#Genes whose chosen transcript is UpHC at one or more timepoints
upHC_genes <- selected %>%
  filter(Regulation == "UpHC") %>%
  distinct(geneName)

#One row per gene, one column per timepoint
aggFile_wide <- selected %>%
  filter(geneName %in% upHC_genes$geneName) %>%
  distinct(geneName, condition, .keep_all = TRUE) %>%
  select(geneName, condition, log2FC) %>%
  pivot_wider(names_from = condition, values_from = log2FC)

#Numeric matrix with gene names as row names, in time order
mat <- as.data.frame(aggFile_wide)
rownames(mat) <- mat$geneName
mat <- as.matrix(mat[, conditions])

#Keep only genes with finite values that vary across timepoints
keep <- apply(mat, 1, function(x) all(is.finite(x)) && sd(x) > 0)
message("Removing ", sum(!keep), " of ", nrow(mat), " genes")
mat <- mat[keep, , drop = FALSE]

#Row z-score used ONLY for clustering (groups genes by temporal pattern)
mat_z <- t(scale(t(mat)))

#Elbow plot, to support the choice of k
set.seed(123)
wss <- sapply(1:10, function(k)
  kmeans(mat_z, centers = k, nstart = 50, iter.max = 100)$tot.withinss)

png(file.path(outDir, "UpHC_elbow.png"),
    width = 6, height = 5, units = "in", res = 300)
plot(1:10, wss, type = "b",
     xlab = "k", ylab = "Within-cluster sum of squares",
     main = "(a) Elbow plot of upregulated genes")
dev.off()

#K-means clustering
n_clusters <- 4

set.seed(123)
km <- kmeans(mat_z, centers = n_clusters, nstart = 50, iter.max = 100)

ord <- order(km$cluster)

#Uses raw log2FC for plotting so colors show actual direction & size
mat_plot <- mat
colnames(mat_plot) <- sub("Herpes_", "", colnames(mat_plot))

#Check distribution of log2FC in the console to pick a good symmetric limit
message("log2FC 1st and 99th percentiles:")
print(round(quantile(mat_plot, c(0.01, 0.99)), 2))

limit <- 2.5

p <- pheatmap(
  mat_plot[ord, ],
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  gaps_row = head(cumsum(table(km$cluster)), -1),
  annotation_row = data.frame(Cluster = factor(km$cluster),
                              row.names = rownames(mat_plot)),
  color = colorRampPalette(rev(RColorBrewer::brewer.pal(n = 7, name = "RdYlBu")))(100),
  breaks = seq(-limit, limit, length.out = 101),
  show_rownames = FALSE,
  border_color = NA,
  angle_col = 0,
  main = "K-means clustering of upregulated genes",
  silent = TRUE
)

#Add margins: top, right, bottom, left
g <- gtable::gtable_add_padding(p$gtable,
                                grid::unit(c(2, 2, 2, 10), "mm"))

png(file.path(outDir, "UpHC_heatmap.png"),
    width = 7, height = 8, units = "in", res = 300)
grid::grid.draw(g)
dev.off()

#Table of genes and their clusters
gene_clusters <- data.frame(geneName = names(km$cluster),
                            cluster = km$cluster) %>%
  arrange(cluster, geneName)

write.csv(gene_clusters,
          file.path(outDir, "UpHC_gene_clusters.csv"),
          row.names = FALSE)

#One gene list per cluster, for pasting into web tools
cluster_list <- split(gene_clusters$geneName, gene_clusters$cluster)

for (i in names(cluster_list)) {
  writeLines(cluster_list[[i]],
             file.path(outDir, paste0("UpHC_cluster_", i, ".txt")))
}

#Background list for enrichment analysis
background_genes <- selected %>%
  filter(is.finite(log2FC)) %>%
  group_by(geneName) %>%
  summarise(n_timepoints = n_distinct(condition)) %>%
  filter(n_timepoints == length(conditions)) %>%
  pull(geneName)

writeLines(as.character(background_genes),
           file.path(outDir, "UpHC_background_genes.txt"))

