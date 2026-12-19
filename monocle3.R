library(monocle3)
library(Seurat)
library(dplyr)
library(data.table)
library(Matrix)
library(ggplot2)
library(tidyverse)
library(ggsci)
data <- readRDS("VenECs.rds")
MP1 <- read.table("/MP1.txt" , sep = "\t")
data@meta.data$MP1 <- MP1$V1
MP2 <- read.table("/MP2.txt" , sep = "\t")
data@meta.data$MP2 <- MP2$V1
MP3 <- read.table("MP3.txt" , sep = "\t")
data@meta.data$MP3 <- MP3$V1

count <- GetAssayData(data , assay = "RNA" , slot = "counts")
cell_metadata <- data@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(count) , row.names = rownames(count))
cds <- new_cell_data_set(count , cell_metadata = cell_metadata , gene_metadata = gene_annotation)

cds <- preprocess_cds(cds , method = "PCA")
# cds <- align_cds(cds , alignment_group = "orig.ident" , preprocess_method = "PCA")
cds <- reduce_dimension(cds , cores = 5 , reduction_method = "UMAP" , preprocess_method = "PCA")
int.embed <- Embeddings(data , reduction = "umap_harmony")
int.embed <- int.embed[rownames(cds@int_colData$reducedDims$UMAP),]
cds@int_colData$reducedDims$UMAP <- int.embed
plot_cells(cds , reduction_method = "UMAP" , color_cells_by = "subtype" , show_trajectory_graph = F)
cds <- cluster_cells(cds , k = 200) ## 150
cds <- learn_graph(cds , learn_graph_control = list(euclidean_distance_ratio = 0.2))
cds <- order_cells(cds)
saveRDS(cds , "cds.rds")
cds <- readRDS("cds.rds")

pdf("VenECs_pseudotime.pdf" , 6 , 5)
plot_cells(cds , color_cells_by = "pseudotime",
           show_trajectory_graph=T , label_cell_groups = F , label_leaves = F , label_branch_points = F , trajectory_graph_color = "black" , cell_size = 0)
dev.off()

data@meta.data$pseudotime <- cds@principal_graph_aux@listData[["UMAP"]][["pseudotime"]]
result_cytotrace2 <- readRDS("result_cytotrace2.rds")
data@meta.data$cytotrace2 <- result_cytotrace2$CytoTRACE2_Score

pdf("CytoTRACE2.pdf" , 5 , 5)
cytotrace_cols <- colorRampPalette(c("#220066", "#44AACC", "#AAEE66", "#FFCC33", "#FF8833", "#AA1111"))(100)
FeaturePlot(data  , features = "cytotrace2" , cols = cytotrace_cols , raster = F , order = F)
dev.off()
pdf("Monocle3.pdf" , 5 , 5)
pseudo_cols <- colorRampPalette(c("#3A0070", "#7A2090", "#C84080", "#F28050", "#FFE855"))(100)
FeaturePlot(data  , features = "pseudotime" , cols = pseudo_cols , raster = F)
dev.off()



# Track_genes <- graph_test(cds, neighbor_graph="principal_graph", cores=10)
# Track_genes <- read.table("Track_genes.txt")
# Track_genes_sig <- Track_genes %>% top_n(n=10, morans_I) %>%pull(gene_short_name) %>% as.character()
# p <- plot_genes_in_pseudotime(cds[Track_genes_sig,], color_cells_by="RNA_snn_res.0.22", min_expr=0.5, ncol = 2)
# p
pdf("MPs_AUCell_pseudotime.pdf" , 5 , 4)
ggplot(data@meta.data) + 
  geom_smooth(aes(x = pseudotime , y = MP1) , color = "#D6E6B8") + 
  geom_smooth(aes(x = pseudotime , y = MP2) , color = "#E6CFB8") + 
  geom_smooth(aes(x = pseudotime , y = MP3) , color = "#B8D2E6") + 
  theme_bw()
dev.off()

data@meta.data$NPM1 <- GetAssayData(data , slot = "data")[which(rownames(data) == "NPM1"),]
pdf("NPM1_pseudotime.pdf" , 4 , 4)
ggplot(data@meta.data) + 
  geom_smooth(aes(x = pseudotime , y = NPM1) , color = "#D6E6B8") + 
  theme_bw()
dev.off()
