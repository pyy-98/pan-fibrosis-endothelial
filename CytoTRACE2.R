library(CytoTRACE2)
library(ggplot2)
library(Seurat)
data <- readRDS("Endothelial_subtype.rds")
Idents(data) <- data@meta.data$Cell_type
data <- subset(data , idents = "VenECs")

count <- as.data.frame(GetAssayData(data , slot = "count"))
count <- count[rowSums(count > 0) >= 10,]
result_cytotrace2 <- cytotrace2(count , is_seurat = F , slot_type = "counts" , species = "human")

plot_data <- data.frame(Cell = rownames(result_cytotrace2) , 
                        CytoTRACE = result_cytotrace2$CytoTRACE2_Score , 
                        CellType = data@meta.data$subtype)
pdf("cytoTRACE2_boxplot.pdf" , 7 , 5)
ggplot(plot_data, aes(x = CellType, y = CytoTRACE, fill = CellType)) +
  geom_boxplot() +
  theme_classic() +
  labs(x = "Cell Type", y = "CytoTRACE Score")
dev.off()

data@meta.data$cytoTRACE_score <- result_cytotrace2$CytoTRACE2_Score
# DimPlot(data , reduction = "umap" , group.by = "subtype" , label = T) + 
#   FeaturePlot(data , features = "cytoTRACE_score" , cols = c("grey" , "red")) + ggtitle("CytoTRACE Scores on umap")



