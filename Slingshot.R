library(slingshot)
library(Seurat)
library(devtools)
library(cowplot)
library(ggplot2)
library(Matrix)
library(dplyr)
library(tradeSeq)
library(RColorBrewer)
library(DelayedMatrixStats)
library(scales)
library(paletteer) 
library(viridis)
library(patchwork)
data <- readRDS("VenECs.rds")
sce <- as.SingleCellExperiment(data)

sce <- slingshot(data = sce , 
                 clusterLabels = "RNA_snn_res.0.22" , 
                 reducedDim = "UMAP_HARMONY" , 
                 start.clus = "0")
colnames(colData(sce))

sds <- SlingshotDataSet(sce)
print(sds)

colors <- colorRampPalette(brewer.pal(11, "Spectral"))(100)
plotcol <- colors[cut(sce$slingPseudotime_1, breaks = 100)]
# 伪时间为NA的细胞（不在主轨迹上）设为灰色
plotcol[is.na(plotcol)] <- "lightgrey"
pdf("Slingshot.pdf" , 5 , 6)
plot(
  reducedDims(sce)$UMAP_HARMONY,
  col = plotcol,
  pch = 16, 
  cex = 0.3
)
# 叠加轨迹线
lines(SlingshotDataSet(sce), lwd = 2, col = brewer.pal(9, "Set1"))
# 图例
legend(
  "right",
  legend = c("Lineage1" , "Lineage2"),
  col = unique(brewer.pal(6, "Set1")),
  inset = 0.8,
  pch = 16
)
dev.off()

