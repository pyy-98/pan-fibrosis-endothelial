library(Seurat)
library(ggplot2)
library(dplyr)
library(harmony)
library(e1071)
library(pROC)
data <- readRDS("Endothelial_subtype.rds")
gene <- c("COL15A1" , "RPL17" , "COL4A1" , "IGFBP7" , "MGP" , "RPL36A" , "SOX4" , "VIM")
subdata <- subset(data , features = gene)

count <- as.data.frame(t(as.data.frame(GetAssayData(subdata , slot = "counts"))))
count$means <- rowMeans(count)
count$class <- factor(subdata@meta.data$disease)

ind <- sample(2 , nrow(count) , replace = T , prob = c(0.7 , 0.3))
trainset <- count[ind == 1,]
testset <- count[ind == 2,]


# Random Forest
#### merge
tree_model <- rpart::rpart(class ~ COL15A1 + RPL17 + COL4A1 + IGFBP7 + MGP + RPL36A + SOX4 + VIM , data = trainset , method = "class")
tree_probs <- predict(tree_model , newdata = testset , type = "prob")
actural <- testset$class
all_probs <- as.vector(tree_probs)
all_labels <- as.vector(model.matrix(~actural - 1))
micro_roc <- roc(all_labels , all_probs)
roc_data_merge <- data.frame(TPR = micro_roc$sensitivities , FPR = 1 - micro_roc$specificities ,
                             Class = paste0("merge = " , round(auc(micro_roc) , 2)))
#### COL15A1
tree_model <- rpart::rpart(class ~ COL15A1 , data = trainset , method = "class")
tree_probs <- predict(tree_model , newdata = testset , type = "prob")
actural <- testset$class
all_probs <- as.vector(tree_probs)
all_labels <- as.vector(model.matrix(~actural - 1))
micro_roc <- roc(all_labels , all_probs)
roc_data_COL15A1 <- data.frame(TPR = micro_roc$sensitivities , FPR = 1 - micro_roc$specificities ,
                               Class = paste0("COL15A1 = " , round(auc(micro_roc) , 2)))
### RPL17
tree_model <- rpart::rpart(class ~ RPL17 , data = trainset , method = "class")
tree_probs <- predict(tree_model , newdata = testset , type = "prob")
actural <- testset$class
all_probs <- as.vector(tree_probs)
all_labels <- as.vector(model.matrix(~actural - 1))
micro_roc <- roc(all_labels , all_probs)
roc_data_RPL17 <- data.frame(TPR = micro_roc$sensitivities , FPR = 1 - micro_roc$specificities ,
                             Class = paste0("RPL17 = " , round(auc(micro_roc) , 2)))
###  COL4A1
tree_model <- rpart::rpart(class ~ COL4A1 , data = trainset , method = "class")
tree_probs <- predict(tree_model , newdata = testset , type = "prob")
actural <- testset$class
all_probs <- as.vector(tree_probs)
all_labels <- as.vector(model.matrix(~actural - 1))
micro_roc <- roc(all_labels , all_probs)
roc_data_COL4A1 <- data.frame(TPR = micro_roc$sensitivities , FPR = 1 - micro_roc$specificities ,
                              Class = paste0("COL4A1 = " , round(auc(micro_roc) , 2)))
### IGFBP7
tree_model <- rpart::rpart(class ~ IGFBP7 , data = trainset , method = "class")
tree_probs <- predict(tree_model , newdata = testset , type = "prob")
actural <- testset$class
all_probs <- as.vector(tree_probs)
all_labels <- as.vector(model.matrix(~actural - 1))
micro_roc <- roc(all_labels , all_probs)
roc_data_IGFBP7 <- data.frame(TPR = micro_roc$sensitivities , FPR = 1 - micro_roc$specificities ,
                              Class = paste0("IGFBP7 = " , round(auc(micro_roc) , 2)))
### MGP
tree_model <- rpart::rpart(class ~ MGP , data = trainset , method = "class")
tree_probs <- predict(tree_model , newdata = testset , type = "prob")
actural <- testset$class
all_probs <- as.vector(tree_probs)
all_labels <- as.vector(model.matrix(~actural - 1))
micro_roc <- roc(all_labels , all_probs)
roc_data_MGP <- data.frame(TPR = micro_roc$sensitivities , FPR = 1 - micro_roc$specificities ,
                           Class = paste0("MGP = " , round(auc(micro_roc) , 2)))
### RPL36A
tree_model <- rpart::rpart(class ~ RPL36A , data = trainset , method = "class")
tree_probs <- predict(tree_model , newdata = testset , type = "prob")
actural <- testset$class
all_probs <- as.vector(tree_probs)
all_labels <- as.vector(model.matrix(~actural - 1))
micro_roc <- roc(all_labels , all_probs)
roc_data_RPL36A <- data.frame(TPR = micro_roc$sensitivities , FPR = 1 - micro_roc$specificities ,
                              Class = paste0("RPL36A = " , round(auc(micro_roc) , 2)))
### SOX4
tree_model <- rpart::rpart(class ~ SOX4 , data = trainset , method = "class")
tree_probs <- predict(tree_model , newdata = testset , type = "prob")
actural <- testset$class
all_probs <- as.vector(tree_probs)
all_labels <- as.vector(model.matrix(~actural - 1))
micro_roc <- roc(all_labels , all_probs)
roc_data_SOX4 <- data.frame(TPR = micro_roc$sensitivities , FPR = 1 - micro_roc$specificities ,
                            Class = paste0("SOX4 = " , round(auc(micro_roc) , 2)))
### VIM
tree_model <- rpart::rpart(class ~ VIM , data = trainset , method = "class")
tree_probs <- predict(tree_model , newdata = testset , type = "prob")
actural <- testset$class
all_probs <- as.vector(tree_probs)
all_labels <- as.vector(model.matrix(~actural - 1))
micro_roc <- roc(all_labels , all_probs)
roc_data_VIM <- data.frame(TPR = micro_roc$sensitivities , FPR = 1 - micro_roc$specificities ,
                           Class = paste0("VIM = " , round(auc(micro_roc) , 2)))
roc_data <- rbind(roc_data_merge , roc_data_COL15A1 , roc_data_COL4A1 , roc_data_IGFBP7 , roc_data_RPL17 , roc_data_MGP , roc_data_RPL36A , roc_data_SOX4 , roc_data_VIM)

pdf("AUCplot_celltype.pdf" , 7 , 7)
ggplot(data = roc_data, aes(x = FPR, y = TPR, color = Class)) +
  geom_line(linewidth = 1) +
  geom_abline(linetype = "dashed", color = "black") +
  labs(title = "ROC Curves for Decision Tree Model", 
       x = "False Positive Rate", 
       y = "True Positive Rate") +
  theme_minimal(base_size = 14) +
  scale_color_manual(values = paletteer::paletteer_c("scico::berlin" , n = 9)) +
  theme(
    panel.grid.major = element_blank(),           
    
    panel.background = element_rect(fill = "white"), 
    plot.background = element_rect(fill = "white", color = "black"), 
    axis.line = element_line(color = "black"),   
    legend.position = c(0.75, 0.075),            
    legend.title = element_blank(),           
    legend.text = element_text(size = 10),  
    plot.title = element_text(hjust = 0.5),  
    axis.title = element_text(size = 12) , 
  ) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) 
dev.off()



