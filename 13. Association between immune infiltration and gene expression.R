#可代做生信分析，QQ1278700779

# 如果没有安装BiocManager包，则安装之
#if (!requireNamespace("BiocManager", quietly = TRUE))
 #   install.packages("BiocManager")
#BiocManager::install("limma")

# 安装所需的R包
#install.packages("dplyr")
#install.packages("ggplot2")
#install.packages("tidyverse")

# 安装devtools包，并通过GitHub安装linkET包
#install.packages("devtools")
#devtools::install_github("Hy4m/linkET", force = TRUE)

# 载入所需的R包
library(limma)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(linkET)

# 设置工作目录
setwd("/path/to/your/project")

# 读取文件路径
expFile = "test.normalize.txt"  # 基因表达数据文件
geneFile = "intersect.txt"        # 基因列表文件
immFile = "CIBERSORT-Results.txt" # 免疫细胞数据文件

# 读取和处理基因表达数据
rt = read.table(expFile, header = T, sep = "\t", check.names = F)
rt = as.matrix(rt)
rownames(rt) = rt[, 1]
exp = rt[, 2:ncol(rt)]
dimnames = list(rownames(exp), colnames(exp))
data = matrix(as.numeric(as.matrix(exp)), nrow = nrow(exp), dimnames = dimnames)
data = avereps(data)

# 根据基因列表进行筛选
geneRT = read.table(geneFile, header = F, sep = "\t", check.names = F)
data = data[as.vector(geneRT[, 1]),]

# 转置数据
data = t(data)

# 处理免疫细胞数据，保留与基因表达数据中相同的样本
immune = read.table(immFile, header = T, sep = "\t", check.names = F, row.names = 1)
sameSample = intersect(row.names(data), row.names(immune))
data = data[sameSample,, drop = F]
immune = immune[sameSample,, drop = F]
immune = immune[, apply(immune, 2, sd) > 0]

# 计算基因与免疫细胞之间的相关性
geneCor = data.frame()
for (cell in colnames(immune)) {
    if (sd(immune[, cell]) == 0) {next}
    for (gene in colnames(data)) {
        x = as.numeric(immune[, cell])
        y = as.numeric(data[, gene])
        corT = cor.test(x, y, method = "spearman")
        cor = corT$estimate
        pvalue = corT$p.value
        geneCor = rbind(geneCor, cbind(spec = gene, env = cell, r = cor, p = pvalue))
    }
}
# 可代做生信分析，QQ1278700779
geneCor$r = as.numeric(geneCor$r)
geneCor$p = as.numeric(geneCor$p)
geneCor$pd = ifelse(geneCor$p < 0.05, ifelse(geneCor$r > 0, "正相关", "负相关"), "不显著")
geneCor$r = abs(geneCor$r)
geneCor = geneCor %>% mutate(rd = cut(r, breaks = c(-Inf, 0.2, 0.4, 0.6, Inf),
                  labels = c("< 0.2", "0.2 - 0.4", "0.4 - 0.6", ">= 0.6")))

# 绘制相关性矩阵图
qcorPlot = qcorrplot(correlate(immune, method = "spearman"), type = "lower", diag = FALSE) +
  geom_square() +
  geom_couple(aes(colour = pd, size = rd), 
              data = geneCor, 
              curvature = nice_curvature()) +
  scale_fill_gradientn(colours = rev(RColorBrewer::brewer.pal(11, "RdBu"))) +
  scale_size_manual(values = c(0.5, 1, 2, 3)) +
  scale_colour_manual(values = c("#1B9E77", "#CCCCCC99", "#D95F02")) +
  guides(size = guide_legend(title = "abs(Cor)",
                             override.aes = list(colour = "grey35"), 
                             order = 2),
         colour = guide_legend(title = "pvalue", 
                               override.aes = list(size = 3), 
                               order = 1),
         fill = guide_colorbar(title = "Cell-cell cor", order = 3))

# 将图保存为PDF文件
pdf(file = "cor.pdf", width = 9, height = 7)
print(qcorPlot)
dev.off()

# 将geneCor保存为CSV文件
write.csv(geneCor, file = "gene_correlation_results.csv", row.names = FALSE)
# 可代做生信分析，QQ1278700779