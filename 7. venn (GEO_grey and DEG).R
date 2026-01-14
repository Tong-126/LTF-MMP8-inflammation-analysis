# install.packages("VennDiagram")  # 安装VennDiagram包

library(VennDiagram)  # 引用包
setwd("/path/to/your/project")  # 设置工作目录
files = dir()  # 获取目录下所有文件
files = grep("txt", files, value = TRUE)  # 提取.txt结尾的文件
geneList = list()  # 初始化一个空列表来存储基因数据

# 读取所有txt文件中的基因信息，保存到geneList
for(i in 1:length(files)) {
  inputFile = files[i]
  if(inputFile == "intersect.txt") { next }  # 跳过名为intersect.txt的文件
  rt = read.table(inputFile, header = FALSE)  # 读取txt文件
  header = unlist(strsplit(inputFile, "\\.|\\-"))  # 分割文件名
  geneList[[header[1]]] = as.vector(rt[,1])  # 将基因数据存储到geneList中
  uniqLength = length(unique(as.vector(rt[,1])))  # 获取基因数据的唯一长度
  print(paste(header[1], uniqLength, sep = " "))  # 打印文件名和唯一长度
}

# 绘制Venn图
venn.plot = venn.diagram(
  geneList,
  filename = NULL,
  fill = adjustcolor(rainbow(length(geneList)), alpha.f = 0.6),  # 设置颜色透明度为60%
  cex = 1.5,  # 设置字体大小
  cat.cex = 1.5,  # 设置类别标签字体大小
  scaled = FALSE  # 设置圈大小相同
)
pdf(file = "venn.pdf", width = 8, height = 8)  # 将Venn图保存为PDF文件
grid.draw(venn.plot)
dev.off()  # 关闭PDF设备

# 保存交集基因
intersectGenes = Reduce(intersect, geneList)  # 获取所有基因列表的交集
write.table(file = "intersect.txt", intersectGenes, sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)  # 将交集基因保存到txt文件
