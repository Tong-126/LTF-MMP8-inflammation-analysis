#if (!requireNamespace("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install("limma")

#if (!requireNamespace("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install("GSVA")

#if (!requireNamespace("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install("GSEABase")

#install.packages("ggpubr")
#install.packages("reshape2")


#???ð?
library(limma)
library(GSVA)
library(GSEABase)
library(ggpubr)
library(reshape2)

gene="LTF"    
expFile="test.normalize.txt"     
gmtFile="immune.gmt"              
setwd("/path/to/your/project")    


rt=read.table(expFile, header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
mat=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
mat=avereps(mat)
#mat=mat[rowMeans(mat)>0,]


Type=gsub("(.*)\\_(.*)", "\\2", colnames(mat))
mat=mat[,Type=="treat",drop=F]



geneSet=getGmt(gmtFile, geneIdType=SymbolIdentifier())
	

ssgseaScore=gsva(mat, geneSet, method='ssgsea', kcdf='Gaussian', abs.ranking=TRUE)

normalize=function(x){
	return((x-min(x))/(max(x)-min(x)))}

normalScore=normalize(ssgseaScore)
ssgseaOut=rbind(id=colnames(normalScore), normalScore)
write.table(ssgseaOut, file="BDNF immFunScore.txt", sep="\t", quote=F, col.names=F)


Type=ifelse(mat[gene,]>median(mat[gene,]), "High", "Low")
rt1=cbind(as.data.frame(t(normalScore)), Type)


data=melt(rt1,id.vars=c("Type"))
colnames(data)=c("Type","Function","Score")
data$Type=factor(data$Type, levels=c("Low","High"))


p=ggboxplot(data, x="Function", y="Score", fill = "Type",
     notch=T, outlier.shape = NA,
     xlab="",ylab="Score", legend.title=gene,
     add = "none", palette=c("blue","red") )
p=p+rotate_x_text(50)
p1=p+stat_compare_means(aes(group=Type),symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), symbols = c("***", "**", "*", "")),label = "p.signif")


pdf(file="LARGE2 immFunction.pdf", width=7.5, height=5.5)
print(p1)
dev.off()


#