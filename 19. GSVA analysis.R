#if (!requireNamespace("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install("limma")
#BiocManager::install("GSEABase")
#BiocManager::install("GSVA")

#install.packages("ggpubr")


#???ð?
library(reshape2)
library(ggpubr)
library(limma)
library(GSEABase)
library(GSVA)

gene="LTF"     
expFile="test.normalize.txt"          
gmtFile="c5.go.Hs.symbols.gmt"     
setwdsetwd("/path/to/your/project")    


rt=read.table(expFile, header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
data=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
data=avereps(data)


Type=gsub("(.*)\\_(.*)", "\\2", colnames(data))
data=data[,Type=="treat",drop=F]


geneSets=getGmt(gmtFile, geneIdType=SymbolIdentifier())


gsvaScore=gsva(data, geneSets, method='ssgsea', kcdf='Gaussian', abs.ranking=TRUE)

normalize=function(x){
  return((x-min(x))/(max(x)-min(x)))}
gsvaScore=normalize(gsvaScore)
gsvaScore=gsvaScore[apply(gsvaScore,1,sd)>0.01,]

Name=colnames(data)[data[gene,]<median(data[gene,])]       #?ͱhName=colnames(data)[data[gene,]>=median(data[gene,])]     #?߱Score=gsvaScore[,lowName]
highScore=gsvaScore[,highName]
data=cbind(lowScore, highScore)
conNum=ncol(lowScore)
treatNum=ncol(highScore)
Type=c(rep("Control",conNum), rep("Treat",treatNum))

#??�Tab=data.frame()
for(i in row.names(data)){
	test=t.test(data[i,] ~ Type)
	t=test$statistic
	pvalue=test$p.value
	Sig=ifelse(pvalue>0.5, "Not", ifelse(t>0,"Up","Down"))
	outTab=rbind(outTab, cbind(Pathway=i, t, pvalue, Sig))
}
notSigTab=outTab[outTab$Sig=="Not",]
notSigTab=notSigTab[order(as.numeric(notSigTab$t)),]
sigTab=outTab[outTab$Sig!="Not",]
sigTab=sigTab[order(as.numeric(sigTab$t)),]
if(nrow(sigTab)>20){
	outTab=rbind(sigTab[c(1:10,((nrow(sigTab)-9):nrow(sigTab))),],notSigTab[c(1:5,((nrow(notSigTab)-4):nrow(notSigTab))),])
}else{
	outTab=rbind(sigTab,notSigTab[c(1:5,((nrow(notSigTab)-4):nrow(notSigTab))),])
}

#???(file="LARGE2 barplot.pdf", width=10.5, height=7)
outTab$t=as.numeric(outTab$t)
outTab$Sig=factor(outTab$Sig, levels=c("Down", "Not", "Up"))
gg1=ggbarplot(outTab, x="Pathway", y="t", fill = "Sig", color = "white",
		palette=c("green3","grey","red3"), sort.val = "asc", sort.by.groups = T,
		rotate=TRUE, legend="right", title=gene,
		xlab="", ylab="t value of GSVA score",  legend.title="Group", x.text.angle=60)
print(gg1)
dev.off()
dev.off()

####

#if (!requireNamespace("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install("limma")
#BiocManager::install("GSEABase")
#BiocManager::install("GSVA")

#install.packages("ggpubr")


#
####

