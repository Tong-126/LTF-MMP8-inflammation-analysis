#if (!requireNamespace("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install("limma")

#install.packages("reshape2")
#install.packages("ggpubr")
#install.packages("ggExtra")



library(limma)
library(reshape2)
library(ggpubr)
library(ggExtra)

gene="MMP8"                      
expFile="test.normalize.txt"      
immFile="CIBERSORT-Results.txt"     
# setwd("/path/to/your/project")    


rt=read.table(expFile, header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
data=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
data=avereps(data)


Type=gsub("(.*)\\_(.*)", "\\2", colnames(data))
data=data[,Type=="treat",drop=F]

a=t(data[gene,,drop=F])
data=as.data.frame(data)

#??Èune=read.table(immFile, header=T, sep="\t", check.names=F, row.names=1)

#???eSample=intersect(row.names(immune), row.names(data))
rt=cbind(immune[sameSample,,drop=F], data[sameSample,,drop=F])

#???Tab=data.frame()
for(i in colnames(rt)[1:(ncol(rt)-1)]){
	x=as.numeric(rt[,gene])
	y=as.numeric(rt[,i])
	if(sd(y)==0){y[1]=0.00001}
	cor=cor.test(x, y, method="spearman")
	
	outVector=cbind(Gene=gene, Cell=i, cor=cor$estimate, pvalue=cor$p.value)
	outTab=rbind(outTab,outVector)
	
	#(cor$p.value<0.5){
		ooutFile=paste0("cor_LARMMP8_", i, ".pdf") f1=as.data.frame(cbind(x,y))
		p1=ggplot(df1, aes(x, y)) + 
				  xlab(paste0(gene, " expression")) + ylab(i)+
				  geom_point() + geom_smooth(method="lm",formula = y ~ x) + theme_bw()+
				    stat_cor(method = 'spearman', aes(x =x, y =y))
		p2=ggMarginal(p1, type="density", xparams=list(fill = "#FD7446FF"), yparams=list(fill = "#3B4992FF"))
		#??????Í¼??
		pdf(file=outFile, width=5, height=4.3)
		print(p2)
		dev.off()
		
}

e.table(outTab,file="LARGMMP8.result.txt",sep="\t",row.names=F,quote=F)

