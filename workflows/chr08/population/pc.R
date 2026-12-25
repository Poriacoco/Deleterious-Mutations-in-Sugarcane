args=commandArgs(TRUE)
D=args[1]; G=args[2]
.libPaths(c(args[3],.libPaths()))
suppressPackageStartupMessages({library(data.table);library(pcadapt)})
setDTthreads(2)
stopifnot(G %in% c("Ss","So"),grepl("libR",find.package("pcadapt")),packageVersion("pcadapt")=="4.4.1")
ids=readLines(file.path(D,paste0(G,".line")))
n=length(ids); stopifnot(n==if(G=="So")49 else 103)
tab=fread(file.path(D,paste0(G,".pc.tsv")))
if(length(args)>3) tab=tab[seq_len(min(nrow(tab),as.integer(args[4])))]
rawgeno=readBin(file.path(D,paste0(G,".pc.bin")),integer(),n=n*nrow(tab),size=1,signed=FALSE)
stopifnot(length(rawgeno)==n*nrow(tab),all(rawgeno<=9))
rawgeno[rawgeno==9L]=NA_integer_
dim(rawgeno)=c(n,nrow(tab))
stopifnot(all(colSums(!is.na(rawgeno))==tab$N),all(colSums(rawgeno,na.rm=TRUE)==tab$AC8),all(tab$N>=if(G=="So")27 else 57))
tab[,AF8:=AC8/(8*N)]
stopifnot(all(tab$AF8>=.05 & tab$AF8<=.95),!is.unsorted(tab$POS))
ok=which(tab$Varies==1)
X=read.pcadapt(rawgeno[,ok,drop=FALSE],type="lfmm")
stopifnot(all(dim(X)==c(n,length(ok))),all(is.finite(rowMeans(X,na.rm=TRUE))))
rm(rawgeno);invisible(gc())
cat(G,"total",nrow(tab),"variable",length(ok),"samples",n,"\n")
set.seed(0)
s=pcadapt(X,K=20,ploidy=8,min.maf=.05-1e-12,LD.clumping=list(size=200,thr=.1),pca.only=TRUE)
stopifnot(length(s$d)==20,all(is.finite(s$d)),max(abs(s$af-tab$AF8[ok]))<1e-12)
# Normalize to the variance of the clumped matrix, not all input markers.
denom=pcadapt:::total_var_scaled(X,as.integer(s$snps.included),s$af,8)
scree=data.table(PC=1:20,SingularValue=s$d,VarianceFraction=s$d^2/denom,
                 PcadaptFraction=s$d^2/s$total_var)
fwrite(scree,"scree.tsv",sep="\t")
tab[,In_K20_clump:=FALSE]
tab[ok[s$snps.included],In_K20_clump:=TRUE]
cat("clumped",length(s$snps.included),"\n")
rm(s);invisible(gc())
set.seed(0)
x=pcadapt(X,K=3,ploidy=8,min.maf=.05-1e-12)
stopifnot(all(dim(x$loadings)==c(length(ok),3)),all(dim(x$scores)==c(n,3)),max(abs(x$af-tab$AF8[ok]))<1e-12)
stopifnot(all(is.finite(x$scores)),all(is.finite(x$loadings)))
tab[,c("PC1","PC2","PC3","P","Stat","ChiSq"):=list(NA_real_,NA_real_,NA_real_,NA_real_,NA_real_,NA_real_)]
tab[ok,c("PC1","PC2","PC3","P","Stat","ChiSq"):=list(x$loadings[,1],x$loadings[,2],x$loadings[,3],x$pvalues,x$stat,x$chi2.stat)]
stopifnot(all(tab$P>=0 & tab$P<=1,na.rm=TRUE),sum(is.finite(tab$P))>=.98*length(ok))
tab[,Bonferroni:=p.adjust(P,method="bonferroni",n=nrow(tab))]
tab[,Outlier:=!is.na(Bonferroni)&Bonferroni<.1]
tab[,Group:=G]
fwrite(tab,"markers.tsv.gz",sep="\t",na="NA",compress="gzip")
fwrite(tab[Outlier==TRUE][order(P)],"outliers.tsv",sep="\t",na="NA")
scores=data.table(IID=ids,Group=G,PC1=x$scores[,1],PC2=x$scores[,2],PC3=x$scores[,3],CallRate=rowMeans(!is.na(X)))
fwrite(scores,"scores.tsv",sep="\t")
summary=data.table(Group=G,Samples=n,Filtered=nrow(tab),Constant=sum(!tab$Varies),Variable=length(ok),Clumped_K20=sum(tab$In_K20_clump),Tested=sum(is.finite(tab$P)),GIF=x$gif,Bonferroni_threshold=.1/nrow(tab),Outliers=sum(tab$Outlier))
fwrite(summary,"summary.tsv",sep="\t")
print(summary)
fwrite(tab[,.(Filtered=.N,Tested=sum(!is.na(P)),Outliers=sum(Outlier)),by=Type],"by_type.tsv",sep="\t")
pdf("diagnostics.pdf",width=10,height=7)
par(mfrow=c(2,2),mar=c(4,4,3,1),las=1)
plot(1:20,scree$VarianceFraction*100,type="b",pch=16,col="#176C79",xlab="PC",ylab="Variance (%)",main=paste(G,"K=20 | clumped"))
hist(tab$P,breaks=seq(0,1,.02),main=paste(G,"K=3 | P values"),col="#E3A246",xlab="P value")
plot(x,option="stat.distribution")
plot(scores$PC1,scores$PC2,pch=19,col="#176C79",xlab="PC1",ylab="PC2",main=paste(G,"K=3 | samples"))
dev.off()
capture.output(sessionInfo(),file="session.txt")
file.create("PC_DONE")
