library(ggplot2)
library(reshape2)

args <- commandArgs(trailingOnly=T)

df <- read.table(paste(args[1],"ct",sep="."),header=F,sep="\t")

# chip scale: 1541*1000

dt1 <- matrix(log((df$V2+1),base=2),ncol=1,byrow=T)
dt1_a <- matrix(0,998,1)
dt1 <- as.data.frame(matrix(rbind(dt1,dt1_a),nrow=1541,byrow=T))

colnames(dt1) <- c(1:1000)
rownames(dt1) <- c(1:1541)
dt1$id <- rownames(dt1)
dt1_m <- melt(dt1,id.vars=c("id"))
dt1_m$id <- factor(dt1_m$id,levels=c(1541:1))

tiff(paste(args[1],"tiff",sep="."),width=10,height=16,res=1000,units="in")
ggplot(dt1_m,aes(x=variable,y=id,fill=value)) + geom_tile() + scale_fill_gradient(low="white",high="aquamarine") + theme(axis.text.x=element_text(size=0.8,angle=90),axis.text.y=element_text(size=0.8),legend.title=element_blank(),legend.text=element_text(size=4,face='bold'),legend.position='right') + labs(x="",y="")
dev.off()
