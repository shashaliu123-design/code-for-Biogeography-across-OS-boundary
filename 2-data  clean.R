#设置工作路径, 并确保该文件夹下存在数据文件
setwd("/Volumes/My passport/Happy Working/Rscript/data/data reverse") 
pbdb <- read.csv("postclean_PBDB_os.csv", header = T, sep = ",")
colltoclean<-unique(subset(pbdb, select=c(collection_no, early_interval, late_interval,
                                          paleolng, paleolat, geoplate, formation, member, 
                                          lithology1)))
kruger<-read.csv("kruger.csv", header = T, sep=",")#change the name of 'early_interval'
kruger <- unique(kruger)
k <- table(kruger$formation)
k <- k[k==1]
kruger. <- subset(kruger, formation %in% names(k))
mergedata <- merge(colltoclean, kruger., by="formation", all.x=T)##reverse the stage according to kruger  
mergedata. <- subset(mergedata, !early_stg=="")
mergedata.. <- unique(subset(mergedata., select = c(collection_no, formation, early_stg, late_stg, paleolng, paleolat, geoplate)))
mergedata..$geoplate_rev <- mergedata..$geoplate  ##add a column

write.csv(mergedata.., "cleangeoplate-1.csv")
 ##then clean the geoplate of the "cleanplate-1" by hand
##merge the data according to the collection
reversedata <- read.csv("cleangeoplate-1.csv", header = T, sep = ",")
library(dplyr)
pbdb<-select(pbdb,-c("paleolng","paleolat","geoplate","formation"))
mergedata1 <- merge(reversedata, pbdb, by="collection_no", all.x=T)
table(mergedata1$geoplate_rev)
write.csv(mergedata1, "cleangeoplate-2.csv")

cleangeoplate<-read.csv("cleangeoplate-3.csv",header = T,sep = ",")
singlelint<-subset(cleangeoplate, early_com_stage==late_com_stage)
table(singlelint$early_com_stage)
#combine Hi1 and Hi2, combine Rhud1 and Rhud2
Hi <- c("Hi1", "Hi2")
Rhud <- c("Rhud1", "Rhud2")
e.t <- as.character(singlelint$early_stg)
e.t <- replace(e.t, e.t %in% Hi, "Hi")
e.t <- replace(e.t, e.t %in% Rhud, "Rhud")

l.t <- as.character(singlelint$late_stg)
l.t <- replace(l.t, l.t %in% Hi, "Hi")
l.t <- replace(l.t, l.t %in% Rhud, "Rhud")

singlelint$early_stg_r <- e.t
singlelint$late_stg_r <- l.t
singletime <- subset(singlelint, early_stg_r==late_stg_r)
table(singletime$early_stg_r)
write.csv(singlelint, "singlelint.csv")
write.csv(singletime, "singletime.csv")
