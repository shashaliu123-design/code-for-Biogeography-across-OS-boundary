rm(list = ls())

library(segmented)
library(scales)

setwd("/Volumes/My passport/Happy Working/Rscript/data/data reverse/subsample from Dorrach2015")
singlelint10 <- unique(read.csv("singlelint10.csv", header = T, sep = ","))
binbin <- unique(subset(singlelint10, select=c(collection_no, early_com_stage, bin, formation)))
colnames(binbin) <- c("collection_no", "early_com_stage", "bin", "formation")
OS_cells <- read.csv("OS_cells.csv", header = T, sep=",")
OS_cells <- OS_cells[,-1]
OS_cells <- OS_cells[,-9]
OS_cells <- OS_cells[,-1]
os_cells <- merge(OS_cells, binbin, by = "collection_no", all.x=T)

#write.csv(os_cells, file = "os_cells_new.csv")
library(divDyn)
library(igraph) 
library(bipartite)
library(maxnodf)
library(dplyr)

## 去掉singleton
# -------------------------------
# 统计每个 genus2 的信息
# -------------------------------
genus_summary <- os_cells %>%
  group_by(genus2) %>%
  summarise(
    n_bin  = n_distinct(bin),
    n_cell = n_distinct(cell9),
    n_occ  = n(),   # 总出现次数
    .groups = "drop"
  )

# -------------------------------
# 找到 “只出现一次”的 genus
# -------------------------------
genus_singletons <- genus_summary %>%
  filter(n_bin == 1 & n_cell == 1 & n_occ == 1)

# -------------------------------
# 从原数据删除
# -------------------------------
os_cells_filtered <- os_cells %>%
  filter(!genus2 %in% genus_singletons$genus2)

# occurrences weighted by-list (OW) subsampling
temp <- unique(subset(os_cells_filtered, select=c(collection_no, genus2, paleolng, paleolat, 
                                        bin, cell9,cell5)))
age <- c(455.7, 450.95, 447.05, 444.5, 442.3, 439.65, 435.95)
occ <- unique(subset(temp,select=c(collection_no, genus2, bin)))
ocs <- table(occ$bin)
sq <- min(ocs) #quota
sq <- 170
vl <- 7

trial <- 500
mat<- matrix(ncol=trial, nrow=vl)
mod <- mat
alpha <- mat
ave <- mat
degree_cent <- mat
beta <- mat
rich <- mat
nodf_nestedness <- mat
# Build subsampled data frame smat

for (k in 1:trial){
  
  #smat <- data.frame()
  
  for (i in 1:vl) {
    
    if (ocs[i] >= sq)  {
      
      # For OW
      # list number of occurrences in bins and collections and sort randomly
      bin <- subset(temp, bin==i) 
      coll <-  table(bin$collection_no)
      coll <- sample(coll)
      
      # How many collections are needed to reach subsampling quota?
      nocc <- 0; ncol <- 0
      while (nocc < sq) { 
        ncol <- ncol+1
        nocc <- sum(coll[1:ncol]) # nocc <- sum(coll[1:ncol]^2) for ow2 subsampling
      }
      
      coll <- names(coll[1:ncol])
      
      data <- subset(temp, collection_no %in% coll)
      #smat<-rbind(smat,data)
      
      temp.geo <- data[, c("genus2", "cell9")] # alternatively check geoplate, cell5 and, cell9
      temp.geo. <- table(temp.geo)
      temp.geo.[temp.geo.>1] <- 1
      graph <- graph_from_biadjacency_matrix(temp.geo.)
      cfg <- cluster_fast_greedy(as.undirected(graph))
      degree_cent[i, k] <- centr_degree(graph, mode="in", normalized=T)$centralization
      ave[i, k] <- mean_distance(graph, directed=F)
      
      a <- nestednodf(temp.geo.)$fill
      nodf_nestedness[i, k] <- as.numeric(a)
      #aa <- nested(temp.geo., method = "NODF")
      #nodf_nestedness[i, k] <- as.numeric(aa)
      mod[i, k] <- modularity(cfg)
      cols <-length(levels(factor(data$collection_no))) # number of collections in each bin
      oc <-nrow(data) # number of occurrrences in bin
      rich[i, k] <-length(levels(factor(data$genus2))) # generic richness in each bin
    }
    alpha[i,k] <- oc/cols
    beta[i,k] <- rich[i, k]/alpha[i,k]
   
  }
  
  
}

n.mod <- apply(mod, 1, mean)
sd.n.mod <- apply(mod, 1, sd)

n.rich <- apply(rich, 1, mean)##compare the modularity 
sd.n.rich <- apply(rich, 1, sd)

n.nodf_nestedness <- apply(nodf_nestedness, 1, mean)
sd.n.nodf_nestedness <- apply(nodf_nestedness, 1, sd)

n.cent <- apply(degree_cent, 1, mean)
sd.n.cent <- apply(degree_cent, 1, sd)
n.ave <-apply(ave, 1, mean) 
sd.n.ave <- apply(ave, 1, sd)

al <- apply(alpha, 1, mean)
sd.al <- apply(alpha, 1, sd)
be <- apply(beta, 1, mean)
sd.be <- apply(beta, 1, sd)
ga <- apply(rich, 1, mean)
sd.ga <- apply(rich, 1, sd)

###########
library(Hmisc)
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, n.mod, type="n", xlim=c(458.4,433.4), ylim=c(0.2, 1), xlab="Age (Ma)", 
     ylab="Modularity")
# smaller rectangles for subdivisions
rect(458.4, bt, 453, pto, border=NA, col="grey97")
rect(448.9, bt, 445.2, pto, border=NA, col="grey97")
rect(443.8, bt, 440.8, pto, border=NA, col="grey97")
rect(438.5, bt, 433.4, pto, border=NA, col="grey97")

points(age, n.mod, type="l", col="brown", lwd=3) # ocs
polygon(c(age, rev(age)), c(n.mod+sd.n.mod, rev(n.mod-sd.n.mod)), col = alpha("brown", 0.2), border = NA)
#errbar(age, n.mod, n.mod+sd.n.mod, n.mod-sd.n.mod, add=T, errbar.col="brown")
rect(458.4, 0.2, 453, 0.28, border="black", col="white")
rect(453, 0.2, 448.9, 0.28, border="black", col="white")
rect(448.9, 0.2, 445.2, 0.28, border="black", col="white")
rect(445.2, 0.2, 443.8, 0.28, border="black", col="white")
rect(443.8, 0.2, 440.8, 0.28, border="black", col="white")
rect(440.8, 0.2, 438.5, 0.28, border="black", col="white")
rect(438.5, 0.2, 433.4, 0.28, border="black", col="white")
text(455.7,0.24,"San",cex=1.8)
text(450.95,0.24,"Kat1",cex=1.8)
text(447.05,0.24,"Kat2",cex=1.8)
text(444.5,0.24,"Hir",cex=1.8)
text(442.3,0.24,"Rhud",cex=1.8)
text(439.65,0.24,"Aero",cex=1.8)
text(435.95,0.24,"Tely",cex=1.8) 
box()


### network nestedness
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, n.nodf_nestedness, type="n", xlim=c(458.4,433.4), ylim=c(0, 0.35), xlab="Age (Ma)", 
     ylab="NODF")
# smaller rectangles for subdivisions
rect(458.4, bt, 453, pto, border=NA, col="grey97")
rect(448.9, bt, 445.2, pto, border=NA, col="grey97")
rect(443.8, bt, 440.8, pto, border=NA, col="grey97")
rect(438.5, bt, 433.4, pto, border=NA, col="grey97")

points(age, n.nodf_nestedness, type="l", col="purple3", lwd=3) # ocs
polygon(c(age, rev(age)), c(n.nodf_nestedness+sd.n.nodf_nestedness, rev(n.nodf_nestedness-sd.n.nodf_nestedness)), col = alpha("purple", 0.2), border = NA)
#errbar(age, n.nodf_nestedness, n.nodf_nestedness+sd.n.nodf_nestedness, n.nodf_nestedness-sd.n.nodf_nestedness, add=T, errbar.col="brown")
rect(458.4, 0, 453, 0.038, border="black", col="white")
rect(453, 0, 448.9, 0.038, border="black", col="white")
rect(448.9, 0, 445.2, 0.038, border="black", col="white")
rect(445.2, 0, 443.8, 0.038, border="black", col="white")
rect(443.8, 0, 440.8, 0.038, border="black", col="white")
rect(440.8, 0, 438.5, 0.038, border="black", col="white")
rect(438.5, 0, 433.4, 0.038, border="black", col="white")
text(455.7,0.0195,"San",cex=1.8)
text(450.95,0.0195,"Kat1",cex=1.8)
text(447.05,0.0195,"Kat2",cex=1.8)
text(444.5,0.0195,"Hir",cex=1.8)
text(442.3,0.0195,"Rhud",cex=1.8)
text(439.65,0.0195,"Aero",cex=1.8)
text(435.95,0.0195,"Tely",cex=1.8) 
box()


### degree
library(Hmisc)
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, n.cent, type="n", xlim=c(458.4,433.4), ylim=c(-0.1, 0.8), xlab="Age (Ma)", 
     ylab="Degree centrality")
# smaller rectangles for subdivisions
rect(458.4, -1, 453, pto, border=NA, col="grey97")
rect(448.9, -1, 445.2, pto, border=NA, col="grey97")
rect(443.8, -1, 440.8, pto, border=NA, col="grey97")
rect(438.5, -1, 433.4, pto, border=NA, col="grey97")

points(age, n.cent, type="l", col="blue", lwd=3) 
polygon(c(age, rev(age)), c(n.cent+sd.n.cent, rev(n.cent-sd.n.cent)), col = alpha("blue", 0.2), border = NA)
#errbar(age, n.mod, n.mod+sd.n.mod, n.mod-sd.n.mod, add=T, errbar.col="brown")
#errbar(age, n.cent, n.cent+sd.n.cent, n.cent-sd.n.cent, add=T, errbar.col = "blue")

rect(458.4, -1, 453, 0, border="black", col="white")
rect(453, -1, 448.9, 0, border="black", col="white")
rect(448.9, -1, 445.2, 0, border="black", col="white")
rect(445.2, -1, 443.8, 0, border="black", col="white")
rect(443.8, -1, 440.8, 0, border="black", col="white")
rect(440.8, -1, 438.5, 0, border="black", col="white")
rect(438.5, -1, 433.4, 0, border="black", col="white")
text(455.7,-0.05,"San",cex=1.8)
text(450.95,-0.05,"Kat1",cex=1.8)
text(447.05,-0.05,"Kat2",cex=1.8)
text(444.5,-0.05,"Hir",cex=1.8)
text(442.3,-0.05,"Rhud",cex=1.8)
text(439.65,-0.05,"Aero",cex=1.8)
text(435.95,-0.05,"Tely",cex=1.8) 
box()


### average path length 

op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, n.ave, type="n", xlim=c(458.4,433.4), ylim=c(2, 5), xlab="Age (Ma)", 
     ylab="Average path length")
# smaller rectangles for subdivisions
rect(458.4, bt, 453, pto, border=NA, col="grey97")
rect(448.9, bt, 445.2, pto, border=NA, col="grey97")
rect(443.8, bt, 440.8, pto, border=NA, col="grey97")
rect(438.5, bt, 433.4, pto, border=NA, col="grey97")

points(age, n.ave, type="l", col="green4", lwd=3) # ocs
polygon(c(age, rev(age)), c(n.ave+sd.n.ave, rev(n.ave-sd.n.ave)), col = alpha("green4", 0.2), border = NA)
#errbar(age, n.ave, n.ave+sd.n.ave, n.ave-sd.n.ave, add=T, errbar.col="green4")
rect(458.4, 2, 453, 2.25, border="black", col="white")
rect(453, 2, 448.9, 2.25, border="black", col="white")
rect(448.9, 2, 445.2, 2.25, border="black", col="white")
rect(445.2, 2, 443.8, 2.25, border="black", col="white")
rect(443.8, 2, 440.8, 2.25, border="black", col="white")
rect(440.8, 2, 438.5, 2.25, border="black", col="white")
rect(438.5, 2, 433.4, 2.25, border="black", col="white")
text(455.7,2.125,"San",cex=1.8)
text(450.95,2.125,"Kat1",cex=1.8)
text(447.05,2.125,"Kat2",cex=1.8)
text(444.5,2.125,"Hir",cex=1.8)
text(442.3,2.125,"Rhud",cex=1.8)
text(439.65,2.125,"Aero",cex=1.8)
text(435.95,2.125,"Tely",cex=1.8) 
box()

