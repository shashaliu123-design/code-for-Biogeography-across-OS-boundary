rm(list = ls())

library(betapart)
library(scales)

setwd("/Volumes/My passport/Happy Working/Rscript/data/data reverse/subsample from Dorrach2015")

os_cells<-read.csv("os_cells_new.csv", header = T, sep = ",")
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

# -------------------------------
# 输出信息
# -------------------------------
cat("删除的 genus 数量:", nrow(genus_singletons), "\n")
cat("原始行数:", nrow(os_cells), "\n")
cat("过滤后行数:", nrow(os_cells_filtered), "\n")

unioccu <- unique(subset(os_cells_filtered, select=c(collection_no, genus2, paleolng, paleolat,
                                            early_com_stage, geoplate_rev_com,
                                            bin, formation)))

age <- c(455.7, 450.95, 447.05, 444.5, 442.3, 439.65, 435.95)

#occ <- table(unioccu$collection_no)

#t <- occ[occ>10]

#temp <- subset(unioccu, collection_no %in% names(t))

temp <- unioccu
occ <- unique(subset(temp,select=c(collection_no, genus2, bin)))

ocs <- table(occ$bin)
sq<- min(ocs)
sq <- 160
vl <- 7
trial <- 500

mat<- matrix(ncol=trial, nrow=vl)

rich <- mat
alpha <- mat

# Sorensen
betaSIM_sor <- mat
betaSNE_sor <- mat
betaSOR_sor <- mat

# Jaccard
betaSIM_jac <- mat
betaSNE_jac <- mat
betaSOR_jac <- mat

for (k in 1:trial){
  
  for (i in 1:vl) {
    
    if (ocs[i] >= sq){
      
      bin <- subset(temp, bin==i)
      
      coll <- table(bin$collection_no)
      
      coll <- sample(coll)
      
      nocc <- 0
      ncol <- 0
      
      while (nocc < sq){
        ncol <- ncol + 1
        nocc <- sum(coll[1:ncol])
      }
      
      coll <- names(coll[1:ncol])
      
      data <- subset(temp, collection_no %in% coll)
      
      cols <- length(levels(factor(data$collection_no)))
      
      oc <- nrow(data)
      
      rich[i,k] <- length(levels(factor(data$genus2)))
      
      samplegenform <- unique(subset(data, select=c(genus2, collection_no)))
      
      allgen <- table(samplegenform$genus2, samplegenform$collection_no)
      
      # Sorensen
      beta_sor <- beta.multi(allgen, index.family="sorensen")
      
      betaSIM_sor[i,k] <- beta_sor$beta.SIM
      betaSNE_sor[i,k] <- beta_sor$beta.SNE
      betaSOR_sor[i,k] <- beta_sor$beta.SOR
      
      # Jaccard
      beta_jac <- beta.multi(allgen, index.family="jaccard")
      
      betaSIM_jac[i,k] <- beta_jac$beta.JTU
      betaSNE_jac[i,k] <- beta_jac$beta.JNE
      betaSOR_jac[i,k] <- beta_jac$beta.JAC
    }
    
    alpha[i,k] <- oc/cols
  }
}

besim_sor <- apply(betaSIM_sor,1,mean,na.rm=TRUE)
sd_besim_sor <- apply(betaSIM_sor,1,sd,na.rm=TRUE)

besim_jac <- apply(betaSIM_jac,1,mean)
sd_besim_jac <- apply(betaSIM_jac,1,sd)

besne_sor <- apply(betaSNE_sor,1,mean)
sd_besne_sor <- apply(betaSNE_sor,1,sd)

besne_jac <- apply(betaSNE_jac,1,mean)
sd_besne_jac <- apply(betaSNE_jac,1,sd)

besor_sor <- apply(betaSOR_sor,1,mean)
sd_besor_sor <- apply(betaSOR_sor,1,sd)

besor_jac <- apply(betaSOR_jac,1,mean)
sd_besor_jac <- apply(betaSOR_jac,1,sd)

op <- par(xaxs="i", yaxs="i")

par(cex.axis=1.8, cex.lab=1.8)
par(pin=c(7.5,5.5))

subdiv_edges <- c(458.4,453,448.9,445.2,443.8,440.8,438.5,433.4)
labels <- c("San","Kat1","Kat2","Hir","Rhud","Aero","Tely")

text_x <- (subdiv_edges[-1] + subdiv_edges[-length(subdiv_edges)]) / 2


##turnover
ylim_new <- c(0.95,1)

plot(age,besim_sor,type="n",
     xlim=c(458.4,433.4),
     ylim=ylim_new,
     xlab="Age (Ma)",
     ylab="Turnover")

rect(458.4,0,453,1000,col="grey97",border=NA)
rect(448.9,0,445.2,1000,col="grey97",border=NA)
rect(443.8,0,440.8,1000,col="grey97",border=NA)
rect(438.5,0,433.4,1000,col="grey97",border=NA)

polygon(c(age,rev(age)),
        c(besim_jac+sd_besim_jac,rev(besim_jac-sd_besim_jac)),
        col=alpha("red3",0.25),
        border=NA)

lines(age,besim_jac,col="red3",lwd=3)

polygon(c(age,rev(age)),
        c(besim_sor+sd_besim_sor,rev(besim_sor-sd_besim_sor)),
        col=alpha("blue",0.25),
        border=NA)

lines(age,besim_sor,col="blue",lwd=3)

legend("topright",
       c("Jaccard","Sorensen"),
       col=c("red3","blue"),
       lwd=3,
       cex=1.4)
rect_height <- 0.11*diff(ylim_new)
text_y <- rect_height/2

for(i in 1:7){
  rect(subdiv_edges[i],ylim_new[1],subdiv_edges[i+1],ylim_new[1]+rect_height,
       border="black",col="white")
}

text(text_x,ylim_new[1]+text_y,labels,cex=1.6)

box()


### beta SNE / JNE

ylim_new <- c(-0.02,0.02)

plot(age,besne_sor,type="n",
     xlim=c(458.4,433.4),
     ylim=ylim_new,
     xlab="Age (Ma)",
     ylab="Nestedness")

rect(458.4,-0.04,453,1000,col="grey97",border=NA)
rect(448.9,-0.04,445.2,1000,col="grey97",border=NA)
rect(443.8,-0.04,440.8,1000,col="grey97",border=NA)
rect(438.5,-0.04,433.4,1000,col="grey97",border=NA)

# Jaccard
polygon(c(age,rev(age)),
        c(besne_jac+sd_besne_jac,rev(besne_jac-sd_besne_jac)),
        col=alpha("red3",0.25),
        border=NA)

lines(age,besne_jac,col="red3",lwd=3)

# Sorensen
polygon(c(age,rev(age)),
        c(besne_sor+sd_besne_sor,rev(besne_sor-sd_besne_sor)),
        col=alpha("blue",0.25),
        border=NA)

lines(age,besne_sor,col="blue",lwd=3)

legend("topright",
       c("Jaccard","Sorensen"),
       col=c("red3","blue"),
       lwd=3,
       cex=1.4)

rect_height <- 0.11*diff(ylim_new)
text_y <- rect_height/2

for(i in 1:7){
  rect(subdiv_edges[i],ylim_new[1],subdiv_edges[i+1],ylim_new[1]+rect_height,
       border="black",col="white")
}

text(text_x,ylim_new[1]+text_y,labels,cex=1.6)

box()

### beta SOR / JAC

ylim_new <- c(0.96,1)

plot(age,besor_sor,type="n",
     xlim=c(458.4,433.4),
     ylim=ylim_new,
     xlab="Age (Ma)",
     ylab="beta diversity")

rect(458.4,0,453,1000,col="grey97",border=NA)
rect(448.9,0,445.2,1000,col="grey97",border=NA)
rect(443.8,0,440.8,1000,col="grey97",border=NA)
rect(438.5,0,433.4,1000,col="grey97",border=NA)

# Jaccard
polygon(c(age,rev(age)),
        c(besor_jac+sd_besor_jac,rev(besor_jac-sd_besor_jac)),
        col=alpha("red3",0.25),
        border=NA)

lines(age,besor_jac,col="red3",lwd=3)

# Sorensen
polygon(c(age,rev(age)),
        c(besor_sor+sd_besor_sor,rev(besor_sor-sd_besor_sor)),
        col=alpha("blue",0.25),
        border=NA)

lines(age,besor_sor,col="blue",lwd=3)

legend("topright",
       c("Jaccard","Sorensen"),
       col=c("red3","blue"),
       lwd=3,
       cex=1.4)

rect_height <- 0.11*diff(ylim_new)
text_y <- rect_height/2

for(i in 1:7){
  rect(subdiv_edges[i],ylim_new[1],subdiv_edges[i+1],ylim_new[1]+rect_height,
       border="black",col="white")
}

text(text_x,ylim_new[1]+text_y,labels,cex=1.6)

box()
