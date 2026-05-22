rm(list = ls())
library(stringr) # CRAN
library(chronosphere) # CRAN
library(data.table) # CRAN
library(segmented)
library(scales)
library(divDyn)
library(geosphere)
library(igraph) 
library(dplyr)
library(betapart)
library(Hmisc)
library(vegan)
setwd("/Volumes/My passport/Happy Working/Rscript/data/data reverse/subsample from Dorrach2015")
os_cells <-read.csv("os_cells_new.csv", header = T, sep = ",")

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

#one occurrence per genus per collection
unioccu <- unique(subset(os_cells_filtered, select=c(collection_no, genus2, paleolng, paleolat, early_com_stage,
                                            geoplate_rev_com,bin,formation)))
age <- c(455.7, 450.95, 447.05, 444.5, 442.3, 439.65, 435.95)
##check occurrence numbers per formation
occ <- table(unioccu$collection_no)

#set the minimum number of occurrences per formation as 10
t <- occ[occ>10]
temp <- subset(unioccu, collection_no %in% names(t))
temp <- subset(temp, !paleolng=="")
temp. <- unique(data.frame(temp$paleolng, temp$paleolat, temp$formation))
f <- unique(temp$formation)
colnames(temp.) <- c("lng", "lat", "formation")
mat <- data.frame()
for (h in 1:length(f)){
  coor <- subset(temp., formation==f[h])
  mlng <- mean(coor$lng)
  mlat <- mean(coor$lat)
  coornew <- data.frame(f[h], mlng, mlat)
  mat <- rbind(mat, coornew)
}
colnames(mat) <- c("formation", "mlng", "mlat")
temp1 <- merge(temp, mat, by="formation")

#formation and occurrences subsampling


occ <- unique(subset(temp1,select=c(formation, bin, early_com_stage, mlng, mlat)))
ocs <- table(occ$bin)
sq <- min(ocs) #quota
sq <- 6
vl <- 7

trial <- 500
mat<- matrix(ncol=trial, nrow=vl)
beta_rc <- mat
beta <- mat
beta1 <- mat
beta2 <- mat
beta_ses <- mat
alpha <- mat
gamma <- mat
# Build subsampled data frame smat

for (k in 1:trial) {
  
  for (i in 1:vl) {
    
    if (ocs[i] >= sq)  {
      
      # list number of formations in bins and collections and sort randomly
      bin <- subset(occ, bin==i)
      coll <- table(bin$formation)
      coll <- sample(coll,6)
      sampleform <- subset(temp1, formation %in% names(coll))
      samplecoor <- unique(data.frame(sampleform$mlng, sampleform$mlat, sampleform$formation))
      
      
      samplegen <- data.frame()
      for (j in 1:length(coll)){
        genocc <- subset(sampleform, formation == names(coll[j]))
        gen <- sample_n(genocc, 10)  ### sample 10 rows
        samplegen <- rbind(samplegen, gen)
      }
      samplegenform <- unique(subset(samplegen, select=c(genus2, formation)))
      
      # rows = formations, cols = genera
      allgen <- table(samplegenform$formation, samplegenform$genus2)
      allgen <- as.matrix(allgen)
      allgen[allgen > 0] <- 1 # ensure presence-absence
      
      # observed beta
      beta.obs <- beta.multi(allgen, index.family = "sorensen")
      beta[i,k] <- beta.obs$beta.SIM
      beta1[i,k] <- beta.obs$beta.SNE
      beta2[i,k] <- beta.obs$beta.SOR
      
      a <- rowSums(allgen)
      alpha[i,k] <- mean(a)
      gamma[i,k] <- ncol(allgen)
      
      pm <- raupcrick(allgen, null="r1", nsimul = 999)
      om <- mean(pm)
      beta_rc[i,k] <- om
      
      beta_ses[i,k] <- (beta.obs$beta.SOR - mean(pm)) / sd(pm)
    }
  }
  
}

be <- apply(beta, 1, mean)
sd.be <- apply(beta, 1, sd)
be1 <- apply(beta1, 1, mean)
sd.be1 <- apply(beta1, 1, sd)
be2 <- apply(beta2, 1, mean)
sd.be2 <- apply(beta2, 1, sd)
be.rc <- apply(beta_rc, 1, mean)
be.ses <- apply(beta_ses, 1, mean, na.rm=TRUE)

# ------------------ plot 2: RC vs Sorensen ------------------
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000

plot(age, be2, type="l", col="blue", lwd=3,
     ylim=c(0.7,1.1), xlim=c(458.4,433.4),xlab="Age (Ma)", ylab="Dissimilarity")

lines(age, be.rc, col="black", lwd=3)

legend("topleft",
       c("Sorensen", "Raup-Crick"),
       col=c("blue","black"), lwd=3)

# ------------------ plot 3: SES ------------------
plot(age, be.ses, type="l", col="darkgreen", lwd=3,
     xlab="Age (Ma)", xlim=c(458.4,433.4), ylim=c(0,0.3),
     ylab="SES (βSOR)")

abline(h=0, lty=2)

