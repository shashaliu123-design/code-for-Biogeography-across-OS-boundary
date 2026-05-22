rm(list = ls())
library(stringr) # CRAN
library(chronosphere) # CRAN
library(data.table) # CRAN
library(fossilbrush) # Github
library(segmented)
library(scales)
library(divDyn)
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
library(geosphere)
library(divDyn)
library(igraph) 
library(dplyr)
library(betapart)
library(Hmisc)
#formation and occurrences subsampling


occ <- unique(subset(temp1,select=c(formation, bin, early_com_stage, mlng, mlat)))
ocs <- table(occ$bin)
sq <- min(ocs) #quota
sq <- 6
vl <- 7

trial <- 500
mat<- matrix(ncol=trial, nrow=vl)
alpha <- mat
beta <- mat
beta1 <- mat
beta2 <- mat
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
      
      allgen <- table(samplegenform$genus2, samplegenform$formation)
      beta. <- beta.multi(allgen, index.family = "sorensen")
      beta[i,k] <- beta.$beta.SIM
      beta1[i,k] <- beta.$beta.SNE
      beta2[i,k] <- beta.$beta.SOR
      a<- as.numeric(table(samplegenform$formation))
      alpha[i, k] <- mean(a)
      gamma[i, k] <- length(unique(samplegenform$genus2))
      #beta <- gamma/alpha #whitaker's beta
    }
  }
  
}


al <- apply(alpha, 1, mean)
sd.al <- apply(alpha, 1, sd)
be <- apply(beta, 1, mean)
sd.be <- apply(beta, 1, sd)
be1 <- apply(beta1, 1, mean)
sd.be1 <- apply(beta1, 1, sd)
be2 <- apply(beta2, 1, mean)
sd.be2 <- apply(beta2, 1, sd)
ga <- apply(gamma, 1, mean)
sd.ga <- apply(gamma, 1, sd)



###plot
## Beta diversity SIM
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, be, type="n", xlim=c(458.4,433.4), ylim=c(0.92, 0.97), xlab="Age (Ma)", 
     ylab="Beta diversity(SIM)")
# smaller rectangles for subdivisions
rect(458.4, bt, 453, pto, border=NA, col="grey97")
rect(448.9, bt, 445.2, pto, border=NA, col="grey97")
rect(443.8, bt, 440.8, pto, border=NA, col="grey97")
rect(438.5, bt, 433.4, pto, border=NA, col="grey97")

points(age, be, type="l", col="red", lwd=3) # ocs
polygon(c(age, rev(age)), c(be+sd.be, rev(be-sd.be)), col = alpha("red", 0.2), border = NA)
#errbar(age, be, be+sd.be, be-sd.be, add = TRUE, errbar.col = "red")
rect(458.4, bt, 453, 0.925, border="black", col="white")
rect(453, bt, 448.9, 0.925, border="black", col="white")
rect(448.9, bt, 445.2,0.925, border="black", col="white")
rect(445.2, bt, 443.8, 0.925, border="black", col="white")
rect(443.8, bt, 440.8, 0.925, border="black", col="white")
rect(440.8, bt, 438.5, 0.925, border="black", col="white")
rect(438.5, bt, 433.4, 0.925, border="black", col="white")
text(455.7,0.9225,"San",cex=1.8)
text(450.95,0.9225,"Kat1",cex=1.8)
text(447.05,0.9225,"Kat2",cex=1.8)
text(444.5,0.9225,"Hir",cex=1.8)
text(442.3,0.9225,"Rhud",cex=1.8)
text(439.65,0.9225,"Aero",cex=1.8)
text(435.95,0.9225,"Tely",cex=1.8) 

box()

## Beta diversity SNE
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, be1, type="n", xlim=c(458.4,433.4), ylim=c(-0.02, 0.02), xlab="Age (Ma)", 
     ylab="Beta diversity(SNE)")
# smaller rectangles for subdivisions
rect(458.4, -0.02, 453, pto, border=NA, col="grey97")
rect(448.9, -0.02, 445.2, pto, border=NA, col="grey97")
rect(443.8, -0.02, 440.8, pto, border=NA, col="grey97")
rect(438.5, -0.02, 433.4, pto, border=NA, col="grey97")

points(age, be1, type="l", col="blue", lwd=3) # ocs
polygon(c(age, rev(age)), c(be1+sd.be1, rev(be1-sd.be1)), col = alpha("blue", 0.2), border = NA)
#errbar(age, be1, be1+sd.be1, be1-sd.be1, add = TRUE, errbar.col = "brown")
rect(458.4, -0.02, 453, -0.0165, border="black", col="white")
rect(453, -0.02, 448.9, -0.0165, border="black", col="white")
rect(448.9, -0.02, 445.2, -0.0165, border="black", col="white")
rect(445.2, -0.02, 443.8, -0.0165, border="black", col="white")
rect(443.8, -0.02, 440.8, -0.0165, border="black", col="white")
rect(440.8, -0.02, 438.5, -0.0165, border="black", col="white")
rect(438.5, -0.02, 433.4, -0.0165, border="black", col="white")
text(455.7,-0.0184,"San",cex=1.8)
text(450.95,-0.0184,"Kat1",cex=1.8)
text(447.05,-0.0184,"Kat2",cex=1.8)
text(444.5,-0.0184,"Hir",cex=1.8)
text(442.3,-0.0184,"Rhud",cex=1.8)
text(439.65,-0.0184,"Aero",cex=1.8)
text(435.95,-0.0184,"Tely",cex=1.8) 
box()

### beta SOR
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, be2, type="n", xlim=c(458.4,433.4), ylim=c(0.94, 0.97), xlab="Age (Ma)", 
     ylab="Beta diversity(SOR)")
# smaller rectangles for subdivisions
rect(458.4, bt, 453, pto, border=NA, col="grey97")
rect(448.9, bt, 445.2, pto, border=NA, col="grey97")
rect(443.8, bt, 440.8, pto, border=NA, col="grey97")
rect(438.5, bt, 433.4, pto, border=NA, col="grey97")

points(age, be2, type="l", col="green", lwd=3) # ocs
polygon(c(age, rev(age)), c(be2+sd.be2, rev(be2-sd.be2)), col = alpha("green", 0.2), border = NA)
#errbar(age, be2, be2+sd.be2, be2-sd.be2, add = TRUE, errbar.col = "brown")
rect(458.4, bt, 453, 0.9425, border="black", col="white")
rect(453, bt, 448.9, 0.9425, border="black", col="white")
rect(448.9, bt, 445.2, 0.9425, border="black", col="white")
rect(445.2, bt, 443.8, 0.9425, border="black", col="white")
rect(443.8, bt, 440.8, 0.9425, border="black", col="white")
rect(440.8, bt, 438.5, 0.9425, border="black", col="white")
rect(438.5, bt, 433.4, 0.9425, border="black", col="white")
text(455.7,0.94125,"San",cex=1.8)
text(450.95,0.94125,"Kat1",cex=1.8)
text(447.05,0.94125,"Kat2",cex=1.8)
text(444.5,0.94125,"Hir",cex=1.8)
text(442.3,0.94125,"Rhud",cex=1.8)
text(439.65,0.94125,"Aero",cex=1.8)
text(435.95,0.94125,"Tely",cex=1.8) 
box()

##ALpha diversity 
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, al, type="n", xlim=c(458.4,433.4), ylim=c(8.8, 10.1), xlab="Age (Ma)", 
     ylab="Alpha diversity")
# smaller rectangles for subdivisions
rect(458.4, bt, 453, pto, border=NA, col="grey97")
rect(448.9, bt, 445.2, pto, border=NA, col="grey97")
rect(443.8, bt, 440.8, pto, border=NA, col="grey97")
rect(438.5, bt, 433.4, pto, border=NA, col="grey97")

points(age, al, type="l", col="orange", lwd=3) # ocs
polygon(c(age, rev(age)), c(al+sd.al, rev(al-sd.al)), col = alpha("orange", 0.2), border = NA)
#errbar(age, al, al+sd.al, al-sd.al, add = TRUE, errbar.col = "blue3")
rect(458.4, bt, 453, 8.92, border="black", col="white")
rect(453, bt, 448.9, 8.92, border="black", col="white")
rect(448.9, bt, 445.2, 8.92, border="black", col="white")
rect(445.2, bt, 443.8, 8.92, border="black", col="white")
rect(443.8, bt, 440.8, 8.92, border="black", col="white")
rect(440.8, bt, 438.5, 8.92, border="black", col="white")
rect(438.5, bt, 433.4, 8.92, border="black", col="white")
text(455.7,8.86,"San",cex=1.8)
text(450.95,8.86,"Kat1",cex=1.8)
text(447.05,8.86,"Kat2",cex=1.8)
text(444.5,8.86,"Hir",cex=1.8)
text(442.3,8.86,"Rhud",cex=1.8)
text(439.65,8.86,"Aero",cex=1.8)
text(435.95,8.86,"Tely",cex=1.8) 
box()

##
#Gamma diversity
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, ga, type="n", xlim=c(458.4,433.4), ylim=c(40, 60), xlab="Age (Ma)", 
     ylab="Gamma diversity")
# smaller rectangles for subdivisions
rect(458.4, bt, 453, pto, border=NA, col="grey97")
rect(448.9, bt, 445.2, pto, border=NA, col="grey97")
rect(443.8, bt, 440.8, pto, border=NA, col="grey97")
rect(438.5, bt, 433.4, pto, border=NA, col="grey97")

points(age, ga, type="l", col="pink3", lwd=3) # ocs
polygon(c(age, rev(age)), c(ga+sd.ga, rev(ga-sd.ga)), col = alpha("pink3", 0.2), border = NA)
#errbar(age, ga, ga+sd.ga, ga-sd.ga, add = TRUE, errbar.col = "green4")
rect(458.4, bt, 453, 41.4, border="black", col="white")
rect(453, bt, 448.9, 41.4, border="black", col="white")
rect(448.9, bt, 445.2, 41.4, border="black", col="white")
rect(445.2, bt, 443.8, 41.4, border="black", col="white")
rect(443.8, bt, 440.8, 41.4, border="black", col="white")
rect(440.8, bt, 438.5, 41.4, border="black", col="white")
rect(438.5, bt, 433.4, 41.4, border="black", col="white")
text(455.7,40.7,"San",cex=1.8)
text(450.95,40.7,"Kat1",cex=1.8)
text(447.05,40.7,"Kat2",cex=1.8)
text(444.5,40.7,"Hir",cex=1.8)
text(442.3,40.7,"Rhud",cex=1.8)
text(439.65,40.7,"Aero",cex=1.8)
text(435.95,40.7,"Tely",cex=1.8) 
box()

####alpha+gamma
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, al, type="n", xlim=c(458.4,433.4), ylim=c(8.8, 10.5), xlab="Age (Ma)", 
     ylab="Alpha diversity")
# smaller rectangles for subdivisions
rect(458.4, bt, 453, pto, border=NA, col="grey97")
rect(448.9, bt, 445.2, pto, border=NA, col="grey97")
rect(443.8, bt, 440.8, pto, border=NA, col="grey97")
rect(438.5, bt, 433.4, pto, border=NA, col="grey97")

points(age, al, type="l", col="red", lwd=3) # ocs
polygon(c(age, rev(age)), c(al+sd.al, rev(al-sd.al)), col = alpha("red", 0.2), border = NA)

par(new=TRUE)
plot(age, ga, type="n", xlim=c(458.4,433.4), ylim=c(40, 62), xaxt="n", yaxt= "n", xlab="", 
     ylab="")
axis(side = 4)
points(age, ga, type="l", col="blue", lwd=3) # ocs
polygon(c(age, rev(age)), c(ga+sd.ga, rev(ga-sd.ga)), col = alpha("blue", 0.2), border = NA)

mtext("Gamma diversity", side = 4, line=3, cex=1.8)
legend("topleft", c("Alpha diversity","Gamma diversity"), col=c("red","blue"), lty=c(1,1),cex = 1.3)

rect(458.4, bt, 453, 42, border="black", col="white")
rect(453, bt, 448.9, 42, border="black", col="white")
rect(448.9, bt, 445.2, 42, border="black", col="white")
rect(445.2, bt, 443.8, 42, border="black", col="white")
rect(443.8, bt, 440.8, 42, border="black", col="white")
rect(440.8, bt, 438.5, 42, border="black", col="white")
rect(438.5, bt, 433.4, 42, border="black", col="white")
text(455.7,41,"San",cex=1.8)
text(450.95,41,"Kat1",cex=1.8)
text(447.05,41,"Kat2",cex=1.8)
text(444.5,41,"Hir",cex=1.8)
text(442.3,41,"Rhud",cex=1.8)
text(439.65,41,"Aero",cex=1.8)
text(435.95,41,"Tely",cex=1.8) 
box()
