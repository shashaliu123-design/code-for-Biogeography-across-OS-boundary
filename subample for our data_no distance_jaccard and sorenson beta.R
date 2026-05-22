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
beta3 <- mat
beta4 <- mat
beta5 <- mat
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
      beta. <- beta.multi(allgen, index.family = "jaccard")
      beta3[i,k] <- beta.$beta.JTU
      beta4[i,k] <- beta.$beta.JNE
      beta5[i,k] <- beta.$beta.JAC
      a<- as.numeric(table(samplegenform$formation))
      alpha[i, k] <- mean(a)
      gamma[i, k] <- length(unique(samplegenform$genus2))
      #beta <- gamma/alpha #whitaker's beta
    }
  }
  
}


be3 <- apply(beta3, 1, mean)
sd.be3 <- apply(beta3, 1, sd)
be4 <- apply(beta4, 1, mean)
sd.be4 <- apply(beta4, 1, sd)
be5 <- apply(beta5, 1, mean)
sd.be5 <- apply(beta5, 1, sd)




###plot
## Beta diversity JTU and SIM
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, be3, type="n", xlim=c(458.4,433.4), ylim=c(0.92, 1), xlab="Age (Ma)", 
     ylab="Turnover")
# smaller rectangles for subdivisions
rect(458.4, bt, 453, pto, border=NA, col="grey97")
rect(448.9, bt, 445.2, pto, border=NA, col="grey97")
rect(443.8, bt, 440.8, pto, border=NA, col="grey97")
rect(438.5, bt, 433.4, pto, border=NA, col="grey97")

points(age, be3, type="l", col="red3", lwd=3) # ocs
polygon(c(age, rev(age)), c(be3+sd.be3, rev(be3-sd.be3)), col = alpha("red3", 0.2), border = NA)
points(age, be, type="l", col="blue", lwd=3) # ocs
polygon(c(age, rev(age)), c(be+sd.be, rev(be-sd.be)), col = alpha("blue", 0.2), border = NA)
legend("topright", c("Jaccard","Sorenson"), col=c("red3","blue"), lty=c(1,1),cex = 1.3)

#errbar(age, be, be+sd.be, be-sd.be, add = TRUE, errbar.col = "red")
rect(458.4, bt, 453, 0.928, border="black", col="white")
rect(453, bt, 448.9, 0.928, border="black", col="white")
rect(448.9, bt, 445.2,0.928, border="black", col="white")
rect(445.2, bt, 443.8, 0.928, border="black", col="white")
rect(443.8, bt, 440.8, 0.928, border="black", col="white")
rect(440.8, bt, 438.5, 0.928, border="black", col="white")
rect(438.5, bt, 433.4, 0.928, border="black", col="white")
text(455.7,0.924,"San",cex=1.8)
text(450.95,0.924,"Kat1",cex=1.8)
text(447.05,0.924,"Kat2",cex=1.8)
text(444.5,0.924,"Hir",cex=1.8)
text(442.3,0.924,"Rhud",cex=1.8)
text(439.65,0.924,"Aero",cex=1.8)
text(435.95,0.924,"Tely",cex=1.8) 

box()

## Beta diversity JNE and NES

op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8)
par(pin=c(7.5,5.5))

# 计算原始曲线范围
ymin <- min(c(be1 - sd.be1, be4 - sd.be4))
ymax <- max(c(be1 + sd.be1, be4 + sd.be4))
yrange <- ymax - ymin
curve_center <- (ymax + ymin) / 2

# 新纵轴范围（增加上下留白）
ylim_new <- c(0, 1.6 * yrange)

# 纵轴中心
y_center <- mean(ylim_new)

# 缩放因子（减小振幅）
scale_factor <- 0.35

# 缩放曲线并移动到中间
be4_scaled <- (be4 - curve_center) * scale_factor + y_center
be1_scaled <- (be1 - curve_center) * scale_factor + y_center
sd_be4_scaled <- sd.be4 * scale_factor
sd_be1_scaled <- sd.be1 * scale_factor

# 绘图框架
plot(age, be4_scaled, type="n",
     xlim=c(458.4,433.4),
     ylim=ylim_new,
     xlab="Age (Ma)",
     ylab="Nestedness")

# 灰色背景区
rect(458.4, 0, 453, 1000, border=NA, col="grey97")
rect(448.9, 0, 445.2, 1000, border=NA, col="grey97")
rect(443.8, 0, 440.8, 1000, border=NA, col="grey97")
rect(438.5, 0, 433.4, 1000, border=NA, col="grey97")

# Jaccard 曲线
points(age, be4_scaled, type="l", col="red3", lwd=3)
polygon(c(age, rev(age)),
        c(be4_scaled + sd_be4_scaled,
          rev(be4_scaled - sd_be4_scaled)),
        col = alpha("red3", 0.2),
        border = NA)

# Sorenson 曲线
points(age, be1_scaled, type="l", col="blue", lwd=3)
polygon(c(age, rev(age)),
        c(be1_scaled + sd_be1_scaled,
          rev(be1_scaled - sd_be1_scaled)),
        col = alpha("blue", 0.2),
        border = NA)

# 图例
legend("topright",
       c("Jaccard","Sorenson"),
       col=c("red3","blue"),
       lty=c(1,1),
       cex=1.3)

# --------底部时间分区---------
n_subdiv <- 7
subdiv_edges <- c(458.4, 453, 448.9, 445.2, 443.8, 440.8, 438.5, 433.4)

# 按y轴比例计算矩形高度（保持比例不变）
rect_height <- 0.11 * diff(ylim_new)

text_y <- rect_height / 2

for(i in 1:n_subdiv){
  rect(subdiv_edges[i], 0, subdiv_edges[i+1], rect_height,
       border="black", col="white")
}

labels <- c("San","Kat1","Kat2","Hir","Rhud","Aero","Tely")
text_x <- (subdiv_edges[-1] + subdiv_edges[-length(subdiv_edges)]) / 2

text(text_x, text_y, labels, cex=1.8)

box()




### beta JAC and SOR
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, be5, type="n", xlim=c(458.4,433.4), ylim=c(0.942, 0.99), xlab="Age (Ma)", 
     ylab="Beta diversity")
# smaller rectangles for subdivisions
rect(458.4, bt, 453, pto, border=NA, col="grey97")
rect(448.9, bt, 445.2, pto, border=NA, col="grey97")
rect(443.8, bt, 440.8, pto, border=NA, col="grey97")
rect(438.5, bt, 433.4, pto, border=NA, col="grey97")

points(age, be5, type="l", col="red3", lwd=3) # ocs
polygon(c(age, rev(age)), c(be5+sd.be5, rev(be5-sd.be5)), col = alpha("red3", 0.2), border = NA)
points(age, be2, type="l", col="blue", lwd=3) # ocs
polygon(c(age, rev(age)), c(be2+sd.be2, rev(be2-sd.be2)), col = alpha("blue", 0.2), border = NA)
legend("topright", c("Jaccard","Sorenson"), col=c("red3","blue"), lty=c(1,1),cex = 1.3)

#errbar(age, be2, be2+sd.be2, be2-sd.be2, add = TRUE, errbar.col = "brown")
rect(458.4, bt, 453, 0.947, border="black", col="white")
rect(453, bt, 448.9, 0.947, border="black", col="white")
rect(448.9, bt, 445.2, 0.947, border="black", col="white")
rect(445.2, bt, 443.8, 0.947, border="black", col="white")
rect(443.8, bt, 440.8, 0.947, border="black", col="white")
rect(440.8, bt, 438.5, 0.947, border="black", col="white")
rect(438.5, bt, 433.4, 0.947, border="black", col="white")
text(455.7,0.9445,"San",cex=1.8)
text(450.95,0.9445,"Kat1",cex=1.8)
text(447.05,0.9445,"Kat2",cex=1.8)
text(444.5,0.9445,"Hir",cex=1.8)
text(442.3,0.9445,"Rhud",cex=1.8)
text(439.65,0.9445,"Aero",cex=1.8)
text(435.95,0.9445,"Tely",cex=1.8) 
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

points(age, al, type="l", col="orange2", lwd=3) # ocs
polygon(c(age, rev(age)), c(al+sd.al, rev(al-sd.al)), col = alpha("orange2", 0.2), border = NA)

par(new=TRUE)
plot(age, ga, type="n", xlim=c(458.4,433.4), ylim=c(40, 62), xaxt="n", yaxt= "n", xlab="", 
     ylab="")
axis(side = 4)
points(age, ga, type="l", col="green3", lwd=3) # ocs
polygon(c(age, rev(age)), c(ga+sd.ga, rev(ga-sd.ga)), col = alpha("green3", 0.2), border = NA)

mtext("Gamma diversity", side = 4, line=3, cex=1.8)
legend("topright", c("Alpha diversity","Gamma diversity"), col=c("orange2","green3"), lty=c(1,1),cex = 1.3)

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
