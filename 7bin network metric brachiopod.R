rm(list = ls())
library(segmented)
library(scales)
library(dplyr)
library(divDyn)
library(igraph)
library(bipartite)
library(maxnodf)
library(Hmisc)

setwd("/Volumes/My passport/Happy Working/Rscript/data/data reverse/subsample from Dorrach2015")

# =====================================================
# 1. 读入并生成 brachiopoda-only 数据
# =====================================================
singlelint10 <- unique(read.csv("singlelint10.csv", header = TRUE, sep = ","))

binbin <- unique(subset(singlelint10, select = c(collection_no, early_com_stage, bin, formation)))
colnames(binbin) <- c("collection_no", "early_com_stage", "bin", "formation")

OS_cells <- read.csv("OS_cells.csv", header = TRUE, sep = ",")
OS_cells <- OS_cells[, -1]
OS_cells <- OS_cells[, -9]
OS_cells <- OS_cells[, -1]

os_cells <- merge(OS_cells, binbin, by = "collection_no", all.x = TRUE)

bin7 <- unique(subset(singlelint10, select = c(collection_no, bin, genus2, phylum, environment)))
colnames(bin7) <- c("collection_no", "bin", "genus2", "phylum", "environment")

os_cells7 <- merge(os_cells, bin7, by = c("collection_no", "genus2", "bin"), all.x = TRUE)

# 这里保留 network 分析需要的列
Brachiopoda <- unique(subset(
  os_cells7,
  phylum %in% "Brachiopoda",
  select = c(collection_no, genus2, bin, early_com_stage, formation,
             phylum, environment, paleolng, paleolat, cell9, cell5)
))

brachio_cells <- Brachiopoda

cat("Brachiopoda 原始行数:", nrow(brachio_cells), "\n")

# =====================================================
# 2. 去掉 singleton
# =====================================================
genus_summary <- brachio_cells %>%
  group_by(genus2) %>%
  summarise(
    n_bin  = n_distinct(bin),
    n_cell = n_distinct(cell9),
    n_occ  = n(),
    .groups = "drop"
  )

genus_singletons <- genus_summary %>%
  filter(n_bin == 1 & n_cell == 1 & n_occ == 1)

brachio_cells_filtered <- brachio_cells %>%
  filter(!genus2 %in% genus_singletons$genus2)

cat("删除的 singleton genus 数量:", nrow(genus_singletons), "\n")
cat("Brachiopoda 过滤后行数:", nrow(brachio_cells_filtered), "\n")

# =====================================================
# 3. occurrences weighted by-list (OW) subsampling
# =====================================================
temp <- unique(subset(
  brachio_cells_filtered,
  select = c(collection_no, genus2, paleolng, paleolat, bin, cell9, cell5)
))

age <- c(455.7, 450.95, 447.05, 444.5, 442.3, 439.65, 435.95)

occ <- unique(subset(temp, select = c(collection_no, genus2, bin)))
ocs <- table(occ$bin)
print(ocs)

# brachiopoda-only 数据量可能更少，这里建议自动控制 quota
sq <- min(ocs)
#sq <- min(170, sq)
sq<- 80
vl <- 7
trial <- 500

mat <- matrix(NA, ncol = trial, nrow = vl)
mod <- mat
alpha <- mat
ave <- mat
degree_cent <- mat
beta <- mat
rich <- mat
nodf_nestedness <- mat

# =====================================================
# 4. subsampling + network calculation
# =====================================================
for (k in 1:trial) {
  
  for (i in 1:vl) {
    
    if (ocs[i] >= sq) {
      
      # 当前 bin 内 collection occurrences
      bin_dat <- subset(temp, bin == i)
      coll <- table(bin_dat$collection_no)
      coll <- sample(coll)
      
      # 需要多少个 collection 才能达到 subsampling quota
      nocc <- 0
      ncol <- 0
      
      while (nocc < sq && ncol < length(coll)) {
        ncol <- ncol + 1
        nocc <- sum(coll[1:ncol])
      }
      
      coll_names <- names(coll[1:ncol])
      
      # 只保留当前 bin，避免其他 bin 混入
      data_i <- subset(temp, collection_no %in% coll_names & bin == i)
      
      temp.geo <- data_i[, c("genus2", "cell9")]
      temp.geo.mat <- table(temp.geo)
      temp.geo.mat[temp.geo.mat > 1] <- 1
      
      # 防止矩阵太小导致图算法报错
      if (nrow(temp.geo.mat) >= 2 && ncol(temp.geo.mat) >= 2) {
        
        graph <- graph_from_biadjacency_matrix(temp.geo.mat)
        
        if (ecount(graph) > 0) {
          cfg <- cluster_fast_greedy(as.undirected(graph))
          degree_cent[i, k] <- centr_degree(graph, mode = "in", normalized = TRUE)$centralization
          ave[i, k] <- mean_distance(graph, directed = FALSE)
          mod[i, k] <- modularity(cfg)
        }
        
        nodf_nestedness[i, k] <- as.numeric(nestednodf(temp.geo.mat)$fill)
      }
      
      cols <- length(unique(data_i$collection_no))
      oc   <- nrow(data_i)
      rich[i, k] <- length(unique(data_i$genus2))
      
      if (cols > 0) {
        alpha[i, k] <- oc / cols
      }
      
      if (!is.na(alpha[i, k]) && alpha[i, k] > 0) {
        beta[i, k] <- rich[i, k] / alpha[i, k]
      }
    }
  }
}

# =====================================================
# 5. summary statistics
# =====================================================
n.mod <- apply(mod, 1, mean, na.rm = TRUE)
sd.n.mod <- apply(mod, 1, sd, na.rm = TRUE)

n.rich <- apply(rich, 1, mean, na.rm = TRUE)
sd.n.rich <- apply(rich, 1, sd, na.rm = TRUE)

n.nodf_nestedness <- apply(nodf_nestedness, 1, mean, na.rm = TRUE)
sd.n.nodf_nestedness <- apply(nodf_nestedness, 1, sd, na.rm = TRUE)

n.cent <- apply(degree_cent, 1, mean, na.rm = TRUE)
sd.n.cent <- apply(degree_cent, 1, sd, na.rm = TRUE)

n.ave <- apply(ave, 1, mean, na.rm = TRUE)
sd.n.ave <- apply(ave, 1, sd, na.rm = TRUE)

al <- apply(alpha, 1, mean, na.rm = TRUE)
sd.al <- apply(alpha, 1, sd, na.rm = TRUE)

be <- apply(beta, 1, mean, na.rm = TRUE)
sd.be <- apply(beta, 1, sd, na.rm = TRUE)

ga <- apply(rich, 1, mean, na.rm = TRUE)
sd.ga <- apply(rich, 1, sd, na.rm = TRUE)

# =====================================================
# 6. plot: Modularity
# =====================================================
op <- par(xaxs = "i", yaxs = "i")
par(cex.axis = 1.8, cex.lab = 1.8)
par(pin = c(7.5, 5.5))

bt <- 0
pto <- 1000

plot(age, n.mod, type = "n",
     xlim = c(458.4, 433.4), ylim = c(0.1, 0.9),
     xlab = "Age (Ma)", ylab = "Modularity")

rect(458.4, bt, 453, pto, border = NA, col = "grey97")
rect(448.9, bt, 445.2, pto, border = NA, col = "grey97")
rect(443.8, bt, 440.8, pto, border = NA, col = "grey97")
rect(438.5, bt, 433.4, pto, border = NA, col = "grey97")

points(age, n.mod, type = "l", col = "brown", lwd = 3)
polygon(c(age, rev(age)),
        c(n.mod + sd.n.mod, rev(n.mod - sd.n.mod)),
        col = alpha("brown", 0.2), border = NA)

rect(458.4, bt, 453, 0.18, border = "black", col = "white")
rect(453, bt, 448.9, 0.18, border = "black", col = "white")
rect(448.9, bt, 445.2, 0.18, border = "black", col = "white")
rect(445.2, bt, 443.8, 0.18, border = "black", col = "white")
rect(443.8, bt, 440.8, 0.18, border = "black", col = "white")
rect(440.8, bt, 438.5, 0.18, border = "black", col = "white")
rect(438.5, bt, 433.4, 0.18, border = "black", col = "white")

text(455.7, 0.14, "San",  cex = 1.8)
text(450.95, 0.14, "Kat1", cex = 1.8)
text(447.05, 0.14, "Kat2", cex = 1.8)
text(444.5,  0.14, "Hir",  cex = 1.8)
text(442.3,  0.14, "Rhud", cex = 1.8)
text(439.65, 0.14, "Aero", cex = 1.8)
text(435.95, 0.14, "Tely", cex = 1.8)

box()

# =====================================================
# 7. plot: NODF
# =====================================================
op <- par(xaxs = "i", yaxs = "i")
par(cex.axis = 1.8, cex.lab = 1.8)
par(pin = c(7.5, 5.5))

plot(age, n.nodf_nestedness, type = "n",
     xlim = c(458.4, 433.4), ylim = c(0, 0.5),
     xlab = "Age (Ma)", ylab = "NODF")

rect(458.4, bt, 453, pto, border = NA, col = "grey97")
rect(448.9, bt, 445.2, pto, border = NA, col = "grey97")
rect(443.8, bt, 440.8, pto, border = NA, col = "grey97")
rect(438.5, bt, 433.4, pto, border = NA, col = "grey97")

points(age, n.nodf_nestedness, type = "l", col = "purple3", lwd = 3)
polygon(c(age, rev(age)),
        c(n.nodf_nestedness + sd.n.nodf_nestedness,
          rev(n.nodf_nestedness - sd.n.nodf_nestedness)),
        col = alpha("purple", 0.2), border = NA)

rect(458.4, 0, 453, 0.05, border = "black", col = "white")
rect(453, 0, 448.9, 0.05, border = "black", col = "white")
rect(448.9, 0, 445.2, 0.05, border = "black", col = "white")
rect(445.2, 0, 443.8, 0.05, border = "black", col = "white")
rect(443.8, 0, 440.8, 0.05, border = "black", col = "white")
rect(440.8, 0, 438.5, 0.05, border = "black", col = "white")
rect(438.5, 0, 433.4, 0.05, border = "black", col = "white")

text(455.7, 0.025, "San",  cex = 1.8)
text(450.95, 0.025, "Kat1", cex = 1.8)
text(447.05, 0.025, "Kat2", cex = 1.8)
text(444.5,  0.025, "Hir",  cex = 1.8)
text(442.3,  0.025, "Rhud", cex = 1.8)
text(439.65, 0.025, "Aero", cex = 1.8)
text(435.95, 0.025, "Tely", cex = 1.8)

box()

# =====================================================
# 8. plot: Degree centrality
# =====================================================
op <- par(xaxs = "i", yaxs = "i")
par(cex.axis = 1.8, cex.lab = 1.8)
par(pin = c(7.5, 5.5))

plot(age, n.cent, type = "n",
     xlim = c(458.4, 433.4), ylim = c(-0.1, 0.8),
     xlab = "Age (Ma)", ylab = "Degree centrality")

rect(458.4, -1, 453, pto, border = NA, col = "grey97")
rect(448.9, -1, 445.2, pto, border = NA, col = "grey97")
rect(443.8, -1, 440.8, pto, border = NA, col = "grey97")
rect(438.5, -1, 433.4, pto, border = NA, col = "grey97")

points(age, n.cent, type = "l", col = "blue", lwd = 3)
polygon(c(age, rev(age)),
        c(n.cent + sd.n.cent, rev(n.cent - sd.n.cent)),
        col = alpha("blue", 0.2), border = NA)

rect(458.4, -1, 453, 0, border = "black", col = "white")
rect(453, -1, 448.9, 0, border = "black", col = "white")
rect(448.9, -1, 445.2, 0, border = "black", col = "white")
rect(445.2, -1, 443.8, 0, border = "black", col = "white")
rect(443.8, -1, 440.8, 0, border = "black", col = "white")
rect(440.8, -1, 438.5, 0, border = "black", col = "white")
rect(438.5, -1, 433.4, 0, border = "black", col = "white")

text(455.7, -0.05, "San",  cex = 1.8)
text(450.95, -0.05, "Kat1", cex = 1.8)
text(447.05, -0.05, "Kat2", cex = 1.8)
text(444.5,  -0.05, "Hir",  cex = 1.8)
text(442.3,  -0.05, "Rhud", cex = 1.8)
text(439.65, -0.05, "Aero", cex = 1.8)
text(435.95, -0.05, "Tely", cex = 1.8)

box()

# =====================================================
# 9. plot: Average path length
# =====================================================
op <- par(xaxs = "i", yaxs = "i")
par(cex.axis = 1.8, cex.lab = 1.8)
par(pin = c(7.5, 5.5))

plot(age, n.ave, type = "n",
     xlim = c(458.4, 433.4), ylim = c(1, 5),
     xlab = "Age (Ma)", ylab = "Average path length")

rect(458.4, bt, 453, pto, border = NA, col = "grey97")
rect(448.9, bt, 445.2, pto, border = NA, col = "grey97")
rect(443.8, bt, 440.8, pto, border = NA, col = "grey97")
rect(438.5, bt, 433.4, pto, border = NA, col = "grey97")

points(age, n.ave, type = "l", col = "green4", lwd = 3)
polygon(c(age, rev(age)),
        c(n.ave + sd.n.ave, rev(n.ave - sd.n.ave)),
        col = alpha("green4", 0.2), border = NA)

rect(458.4, bt, 453, 1.4, border = "black", col = "white")
rect(453, bt, 448.9, 1.4, border = "black", col = "white")
rect(448.9, bt, 445.2, 1.4, border = "black", col = "white")
rect(445.2, bt, 443.8, 1.4, border = "black", col = "white")
rect(443.8, bt, 440.8, 1.4, border = "black", col = "white")
rect(440.8, bt, 438.5, 1.4, border = "black", col = "white")
rect(438.5, bt, 433.4, 1.4, border = "black", col = "white")

text(455.7, 1.2, "San",  cex = 1.8)
text(450.95, 1.2, "Kat1", cex = 1.8)
text(447.05, 1.2, "Kat2", cex = 1.8)
text(444.5,  1.2, "Hir",  cex = 1.8)
text(442.3,  1.2, "Rhud", cex = 1.8)
text(439.65, 1.2, "Aero", cex = 1.8)
text(435.95, 1.2, "Tely", cex = 1.8)

box()


###alpha+gamma diversity
op <- par(xaxs="i", yaxs="i")
par(cex.axis=1.8, cex.lab=1.8) ##adjust the size
par(pin=c(7.5,5.5)) # adjust the position of the plot
bt<-0
pto <-1000
plot(age, al, type="n", xlim=c(458.4,433.4), ylim=c(0, 20), xlab="Age (Ma)", 
     ylab="Alpha diversity")
# smaller rectangles for subdivisions
rect(458.4, -10, 453, pto, border=NA, col="grey97")
rect(448.9, -10, 445.2, pto, border=NA, col="grey97")
rect(443.8, -10, 440.8, pto, border=NA, col="grey97")
rect(438.5, -10, 433.4, pto, border=NA, col="grey97")

points(age, al, type="l", col="red", lwd=3) # ocs
polygon(c(age, rev(age)), c(al+sd.al, rev(al-sd.al)), col = alpha("red", 0.2), border = NA)

par(new=TRUE)
plot(age, ga, type="n", xlim=c(458.4,433.4), ylim=c(-10, 90), xaxt="n", yaxt= "n", xlab="", 
     ylab="")
axis(side = 4)
points(age, ga, type="l", col="blue", lwd=3) # ocs
polygon(c(age, rev(age)), c(ga+sd.ga, rev(ga-sd.ga)), col = alpha("blue", 0.2), border = NA)

mtext("Gamma diversity", side = 4, line=3, cex=1.8)
legend("topleft", c("Alpha diversity","Gamma diversity"), col=c("red","blue"), lty=c(1,1),cex = 1.3)

rect(458.4, -10, 453, 2, border="black", col="white")
rect(453, -10, 448.9, 2, border="black", col="white")
rect(448.9, -10, 445.2, 2, border="black", col="white")
rect(445.2, -10, 443.8, 2, border="black", col="white")
rect(443.8, -10, 440.8, 2, border="black", col="white")
rect(440.8, -10, 438.5, 2, border="black", col="white")
rect(438.5, -10, 433.4, 2, border="black", col="white")
text(455.7,-4,"San",cex=1.8)
text(450.95,-4,"Kat1",cex=1.8)
text(447.05,-4,"Kat2",cex=1.8)
text(444.5,-4,"Hir",cex=1.8)
text(442.3,-4,"Rhud",cex=1.8)
text(439.65,-4,"Aero",cex=1.8)
text(435.95,-4,"Tely",cex=1.8) 
box()

