rm(list = ls())

library(segmented)
library(scales)
library(divDyn)
library(dplyr)
library(geosphere)
library(igraph)
library(betapart)
library(Hmisc)

setwd("/Volumes/My passport/Happy Working/Rscript/data/data reverse/subsample from Dorrach2015")

# =====================================================
# 1. 读入并生成 brachiopod-only 数据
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

Os_cells <- unique(subset(
  os_cells7,
  select = c(collection_no, early_com_stage, formation, phylum, bin, genus2, cell9, environment)
))

Brachiopoda <- unique(subset(Os_cells, phylum %in% "Brachiopoda"))

# 以后都用这个对象
brachio_cells <- Brachiopoda

# 把分析所需坐标信息补回来
coord_info <- unique(subset(
  os_cells7,
  select = c(collection_no, genus2, bin, paleolng, paleolat, geoplate_rev_com)
))

brachio_cells <- merge(
  brachio_cells,
  coord_info,
  by = c("collection_no", "genus2", "bin"),
  all.x = TRUE
)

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

cat("删除的 genus 数量:", nrow(genus_singletons), "\n")
cat("Brachiopoda 原始行数:", nrow(brachio_cells), "\n")
cat("Brachiopoda 过滤后行数:", nrow(brachio_cells_filtered), "\n")

# =====================================================
# 3. one occurrence per genus per collection
# =====================================================
unioccu <- unique(subset(
  brachio_cells_filtered,
  select = c(collection_no, genus2, paleolng, paleolat,
             early_com_stage, geoplate_rev_com, bin, formation)
))

age <- c(455.7, 450.95, 447.05, 444.5, 442.3, 439.65, 435.95)

# check occurrence numbers per collection
occ <- table(unioccu$collection_no)

# 至少 10 个 occurrences 的 collection
t <- occ[occ > 10]
temp <- subset(unioccu, collection_no %in% names(t))
temp <- subset(temp, !is.na(paleolng) & paleolng != "" &
                 !is.na(paleolat) & paleolat != "")

# =====================================================
# 4. formation mean coordinates
# =====================================================
temp. <- unique(data.frame(temp$paleolng, temp$paleolat, temp$formation))
colnames(temp.) <- c("lng", "lat", "formation")

f <- unique(temp$formation)

mat <- data.frame()
for (h in 1:length(f)) {
  coor <- subset(temp., formation == f[h])
  mlng <- mean(as.numeric(coor$lng), na.rm = TRUE)
  mlat <- mean(as.numeric(coor$lat), na.rm = TRUE)
  coornew <- data.frame(formation = f[h], mlng = mlng, mlat = mlat)
  mat <- rbind(mat, coornew)
}

temp1 <- merge(temp, mat, by = "formation")

# =====================================================
# 5. formation and occurrences subsampling
# =====================================================
occ <- unique(subset(temp1, select = c(formation, bin, early_com_stage, mlng, mlat)))
ocs <- table(occ$bin)

print(ocs)

sq <- min(ocs)
#sq <- min(6, sq)
vl <- 7
trial <- 500

mat <- matrix(NA, ncol = trial, nrow = vl)

alpha <- mat
gamma <- mat

# Sorensen
beta_sim <- mat
beta_sne <- mat
beta_sor <- mat

# Jaccard
beta_jtu <- mat
beta_jne <- mat
beta_jac <- mat

for (k in 1:trial) {
  
  for (i in 1:vl) {
    
    if (ocs[i] >= sq) {
      
      bin_dat <- subset(occ, bin == i)
      coll <- table(bin_dat$formation)
      
      n_form <- min(2, length(coll))
      coll <- sample(coll, n_form)
      
      sampleform <- subset(temp1, formation %in% names(coll) & bin == i)
      
      samplegen <- data.frame()
      
      for (j in 1:length(coll)) {
        genocc <- subset(sampleform, formation == names(coll[j]))
        
        if (nrow(genocc) >= 10) {
          gen <- sample_n(genocc, 10)
        } else {
          gen <- genocc
        }
        
        samplegen <- rbind(samplegen, gen)
      }
      
      samplegenform <- unique(subset(samplegen, select = c(genus2, formation)))
      allgen <- table(samplegenform$genus2, samplegenform$formation)
      
      if (nrow(allgen) >= 2 && ncol(allgen) >= 2) {
        
        # Sorensen
        beta_sor_res <- beta.multi(allgen, index.family = "sorensen")
        beta_sim[i, k] <- beta_sor_res$beta.SIM
        beta_sne[i, k] <- beta_sor_res$beta.SNE
        beta_sor[i, k] <- beta_sor_res$beta.SOR
        
        # Jaccard
        beta_jac_res <- beta.multi(allgen, index.family = "jaccard")
        beta_jtu[i, k] <- beta_jac_res$beta.JTU
        beta_jne[i, k] <- beta_jac_res$beta.JNE
        beta_jac[i, k] <- beta_jac_res$beta.JAC
      }
      
      a <- as.numeric(table(samplegenform$formation))
      alpha[i, k] <- mean(a, na.rm = TRUE)
      gamma[i, k] <- length(unique(samplegenform$genus2))
    }
  }
}

# =====================================================
# 6. summaries
# =====================================================
al <- apply(alpha, 1, mean, na.rm = TRUE)
sd.al <- apply(alpha, 1, sd, na.rm = TRUE)

ga <- apply(gamma, 1, mean, na.rm = TRUE)
sd.ga <- apply(gamma, 1, sd, na.rm = TRUE)

# Sorensen
be  <- apply(beta_sim, 1, mean, na.rm = TRUE)
sd.be  <- apply(beta_sim, 1, sd, na.rm = TRUE)

be1 <- apply(beta_sne, 1, mean, na.rm = TRUE)
sd.be1 <- apply(beta_sne, 1, sd, na.rm = TRUE)

be2 <- apply(beta_sor, 1, mean, na.rm = TRUE)
sd.be2 <- apply(beta_sor, 1, sd, na.rm = TRUE)

# Jaccard
be3 <- apply(beta_jtu, 1, mean, na.rm = TRUE)
sd.be3 <- apply(beta_jtu, 1, sd, na.rm = TRUE)

be4 <- apply(beta_jne, 1, mean, na.rm = TRUE)
sd.be4 <- apply(beta_jne, 1, sd, na.rm = TRUE)

be5 <- apply(beta_jac, 1, mean, na.rm = TRUE)
sd.be5 <- apply(beta_jac, 1, sd, na.rm = TRUE)

# =====================================================
# 7. plot 1: Turnover (JTU + SIM)
# =====================================================
op <- par(xaxs = "i", yaxs = "i")
par(cex.axis = 1.8, cex.lab = 1.8)
par(pin = c(7.5, 5.5))

bt <- 0
pto <- 1000

plot(age, be3, type = "n",
     xlim = c(458.4, 433.4),
     ylim = c(0.55, 1),
     xlab = "Age (Ma)",
     ylab = "Turnover")

rect(458.4, bt, 453, pto, border = NA, col = "grey97")
rect(448.9, bt, 445.2, pto, border = NA, col = "grey97")
rect(443.8, bt, 440.8, pto, border = NA, col = "grey97")
rect(438.5, bt, 433.4, pto, border = NA, col = "grey97")

points(age, be3, type = "l", col = "red3", lwd = 3)
polygon(c(age, rev(age)),
        c(be3 + sd.be3, rev(be3 - sd.be3)),
        col = alpha("red3", 0.2), border = NA)

points(age, be, type = "l", col = "blue", lwd = 3)
polygon(c(age, rev(age)),
        c(be + sd.be, rev(be - sd.be)),
        col = alpha("blue", 0.2), border = NA)

legend("topright", c("Jaccard", "Sorensen"),
       col = c("red3", "blue"), lty = c(1, 1), cex = 1.3)

rect(458.4, bt, 453, 0.6, border = "black", col = "white")
rect(453, bt, 448.9, 0.6, border = "black", col = "white")
rect(448.9, bt, 445.2, 0.6, border = "black", col = "white")
rect(445.2, bt, 443.8, 0.6, border = "black", col = "white")
rect(443.8, bt, 440.8, 0.6, border = "black", col = "white")
rect(440.8, bt, 438.5, 0.6, border = "black", col = "white")
rect(438.5, bt, 433.4, 0.6, border = "black", col = "white")

text(455.7, 0.575, "San",  cex = 1.8)
text(450.95, 0.575, "Kat1", cex = 1.8)
text(447.05, 0.575, "Kat2", cex = 1.8)
text(444.5,  0.575, "Hir",  cex = 1.8)
text(442.3,  0.575, "Rhud", cex = 1.8)
text(439.65, 0.575, "Aero", cex = 1.8)
text(435.95, 0.575, "Tely", cex = 1.8)

box()

# =====================================================
# 8. plot 2: Nestedness (JNE + SNE)
# =====================================================
op <- par(xaxs = "i", yaxs = "i")
par(cex.axis = 1.8, cex.lab = 1.8)
par(pin = c(7.5, 5.5))

ymin <- min(c(be1 - sd.be1, be4 - sd.be4), na.rm = TRUE)
ymax <- max(c(be1 + sd.be1, be4 + sd.be4), na.rm = TRUE)
yrange <- ymax - ymin
curve_center <- (ymax + ymin) / 2

ylim_new <- c(0, 1.6 * yrange)
y_center <- mean(ylim_new)
scale_factor <- 0.35

be4_scaled <- (be4 - curve_center) * scale_factor + y_center
be1_scaled <- (be1 - curve_center) * scale_factor + y_center
sd_be4_scaled <- sd.be4 * scale_factor
sd_be1_scaled <- sd.be1 * scale_factor

plot(age, be4_scaled, type = "n",
     xlim = c(458.4, 433.4),
     ylim = ylim_new,
     xlab = "Age (Ma)",
     ylab = "Nestedness")

rect(458.4, 0, 453, 1000, border = NA, col = "grey97")
rect(448.9, 0, 445.2, 1000, border = NA, col = "grey97")
rect(443.8, 0, 440.8, 1000, border = NA, col = "grey97")
rect(438.5, 0, 433.4, 1000, border = NA, col = "grey97")

points(age, be4_scaled, type = "l", col = "red3", lwd = 3)
polygon(c(age, rev(age)),
        c(be4_scaled + sd_be4_scaled,
          rev(be4_scaled - sd_be4_scaled)),
        col = alpha("red3", 0.2),
        border = NA)

points(age, be1_scaled, type = "l", col = "blue", lwd = 3)
polygon(c(age, rev(age)),
        c(be1_scaled + sd_be1_scaled,
          rev(be1_scaled - sd_be1_scaled)),
        col = alpha("blue", 0.2),
        border = NA)

legend("topright",
       c("Jaccard", "Sorensen"),
       col = c("red3", "blue"),
       lty = c(1, 1),
       cex = 1.3)

subdiv_edges <- c(458.4, 453, 448.9, 445.2, 443.8, 440.8, 438.5, 433.4)
rect_height <- 0.11 * diff(ylim_new)
text_y <- rect_height / 2

for (i in 1:7) {
  rect(subdiv_edges[i], 0, subdiv_edges[i + 1], rect_height,
       border = "black", col = "white")
}

labels <- c("San", "Kat1", "Kat2", "Hir", "Rhud", "Aero", "Tely")
text_x <- (subdiv_edges[-1] + subdiv_edges[-length(subdiv_edges)]) / 2
text(text_x, text_y, labels, cex = 1.8)

box()

# =====================================================
# 9. plot 3: Total beta (JAC + SOR)
# =====================================================
op <- par(xaxs = "i", yaxs = "i")
par(cex.axis = 1.8, cex.lab = 1.8)
par(pin = c(7.5, 5.5))

bt <- 0
pto <- 1000

plot(age, be5, type = "n",
     xlim = c(458.4, 433.4),
     ylim = c(0.7, 0.98),
     xlab = "Age (Ma)",
     ylab = "Beta diversity")

rect(458.4, bt, 453, pto, border = NA, col = "grey97")
rect(448.9, bt, 445.2, pto, border = NA, col = "grey97")
rect(443.8, bt, 440.8, pto, border = NA, col = "grey97")
rect(438.5, bt, 433.4, pto, border = NA, col = "grey97")

points(age, be5, type = "l", col = "red3", lwd = 3)
polygon(c(age, rev(age)),
        c(be5 + sd.be5, rev(be5 - sd.be5)),
        col = alpha("red3", 0.2), border = NA)

points(age, be2, type = "l", col = "blue", lwd = 3)
polygon(c(age, rev(age)),
        c(be2 + sd.be2, rev(be2 - sd.be2)),
        col = alpha("blue", 0.2), border = NA)

legend("topright", c("Jaccard", "Sorensen"),
       col = c("red3", "blue"), lty = c(1, 1), cex = 1.3)

rect(458.4, bt, 453, 0.73, border = "black", col = "white")
rect(453, bt, 448.9, 0.73, border = "black", col = "white")
rect(448.9, bt, 445.2, 0.73, border = "black", col = "white")
rect(445.2, bt, 443.8, 0.73, border = "black", col = "white")
rect(443.8, bt, 440.8, 0.73, border = "black", col = "white")
rect(440.8, bt, 438.5, 0.73, border = "black", col = "white")
rect(438.5, bt, 433.4, 0.73, border = "black", col = "white")

text(455.7,  0.715, "San",  cex = 1.8)
text(450.95, 0.715, "Kat1", cex = 1.8)
text(447.05, 0.715, "Kat2", cex = 1.8)
text(444.5,  0.715, "Hir",  cex = 1.8)
text(442.3,  0.715, "Rhud", cex = 1.8)
text(439.65, 0.715, "Aero", cex = 1.8)
text(435.95, 0.715, "Tely", cex = 1.8)

box()

# =====================================================
# 10. plot 4: alpha + gamma
# =====================================================
op <- par(xaxs = "i", yaxs = "i")
par(cex.axis = 1.8, cex.lab = 1.8)
par(pin = c(7.5, 5.5))

bt <- 0
pto <- 1000

plot(age, al, type = "n",
     xlim = c(458.4, 433.4),
     ylim = c(8, 11),
     xlab = "Age (Ma)",
     ylab = "Alpha diversity")

rect(458.4, bt, 453, pto, border = NA, col = "grey97")
rect(448.9, bt, 445.2, pto, border = NA, col = "grey97")
rect(443.8, bt, 440.8, pto, border = NA, col = "grey97")
rect(438.5, bt, 433.4, pto, border = NA, col = "grey97")

points(age, al, type = "l", col = "orange2", lwd = 3)
polygon(c(age, rev(age)),
        c(al + sd.al, rev(al - sd.al)),
        col = alpha("orange2", 0.2), border = NA)

par(new = TRUE)
plot(age, ga, type = "n",
     xlim = c(458.4, 433.4),
     ylim = c(15, 20),
     xaxt = "n", yaxt = "n",
     xlab = "", ylab = "")

axis(side = 4)

points(age, ga, type = "l", col = "green3", lwd = 3)
polygon(c(age, rev(age)),
        c(ga + sd.ga, rev(ga - sd.ga)),
        col = alpha("green3", 0.2), border = NA)

mtext("Gamma diversity", side = 4, line = 3, cex = 1.8)

legend("topright",
       c("Alpha diversity", "Gamma diversity"),
       col = c("orange2", "green3"),
       lty = c(1, 1),
       cex = 1.3)

rect(458.4, bt, 453, 42, border = "black", col = "white")
rect(453, bt, 448.9, 42, border = "black", col = "white")
rect(448.9, bt, 445.2, 42, border = "black", col = "white")
rect(445.2, bt, 443.8, 42, border = "black", col = "white")
rect(443.8, bt, 440.8, 42, border = "black", col = "white")
rect(440.8, bt, 438.5, 42, border = "black", col = "white")
rect(438.5, bt, 433.4, 42, border = "black", col = "white")

text(455.7,  41, "San",  cex = 1.8)
text(450.95, 41, "Kat1", cex = 1.8)
text(447.05, 41, "Kat2", cex = 1.8)
text(444.5,  41, "Hir",  cex = 1.8)
text(442.3,  41, "Rhud", cex = 1.8)
text(439.65, 41, "Aero", cex = 1.8)
text(435.95, 41, "Tely", cex = 1.8)

box()