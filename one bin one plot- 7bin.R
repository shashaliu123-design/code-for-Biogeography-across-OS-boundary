rm(list = ls())
setwd("/Volumes/My passport/Happy Working/Rscript/data/data reverse/subsample from Dorrach2015")

library(dplyr)
library(ggplot2)
library(divDyn)
library(igraph) 

os_cells <- read.csv("os_cells_new.csv")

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

df <- os_cells_filtered
# Subsample for bin = 1

occ <- unique(subset(df,select=c(collection_no, genus2, bin)))
ocs <- table(occ$bin)
sq <- min(ocs) #quota

sq <- 170
bin_df <- subset(df, bin == 7)

# Count occurrences per collection
coll_counts <- table(bin_df$collection_no)

# Randomize order of collections
coll_counts <- sample(coll_counts)

# Select collections until reaching quota
nocc <- 0
ncol <- 0
while (nocc < sq & ncol < length(coll_counts)) {
  ncol <- ncol + 1
  nocc <- sum(coll_counts[1:ncol])
}

# Get selected collection IDs
selected_collections <- names(coll_counts[1:ncol])

# Subset the data
data_sub <- subset(bin_df, collection_no %in% selected_collections)

# 如果你希望严格控制记录数为 sq，可以随机抽取到 sq 条：
if (nrow(data_sub) > sq) {
  data_sub <- data_sub[sample(nrow(data_sub), sq), ]
}

# 查看结果
nrow(data_sub)
table(data_sub$collection_no)

######

library(igraph)

# 1. 准备数据
genus <- as.character(data_sub$genus2)
cell <- as.character(data_sub$cell9)

# 创建丰度矩阵（presence-absence）
el_matrix <- table(genus, cell)
el_matrix[el_matrix >= 1] <- 1  # 转换为二值

# 3. 创建 bipartite 图
graph1 <- graph_from_biadjacency_matrix(el_matrix)

# 4. 设置布局
set.seed(500)  # 保证每次布局一致
l <- layout_with_fr(graph1)  # fruchterman.reingold

# 5. 设置节点大小（根据度数）
V(graph1)$size <- igraph::degree(graph1) * 0.3 + 5


# 6. 设置节点颜色：前 nrow(el_matrix) 是 genus，后 ncol(el_matrix) 是 cell
V(graph1)$color <- c(
  rep("gray60", nrow(el_matrix)),  # genus
  rep("red", ncol(el_matrix))      # cell
)

# 7. 设置节点标签颜色
V(graph1)$label.color <- c(
  rep("red", nrow(el_matrix)),    # genus 标签红色
  rep("black", ncol(el_matrix))   # cell 标签黑色
)

# 8. 设置标签字体为斜体
V(graph1)$label.font <- 3

# 9. 设置边宽
E(graph1)$width <- 1

# 10. 绘图
plot(graph1, layout = l,
     vertex.label.cex = 0.8)

