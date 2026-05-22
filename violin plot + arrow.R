rm(list = ls())
setwd("/Volumes/My passport/Happy Working/Rscript/data/data reverse/subsample from Dorrach2015")

library(dplyr)
library(ggplot2)
library(divDyn)
library(igraph) 

# 读取数据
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
# 标准化列名
names(df) <- tolower(names(df))

# 删除没有bin或cell的记录
df <- df %>% filter(!is.na(bin), !is.na(cell9), !is.na(genus2))

# 计算每个bin中每个genus的cell数量
genus_cell_counts <- df %>%
  group_by(bin, genus2) %>%
  summarise(genus_cells = n_distinct(cell9), .groups = "drop")

# 计算每个bin中总的有化石cell数量
total_cell_counts <- df %>%
  group_by(bin) %>%
  summarise(total_cells = n_distinct(cell9), .groups = "drop")

# 合并并计算occupancy
merged <- genus_cell_counts %>%
  left_join(total_cell_counts, by = "bin") %>%
  mutate(occupancy = genus_cells / total_cells) %>%
  filter(!is.na(occupancy), !is.na(bin))

merged <- merged %>%
  mutate(color_group = ifelse(as.numeric(bin) <= 4, "#009270", "#B3E1B6"))
# 绘制violin plot
P <- ggplot(merged, aes(x = as.factor(bin), y = occupancy, fill = color_group)) +
  geom_violin(color = "gray30", trim = FALSE) +
  geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white") +
  scale_fill_identity() +  # 直接使用自定义颜色
  scale_x_discrete(labels = c("Sand", "Kat1", "Kat2", "Hir", "Rhud", "Aero", "Tely")) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Genus Geographic Occupancy Distribution",
    x = "",
    y = "Geographic Occupancy"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 14),
    axis.text.y = element_text(angle = 0, hjust = 0.5, size = 14),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.y = element_line(color = "gray95", linewidth = 0.4)
    
  )

print(P)


library(ggpubr)

my_comparisons <- list(
  c("1", "2"),
  c("2", "3"),
  c("3", "4"),
  c("4", "5"),
  c("5", "6"),
  c("6", "7")
)

# 第一步：计算每组的中位数
meds <- merged %>%
  group_by(bin) %>%
  summarise(median_occ = median(occupancy), .groups = "drop")

# 第二步：计算两两比较 + 箭头
compare_df <- lapply(seq_along(my_comparisons), function(i){
  g1 <- my_comparisons[[i]][1]
  g2 <- my_comparisons[[i]][2]
  
  # 中位数
  m1 <- meds$median_occ[meds$bin == g1]
  m2 <- meds$median_occ[meds$bin == g2]
  
  # 箭头：第二组 > 第一组？
  arrow <- ifelse(m2 > m1, "↑", "↓")
  
  data.frame(g1 = g1, g2 = g2, label = arrow)
}) %>% bind_rows()

# 添加 y 位置（与你的 label.y 对应）
compare_df$y <- c(0.89, 0.95, 1, 1.05, 1.1, 1.15)

####

P_sig <- P +
  stat_compare_means(
    comparisons = my_comparisons,
    method = "wilcox.test",
    label = "p.signif",
    label.y = c(0.85, 0.90, 0.95, 1.00, 1.05, 1.10),
    hide.ns = TRUE,
    size = 5,
    tip.length = 0.01,
    bracket.size = 0.5,
    signif.y.position = NULL,
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")  # 强制最多三颗星
    )
  )
####
P_final <- P_sig +
  geom_text(
    data = compare_df,
    aes(x = c(1.6, 2.65, 3.65, 4.65, 5.65, 6.65), 
        y = y + 0.055, 
        label = label),
    size = 6,
    inherit.aes = FALSE
  )


print(P_final)


###显示wilcox_table

# ======================
# 生成 wilcox_table（含 n1 / n2）
# ======================

# 确保 bin 为字符型
merged$bin <- as.character(merged$bin)

my_comparisons <- list(
  c("1", "2"),
  c("2", "3"),
  c("3", "4"),
  c("4", "5"),
  c("5", "6"),
  c("6", "7")
)

wilcox_results <- lapply(my_comparisons, function(pair){
  
  g1 <- pair[1]
  g2 <- pair[2]
  
  x1 <- merged %>% filter(bin == g1) %>% pull(occupancy)
  x2 <- merged %>% filter(bin == g2) %>% pull(occupancy)
  
  test <- wilcox.test(x1, x2, exact = FALSE)
  
  data.frame(
    bin1 = g1,
    bin2 = g2,
    n1 = length(x1),
    n2 = length(x2),
    median1 = median(x1),
    median2 = median(x2),
    p_value = test$p.value
  )
})

wilcox_table <- bind_rows(wilcox_results)

wilcox_table
