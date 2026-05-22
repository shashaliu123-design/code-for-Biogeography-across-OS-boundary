rm(list = ls())

setwd("/Volumes/My passport/Happy Working/Rscript/data/data reverse/subsample from Dorrach2015")

library(dplyr)
library(ggplot2)
library(ggpubr)

#--------------------------------------------------
# 0. 读取数据
#--------------------------------------------------
df <- read.csv("os_cells_new.csv")
names(df) <- tolower(names(df))

df <- df %>% 
  filter(!is.na(bin), !is.na(cell9), !is.na(genus2))

df$bin <- as.numeric(df$bin)

#--------------------------------------------------
# 1. 每个属的首次出现 bin（FAD）
#--------------------------------------------------
genus_fad <- df %>%
  group_by(genus2) %>%
  summarise(fad = min(bin), .groups = "drop")

df <- df %>% left_join(genus_fad, by = "genus2")

#--------------------------------------------------
# 2. 定义相邻 bin 对
#--------------------------------------------------
bin_pairs <- data.frame(
  bin1 = 1:6,
  bin2 = 2:7
)

#--------------------------------------------------
# 3. 逐对 bin 计算 occupancy
#--------------------------------------------------
pairwise_occ <- lapply(1:nrow(bin_pairs), function(i){
  
  b1 <- bin_pairs$bin1[i]
  b2 <- bin_pairs$bin2[i]
  
  # FAD ≤ b1，且在 b1 和 b2 都出现的属
  valid_genera <- df %>%
    filter(fad <= b1, bin %in% c(b1, b2)) %>%
    distinct(genus2, bin) %>%
    count(genus2) %>%
    filter(n == 2) %>%
    pull(genus2)
  
  df_sub <- df %>%
    filter(genus2 %in% valid_genera, bin %in% c(b1, b2))
  
  # 每个 genus 在每个 bin 的 cell 数
  genus_cells <- df_sub %>%
    group_by(bin, genus2) %>%
    summarise(genus_cells = n_distinct(cell9), .groups = "drop")
  
  # 每个 bin 的总 cell 数（有属的分类）
  #total_cells <- df_sub %>%
  #  group_by(bin) %>%
  #  summarise(total_cells = n_distinct(cell9), .groups = "drop")
  # 分母是所有含属的格子总数
  total_cells <- df %>%
    filter(bin %in% c(b1, b2)) %>%
    group_by(bin) %>%
    summarise(total_cells = n_distinct(cell9), .groups = "drop")
  
  genus_cells %>%
    left_join(total_cells, by = "bin") %>%
    mutate(
      occupancy = genus_cells / total_cells,
      comparison = paste0("Bin ", b1, " → ", b2)
    )
}) %>% bind_rows()

#--------------------------------------------------
# 4. bin → 时代名映射（作图专用）
#--------------------------------------------------
bin_levels <- c("1","2","3","4","5","6","7")
bin_labels <- c(
  "Sandbian",
  "Katian 1",
  "Katian 2",
  "Hirnantian",
  "Rhuddanian",
  "Aeronian",
  "Telychian"
)

pairwise_occ$bin_num <- pairwise_occ$bin   # 统计用
pairwise_occ$bin <- factor(
  pairwise_occ$bin,
  levels = bin_levels,
  labels = bin_labels
)

#--------------------------------------------------
# 5. facet 图：每一对相邻 bin
#--------------------------------------------------
P <- ggplot(pairwise_occ, aes(x = bin, y = occupancy)) +
  geom_violin(fill = "gray85", color = "gray30", trim = FALSE) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  facet_wrap(~ comparison, scales = "free_y") +
  theme_minimal(base_size = 14) +
  labs(
    title = "Pairwise Geographic Occupancy Changes\n(Time-restricted surviving genera)",
    x = "Stage",
    y = "Geographic Occupancy"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

print(P)

#--------------------------------------------------
# 6. comparison → 时代 → 时代（legend）
#--------------------------------------------------
comparison_levels <- paste0("Bin ", 1:6, " → ", 2:7)
comparison_labels <- paste(
  bin_labels[1:6],
  "→",
  bin_labels[2:7]
)

pairwise_occ$comparison <- factor(
  pairwise_occ$comparison,
  levels = comparison_levels,
  labels = comparison_labels
)

#--------------------------------------------------
# 7. 合并图：所有相邻 bin
#--------------------------------------------------
P_all <- ggplot(
  pairwise_occ,
  aes(
    x = bin,
    y = occupancy,
    fill = comparison
  )
) +
  geom_violin(trim = FALSE, alpha = 0.5, color = NA) +
  geom_boxplot(width = 0.08, outlier.shape = NA, alpha = 0.6) +
  scale_fill_brewer(palette = "Set2") +
  theme_minimal(base_size = 14) +
  labs(
    title = "Geographic Occupancy of surviving genera",
    x = " ",
    y = "Geographic Occupancy",
    fill = "Stage comparison"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

print(P_all)

#--------------------------------------------------
# 8. Wilcoxon 检验（继续用数值 bin，不受 factor 影响）
#--------------------------------------------------
wilcox_results <- pairwise_occ %>%
  group_by(comparison) %>%
  summarise(
    bin1 = min(bin_num),
    bin2 = max(bin_num),
    n_bin1 = sum(bin_num == bin1),
    n_bin2 = sum(bin_num == bin2),
    median_bin1 = median(occupancy[bin_num == bin1], na.rm = TRUE),
    median_bin2 = median(occupancy[bin_num == bin2], na.rm = TRUE),
    p_value = wilcox.test(
      occupancy[bin_num == bin1],
      occupancy[bin_num == bin2],
      exact = FALSE
    )$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    delta_median = median_bin2 - median_bin1,
    direction = ifelse(delta_median > 0, "Increase", "Decrease")
  )

wilcox_results

P_all <- ggplot(
  pairwise_occ,
  aes(
    x = bin,
    y = occupancy,
    fill = comparison
  )
) +
  geom_violin(trim = FALSE, alpha = 0.5, color = NA) +
  geom_boxplot(width = 0.08, outlier.shape = NA, alpha = 0.6) +
  scale_fill_brewer(palette = "Set2") +
  theme_minimal(base_size = 14) +
  labs(
    title = "Geographic Occupancy of surviving genera",
    x = " ",
    y = "Geographic Occupancy",
    fill = "Stage comparison"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

library(ggpubr)

# 注意：这里用的是factor标签（不是数字！）
my_comparisons <- list(
  c("Sandbian", "Katian 1"),
  c("Katian 1", "Katian 2"),
  c("Katian 2", "Hirnantian"),
  c("Hirnantian", "Rhuddanian"),
  c("Rhuddanian", "Aeronian"),
  c("Aeronian", "Telychian")
)

#--------------------------------------------------
# 计算每个 bin 的 median（用于箭头）
#--------------------------------------------------
meds <- pairwise_occ %>%
  group_by(bin) %>%
  summarise(median_occ = median(occupancy), .groups = "drop")

#--------------------------------------------------
# 箭头方向
#--------------------------------------------------
compare_df <- lapply(seq_along(my_comparisons), function(i){
  
  g1 <- my_comparisons[[i]][1]
  g2 <- my_comparisons[[i]][2]
  
  m1 <- meds$median_occ[meds$bin == g1]
  m2 <- meds$median_occ[meds$bin == g2]
  
  arrow <- ifelse(m2 > m1, "↑", "↓")
  
  data.frame(g1 = g1, g2 = g2, label = arrow)
}) %>% bind_rows()

#--------------------------------------------------
# 阶梯式高度（关键！）
#--------------------------------------------------
y_base <- max(pairwise_occ$occupancy, na.rm = TRUE)

compare_df$y <- y_base + c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
label_y <- y_base + c(-0.04, 0.01, 0.06, 0.11, 0.16, 0.21)

P_sig <- P_all +
  stat_compare_means(
    comparisons = my_comparisons,
    method = "wilcox.test",
    label = "p.signif",
    label.y = label_y,
    hide.ns = TRUE,
    size = 5,
    tip.length = 0.01,
    bracket.size = 0.5,
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")
    )
  )

#--------------------------------------------------
# 箭头位置（x 需要是 numeric）
#--------------------------------------------------
compare_df$x <- c(1.7, 2.7, 3.7, 4.7, 5.7, 6.7)

P_final <- P_sig +
  geom_text(
    data = compare_df,
    aes(x = x, y = y, label = label),
    size = 6,
    inherit.aes = FALSE
  )

print(P_final)


