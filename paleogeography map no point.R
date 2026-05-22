rm(list = ls())

# ================== 加载包 ==================
library(dplyr)
library(ggplot2)
library(viridis)
library(patchwork)
library(terra)
library(purrr)
library(scales)

setwd("/Volumes/My passport/PhD/OS biogeography manuscript（paper1）/First review - 26.2.26/paper revise/extinction map")

# ================== 古地理底图 ==================
paleo_449 <- rast("raster_Map1a PALEOMAP PaleoAtlas_449.00Ma.tif", lyrs = 1:3)
paleo_445 <- rast("raster_Map1a PALEOMAP PaleoAtlas_445.00Ma.tif", lyrs = 1:3)
paleo_441 <- rast("raster_Map1a PALEOMAP PaleoAtlas_441.00Ma.tif", lyrs = 1:3)

ext(paleo_449) <- ext(-180, 180, -90, 90)
ext(paleo_445) <- ext(-180, 180, -90, 90)
ext(paleo_441) <- ext(-180, 180, -90, 90)

to_df <- function(r){
  as.data.frame(r, xy=TRUE) %>%
    rename(red=3, green=4, blue=5) %>%
    mutate(fill_color = rgb(red/255, green/255, blue/255)) %>%
    select(x,y,fill_color)
}

paleo_df_449 <- to_df(paleo_449)
paleo_df_445 <- to_df(paleo_445)
paleo_df_441 <- to_df(paleo_441)

# ================== 数据 ==================
os_cells <- read.csv("os_cells_new.csv", stringsAsFactors = FALSE)

# 去 singleton + 建格子
os_cells <- os_cells %>%
  group_by(genus2) %>%
  filter(!(n_distinct(bin)==1 & n_distinct(cell9)==1 & n()==1)) %>%
  ungroup() %>%
  mutate(
    lat_bin = floor(paleolat/10)*10,
    lng_bin = floor(paleolng/10)*10
  )

# ================== Foote extinction ==================
foote_extinction <- function(N_b, N_bt){
  if(N_b==0) return(NA_real_)
  if(N_bt==0) return(NA_real_)   # ⭐避免 Inf 污染色标
  -log(N_bt/N_b)
}

# ================== grid data ==================
grid_bin2 <- os_cells %>% filter(bin==2) %>% distinct(genus2)
grid_bin3 <- os_cells %>% filter(bin==3) %>% distinct(genus2, lat_bin, lng_bin)
grid_bin4 <- os_cells %>% filter(bin==4) %>% distinct(genus2, lat_bin, lng_bin)
grid_bin5 <- os_cells %>% filter(bin==5) %>% distinct(genus2, lat_bin, lng_bin)
grid_bin6 <- os_cells %>% filter(bin==6) %>% distinct(genus2)

# ================== extinction计算 ==================
calc_ext_grid <- function(data_now, data_prev, data_next){
  
  data_now %>%
    group_by(lat_bin, lng_bin) %>%
    summarise(
      genus_list = list(genus2),
      N_total = n(),
      .groups="drop"
    ) %>%
    mutate(
      N_b  = map_dbl(genus_list, ~sum(.x %in% data_prev$genus2)),
      N_bt = map_dbl(genus_list, ~sum(.x %in% data_prev$genus2 & .x %in% data_next$genus2)),
      ext_rate = map2_dbl(N_b, N_bt, foote_extinction)
    ) %>%
    select(-genus_list)
}

# ================== 三个时期 ==================
grid_kat2 <- calc_ext_grid(grid_bin3, grid_bin2, grid_bin4)
grid_hirn <- calc_ext_grid(grid_bin4, grid_bin3, grid_bin5)
grid_rhud <- calc_ext_grid(grid_bin5, grid_bin4, grid_bin6)

# ================== ⭐统一色标范围 ==================
all_ext <- c(grid_kat2$ext_rate,
             grid_hirn$ext_rate,
             grid_rhud$ext_rate)

# 去掉 NA / Inf
all_ext <- all_ext[is.finite(all_ext)]

# ⭐推荐：去极端值（论文更稳）
ext_limits <- quantile(all_ext, c(0.01, 0.99), na.rm = TRUE)

# ================== 绘图函数（无点 + 统一色标） ==================
plot_map <- function(paleo_df, grid_df, title, limits){
  
  ggplot() +
    
    geom_raster(
      data=paleo_df,
      aes(x=x,y=y),
      fill=paleo_df$fill_color,
      alpha=0.8
    ) +
    
    geom_tile(
      data=grid_df,
      aes(x=lng_bin+5, y=lat_bin+5, fill=ext_rate),
      width=10, height=10,
      color="black",
      alpha=0.9
    ) +
    
    geom_text(
      data=grid_df,
      aes(x=lng_bin+5, y=lat_bin+5, label=N_total),
      color="white",
      size=3,
      fontface="bold"
    ) +
    
    scale_fill_viridis(
      option="plasma",
      limits = limits,          # ⭐统一色标
      oob = squish,             # ⭐压缩超出范围值
      na.value="gray90",
      name="Extinction rate"
    ) +
    
    coord_fixed(
      xlim=c(-180,180),
      ylim=c(-90,90),
      expand=FALSE
    ) +
    
    theme_bw() +
    labs(title=title, x="Paleolongitude", y="Paleolatitude") +
    
    theme(
      legend.position="bottom",
      legend.key.width=unit(3,"cm"),
      axis.ticks=element_blank(),
      panel.grid=element_blank()
    )
}

# ================== 三张图 ==================
plot_kat2 <- plot_map(paleo_df_449, grid_kat2, "Katian2", ext_limits)
plot_hirn <- plot_map(paleo_df_445, grid_hirn, "Hirnantian", ext_limits)
plot_rhud <- plot_map(paleo_df_441, grid_rhud, "Rhuddanian", ext_limits)

plot_kat2
plot_hirn
plot_rhud

# ================== （可选）拼图 ==================
plot_kat2 + plot_hirn + plot_rhud + plot_layout(ncol = 1)