setwd("/Volumes/My passport/Happy Working/Rscript/data/data reverse") 

# 读入数据
cleangeoplate1 <- read.csv("cleangeoplate-1.csv")
cleangeoplate2 <- read.csv("cleangeoplate-2.csv")
cleangeoplate3 <- read.csv("cleangeoplate-3.csv")

library(dplyr)

cleangeoplate <- read.csv("cleangeoplate-3.csv")

#--------------------------------------------------
# 1. 按 collection 去重（关键！）
#--------------------------------------------------
df <- cleangeoplate %>%
  distinct(collection_no, geoplate, geoplate_rev, geoplate_rev_com)

#--------------------------------------------------
# 2. 定义状态
#--------------------------------------------------
df <- df %>%
  mutate(
    status = case_when(
      is.na(geoplate) & !is.na(geoplate_rev) ~ "filled_missing",
      !is.na(geoplate) & geoplate != geoplate_rev ~ "corrected",
      geoplate == geoplate_rev ~ "unchanged",
      TRUE ~ "other"
    )
  )

#--------------------------------------------------
# 3. 统计数量 & 比例
#--------------------------------------------------
summary_table <- df %>%
  group_by(status) %>%
  summarise(n = n()) %>%
  mutate(percent = round(100 * n / nrow(df), 2))

summary_table
