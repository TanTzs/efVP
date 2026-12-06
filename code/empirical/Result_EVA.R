# 导入包
library(tidyverse)
library(fDMA)
library(ggforce)
library(cowplot)
library(grid)
library(scales)
# 导入数据# scales导入数据
load('data/data/Result/Empirical/EURUSD_fgarch_30sec_Winest1250_Component90_ell10_Ln7_LongRun.RData')
df = as.data.frame(Forecasting_result)
df$Date = as.Date(df$Date)
df[,-1] = apply(df[,-1],2,as.numeric)
colnames(df) = c('Date','BV','efVP','HAR-BV','fVP','fGARCH')

# 绘制预测图像和BV
for(j in c(3:6)){
  df_long <- pivot_longer(df, 
                          cols = colnames(df)[c(2, j)], 
                          names_to = "series", 
                          values_to = "value")
  
  # 提取系列名称（变量名）
  series_main <- colnames(df)[2]   # 主变量
  series_other <- colnames(df)[j]  # 次变量
  
  # 拆分两条曲线
  df1 <- df_long %>% filter(series == series_main)
  df2 <- df_long %>% filter(series == series_other)
  
  # 创建颜色映射
  color_map <- setNames(c("black", "red"), c(series_main, series_other))
  
  p <- ggplot() +
    geom_line(data = df2, aes(x = Date, y = value, color = series),
              size = 0.6, alpha = 1) +  # 次变量：红色
    geom_line(data = df1, aes(x = Date, y = value, color = series),
              size = 1.2, alpha = 0.4) +  # 主变量：黑色
    scale_color_manual(values = color_map) +
    # 添加阴影区域
    annotate("rect",
             xmin = as.Date("2022-01-01"),
             xmax = as.Date("2023-06-01"),
             ymin = -Inf,
             ymax = Inf,
             alpha = 0.3,
             fill = "grey")+
    labs(title = '',
         x = "Date", y = "Diffusive Volatility", color = "") +
    theme_minimal()+
    theme(
      legend.position = c(0.02, 0.98),  # 图内左上角
      legend.justification = c(0, 1),  # 对齐图例左上角
      legend.direction = "vertical",  # 图例横向排列
      legend.box.margin = margin(b = 10),  # 图例与图形之间留白
      axis.title.x = element_text(size = 35, margin = margin(t = 25)),  # x轴标题离轴的距离
      axis.title.y = element_text(size = 35, margin = margin(r = 25)),  # y轴标题离轴的距离
      axis.title = element_text(size = 35),       # 坐标轴标题字体大小
      axis.text = element_text(size = 35),        # 坐标轴刻度字体大小
      legend.text = element_text(size = 35)      # 图例文字大小
    )+ scale_y_continuous(limits = c(0, 4e-04))+
    guides(color = guide_legend(override.aes = list(size = 10)))
  
  print(p)
  # ggsave(paste0('E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\Result\\Report\\Pic\\',
  #               'Vol_forecast_',colnames(df)[j],'.pdf'), plot = p, width = 15, height = 6)
}

# 绘制滚动MSE和DM.test结果
## 全部外样本结果
# MSE
round(apply(select(df,'efVP','HAR-BV','fVP','fGARCH'),2,function(x) mean((x - df$BV)^2))*10^8,3)

# DM test
f = matrix(NA, nrow = 4, ncol = nrow(df))
f[1,] = df$efVP
f[2,] = df$fVP
f[3,] = df$fGARCH
f[4,] = df$`HAR-BV`
dmtest(y = df$BV, f = f)

## 滚动MSE曲线
CalMSE_length = 250
mse = matrix(NA, ncol = 4,nrow = Winlen_fore-CalMSE_length+1)
for(date in 1:nrow(mse)){
  df_target = df[date:(date+CalMSE_length-1),]
  mse[date,] = apply(select(df_target,efVP, `HAR-BV`,fVP,fGARCH),2,function(x) mean((x-df_target$BV)^2))
}
mse = cbind(as.character(tail(df$Date,nrow(mse))),mse)
mse = as.data.frame(mse)
colnames(mse) = c('Date','efVP','HAR-BV','fVP','fGARCH')
# 全局滚动mse曲线 主图
# 手动指定颜色（你可以根据自己的喜好设定颜色）
color_map <- c(
  "efVP" = "red",
  "HAR-BV" = "black",
  "fVP" = "#1b9e77",
  "fGARCH" = "blue"
)

## 确认滚动MSE和p.value的阴影范围
xmin = df1$Date[min(which(df1$Date>='2022-01-01'))+249]
xmax = as.Date("2023-06-01")


# 主图
mse[,-1] = apply(mse[,-1],2,as.numeric)
df_long_mse <- pivot_longer(mse, 
                            cols = colnames(mse)[-1], 
                            names_to = "series", 
                            values_to = "value")
p_mse <- ggplot(df_long_mse, aes(x = as.Date(Date), y = value, color = series)) +
  geom_line(size = 1) +
  labs(title = "",
       x = "Date", y = "MSE", color = "") +
  scale_color_manual(values = color_map) +  # 添加这一行
  theme_minimal() +
  theme(
    legend.position = c(0.02, 0.98),  # 左上角
    legend.justification = c(0, 1),   # 对齐左上角
    legend.direction = "horizontal",  # 水平排列方便分行列
    axis.title.x = element_text(size = 35, margin = margin(t = 25)),
    axis.title.y = element_text(size = 35, margin = margin(r = 25)),
    axis.title = element_text(size = 35),
    axis.text = element_text(size = 35),
    legend.text = element_text(size = 35)
  ) +
  guides(
    color = guide_legend(
      override.aes = list(size = 15),
      nrow = 2,
      ncol = 2
    )
  )+
  # 添加阴影区域
  annotate("rect",
           xmin = xmin,
           xmax = xmax,
           ymin = -Inf,
           ymax = Inf,
           alpha = 0.3,
           fill = "grey")
print(p_mse)

# ggsave(paste0('E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\Result\\Report\\Pic\\',
#               'Moving_MSE_main.pdf'), plot = p_mse, width = 15, height = 6)

# 子图
mse[,-1] = apply(mse[,-1],2,as.numeric)
mse_zoom = select(mse,Date,efVP,`HAR-BV`)
df_long_mse_zoom <- pivot_longer(mse_zoom, 
                            cols = colnames(mse_zoom)[-1], 
                            names_to = "series", 
                            values_to = "value")
p_mse_zoom <- ggplot(df_long_mse, aes(x = as.Date(Date), y = value, color = series)) +
  geom_line(size = 1) +
  labs(title = "",
       x = "Date", y = "MSE", color = "") +
  scale_color_manual(values = color_map) +  # 添加这一行
  theme_minimal() +
  theme(
    legend.position = c(0.02, 0.85),  # 左上角
    legend.justification = c(0, 1),   # 对齐左上角
    legend.direction = "horizontal",  # 水平排列方便分行列
    axis.title.x = element_text(size = 35, margin = margin(t = 25)),
    axis.title.y = element_text(size = 35, margin = margin(r = 25)),
    axis.title = element_text(size = 35),
    axis.text = element_text(size = 35),
    legend.text = element_text(size = 25)
  ) +
  guides(
    color = guide_legend(
      override.aes = list(size = 15),
      nrow = 4,
      ncol = 1
    )
  )+ coord_cartesian(ylim = c(0, 5.5e-10))+
  # 添加阴影区域
  annotate("rect",
           xmin = xmin,
           xmax = xmax,
           ymin = -Inf,
           ymax = Inf,
           alpha = 0.2,
           fill = "grey")

print(p_mse_zoom)
# ggsave(paste0('E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\Result\\Report\\Pic\\',
              # 'Moving_MSE_zoom.pdf'), plot = p_mse_zoom, width = 15, height = 6)

## 滚动p-value曲线
Cal_p.value_length = 250
p.value_mat = matrix(NA, ncol = 3,nrow = Winlen_fore-Cal_p.value_length+1)
for(date in 1:nrow(mse)){
  df_target = df[date:(date+Cal_p.value_length-1),]
  f = matrix(NA, nrow = 4, ncol = nrow(df_target))
  f[1,] = df_target$efVP
  f[2,] = df_target$fVP
  f[3,] = df_target$fGARCH
  f[4,] = df_target$`HAR-BV`
  dmtest.result = dmtest(y = df_target$BV, f = f)
  p.value_mat[date,] = as.numeric(dmtest.result[,4])
}
p.value_mat = cbind(as.character(tail(df$Date,nrow(p.value_mat))),p.value_mat)
p.value_mat = as.data.frame(p.value_mat)
colnames(p.value_mat) = c('Date','vs.fVP','vs.fGARCH','vs.HAR-BV')
# 全局滚动p.value曲线 主图
color_map <- c(
  "efVP" = "red",
  "vs.HAR-BV" = "black",
  "vs.fVP" = "#1b9e77",
  "vs.fGARCH" = "blue"
)


p.value_mat[,-1] = apply(p.value_mat[,-1],2,as.numeric)
df_long_p.value_mat <- pivot_longer(p.value_mat, 
                            cols = colnames(p.value_mat)[-1], 
                            names_to = "series", 
                            values_to = "value")
p_p.value_mat <- ggplot(df_long_p.value_mat, aes(x = as.Date(Date), y = value, color = series)) +
  geom_line(size = 1) +
  labs(title = "",
       x = "Date", y = "p-value", color = "") +
  scale_color_manual(values = color_map) +  # 添加这一行
  theme_minimal() +
  theme(
    legend.position = c(0.25, 1),  # 左上角
    legend.justification = c(0, 1),   # 对齐左上角
    legend.direction = "vertical",  # 水平排列方便分行列
    axis.title.x = element_text(size = 35, margin = margin(t = 25)),
    axis.title.y = element_text(size = 35, margin = margin(r = 25)),
    axis.title = element_text(size = 35),
    axis.text = element_text(size = 35),
    legend.text = element_text(size = 35)
  ) +
  guides(
    color = guide_legend(
      override.aes = list(size = 5),
      nrow = 1,
      ncol = 3
    )
  )+
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "red", size = 1)+
  # 添加阴影区域
  annotate("rect",
           xmin = xmin,
           xmax = xmax,
           ymin = -Inf,
           ymax = Inf,
           alpha = 0.2,
           fill = "grey")
print(p_p.value_mat)
# ggsave(paste0('E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\Result\\Report\\Pic\\',
#               'Moving_p_value_main.pdf'), plot = p_p.value_mat, width = 15, height = 6)

# 0.05以下的曲线情况
p_p.value_mat_below <- ggplot(df_long_p.value_mat, aes(x = as.Date(Date), y = value, color = series)) +
  geom_line(size = 1) +
  labs(title = "",
       x = "Date", y = "p-value", color = "") +
  scale_color_manual(values = color_map) +  # 添加这一行
  theme_minimal() +
  theme(
    legend.position = 'top',  # 左上角
    legend.justification = 'center',   # 对齐左上角
    legend.direction = "vertical",  # 水平排列方便分行列
    axis.title.x = element_text(size = 35, margin = margin(t = 25)),
    axis.title.y = element_text(size = 35, margin = margin(r = 25)),
    axis.title = element_text(size = 35),
    axis.text = element_text(size = 35),
    legend.text = element_text(size = 35)
  ) +
  guides(
    color = guide_legend(
      override.aes = list(size = 5),
      nrow = 1,
      ncol = 3
    )
  )+
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "red", size = 1)+ 
  coord_cartesian(ylim = c(0, 0.05))+
  # 添加阴影区域
  annotate("rect",
           xmin = xmin,
           xmax = xmax,
           ymin = -Inf,
           ymax = Inf,
           alpha = 0.2,
           fill = "grey")

print(p_p.value_mat_below)
# ggsave(paste0('E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\Result\\Report\\Pic\\',
#               'Moving_p_value_below.pdf'), plot = p_p.value_mat_below, width = 15, height = 6)


