df_filtered <- df[df$Date >= as.Date("2022-01-01") & df$Date <= as.Date("2023-06-01"), ]
  df_long <- pivot_longer(df_filtered, 
                          cols = colnames(df)[c(2, 3,4)], 
                          names_to = "series", 
                          values_to = "value")
  
  # 提取系列名称（变量名）
  series_main <- colnames(df)[2]   # 主变量
  series_efVP <- colnames(df)[3]  # 次变量
  series_HAR <- colnames(df)[4]  # 次变量
  
  # 拆分两条曲线
  df1 <- df_long %>% filter(series == series_main)
  df2 <- df_long %>% filter(series == series_efVP)
  df3 <- df_long %>% filter(series == series_HAR)
  
  # 创建颜色映射
  color_map <- setNames(c("black", "red",'blue'), c(series_main, series_efVP, series_HAR))
  
  p <- ggplot() +
    geom_line(data = df3, aes(x = Date, y = value, color = series),
             size = 1, alpha = 1) +  # 次变量：红色
    geom_line(data = df2, aes(x = Date, y = value, color = series),
              size = 1, alpha = 1) +  # 次变量：红色
    geom_line(data = df1, aes(x = Date, y = value, color = series),
              size = 1.2, alpha = 0.4) +  # 主变量：黑色
    # 添加阴影区域
    # annotate("rect",
    #          xmin = as.Date("2022-07-01"),
    #          xmax = as.Date("2022-08-10"),
    #          ymin = -Inf,
    #          ymax = Inf,
    #          alpha = 0.2,
    #          fill = "grey")+
    # # 添加阴影区域
    # annotate("rect",
    #          xmin = as.Date("2022-09-15"),
    #          xmax = as.Date("2022-10-10"),
    #          ymin = -Inf,
    #          ymax = Inf,
    #          alpha = 0.2,
    #          fill = "grey")+
    # scale_color_manual(values = color_map) +
    # annotate("rect",
    #          xmin = as.Date("2023-03-01"),
    #          xmax = as.Date("2023-04-01"),
    #          ymin = -Inf,
    #          ymax = Inf,
    #          alpha = 0.2,
    #          fill = "grey")+
    scale_color_manual(values = color_map) +
    labs(title = '',
         x = "Date", y = "Diffusive Volatility", color = "") +
    theme_minimal()+
    theme(
      legend.position = c(0.02, 0.98),  # 图内左上角
      legend.justification = c(0, 1),  # 对齐图例左上角
      legend.direction = "horizontal",  # 图例横向排列
      legend.box.margin = margin(b = 10),  # 图例与图形之间留白
      axis.title.x = element_text(size = 35, margin = margin(t = 25)),  # x轴标题离轴的距离
      axis.title.y = element_text(size = 35, margin = margin(r = 25)),  # y轴标题离轴的距离
      axis.title = element_text(size = 35),       # 坐标轴标题字体大小
      # axis.text = element_text(size = 35),        # 坐标轴刻度字体大小
      axis.text.x = element_text(margin = margin(t = 25),size = 35),        # 坐标轴刻度字体大小
      axis.text.y = element_text(margin = margin(r = 25),size = 35),        # 坐标轴刻度字体大小
      legend.text = element_text(size = 35)      # 图例文字大小
    )+ scale_y_continuous(limits = c(0, 1.5e-04))+
    guides(color = guide_legend(override.aes = list(size = 10)))
  print(p)
  ggsave(paste0('E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\Result\\Report\\Pic\\',
                'local_efVP_HAR_compare.pdf'), plot = p, width = 15, height = 6)
 
  round(apply(select(df_filtered,'efVP','HAR-BV','fVP','fGARCH'),2,function(x) mean((x - df_filtered$BV)^2))*10^8,3)
  
  # DM test
  f = matrix(NA, nrow = 4, ncol = nrow(df_filtered))
  f[1,] = df_filtered$efVP
  f[2,] = df_filtered$fVP
  f[3,] = df_filtered$fGARCH
  f[4,] = df_filtered$`HAR-BV`
  dmtest(y = df_filtered$BV, f = f)
    