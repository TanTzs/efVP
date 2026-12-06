load("E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\EURUSD.RData")
library(tidyverse)
library(zoo)
### 1.2.1 调整trading day周期 ####
price_mat = pricemin_mat
time_knot = '18:00:00'
time_knot_index = which(price_mat[,1] == time_knot)

# 因为TICKDATA要求周日下午18:00开盘，周五下午18:00 收盘
# 为此我们将每天的数据设置为由前一天的下午18:00至当天下午18:00

# 周日到周四18:00-24:00的数据
price_morning = price_mat[time_knot_index:nrow(price_mat),-ncol(price_mat)]
price_morning = price_morning[,c(1,which(weekdays(as.Date(colnames(price_morning)[-1])) %in% c('Sunday',"Monday", "Tuesday", "Wednesday", "Thursday"))+1)]

# 对应周一到周五00:00-18:00的数据
# 可被填补的周日到周四的日期
morning_index_canbepaste = colnames(price_morning)[which((as.Date(colnames(price_morning)[-1])+1)%in%colnames(price_mat))+1]
# 用于填补的周一到周五的日期
afternoon_index_2paste = (as.Date(colnames(price_morning)[-1])+1)[which((as.Date(colnames(price_morning)[-1])+1)%in%colnames(price_mat))]
# 保留可被填补的日期
price_morning = price_morning[,c(1,which(colnames(price_morning)%in%morning_index_canbepaste))]
# 填补
price_afternoon = price_mat[1:time_knot_index,c(1,which(colnames(price_mat)%in%afternoon_index_2paste))]
price_mat = rbind(price_morning,price_afternoon[-1,])

### 1.2.2 去除缺失值超过0.5%的日期
na.ratio.vec = apply(price_mat,2,function(x) sum(is.na(x))/length(x))
price_mat = price_mat[,na.ratio.vec<=0.20] 
price_mat = as.data.frame(price_mat)
price_mat[,-1] = apply(price_mat[,-1],2,as.numeric)

# 对剩余缺失值进行填补.
price_mat = lapply(price_mat,function(x) na.locf(x,na.rm = FALSE)) # 对剩余缺失值用前一个值进行替代.
price_mat = lapply(price_mat,function(x) na.locf(x,fromLast = TRUE,na.rm = FALSE))
price_mat = as_tibble(price_mat)

### 1.2.3 去除隔夜效应
overnight_adjRatio = as.numeric(price_mat[nrow(price_mat),-c(1,ncol(price_mat))]/price_mat[1,-c(1,2)])
overnight_cum_adjRatio = cumprod(overnight_adjRatio)
price_mat [,-c(1,2)] = t(apply(price_mat[,-c(1,2)],1,function(x) x*overnight_cum_adjRatio))
price_mat = as_tibble(price_mat)

# RV signature Plot
rv_iter = c(1,2,3,4,5,10,20,30,60,120,180,240,300)
rv_sig = c()
for(i in 1:length(rv_iter)){
  freq_iter = rv_iter[i]
  rv_vec = apply(price_mat[seq(1,nrow(price_mat),by = freq_iter),-1],2,function(x) sum(diff(log(x))^2))
  rv_sig = c(rv_sig, mean(rv_vec))
}
library(ggplot2)

# 准备数据框
plot_data <- data.frame(
  sampling_time = rv_iter,
  rv_value = rv_sig,
  label = paste0(rv_iter)
)

# 绘图
signature_plot = ggplot(plot_data, aes(x = sampling_time, y = rv_value)) +
  geom_line(color = "#2c3e50", size = 1) +          # 深色线条
  geom_point(color = "#e74c3c", size = 3) +         # 红色数据点
  scale_x_continuous(breaks = plot_data$sampling_time[which(rv_iter %in%c(1,30,60,120,180,240,300))], 
                     labels = plot_data$label[which(rv_iter %in%c(1,30,60,120,180,240,300))]) +    # 自定义刻度与标签
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.1))) +
  theme_minimal() +                                 # 极简主题
  labs(
    x = "Sampling Interval (in seconds)",
    y = "Realized Volatility"
  ) +
  theme(
    panel.grid.minor = element_blank(),             # 隐藏次级网格
    # axis.text.x = element_text(angle = 0, vjust = 0.5),
    axis.text.x  = element_text(size = 30, margin = margin(t = 30)),   # 刻度 → 标题的间距
    axis.title.x = element_text(size = 20,face = "bold", margin = margin(t = 15)),   # 标题 → 图形的间距
    axis.text.y  = element_text(size = 30, margin = margin(r = 10)),   # y 轴刻度 → y 轴标题
    axis.title.y = element_text(size = 30, margin = margin(r = 15)),    # y 轴标题 → 图形的间距
    plot.margin = margin(t = 10, r = 50, b = 10, l = 10)
  )
print(signature_plot)
ggsave(
  filename = file.path('E:\\FunVolPrediction\\FunVolPrediction\\signaturePlot.pdf'),
  plot = signature_plot,
  width = 12,
  height = 6,
  device = cairo_pdf
)
