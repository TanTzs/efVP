# 读取所有结果
library(ggplot2)
library(reshape2)
library(cowplot)
load('data/data/Result/Simulation/lambda_0dot6/Result_all.RData')
load('data/data/Result/Simulation/lambda_0dot6/BV_list.RData')
# 异常处理
data_all_adjusted = data_all
# change_location = matrix(NA,ncol = 1,nrow = 2)
# for(trail in 1:500){
#   data = data_all[[trail]]
#   # if(data[1,'fGARCH']>=1e10){
#   if(data[1,'fGARCH']>=10*BV_list[[trail]][500]){
#     data[1,'fGARCH'] = BV_list[[trail]][500]
#     change_location = cbind(change_location,c(trail, 1))
#   }
#   
#   for(day in 2:nrow(data)){
#     # if(data[day,'fGARCH']>=1e10){
#     if(data[day,'fGARCH']>=10*data[day-1,'BV']){
#       data[day,'fGARCH'] = data[day-1,'BV'] # 用前一天观测进行替换
#       change_location = cbind(change_location,c(trail, day))
#     }
#   }
#   
#   data_all_adjusted[[trail]] = data
# }
# unique(change_location[1,])

# mse情况
mse = matrix(NA,ncol = 4,nrow = 500)
for(trail in 1:500){
  data = data_all_adjusted[[trail]]
  mse[trail,] = apply(data[,-c(1,2)],2,function(x) mean((x - data[,1])^2))
}
colnames(mse) = c('efVP','HAR-BV','fVP','fGARCH')

# 将 mse 矩阵转为长数据格式
mse_df <- as.data.frame(mse)
mse_df$Trial <- 1:nrow(mse_df)
mse_long <- melt(mse_df, id.vars = "Trial", variable.name = "Method", value.name = "MSE")

# 绘制密度图
cutoff = 1.3e-9
p<-ggplot(mse_long, aes(x = MSE, color = Method,fill = Method)) +
  geom_density(alpha = 0.3) +
  labs(title = "",
       x = "MSE",
       y = "Density") +
  theme_minimal() +
  theme(
    legend.position = 'top',  # 左上角
    legend.justification = 'center',   # 对齐左上角
    axis.title.x = element_text(size = 25, margin = margin(t = 25)),
    axis.title.y = element_text(size = 25, margin = margin(r = 25)),
    axis.title = element_text(size = 25),
    axis.text = element_text(size = 25),
    legend.text = element_text(size = 25),
    text = element_text(size = 12),
    legend.title = element_blank()
  )+scale_x_continuous(limits = c(0, cutoff))
print(p)

# zoomed-in
x_breaks <- seq(0, 5e-10, length.out = 3)
y_breaks <- seq(0, 1.25e+10, length.out = 3)  # 你可以根据数据设置这个值
p2<-ggplot(mse_long, aes(x = MSE, color = Method,fill = Method)) +
  geom_density(alpha = 0.3) +
  labs(title = "",
       x = "MSE",
       y = "Density") +
  theme_minimal() +
  theme(
    legend.position = 'top',  # 左上角
    legend.justification = 'center',   # 对齐左上角
    axis.title.x = element_text(size = 20, margin = margin(t = 20)),
    axis.title.y = element_text(size = 20, margin = margin(r = 20)),
    axis.title = element_text(size = 20),
    axis.text.x = element_text(size = 20, margin = margin(t = 15)),
    axis.text.y = element_text(size = 20, margin = margin(r = 15)),
    legend.text = element_text(size = 15),
    text = element_text(size = 12),
    legend.title = element_blank()
  )+
  scale_x_continuous(limits = c(0, cutoff),breaks = x_breaks) +  # 设置刻度位置
  coord_cartesian(xlim = c(0, 5e-10))+  #
  scale_y_continuous(breaks = y_breaks)
print(p2)

final_plot <- ggdraw() +
  draw_plot(p) +  # 主图
  draw_plot(p2, x = 0.45, y = 0.35, width = 0.5, height = 0.5)+  # 嵌入图，位置可调
  draw_line(
    x = c(0.47, 0.52),  # 箭头起点和终点的x坐标（相对于整个图）
    y = c(0.35, 0.4),   # 箭头起点和终点的y坐标
    arrow = arrow(length = unit(0.04, "npc")),
    size = 3,
    color = "pink")
# 显示最终图
print(final_plot)

ggsave(paste0('E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\Result\\Report\\Pic\\',
              'mse_density_lambda0dot6.pdf'), plot = final_plot, width = 15, height = 10)
# ncol(change_location)/(500*250)
