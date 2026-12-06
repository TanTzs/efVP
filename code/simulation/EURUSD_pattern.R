# 提取金融资产的波动率模式

# 1 设置 ####
library(lubridate)
date_vec <- as.Date(colnames(price_mat)[-1])
P1_start = 2019
P1_end = 2023
price_mat = price_mat[,which(year(date_vec)%in%c(P1_start:P1_end))+1]  # 筛选2019-2023年的数据

# 2 提取价格数据 ####
price_vec = rep(NA, 2880*(ncol(price_mat)-1)+1)
price_vec[1:2881] = unlist(price_mat[,2])
for(date in 3:ncol(price_mat)){
  print(date)
  price_vec[(2881 + (date-3)*(2880)+1): (2881 + (date-3)*(2880)+2880)] = unlist(price_mat[-1,date])
}
price_vec_adjust  = price_vec

# 3 估计波动率均值图像 ####
Return_vec = diff(log(price_vec_adjust)) # 对数收益率计算
data_n = 2880
RV = sapply(seq(1, length(Return_vec), by = data_n), 
            function(i) sum(Return_vec[i:min(i+data_n-1, length(Return_vec))]^2));
BV = sapply(seq(1, length(Return_vec), by = data_n),
            function(i) (pi/2)*sum(abs(Return_vec[i:min(i+data_n-2,length(Return_vec)-1)])*
                                     abs(Return_vec[(i+1):min(i+data_n-1,length(Return_vec))])))
un_A = 3*sqrt(pmin(BV,RV))*(1/data_n)^(3/8)
Return_truncated = Return_vec
Return_truncated[abs(Return_truncated)>=rep(un_A,each = data_n)] = 0
kappa = seq(0.01,1,by = 0.01)
ell = 10
data_N = length(Return_vec)/data_n
Vol_df = sapply(kappa,SpotVol_Est,data_N = data_N, data_n = data_n,
                ell = ell, Return_truncated = Return_truncated) 
Vol_mean = apply(Vol_df,2,mean)

## 3.1 平滑波动率均值 ####
kappa_vec= kappa # 网格数
kappa_vec = c(0,kappa)
xout = seq(0,1,by=1/86400)

g1_est_square = Vol_mean
g1_est_square = append(g1_est_square,g1_est_square[length(g1_est_square)],0)
g1_smooth_square = spline(kappa_vec,g1_est_square,xout = xout)
plot(g1_smooth_square$x,g1_smooth_square$y,type = 'l')

## save
write.table(g1_smooth_square$y,file=(paste0('data\\data\\DGP_data\\Pattern\\',P1_start,'_to_',P1_end,'_g_I_square.txt')),row.names=FALSE,col.names=FALSE)
