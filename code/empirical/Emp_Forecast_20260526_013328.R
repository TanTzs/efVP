# Empirical
# 1 Setup ####
source('utils\\functions.R')
library(vars)
library(tidyverse)
library(fda)
library(CurVol)
library(hms)
library(zoo)
library(forecast)
## 1.1 读取数据 ####
path = 'data/data/Forex/EURUSD/'
file_vec = list.files(path)
load(paste0(path,file_vec[1]))
price_mat = pricemin_mat
for(file_name in file_vec[-1]){
  load(paste0(path,file_name))
  price_mat = cbind(price_mat,pricemin_mat[,-1])
}
rm(pricemin_mat)

## 1.2 数据清洗 ####

### 1.2.1 调整trading day周期 ####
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
price_mat = price_mat[,na.ratio.vec<=0.005] 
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
# 2 预测 ####
## 2.1 提取价格数据 ####
price_vec = rep(NA, 2880*(ncol(price_mat)-1)+1)
price_vec[1:2881] = unlist(price_mat[,2])
for(date in 3:ncol(price_mat)){
  print(date)
  price_vec[(2881 + (date-3)*(2880)+1): (2881 + (date-3)*(2880)+2880)] = unlist(price_mat[-1,date])
}

price_vec_adjust  = price_vec

### 2.2 setup ####
data_n = 2880;
ell = 10;
data_N = (length(price_vec_adjust)-1)/data_n # 数据总天数
grid_interval_fVP = 30; # 给fVP用于设置每天观测之间的间距
data_n_lowfreq = 96; # 给fgarch用于设置每天的point个数
index = floor(data_n*seq(1/data_n_lowfreq,1,by = 1/data_n_lowfreq))
idx = c(1)
for( date in 1:data_N){
  idx = c(idx, 1+(data_n)*(date-1)+index)
}
### 2.3 预测 ####
Price_df = log(price_vec_adjust)
Return_df = diff(Price_df)
BV = sapply(seq(1, length(Return_df), by = data_n),
            function(i) (pi/2)*sum(abs(Return_df[i:min(i+data_n-2,length(Return_df)-1)])*
                                     abs(Return_df[(i+1):min(i+data_n-1,length(Return_df))])))[1:data_N]
Price_df_lowfreq = Price_df[idx]
Return_df_lowfreq = diff(Price_df_lowfreq)

Winlen_est = 1250
Winlen_fore = data_N - Winlen_est
Forecasting_result = matrix(data = NA, ncol = 7, nrow = Winlen_fore)
colnames(Forecasting_result) = c('BV','efVP_ar','efVP_arima','efVP_VAR','HAR_bv','fVP_VAR','fgarch_low_freq')
Forecasting_result[,'BV'] = BV[(Winlen_est+1):length(BV)]
set.seed(123)
for(i in 1:Winlen_fore){
  print(paste0('day: ', i))
  ReturnDf_est = Return_df[((i-1)*data_n + 1):((i+Winlen_est-1)*data_n)] # 用于模型估计的收益率数据框
  ReturnDf_est_lowfreq = Return_df_lowfreq[((i-1)*data_n_lowfreq + 1):((i+Winlen_est-1)*data_n_lowfreq)] 
  
  BV_est = sapply(seq(1, length(ReturnDf_est), by = data_n),
                  function(i) (pi/2)*sum(abs(ReturnDf_est[i:min(i+data_n-2,length(ReturnDf_est)-1)])*
                                           abs(ReturnDf_est[(i+1):min(i+data_n-1,length(ReturnDf_est))])))
  # efVP
  Return_vec = ReturnDf_est
  
  ## ar
  Volpredicted_efVP = efVP(kappa=seq(0.01,1,by = 0.01), data_N = Winlen_est,
                           data_n = data_n, ell = ell, score_predict_type = 'component_AR',
                           Return_vec = ReturnDf_est,cov_type = 'LongRunCov',Ln = 7)
  forecast_efVP = mean(Volpredicted_efVP$predicted_Volfun)
  if(forecast_efVP<0){ # 避免取负数
    forecast_efVP = mean(tail(BV_est,5))
  }
  Forecasting_result[i,'efVP_ar'] = forecast_efVP
  
  ## arima
  Volpredicted_efVP = efVP(kappa=seq(0.01,1,by = 0.01), data_N = Winlen_est,
                           data_n = data_n, ell = ell, score_predict_type = 'component_ARIMA',
                           Return_vec = ReturnDf_est,cov_type = 'LongRunCov',Ln = 7)
  forecast_efVP = mean(Volpredicted_efVP$predicted_Volfun)
  if(forecast_efVP<0){ # 避免取负数
    forecast_efVP = mean(tail(BV_est,5))
  }
  Forecasting_result[i,'efVP_arima'] = forecast_efVP
  
  ## VAR
  Volpredicted_efVP = efVP(kappa=seq(0.01,1,by = 0.01), data_N = Winlen_est,
                           data_n = data_n, ell = ell, score_predict_type = 'VAR',
                           Return_vec = ReturnDf_est,cov_type = 'LongRunCov',Ln = 7)
  forecast_efVP = mean(Volpredicted_efVP$predicted_Volfun)
  if(forecast_efVP<0){ # 避免取负数
    forecast_efVP = mean(tail(BV_est,5))
  }
  Forecasting_result[i,'efVP_VAR'] = forecast_efVP
  

  # HAR-BV
  Volpredicted_HAR_bv = HAR_bv(data_N = Winlen_est,data_n = data_n, Return_vec = ReturnDf_est)
  Volpredicted_HAR_bv  = Volpredicted_HAR_bv$BV_predicted
  if(Volpredicted_HAR_bv<0){ # 避免取负数
    Volpredicted_HAR_bv = mean(tail(BV_est,5))
  }
  Forecasting_result[i,'HAR_bv'] = Volpredicted_HAR_bv

  # fVP
  logVolpredicted_fVP = fVP(data_N = Winlen_est,data_n = data_n, Return_vec = ReturnDf_est,
                            grid_interval = grid_interval_fVP,score_predict_type = 'VAR')
  Forecasting_result[i,'fVP_VAR'] = mean(exp(logVolpredicted_fVP$predicted_logVolfun))
  
  # # fVP
  # logVolpredicted_fVP = fVP(data_N = Winlen_est,data_n = data_n, Return_vec = ReturnDf_est,
  #                           grid_interval = grid_interval_fVP,score_predict_type = 'VAR')
  # Forecasting_result[i,'fVP_component_AR'] = mean(exp(logVolpredicted_fVP$predicted_logVolfun))
 
  # # fgarch
  # wrong_number = 0
  # max_attempts <- 5
  # attempt <- 1
  # Volpredicted_fgarch <- NA  # 初始化
  # success <- FALSE  # 成功标志
  # while (attempt <= max_attempts && !success) {
  #   Volpredicted_fgarch <- tryCatch({
  #     result <- fun_garch(
  #       data_N = Winlen_est,
  #       p=1,
  #       data_n_lowfreq = data_n_lowfreq,
  #       Return_vec_lowfreq = ReturnDf_est_lowfreq
  #     )
  #     success <- TRUE  # 标记成功
  #     sum(result$predicted_Volfun)
  #   }, error = function(e) {
  #     message(sprintf("第 %d 次尝试 fun_garch 出错：%s", attempt, e$message))
  #     attempt <<- attempt + 1  # 增加尝试次数
  #     return(NA)
  #   })
  # }
  # 
  # # 如果全部尝试失败，则使用 BV_est 替代
  # if (!success) {
  #   message("fun_garch 连续失败 5 次，使用 tail(BV_est, 5) 的均值作为 Volpredicted_fgarch 的替代值")
  #   Volpredicted_fgarch <- mean(tail(BV_est, 5), na.rm = TRUE)
  #   wrong_number <- wrong_number + 1  # 计数器加一
  # }
  # Forecasting_result[i,'fgarch_low_freq'] = Volpredicted_fgarch
  
  # # fgarch raw_frequency
  # wrong_number = 0
  # max_attempts <- 5
  # attempt <- 1
  # Volpredicted_fgarch <- NA  # 初始化
  # success <- FALSE  # 成功标志
  # while (attempt <= max_attempts && !success) {
  #   Volpredicted_fgarch <- tryCatch({
  #     result <- fun_garch(
  #       data_N = Winlen_est,
  #       p=1,
  #       data_n_lowfreq = data_n,
  #       Return_vec_lowfreq = ReturnDf_est
  #     )
  #     success <- TRUE  # 标记成功
  #     sum(result$predicted_Volfun)
  #   }, error = function(e) {
  #     message(sprintf("第 %d 次尝试 fun_garch 出错：%s", attempt, e$message))
  #     attempt <<- attempt + 1  # 增加尝试次数
  #     return(NA)
  #   })
  # }
  # 
  # # 如果全部尝试失败，则使用 BV_est 替代
  # if (!success) {
  #   message("fun_garch 连续失败 5 次，使用 tail(BV_est, 5) 的均值作为 Volpredicted_fgarch 的替代值")
  #   Volpredicted_fgarch <- mean(tail(BV_est, 5), na.rm = TRUE)
  #   wrong_number <- wrong_number + 1  # 计数器加一
  # }
  # Forecasting_result[i,'fgarch_raw_freq'] = Volpredicted_fgarch
}
# result_mse = Forecasting_result[,1:(ncol(Forecasting_result)-1)] - Forecasting_result[,1]
# apply(na.omit(result_mse),2,function(x) mean(abs(x)))
# plot(Forecasting_result[,1],type = 'l')
# lines(Forecasting_result[,6],col = 'red')
Forecasting_result = cbind('Date' = colnames(price_mat[,-1])[(Winlen_est+1): (Winlen_est+Winlen_fore)],Forecasting_result)
save.image(file = "data/data/test_result_forecasting_0205.RData")
load('data/data/Result/Empirical/EURUSD_fgarch_30sec_Winest1250_Component90_ell10_Ln7_LongRun.RData')

