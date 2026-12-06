# Simulation Forecasting Evaluation
# 1 设置 ####
source('utils\\functions.R')
library(vars)
library(forecast)
library(tidyverse)
library(fda)
library(CurVol)
data_n = 2880;
data_N = 750;
ell = 10;
grid_interval_fVP = 30;
num_trails = 500;
data_n_lowfreq = 96;
index = floor(data_n*seq(1/data_n_lowfreq,1,by = 1/data_n_lowfreq))
idx = c(1)
for( date in 1:data_N){
  idx = c(idx, 1+(data_n)*(date-1)+index)
}
# 2 预测模型 ####
Forecasting_Result_list = list()
load('data/data/Result/Simulation/lambda_0dot6/efVP_lambda_0dot6_EURUSD_401_440.RData')
## 2.1 数据读取 ####
for(trail in (401+length(Forecasting_Result_list):440)){
  Price_df = read.table(file = paste0('data/data/DGP_data/Sim_Data/efVP_lambda_0dot6_EURUSD/LogPrice/',
                                      'LogPrice_I_Iter',trail,'.txt'))
  Return_df = diff(Price_df$V1)
  Real_Vol = read.table(file = paste0('data/data/DGP_data/Sim_Data/efVP_lambda_0dot6_EURUSD/Vol/',
                                      'Sigma_SM_I_Iter',trail,'.txt'))
  Real_Vol_mat = matrix(Real_Vol$V1[-1],nrow = data_n)
  IV_all = apply(Real_Vol_mat,2,function(x) mean(x))[1:data_N]
  BV = sapply(seq(1, length(Return_df), by = data_n),
              function(i) (pi/2)*sum(abs(Return_df[i:min(i+data_n-2,length(Return_df)-1)])*
                                       abs(Return_df[(i+1):min(i+data_n-1,length(Return_df))])))[1:data_N]
  Price_df_lowfreq = Price_df$V1[idx]
  Return_df_lowfreq = diff(Price_df_lowfreq)
  
  ## 2.2 数据预测 ####
  Winlen_est = 500
  Winlen_fore = data_N - Winlen_est
  Forecasting_result = matrix(data = NA, ncol = 6, nrow = Winlen_fore)
  colnames(Forecasting_result) = c('Real','BV','efVP','HAR_bv','fVP','fGARCH')
  Forecasting_result[,'Real'] = IV_all[(Winlen_est+1):length(IV_all)]
  Forecasting_result[,'BV'] = BV[(Winlen_est+1):length(IV_all)]
  start_time = proc.time()
  for(i in 1:Winlen_fore){
    end_time = proc.time()
    exe_time = end_time - start_time
    print(Sys.time())
    print(paste0('Trail:', trail, ' and day: ', i,' This_trail spent time: 用户:', 
                 round(exe_time[1],4),' 系统: ',round(exe_time[2],4), ' 流逝: ',round(exe_time[3],4)))
    ReturnDf_est = Return_df[((i-1)*data_n + 1):((i+Winlen_est-1)*data_n)] # 用于模型估计的收益率数据框
    ReturnDf_est_lowfreq = Return_df_lowfreq[((i-1)*data_n_lowfreq + 1):((i+Winlen_est-1)*data_n_lowfreq)] 

    # efVP
    Return_vec = ReturnDf_est
    Volpredicted_efVP = efVP(kappa=seq(0.01,1,by = 0.01), data_N = Winlen_est,
                             data_n = data_n, ell = ell, score_predict_type = 'component_AR',
                             Return_vec = ReturnDf_est,cov_type = 'LongRunCov',Ln = 7)
    forecast_efVP = mean(Volpredicted_efVP$predicted_Volfun)
    if(forecast_efVP<0){ # 避免取负数
      forecast_efVP = mean(tail(BV_est,5))
    }
    Forecasting_result[i,'efVP'] = forecast_efVP
    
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
    Forecasting_result[i,'fVP'] = mean(exp(logVolpredicted_fVP$predicted_logVolfun))
    
    # fgarch
    wrong_number = 0
    max_attempts <- 5
    attempt <- 1
    Volpredicted_fgarch <- NA  # 初始化
    success <- FALSE  # 成功标志
    while (attempt <= max_attempts && !success) {
      Volpredicted_fgarch <- tryCatch({
        result <- fun_garch(
          data_N = Winlen_est,
          p=1,
          data_n_lowfreq = data_n_lowfreq,
          Return_vec_lowfreq = ReturnDf_est_lowfreq
        )
        success <- TRUE  # 标记成功
        sum(result$predicted_Volfun)
      }, error = function(e) {
        message(sprintf("第 %d 次尝试 fun_garch 出错：%s", attempt, e$message))
        attempt <<- attempt + 1  # 增加尝试次数
        return(NA)
      })
    }
    
    # 如果全部尝试失败，则使用 BV_est 替代
    if (!success) {
      message("fun_garch 连续失败 5 次，使用 tail(BV_est, 5) 的均值作为 Volpredicted_fgarch 的替代值")
      Volpredicted_fgarch <- mean(tail(BV_est, 5), na.rm = TRUE)
      wrong_number <- wrong_number + 1  # 计数器加一
    }
    Forecasting_result[i,'fGARCH'] = Volpredicted_fgarch
    gc()
  }
  Forecasting_Result_list[[paste0('Trail',trail)]] = Forecasting_result
  save(Forecasting_Result_list,file = 'data/data/Result/Simulation/lambda_0dot6/efVP_lambda_0dot6_EURUSD_401_440.RData')
  gc()
}
