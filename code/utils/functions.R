# 函数文件

# 1 基础依赖函数 ####
## 1.1 点波动率估计函数 ####
SpotVol_Est = function(kappa,data_N,data_n,ell,Return_truncated){
  j_kappa = floor(kappa*data_n)
  j = j_kappa - ell + 1
  SpotVol_est = sapply(1:data_N,
                       function(i) (1/(ell*(1/data_n)))*sum(Return_truncated[max((i-1)*data_n+j,1):max(ell,(i-1)*data_n+j_kappa)]^2) 
  )
  return(SpotVol_est)
}

## 1.2 主成分得分预测模型 ####
VAR_FPC_SCORES<-function(normal_fpc_score_4pre,Knumber,type){
  ## normal_fpc_score_4pre是经过处理的主成分得分数据, 数据类型为matrix, 每一行代表该天的主成分得分
  ## Knumber为主成分得分维度
  ## type可选择使用的多元预测方法, 如: component_AR, component_ARIMA, VAR
  
  if( type == 'VAR'){
    if(Knumber == 1){ # 阶数为1则采用AR模型
      fit <- ar(normal_fpc_score_4pre, aic = TRUE) 
      prediction = predict(fit, n.ahead = 1)$pred[1]
    }else{
      VARorder = VARselect(normal_fpc_score_4pre, lag.max = 7, type = "const")$selection[1]
      var_model <- VAR(normal_fpc_score_4pre, p = VARorder, type = "const")
      forecast_result <- predict(var_model, n.ahead = 1)
      pc_names =  names(forecast_result$fcst)
      prediction = sapply(pc_names, function(pc_names) forecast_result$fcst[[pc_names]][1, "fcst"])
    }
  }else if (type == 'component_AR'){
    if(Knumber == 1){ # 阶数为1则采用AR模型
      fit <- ar(normal_fpc_score_4pre, aic = TRUE) 
      prediction = predict(fit, n.ahead = 1)$pred[1]
    }else{
      prediction = apply(normal_fpc_score_4pre,2,function(x) forecast(auto.arima(x,max.d = 0),h=1)$mean[[1]])
      # prediction = apply(normal_fpc_score_4pre,2,function(x) forecast(auto.arima(x,max.d = 0),h=1)$mean[[1]])
    }
  }else if (type == 'component_ARIMA'){
    if(Knumber == 1){ # 阶数为1则采用ARIMA模型
      arima_model <- auto.arima(normal_fpc_score_4pre)
      prediction<- forecast(arima_model, h = 1)
      prediction<-prediction$mean[[1]]
    }else{
      prediction = apply(normal_fpc_score_4pre,2,function(x) forecast(auto.arima(x),h=1)$mean[[1]])
    }
  }
  return(prediction)
}

## 1.3 fVP主成分分解 ####
normal_fpc_score<-function(data){
  #determine the window
  normal_Y<-data
  delta = 1/nrow(data)
  normal_Y_mean<-apply(normal_Y,1,mean)
  
  G_data<-matrix(data=NA,nrow = 
                   nrow(normal_Y)^2,ncol=ncol(normal_Y))
  
  for (date in 1:ncol(normal_Y)){
    Gdate<-(normal_Y[,date]-normal_Y_mean)%*%
      (t(normal_Y[,date]-normal_Y_mean))
    G_data[,date]<-cbind(Gdate)
  }
  
  #covariance matrix
  G_mean<-apply(G_data,1,mean)
  G_mean<-matrix(G_mean,nrow=nrow(normal_Y))
  G_mean[lower.tri(G_mean)] <- t(G_mean)[lower.tri(G_mean)]
  diag(G_mean)<-NA
  
  G_mean_estimate<-G_mean
  for (i in 1:nrow(G_mean_estimate)){
    for (j in 1:ncol(G_mean_estimate)) {
      if (i == j) {
        # 对角线元素替换为附近的值
        if (i > 1) {
          G_mean_estimate[i, j] <- G_mean_estimate[i - 1, j]
        }
        else {
          G_mean_estimate[i, j] <- G_mean_estimate[i, j+1]
        }
      }
    }
  }
  
  G_mean_estimate[lower.tri(G_mean_estimate)] <- t(G_mean_estimate)[lower.tri(G_mean_estimate)]
  
  #eigen functions
  fpc<-eigen(G_mean_estimate)
  positive_index<-which(fpc$values>=0)
  fpc_positive<-list(
    "fpc_value"=fpc$values[positive_index],
    "fpc_fun"=fpc$vectors[,positive_index]*(1/sqrt(delta))
  )
  variance_explained<-cumsum(fpc_positive$fpc_value)/sum(fpc_positive$fpc_value)
  
  fpc_score<-function(i,k){
    delta*sum(((normal_Y[,i]-normal_Y_mean)*fpc_positive$fpc_fun[,k]))
  }
  
  fpc_score<-Vectorize(fpc_score)
  day<-c(1:ncol(normal_Y));
  fpc_fun_number<-c(1:length(positive_index));
  normal_fpc_score<-outer(day,fpc_fun_number,"fpc_score")
  result<-list("1d_mean"=normal_Y_mean,"2d_mean"=G_mean_estimate,
               "positive_elements"=fpc_positive,"variance_explained"=variance_explained,
               "fpc_scores"=normal_fpc_score)
  return(result)
}

## 1.4 fgarch(1,1)预测 ####
get.sigma.pred=function(params,basis,yd,p=1,q=1,xd=NULL){
  grid_point = nrow(yd)
  N=ncol(yd)
  basis = as.matrix(basis)
  M = ncol(basis)
  
  d=params$d
  As=params$As
  if(p!=0){
    Bs=params$Bs}
  if( is.null(xd) == FALSE){
    Gs=params$Gs
  }
  
  int_approx = function(mat){
    temp_n=NROW(mat)
    return((1/temp_n)*sum(mat))}
  positive_c <- function(x) { x[x<0] <- 0; x}
  
  times = 1:grid_point/grid_point
  delta_hat=0
  for (i in 1:M){
    delta_hat=delta_hat+d[i]*basis[,i]
  }
  
  alpha_Op_hat=list()
  for (h in 1:q){
    alpha_M=matrix(0,NROW(times),NROW(times))
    A_mat=as.matrix(As[[h]])
    temp_alpha_m=0
    for(t in 1:M){
      for(s in 1:M){
        temp_alpha_m=temp_alpha_m+A_mat[t,s]*basis[,t]%*%t(basis[,s])
      }
    }
    alpha_M=temp_alpha_m
    alpha_Op_hat[[h]]=positive_c(alpha_M)
  }
  
  if(p!=0){
    beta_Op_hat=list()
    for (h in 1:p){
      beta_M=matrix(0,NROW(times),NROW(times))
      B_mat=as.matrix(Bs[[h]])
      temp_beta_m=0
      for(t in 1:M){
        for(s in 1:M){
          temp_beta_m=temp_beta_m+B_mat[t,s]*basis[,t]%*%t(basis[,s])
        }
      }
      beta_M=temp_beta_m
      beta_Op_hat[[h]]=positive_c(beta_M)
    }
  }
  
  if(is.null(xd) == FALSE){
    gamma_M=matrix(0,NROW(times),NROW(times))
    G_mat=as.matrix(Gs[[1]])
    temp_gamma_m=0
    for(t in 1:M){
      for(s in 1:M){
        temp_gamma_m=temp_gamma_m+G_mat[t,s]*basis[,t]%*%t(basis[,s])
      }
    }
    gamma_M=temp_gamma_m
    gamma_Op_hat=positive_c(gamma_M)
  }
  
  sigma2_fit <- matrix(delta_hat, nrow = grid_point, ncol = N + 1)
  max_pq <- max(p, q)
  
  # 预计算yd的平方
  if (q > 0) yd_sq <- yd^2  # 注意维度应与alpha_Op_hat匹配
  
  for (i in (max_pq + 1):(N + 1)) {
    # ARCH部分（q阶）
    fit_arch_op <- if (q > 0) {
      arch_terms <- lapply(1:q, function(h) {
        (alpha_Op_hat[[h]] %*% yd_sq[, i - h]) / ncol(alpha_Op_hat[[h]])
      })
      Reduce(`+`, arch_terms)
    } else 0
    
    # GARCH部分（p阶）
    fit_garch_op <- if (p > 0) {
      garch_terms <- lapply(1:p, function(h) {
        (beta_Op_hat[[h]] %*% sigma2_fit[, i - h]) / ncol(beta_Op_hat[[h]])
      })
      Reduce(`+`, garch_terms)
    } else 0
    
    # 组合结果
    sigma2_fit[, i] <- delta_hat + fit_arch_op + fit_garch_op
    
    # 外生变量项（需验证gamma_Op_hat维度）
    if (!is.null(xd)) {
      sigma2_fit[, i] <- sigma2_fit[, i] + 
        (gamma_Op_hat %*% xd[, i - 1]) / ncol(gamma_Op_hat)
    }
    
    # 数值稳定性检查
    if (any(is.infinite(sigma2_fit[, i]))) {
      warning(paste("Inf values detected at iteration", i))
      break
    }
  }
  return(list(sigma2 = sigma2_fit))
}

# 2. 不同预测方法 ####

## 2.1 efVP ####
efVP = function(kappa, data_N, data_n, ell, Return_vec, cov_type, score_predict_type,Ln){
  # 确定truncated标准
  RV= sapply(seq(1, length(Return_vec), by = data_n), 
             function(i) sum(Return_vec[i:min(i+data_n-1, length(Return_vec))]^2));
  BV = sapply(seq(1, length(Return_vec), by = data_n),
              function(i) (pi/2)*sum(abs(Return_vec[i:min(i+data_n-2,length(Return_vec)-1)])*
                                       abs(Return_vec[(i+1):min(i+data_n-1,length(Return_vec))])))
  un = 3*sqrt(pmin(BV,RV))*(1/data_n)^(3/8)
  Return_truncated = Return_vec
  Return_truncated[abs(Return_truncated)>=rep(un,each = data_n)] = 0
  
  # 估计日内波动率曲线
  intraday_Vol = t(sapply(kappa,SpotVol_Est,data_N = data_N, data_n = data_n, ell = ell, 
                          Return_truncated = Return_truncated))
  
  # 得到波动率曲线的均值和协方差
  Vol_mean<-apply(intraday_Vol,1,mean)
  
  # 计算协方差矩阵
  
  # Long-run Covariance
  if(cov_type == 'LongRunCov'){
    A_1_kappa<-intraday_Vol-apply(intraday_Vol,1,mean) # A_1
    C_ij_kappa<-array(0,dim = c(3,3,length(kappa),length(kappa)))
    
    component_1_mat<-(1/data_N)*A_1_kappa%*%t(A_1_kappa)
    component_2_mat<-matrix(0,ncol=ncol(component_1_mat),
                            nrow=nrow(component_1_mat))
    for(h in 1:Ln){
      a2<-A_1_kappa[,1:(data_N-h)]%*%t(A_1_kappa[,(1+h):data_N])+
        A_1_kappa[,(1+h):data_N]%*%t(A_1_kappa[,1:(data_N-h)])
      component_2_mat<-component_2_mat+a2/(data_N-h)
    }
    G_mean<-component_1_mat+component_2_mat
  }else if(cov_type == 'ShortRunCov'){
    # short-run Covariance
    G_data<-matrix(data=NA,nrow = 
                     nrow(intraday_Vol)^2,ncol=ncol(intraday_Vol))
    
    for (date in 1:ncol(intraday_Vol)){
      Gdate<-(intraday_Vol[,date]-Vol_mean)%*%
        (t(intraday_Vol[,date]-Vol_mean))
      G_data[,date]<-cbind(Gdate)
    }
    
    #covariance matrix
    G_mean<-apply(G_data,1,mean)
    G_mean<-matrix(G_mean,nrow=nrow(intraday_Vol))
    G_mean[lower.tri(G_mean)] <- t(G_mean)[lower.tri(G_mean)]
  }
  
  #eigen functions
  fpc<-eigen(G_mean)
  positive_index<-which(fpc$values>=0)
  fpc_positive<-list(
    "fpc_value"=fpc$values[positive_index],
    "fpc_fun"=fpc$vectors[,positive_index]*(1/sqrt(1/nrow(intraday_Vol)))
  )
  variance_explained<-cumsum(fpc_positive$fpc_value)/sum(fpc_positive$fpc_value)
  
  fpc_score<-function(i,k){
    (1/nrow(intraday_Vol))*sum(((intraday_Vol[,i]-Vol_mean)*fpc_positive$fpc_fun[,k]))
  }
  
  fpc_score<-Vectorize(fpc_score)
  day<-c(1:ncol(intraday_Vol));fpc_fun_number<-c(1:length(positive_index));
  normal_fpc_score<-outer(day,fpc_fun_number,"fpc_score")
  Knumber =  min(which(variance_explained>=0.90)[1])
  # 预测并还原
  normal_fpc_score_4pre = normal_fpc_score[,1:Knumber]
  normal_fpc_score_predicted = VAR_FPC_SCORES(normal_fpc_score_4pre,
                                              Knumber = Knumber,type = score_predict_type)
  
  # 还原预测值
  vol_predicted = Vol_mean +  normal_fpc_score_predicted%*%
    t(as.matrix(fpc_positive$fpc_fun[,1:Knumber]))
  
  # 输出结果
  result<-list("Vol_mean"=Vol_mean,
               "Cov_mean"=G_mean,
               "positive_elements"=fpc_positive,
               "fpc_scores"=normal_fpc_score_4pre,
               "predicted_Volfun"=as.numeric(vol_predicted))
}

## 2.2 HAR-BV ####
HAR_bv = function(data_N, data_n, Return_vec, next_day = FALSE){
  BV = sapply(seq(1, length(Return_vec), by = data_n),
              function(i) (pi/2)*sum(abs(Return_vec[i:min(i+data_n-2,length(Return_vec)-1)])*
                                       abs(Return_vec[(i+1):min(i+data_n-1,length(Return_vec))])))
  Data_HAR = data.frame(
    'Date' = c(1:data_N),
    # HAR-RV用的变量
    'BV' = BV,
    'BV_lag1' = c(NA,BV[1:(length(BV)-1)]),
    'BV_w' = rep(NA,length(BV)),
    'BV_m' = rep(NA,length(BV))
  )
  for(i in 6:nrow(Data_HAR)){
    Data_HAR[i,'BV_w'] = mean(Data_HAR[(i-5):(i-2),'BV'])
  }
  for(i in 23:nrow(Data_HAR)){
    Data_HAR[i,'BV_m'] = mean(Data_HAR[(i-22):(i-6),'BV'])
  }
  HarModel = lm(BV ~ `BV_lag1` + `BV_w` + `BV_m`, data = Data_HAR) # 模型估计
  Data4fore = Data_HAR[nrow(Data_HAR),c('BV_lag1','BV_w','BV_m')] # 自变量向量
  if (next_day) {
    Data4fore <- data.frame(BV_lag1 = BV[data_N],
                            BV_w = mean(BV[(data_N-4):(data_N-1)]),
                            BV_m = mean(BV[(data_N-21):(data_N-5)]))
  }
  vol_predicted = (predict(HarModel, newdata = Data4fore)) # 模型预测
  result = list(
    'BV_predicted' = vol_predicted
  )
  return(result)
}

## 2.3 fVP ####
fVP = function(data_N, data_n, Return_vec, grid_interval,score_predict_type){
  q0f<-function(x){
    log(x)*exp(-x^2/2)
  }
  q0<-(4/sqrt(2*pi))*integrate(q0f,0,Inf)$value
  
  RV= sapply(seq(1, length(Return_vec), by = data_n), 
             function(i) sum(Return_vec[i:min(i+data_n-1, length(Return_vec))]^2));
  BV = sapply(seq(1, length(Return_vec), by = data_n),
              function(i) (pi/2)*sum(abs(Return_vec[i:min(i+data_n-2,length(Return_vec)-1)])*
                                       abs(Return_vec[(i+1):min(i+data_n-1,length(Return_vec))])))
  
  un = 3*sqrt(pmin(BV,RV))*(1/data_n)^(3/8) # 这个改回JASA的设定.
  Return_truncated = Return_vec
  
  trun_id = which(abs(Return_truncated)>=rep(un,each = data_n))
  Return_truncated[trun_id] = rep(un,each = data_n)[trun_id]
  
  DATA = matrix(Return_truncated, nrow = data_n)
  delta<-1/nrow(DATA)
  DATA<-1/sqrt(delta)*DATA
  ob_time<-seq(delta:1,by=delta)
  DATA[0>DATA&DATA>=-5*10^(-15)]<-max(DATA[DATA<=-5*10^(-15)])
  DATA[0<=DATA&DATA<=5*10^(-15)]<-min(DATA[DATA>=5*10^(-15)])
  
  # 去噪声
  DATA<-log(DATA^2)-q0
  
  logVol_mean<-apply(DATA,1,mean)
  
  index_fVP_gdata = round(seq(grid_interval, length(logVol_mean), by = grid_interval))
  
  DATA = DATA[index_fVP_gdata,]
  
  logVol_mean = logVol_mean[index_fVP_gdata]
  
  G_data<- matrix(data = 0, nrow = nrow(DATA),ncol = nrow(DATA))
  
  for (date in 1:ncol(DATA)){
    G_data<-G_data + (DATA[,date]-logVol_mean)%*%
      (t(DATA[,date]-logVol_mean))
  }
  G_mean = G_data/ncol(DATA)
  
  #covariance matrix
  G_mean[lower.tri(G_mean)] <- t(G_mean)[lower.tri(G_mean)]
  
  diag(G_mean)<-NA
  
  G_mean_estimate<-G_mean
  for (i in 1:nrow(G_mean_estimate)){
    for (j in 1:ncol(G_mean_estimate)) {
      if (i == j) {
        # 对角线元素替换为附近的值
        if (i > 1) {
          G_mean_estimate[i, j] <- G_mean_estimate[i - 1, j]
        }
        else {
          G_mean_estimate[i, j] <- G_mean_estimate[i, j+1]
        }
      }
    }
  }
  G_mean_estimate[lower.tri(G_mean_estimate)] <- t(G_mean_estimate)[lower.tri(G_mean_estimate)]
  
  #eigen functions
  fpc<-eigen(G_mean_estimate)
  positive_index<-which(fpc$values>=0)
  fpc_positive<-list(
    "fpc_value"=fpc$values[positive_index],
    "fpc_fun"=fpc$vectors[,positive_index]*(1/sqrt(1/nrow(DATA)))
  )
  variance_explained<-cumsum(fpc_positive$fpc_value)/sum(fpc_positive$fpc_value)
  
  fpc_score<-function(i,k){
    (1/nrow(DATA))*sum(((DATA[,i]-logVol_mean)*fpc_positive$fpc_fun[,k]))
  }
  
  fpc_score<-Vectorize(fpc_score)
  day<-c(1:ncol(DATA));fpc_fun_number<-c(1:length(positive_index));
  normal_fpc_score<-outer(day,fpc_fun_number,"fpc_score")
  Knumber = min(which(variance_explained>=0.90)[1])
  # 预测并还原
  normal_fpc_score_4pre = normal_fpc_score[,1:Knumber]
  normal_fpc_score_predicted = VAR_FPC_SCORES(normal_fpc_score_4pre,
                                              Knumber = Knumber,
                                              type = score_predict_type)
  vol_predicted = logVol_mean +  normal_fpc_score_predicted%*%
    t(as.matrix(fpc_positive$fpc_fun[,1:Knumber]))
  result<-list("logVol_mean"=logVol_mean,
               "Cov_mean"=G_mean_estimate,
               "positive_elements"=fpc_positive,
               "fpc_scores"=normal_fpc_score_4pre,
               "predicted_logVolfun"=as.numeric(vol_predicted))
  return(result)
}

## 2.4 fGARCH ####
fun_garch<-function(data_N, data_n_lowfreq, Return_vec_lowfreq,p){
  return_mat = matrix(Return_vec_lowfreq,nrow = data_n_lowfreq)
  fd = fda::Data2fd(argvals=seq(0,1,len=data_n_lowfreq),
                    y=return_mat,
                    fda::create.bspline.basis(nbasis=32))
  basis_fun = basis.est(return_mat, 2, 'tfpca')
  garch11_est = est.fGarch(fd, basis_fun$basis)
  diag_fgarch = get.sigma.pred(garch11_est, basis_fun$basis, return_mat,p=p)
  vol_predicted = diag_fgarch$sigma2[,ncol(diag_fgarch$sigma2)]
  result<-list(
    "predicted_Volfun"=as.numeric(vol_predicted)
  )
  return(result)
}
