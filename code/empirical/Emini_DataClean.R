## 1 Setup ####
source('utils\\functions.R')
library(vars)
library(tidyverse)
library(fda)
library(CurVol)
library(hms)
## 2 Data ####
data_path = "data\\data\\EMini\\" # 文件路径
P1_start = 2013
P1_end = 2020

datafile_name = list.files(data_path)
EMini_df = read.csv(paste0(data_path,datafile_name)) # 读取数据
EMini_df$Date <- as.Date(EMini_df$Date,format = "%m/%d/%Y") # 修改Date类型
EMini_df$Time <- as_hms(EMini_df$Time)
EMini_df <- EMini_df %>%
  filter(year(Date) >= P1_start & year(Date) <= P1_end) # 筛选合适的数据时段

## 2.1 Emini Data Clean ####
date_all = unique(EMini_df$Date)
price_vec = c()
date_vec = c()
time_vec = c()
for(i in 1:length(date_all)){
  date_start = date_all[i]  # 确认交易日的起始日期
  print(date_start)
  index_1 = which(EMini_df$Date == date_start
                  &EMini_df$Time >= as_hms("23:00:00"))
  index_2 = which(EMini_df$Date == (date_start + 1)
                  &EMini_df$Time <= as_hms("22:00:00"))
  
  if((length(index_1)+length(index_2))==2730){ # 冬令时时的价格数据保存
    
    # 针对trading halt的ratio-forward adjustment
    tradingHalt_index_1 = which(EMini_df$Time[c(index_1,index_2)]==as_hms('21:15:00')) # 用于取收盘价
    tradingHalt_index_2 = which(EMini_df$Time[c(index_1,index_2)]==as_hms('21:30:30')) # 用于取开盘价
    
    tradingHalt_adjRatio = EMini_df$Close[c(index_1,index_2)][tradingHalt_index_1]/
      EMini_df$Close[c(index_1,index_2)][tradingHalt_index_2]
    
    # 填充数据
    price_vec_add = EMini_df$Close[c(index_1,index_2)]
    price_vec_add[tradingHalt_index_2:length(price_vec_add)] =  tradingHalt_adjRatio *
      price_vec_add[tradingHalt_index_2:length(price_vec_add)]
    
    # 判断价格流动性
    price_change_check <- sapply(
      seq(1, length(price_vec_add), by = 120),
      function(i) {
        end <- min(i + 119, length(price_vec_add))
        length(unique(price_vec_add[i:end])) > 1
      }
    )
    
    if(all(price_change_check)){# 价格变动较多则保存
      price_vec = c(price_vec, price_vec_add)
      date_vec = c(date_vec, as.character(EMini_df$Date[c(index_1,index_2)]))
      time_vec = c(time_vec,as.character(EMini_df$Time[c(index_1,index_2)])) 
    }else{# 价格存在某小时内不发生变动则舍去
      next
    }
    
  }else{
    index_1 = which(EMini_df$Date == date_start
                    &EMini_df$Time >= as_hms("22:00:00"))
    index_2 = which(EMini_df$Date == (date_start + 1)
                    &EMini_df$Time <= as_hms("21:00:00"))
    
    if((length(index_1)+length(index_2))==2730){# 夏令时时的价格数据保存
      # 针对trading halt的ratio-forward adjustment
      tradingHalt_index_1 = which(EMini_df$Time[c(index_1,index_2)]==as_hms('20:15:00')) # 用于取收盘价
      tradingHalt_index_2 = which(EMini_df$Time[c(index_1,index_2)]==as_hms('20:30:30')) # 用于取开盘价
      
      tradingHalt_adjRatio = EMini_df$Close[c(index_1,index_2)][tradingHalt_index_1]/
        EMini_df$Close[c(index_1,index_2)][tradingHalt_index_2]
      
      
      # 填充数据
      price_vec_add = EMini_df$Close[c(index_1,index_2)]
      price_vec_add[tradingHalt_index_2:length(price_vec_add)] =  tradingHalt_adjRatio *
        price_vec_add[tradingHalt_index_2:length(price_vec_add)]
      
      # 判断价格流动性
      price_change_check <- sapply(
        seq(1, length(price_vec_add), by = 120),
        function(i) {
          end <- min(i + 119, length(price_vec_add))
          length(unique(price_vec_add[i:end])) > 1
        }
      )
      
      if(all(price_change_check)){# 价格变动较多则保存
        price_vec = c(price_vec, price_vec_add)
        date_vec = c(date_vec, as.character(EMini_df$Date[c(index_1,index_2)]))
        time_vec = c(time_vec,as.character(EMini_df$Time[c(index_1,index_2)])) 
      }else{# 价格存在某小时内不发生变动则舍去
        next
      }
    }
  }
}

## Remove Overnight effect
price_vec_adjust = price_vec
for(i in 1:(length(date_vec)/2730-1)){
  print(i)
  price_tomorrow = EMini_df$Open[EMini_df$Date==date_vec[(i*2730+1)]&
                                   as_hms(EMini_df$Time) == 
                                   as_hms(time_vec[i*2730+1])]
  price_today = EMini_df$Close[EMini_df$Date==date_vec[(i*2730)]&
                                 as_hms(EMini_df$Time) == 
                                 as_hms(time_vec[i*2730])]
  overnight_adjRatio = price_today/price_tomorrow
  
  new_price_vec = (overnight_adjRatio * price_vec_adjust[(i*2730+1):length(price_vec_adjust)])
  price_vec_adjust[(i*2730+1):length(price_vec_adjust)] = (overnight_adjRatio * price_vec_adjust[(i*2730+1):length(price_vec_adjust)])
}
price_vec_Emini = price_vec_adjust
date_vec_Emini = date_vec
time_vec_Emini = time_vec

## 补上开盘价格以及稀疏采样
price_vec_raw = c(EMini_df$Open[which(EMini_df$Date==date_vec[1])][1],price_vec_Emini)
price_vec_adjust =  price_vec_raw[seq(1,length(price_vec_raw),by = 1)] # by = 10的话, 即5分钟价格数据
save(price_vec_adjust,
     file = "E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\Result\\Empirical\\Emini_30sec_Price.RData")
save(date_vec_Emini, 
     file = "E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\Result\\Empirical\\Emini_30sec_DateVec.RData")
