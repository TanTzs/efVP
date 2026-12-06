# 外汇数据清洗

# 1. 设置 ####
library(tidyverse)
library(data.table)
library(lubridate)
path  =  'data/data/Forex/EURUSD/csv/'
save_path = 'data/data/Forex/EURUSD/RData/'

file_vec = list.files(path)
for( file_name in file_vec){
  NameRData = paste0(substr(file_name,1,8),'.RData')
  
  # 生成时间网格
  start_time <- as.POSIXct("00:00:00", format="%H:%M:%S")
  end_time <- as.POSIXct("23:59:30", format="%H:%M:%S")
  time_strings <- seq(from = start_time, to = end_time, by = 30)|>format("%H:%M:%S")
  time_strings<-c(time_strings,'24:00:00')
  
  # 2. 分批处理数据 ####
  
  ## 预处理
  chunk_nrow = 10000000 # 每次读取千万行数据
  skip = 0 # 初始化为0
  
  pricemin_mat = matrix(NA,nrow = length(time_strings)) # 生成存储数据的矩阵
  pricemin_mat[,1] = time_strings # 附上时间戳
  colnames(pricemin_mat) = 'Time'
  
  ## 分批读取并清洗
  repeat{ 
    
    # 读取 chunk_nrow行 数据
    data_chunk = fread(paste0(path,file_name),nrows = chunk_nrow,skip =skip) # 读取部分数据
    data_chunk = cbind(data_chunk[,c(1,2)],
                       (data_chunk[,3]+data_chunk[,4])/2) # Bid price和Ask price取均值
    colnames(data_chunk) = c('Date','Time','Price')
    InputNrow = nrow(data_chunk)
    
    # 按照日期与30s进行筛选
    
    ## 预先扩张价格矩阵
    Date_vec = as.character(unique(data_chunk$Date)) # 确定新读取数据的日期
    date_InSe = intersect(colnames(pricemin_mat[,-1]), # 判断新读取数据的日期与原价格矩阵日期的交集
                          Date_vec) 
    Date_new = setdiff(Date_vec,date_InSe) # 剔除新读取数据日期中和原价格矩阵日期的相交部分
    
    if(length(Date_vec)!=length(date_InSe)){# 如果新读取数据的日期存在原有价格数据不包含的日期, 则对价格矩阵进行扩张
      MatApp = matrix(NA,nrow = nrow(pricemin_mat),
                      ncol = length(Date_new)) 
      colnames(MatApp) = Date_new
      rm(date_InSe,Date_new)
      pricemin_mat = cbind(pricemin_mat,MatApp)
    }
    
    ## 按照日期筛选数据并对价格矩阵进行填充
    for(date_iter in 1:length(Date_vec)){ # 对新读取的数据进行提取
      print(paste0(substr(file_name,1,8),' and ',Date_vec[date_iter]))
      
      ### 确定了当天日期的数据
      data_date = filter(data_chunk,Date==Date_vec[date_iter])
      
      ### 按30s进行数据保留
      std_data_date = 
        mutate(data_date,
               stdTime = format(ceiling_date(
                 as.POSIXct(Time,format = "%H:%M:%S"),
                 unit = "30 seconds"),"%H:%M:%S"))
      
      ### 将00:00:00改为24:00:00
      EndIndex = which(as.POSIXct(std_data_date$Time,format = "%H:%M:%S")>
                         as.POSIXct('23:59:30',format = "%H:%M:%S"))[1] # 这样可区分00:00:00:sss的价格和23:59:30之后的价格
      if(!is.na(EndIndex)){
        std_data_date$stdTime[EndIndex:nrow(std_data_date)] = '24:00:00'
      }else{
        rm(EndIndex)
      }
      
      ### 将当天最早观测价的时间向前30s取整
      std_data_date[1,'stdTime'] = format(floor_date(
        as.POSIXct(std_data_date$Time[1],format = "%H:%M:%S"),
        unit = "30 seconds"),"%H:%M:%S")
      
      ### 保存除第一个标准时间点外的标准时间网格上最末尾的观测, 并与第一个标准时间点之前的观测进行合并
      std_data_date_head = std_data_date[1,c('stdTime','Price')]
      std_data_date_tail = std_data_date|>group_by(stdTime) |>
        summarise(Price = last(Price))|>slice(-1)
      std_data_date = rbind(std_data_date_head,std_data_date_tail)
      
      ### 将其填充至价格数据框中
      fill_index = which(pricemin_mat[,'Time']%in%std_data_date$stdTime)
      pricemin_mat[fill_index,Date_vec[date_iter]] = std_data_date$Price
    }
    
    if(InputNrow<chunk_nrow){ # 读取数据行数小于设定行数，代表读取完成; 此时我们对价格数据进行衔接调整
      ## 如果日期与前一天没有间断, 则当天00:00:00的价格应为前一天24:00:00的价格; 
      ## 如果日期与前一天存在间断, 则当天仅有18:00:00开盘价格, 不需要调整开盘价; 
      
      ### 判断日期衔接不存在间断的坐标
      date_df <- tibble(date = ymd(colnames(pricemin_mat[,-1]))) |> 
        mutate(
          prev_date = lag(date),
          diff_days = as.numeric(date - prev_date)
        )
      
      ### 将当列日期与前一列日期不存在间断的00:00:00价格替换为前一列日期24:00:00的价格
      pricemin_mat[1,which(date_df$diff_days==1)+1] = pricemin_mat[nrow(pricemin_mat),which(date_df$diff_days==1)]
      
      ### 处理完毕, 保存完价格即可跳出循环, 停止价格读取.
      print('本文件价格处理完毕!')
      save(pricemin_mat,file = paste0(save_path,NameRData))
      break
    }
    
    # 记录已处理的数据位置
    rm(data_chunk)
    gc()
    skip = skip + InputNrow # 处理完了才会进行跳跃
    
    # 防止中间出错, 循环间备份存储
    save(pricemin_mat,skip,file = paste0(save_path,NameRData)) 
  }
}
