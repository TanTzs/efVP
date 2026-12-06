# 2 预测模型 ####
## 2.1 数据读取 ####
Price_df = read.table(file = "E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\DGP_data\\Sim_Data\\efVP_lambda_4_EURUSD\\LogPrice\\LogPrice_I_Iter1.txt")
Price_df_nojump = read.table(file = "E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\DGP_data\\Sim_Data\\efVP_lambda_4_EURUSD\\LogPrice_nojump\\LogPrice_I_Iter1.txt")
Real_Vol = read.table(file = "E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\DGP_data\\Sim_Data\\efVP_lambda_4_EURUSD\\Vol\\Sigma_SM_I_Iter1.txt")
Vol_CIR = read.table(file = "E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\DGP_data\\Sim_Data\\efVP_lambda_4_EURUSD\\Vol_CIR\\Sigma_tilde_SM_I_Iter1.txt")
Vol_NonGaussianOU = read.table(file = "E:\\FunVolPrediction\\FunVolPrediction\\data\\data\\DGP_data\\Sim_Data\\efVP_lambda_4_EURUSD\\Vol_NonGaussianOU\\Sigma_tilde_SM_I_Iter1.txt")
Jump_df = Price_df$V1 - Price_df_nojump$V1

## 绘图
plot(Real_Vol$V1,type = 'l',main = '模拟波动率轨道')
plot(Vol_CIR$V1,type = 'l',main = 'CIR波动率轨道')
plot(Vol_NonGaussianOU$V1,type = 'l',main = 'NonGaussianOU波动率轨道')
plot(Price_df$V1,type = 'l',main = '模拟对数价格轨道')
plot(Price_df_nojump$V1,type = 'l',main = '模拟无跳跃对数价格轨道')
plot(Jump_df,type = 'l',main = '对数价格跳跃轨道')
plot(diff(Price_df$V1),type = 'l',main = '对数收益率曲线')
