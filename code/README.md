# 代码说明

## 1. Ultils
`SpotVol_Est(kappa,data_N,data_n,ell,Return_truncated)`: 其中, `kappa`是需要的网格, `data_N`是观测天数, `data_n `是每天的观测数, `ell`是每个局部窗口中的高频收益率个数, `Return_truncated`是被截断的收益率. 最终返回一个每天波动率曲线.