# In RStudio, source this script, then call sim_forecast() with the TXT directory.
sim_forecast <- local({
  # source() supplies ofile; Rscript supplies --file. For selected lines use getwd().
  start_dir <- getwd()
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(args)) start_dir <- dirname(sub("^--file=", "", args[1]))
  for (frame in sys.frames()) {
    if (!is.null(frame$ofile)) start_dir <- dirname(frame$ofile)
  }
  if (!dir.exists(start_dir)) start_dir <- getwd()
  root <- normalizePath(start_dir, winslash = "/", mustWork = TRUE)
  while (!file.exists(file.path(root, "code", "simulation", "Sim_Forecast.R"))) {
    parent <- dirname(root)
    if (parent == root) stop("Cannot locate the efVP project root.")
    root <- parent
  }

  function(simulation_dir, with_fgarch = FALSE, workers = NULL) {
    if (missing(simulation_dir)) stop("Supply the directory containing the simulation TXT files.")
    if (!dir.exists(simulation_dir)) stop("Missing simulation directory: ", simulation_dir)
    simulation_dir <- normalizePath(simulation_dir, winslash = "/")
    scenario <- basename(simulation_dir)
    model_set <- if (with_fgarch) "with_fgarch" else "without_fgarch"
    result_dir <- file.path(root, "data", "RData", "Simulation", scenario, model_set)
    price_dir <- file.path(simulation_dir, "LogPrice")
    vol_dir <- file.path(simulation_dir, "Vol")
    if (!dir.exists(price_dir) && !dir.exists(vol_dir)) {
      price_dir <- vol_dir <- simulation_dir
    }
    trial_ids <- function(folder, prefix) {
      pattern <- paste0("^", prefix, "([1-9][0-9]*)[.]txt$")
      files <- list.files(folder, pattern = pattern)
      sort(as.integer(sub(pattern, "\\1", files)))
    }
    trials <- trial_ids(price_dir, "LogPrice_I_Iter")
    vol_trials <- trial_ids(vol_dir, "Sigma_SM_I_Iter")
    if (!length(trials) || !identical(trials, vol_trials)) {
      stop("Expected paired LogPrice_I_Iter<ID>.txt and Sigma_SM_I_Iter<ID>.txt in ", simulation_dir)
    }
    trials <- trials[!file.exists(file.path(result_dir, sprintf("forecast_%d.rds", trials)))]
    if (!length(trials)) {
      message("All trials already saved in ", result_dir)
      return(invisible(result_dir))
    }
    if (is.null(workers)) workers <- min(4L, parallelly::availableCores(omit = 1L))
    if (length(workers) != 1L || !is.numeric(workers) || !is.finite(workers) ||
        workers < 1 || workers != floor(workers)) stop("workers must be a positive integer.")
    workers <- min(workers, length(trials))
    message(scenario, ": ", length(trials), " pending trials, ", workers, " worker(s); output: ", result_dir)
    dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
    source(file.path(root, "code", "utils", "functions.R"), local = TRUE, encoding = "UTF-8")
    library(vars)
    library(forecast)
    library(tidyverse)
    library(fda)
    if (with_fgarch) library(CurVol)
    data_n = 2880;
    data_N = 750;
    Winlen_est = 500
    ell = 10;
    grid_interval_fVP = 30;
    data_n_lowfreq = 96;
    index = seq.int(data_n / data_n_lowfreq, data_n, by = data_n / data_n_lowfreq)
    idx = c(1)
    for( date in 1:data_N){
      idx = c(idx, 1+(data_n)*(date-1)+index)
    }
    # 2 预测模型 ####
    ## 2.1 数据读取 ####
    forecast_trial <- function(trail, progress) {
      result_file <- file.path(result_dir, sprintf("forecast_%d.rds", trail))
      n_prices <- data_n * data_N + 1L
      Price_df = read.table(file.path(price_dir, sprintf("LogPrice_I_Iter%d.txt", trail)), nrows = n_prices)
      Return_df = diff(Price_df$V1)
      Real_Vol = read.table(file.path(vol_dir, sprintf("Sigma_SM_I_Iter%d.txt", trail)), nrows = n_prices)
      if (nrow(Price_df) != n_prices || nrow(Real_Vol) != n_prices ||
          ncol(Price_df) != 1L || ncol(Real_Vol) != 1L ||
          any(!is.finite(Price_df$V1)) || any(!is.finite(Real_Vol$V1))) {
        stop("Invalid or incomplete simulation input for ", scenario, ", trial ", trail)
      }
      Real_Vol_mat = matrix(Real_Vol$V1[-1],nrow = data_n)
      IV_all = apply(Real_Vol_mat,2,function(x) mean(x))[1:data_N]
      BV = sapply(seq(1, length(Return_df), by = data_n),
                  function(i) (pi/2)*sum(abs(Return_df[i:min(i+data_n-2,length(Return_df)-1)])*
                                           abs(Return_df[(i+1):min(i+data_n-1,length(Return_df))])))[1:data_N]
      Price_df_lowfreq = Price_df$V1[idx]
      Return_df_lowfreq = diff(Price_df_lowfreq)

      ## 2.2 数据预测 ####
      Winlen_fore = data_N - Winlen_est
      columns <- c('Real','BV','efVP','HAR_bv','fVP', if (with_fgarch) 'fGARCH', 'BV_5min')
      Forecasting_result <- matrix(NA_real_, Winlen_fore, length(columns), dimnames = list(NULL, columns))
      r5 <- matrix(diff(Price_df$V1[seq.int(1L, n_prices, by = 10L)]), nrow = data_n / 10L)
      bv5 <- pi / 2 * colSums(abs(r5[-1L, ] * r5[-nrow(r5), ]))
      Forecasting_result[, 'BV_5min'] <- tail(bv5, Winlen_fore)
      Forecasting_result[,'Real'] = IV_all[(Winlen_est+1):length(IV_all)]
      Forecasting_result[,'BV'] = BV[(Winlen_est+1):length(IV_all)]
      start_time = proc.time()
      for(i in 1:Winlen_fore){
        ReturnDf_est = Return_df[((i-1)*data_n + 1):((i+Winlen_est-1)*data_n)] # 用于模型估计的收益率数据框
        ReturnDf_est_lowfreq = Return_df_lowfreq[((i-1)*data_n_lowfreq + 1):((i+Winlen_est-1)*data_n_lowfreq)]

        # efVP
        BV_est <- BV[i:(i + Winlen_est - 1)]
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
        Volpredicted_HAR_bv = HAR_bv(data_N = Winlen_est,data_n = data_n, Return_vec = ReturnDf_est, next_day = TRUE)
        Volpredicted_HAR_bv  = Volpredicted_HAR_bv$BV_predicted
        if(Volpredicted_HAR_bv<0){ # 避免取负数
          Volpredicted_HAR_bv = mean(tail(BV_est,5))
        }
        Forecasting_result[i,'HAR_bv'] = Volpredicted_HAR_bv

        # fVP
        logVolpredicted_fVP = fVP(data_N = Winlen_est,data_n = data_n, Return_vec = ReturnDf_est,
                                  grid_interval = grid_interval_fVP,score_predict_type = 'VAR')
        Forecasting_result[i,'fVP'] = mean(exp(logVolpredicted_fVP$predicted_logVolfun))

        if (with_fgarch) {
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
        if (i %% 25L == 0L || i == Winlen_fore) {
          progress(amount = if (i %% 25L == 0L) 25L else i %% 25L,
                   message = sprintf("Trial %d: %d/%d days, %.0f s", trail, i, Winlen_fore,
                                     proc.time()[["elapsed"]] - start_time[["elapsed"]]))
        }
      }
      invalid <- which(!is.finite(Forecasting_result), arr.ind = TRUE)
      if (nrow(invalid)) {
        stop("Non-finite ", colnames(Forecasting_result)[invalid[1, "col"]],
             " in ", scenario, ", trial ", trail, ", day ", Winlen_est + invalid[1, "row"])
      }
      temp_file <- tempfile(tmpdir = result_dir)
      saveRDS(Forecasting_result, temp_file)
      if (!file.rename(temp_file, result_file)) stop("Cannot save ", result_file)
      invisible(NULL)
    }
    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)
    if (workers == 1L) future::plan(future::sequential)
    else future::plan(future::multisession, workers = workers)
    progressr::with_progress({
      progress <- progressr::progressor(steps = length(trials) * (data_N - Winlen_est))
      future.apply::future_lapply(trials, forecast_trial, progress = progress,
                                  future.chunk.size = 1L, future.seed = TRUE,
                                  future.packages = c("vars", "forecast", "tidyverse", "fda",
                                                      if (with_fgarch) "CurVol"))
    }, enable = TRUE)
    invisible(result_dir)
  }
})

# Direct execution with Rscript also accepts the input directory.
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  inputs <- args[args != "--with-fgarch"]
  if (length(inputs) != 1L) stop("Usage: Rscript Sim_Forecast.R <directory> [--with-fgarch]")
  input <- inputs[1]
  if (!dir.exists(input)) input <- file.path(environment(sim_forecast)$root, "data", "txt", input)
  sim_forecast(input, with_fgarch = "--with-fgarch" %in% args)
}
