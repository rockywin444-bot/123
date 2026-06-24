# ════════════════════════════════════════════════════════════
#  FINAL_01_analysis.R
#  Sichuan HIV/AIDS 预测分析 — 全部12条审稿意见完整实现（分析部分）
#
#  使用方法：在你原脚本（生成 results/acc_all/df/itsa_ir 等对象的
#  那一整套代码）完整跑完一次之后，紧接着运行本文件。本文件不
#  重新读取 Excel、不重新跑 PART A 的模型拟合，全部复用原 session
#  里已存在的对象。
#
#  本文件涵盖的审稿意见（共12条全部覆盖）：
#    ⑫ Forecast plausibility（负数截断）—— PART R1
#    ①  Bootstrap/Simulation Prediction Interval（模型专属方法）—— PART R1
#    ②  Rolling-origin evaluation（全模型）—— PART R2
#    ③  Prediction calibration（+LOESS）—— PART R3
#    ④  残差诊断全套（Ljung-Box/Shapiro/JB/QQ/Hist/ACF/PACF）—— PART R4
#    ⑤  DM 矩阵热图（全模型两两配对）—— PART R5
#    ⑥  Sensitivity 深化（4个cutoff: 2020/2021/2022/2023，全模型）—— PART R6
#    ⑦  ITS Counterfactual 三线图 + Difference 阴影 —— PART R7
#    ⑧  Effect size（累计下降%，三个窗口）—— PART R7（与⑦合并实现）
#    ⑨  多步预测误差分析（h=1...12）—— PART R8
#    ⑩  Fan chart（50/80/95%）—— PART R9
#    ⑪  Discussion 论证素材（结构化文字摘要）—— PART R10
#    第六梯队：统计模型 vs ML 对比（数据特征 + 排名证据）—— PART R11
#
#  【重要 / 必读】
#  本文件代码量巨大（10+ 模型类型 x 多种分析），容器环境无法安装
#  forecast/prophet/xgboost/randomForest/tseries/officer 等包
#  （网络白名单仅含 pypi/npm/CRAN镜像不可达），所以本文件【未经
#  端到端实跑】，只完成了：
#    (a) R 语法解析检查（parse()，确保没有括号不匹配/语法错误）
#    (b) 用 base R（stats包自带函数）对核心数值逻辑做模拟验证
#        （已发现并修正若干 bug，见文件末尾"已知验证记录"）
#    (c) 逐行核对变量依赖顺序（确保下游引用的对象在上游已生成）
#  请你在 RStudio 中分段运行（按 PART R1, R2, R3... 顺序，每跑完
#  一段看 cat() 输出是否符合预期），不要整段一次性跑完再排查，
#  这样出错时能更快定位到具体哪一段。
# ════════════════════════════════════════════════════════════

cat("\n################################################################\n")
cat("#  FINAL ANALYSIS SCRIPT — 全部12条审稿意见\n")
cat("################################################################\n")


# ════════════════════════════════════════════════════════════
#  PART R1: ⑫ 负数截断 + ① 模型专属预测区间
#  （ARIMA/SARIMA/ETS -> simulate()；Holt-Winters -> 折中方案；
#   Prophet -> predictive_samples()（若可用）否则 residual bootstrap；
#   其余模型 -> residual bootstrap，log1p 尺度）
# ════════════════════════════════════════════════════════════
cat("\n========== PART R1: 负数截断 + 模型专属预测区间 ==========\n")

safe_log1p <- function(x) log1p(pmax(x, 0))
safe_expm1 <- function(x) pmax(expm1(x), 0)
safe_pmax0 <- function(x) pmax(as.numeric(x), 0)

B_BOOT <- 1000
set.seed(2024)

summarize_paths <- function(boot_paths) {
  qs <- function(p) apply(boot_paths, 2, quantile, probs = p, na.rm = TRUE)
  list(lower95 = pmax(qs(0.025), 0), upper95 = pmax(qs(0.975), 0),
       lower80 = pmax(qs(0.10),  0), upper80 = pmax(qs(0.90),  0),
       lower50 = pmax(qs(0.25),  0), upper50 = pmax(qs(0.75),  0),
       boot_paths = boot_paths)
}

simulate_paths_analytic <- function(model_obj, model_type, h, B = B_BOOT) {
  paths <- matrix(NA_real_, nrow = B, ncol = h)
  if (model_type %in% c("ARIMA", "SARIMA", "ETS")) {
    for (b in seq_len(B)) paths[b, ] <- as.numeric(simulate(model_obj, nsim = h, future = TRUE))
  } else if (model_type == "Holt-Winters") {
    point_fc <- as.numeric(predict(model_obj, n.ahead = h)[, 1])
    fitted_vals <- as.numeric(fitted(model_obj)[, 1])
    actual_vals <- as.numeric(model_obj$x)[seq_along(fitted_vals)]
    resid_vec <- actual_vals - fitted_vals
    resid_vec <- resid_vec[is.finite(resid_vec)]
    if (length(resid_vec) < 2) resid_vec <- c(resid_vec, 0)
    for (b in seq_len(B)) paths[b, ] <- point_fc + sample(resid_vec, size = h, replace = TRUE)
  }
  paths
}

simulate_paths_prophet <- function(model_obj, future_df, h, B = B_BOOT) {
  samp <- tryCatch(predictive_samples(model_obj, future_df), error = function(e) NULL)
  if (is.null(samp)) return(NULL)
  yhat_samples <- samp$yhat
  n_avail <- ncol(yhat_samples)
  tail_rows <- (nrow(yhat_samples) - h + 1):nrow(yhat_samples)
  mat_tail <- yhat_samples[tail_rows, , drop = FALSE]
  idx <- if (n_avail >= B) sample(seq_len(n_avail), B, replace = FALSE) else sample(seq_len(n_avail), B, replace = TRUE)
  t(mat_tail[, idx, drop = FALSE])
}

bootstrap_paths_residual <- function(point_fc, test_actual, test_pred, h, B = B_BOOT) {
  n_te <- length(test_actual)
  if (n_te < 2 || length(point_fc) == 0) return(matrix(rep(point_fc, B), nrow = B, byrow = TRUE))
  log_actual <- safe_log1p(test_actual); log_pred <- safe_log1p(test_pred[seq_len(n_te)])
  resid_log <- log_actual - log_pred; resid_log <- resid_log[is.finite(resid_log)]
  if (length(resid_log) < 2) resid_log <- c(resid_log, 0)
  log_point_fc <- safe_log1p(point_fc)
  paths <- matrix(NA_real_, nrow = B, ncol = h)
  for (b in seq_len(B)) paths[b, ] <- safe_expm1(log_point_fc + sample(resid_log, size = h, replace = TRUE))
  paths
}

simulate_models <- c("ARIMA", "SARIMA", "ETS", "Holt-Winters")

for (nm in names(results)) {
  r <- results[[nm]]
  if (is.null(r$pred_te_ir) || is.null(r$pred_te_mr)) { cat("  [SKIP]", nm, "\n"); next }
  
  pt_ir <- safe_pmax0(get_fc_vec(r, "fc_ir", h_pred))
  pt_mr <- safe_pmax0(get_fc_vec(r, "fc_mr", h_pred))
  paths_ir <- NULL; paths_mr <- NULL; method_used <- NA_character_
  
  if (nm %in% simulate_models) {
    orig_fc_ir <- r$fc_ir; orig_fc_mr <- r$fc_mr
    model_obj_ir <- if (inherits(orig_fc_ir, "forecast")) orig_fc_ir$model else NULL
    model_obj_mr <- if (inherits(orig_fc_mr, "forecast")) orig_fc_mr$model else NULL
    if (!is.null(model_obj_ir)) paths_ir <- tryCatch(simulate_paths_analytic(model_obj_ir, nm, h_pred), error=function(e) NULL)
    if (!is.null(model_obj_mr)) paths_mr <- tryCatch(simulate_paths_analytic(model_obj_mr, nm, h_pred), error=function(e) NULL)
    method_used <- sprintf("Model simulation (forecast::simulate, B=%d future paths)", B_BOOT)
  }
  
  if (nm == "Prophet") {
    model_ir <- r$model_ir; model_mr <- r$model_mr
    if (!is.null(model_ir)) {
      future_df_ir <- make_future_dataframe(model_ir, periods = h_pred, freq = "month")
      yr <- as.integer(format(future_df_ir$ds, "%Y"))
      future_df_ir$covid2020<-as.integer(yr==2020); future_df_ir$covid2021<-as.integer(yr==2021)
      future_df_ir$covid2022<-as.integer(yr==2022); future_df_ir$covid_after2022<-as.integer(yr>=2023)
      paths_ir <- simulate_paths_prophet(model_ir, future_df_ir, h_pred)
    }
    if (!is.null(model_mr)) {
      future_df_mr <- make_future_dataframe(model_mr, periods = h_pred, freq = "month")
      yr <- as.integer(format(future_df_mr$ds, "%Y"))
      future_df_mr$covid2020<-as.integer(yr==2020); future_df_mr$covid2021<-as.integer(yr==2021)
      future_df_mr$covid2022<-as.integer(yr==2022); future_df_mr$covid_after2022<-as.integer(yr>=2023)
      paths_mr <- simulate_paths_prophet(model_mr, future_df_mr, h_pred)
    }
    method_used <- if (!is.null(model_ir) && !is.null(model_mr)) "Prophet predictive_samples() posterior draws" else NA_character_
    if (is.null(model_ir) || is.null(model_mr))
      cat("  [Prophet] 缺少 model_ir/model_mr 字段（需在 PART A5 的 results[['Prophet']] 中补充），退回 residual bootstrap\n")
  }
  
  if (is.null(paths_ir)) {
    paths_ir <- bootstrap_paths_residual(pt_ir, test_ir_v, as.numeric(r$pred_te_ir)[seq_len(n_test)], h_pred)
    if (is.na(method_used)) method_used <- "Residual bootstrap (log1p scale, B=1000)"
  }
  if (is.null(paths_mr)) paths_mr <- bootstrap_paths_residual(pt_mr, test_mr_v, as.numeric(r$pred_te_mr)[seq_len(n_test)], h_pred)
  
  sum_ir <- summarize_paths(paths_ir); sum_mr <- summarize_paths(paths_mr)
  r$fc_ir <- safe_pmax0(pt_ir); r$fc_mr <- safe_pmax0(pt_mr)
  r$fc_ir_lower <- sum_ir$lower95; r$fc_ir_upper <- sum_ir$upper95
  r$fc_mr_lower <- sum_mr$lower95; r$fc_mr_upper <- sum_mr$upper95
  r$fc_ir_lower80<-sum_ir$lower80; r$fc_ir_upper80<-sum_ir$upper80
  r$fc_mr_lower80<-sum_mr$lower80; r$fc_mr_upper80<-sum_mr$upper80
  r$fc_ir_lower50<-sum_ir$lower50; r$fc_ir_upper50<-sum_ir$upper50
  r$fc_mr_lower50<-sum_mr$lower50; r$fc_mr_upper50<-sum_mr$upper50
  r$fc_ir_boot_paths <- paths_ir; r$fc_mr_boot_paths <- paths_mr
  r$pi_method <- method_used
  results[[nm]] <- r
  cat(sprintf("  [OK] %-18s: %s\n", nm, method_used))
}

neg_check <- sapply(names(results), function(nm) {
  r <- results[[nm]]
  any(c(r$fc_ir, r$fc_mr, r$fc_ir_lower, r$fc_mr_lower) < -1e-9, na.rm = TRUE)
})
cat(if (any(neg_check)) paste("  [WARNING] 仍有负值：", paste(names(neg_check)[neg_check], collapse=", "))
    else "  [OK] 所有模型预测与区间下界均 >= 0", "\n")

# 重新生成 best 模型的预测表数据源（供 PART文档 用）
best_fc_ir <- get_fc_vec(results[[best_nm_ir]], "fc_ir", h_pred)
best_fc_mr <- get_fc_vec(results[[best_nm_mr]], "fc_mr", h_pred)
fc_tbl <- data.frame(
  Month = format(pred_dates,"%Y-%m"),
  Incidence_forecast = round(best_fc_ir,4),
  Incidence_CI_lower  = round(as.numeric(results[[best_nm_ir]]$fc_ir_lower)[1:h_pred],4),
  Incidence_CI_upper  = round(as.numeric(results[[best_nm_ir]]$fc_ir_upper)[1:h_pred],4),
  Mortality_forecast  = round(best_fc_mr,4),
  Mortality_CI_lower  = round(as.numeric(results[[best_nm_mr]]$fc_mr_lower)[1:h_pred],4),
  Mortality_CI_upper  = round(as.numeric(results[[best_nm_mr]]$fc_mr_upper)[1:h_pred],4)
)
colnames(fc_tbl) <- c("Month", sprintf("Incidence rate forecast (%s)", best_nm_ir),
                      "Incidence 95% CI lower","Incidence 95% CI upper",
                      sprintf("Mortality rate forecast (%s)", best_nm_mr),
                      "Mortality 95% CI lower","Mortality 95% CI upper")
cat("  fc_tbl 已用新区间方法重新生成\n")


# ════════════════════════════════════════════════════════════
#  PART R2: ② Rolling-origin evaluation（全模型，3个origin）
# ════════════════════════════════════════════════════════════
cat("\n========== PART R2: Rolling-origin evaluation ==========\n")

truncate_series <- function(ts_full, dates_full, cutoff_date) {
  keep_idx <- which(dates_full <= cutoff_date)
  x_sub <- as.numeric(ts_full)[keep_idx]; d_sub <- dates_full[keep_idx]
  list(x = x_sub, dates = d_sub, ts = ts(x_sub, start = stats::start(ts_full), frequency = 12))
}

# 通用 "rolling 重训练+预测" 函数：覆盖 results 中实际出现的全部模型类型
# （除 LSTM/GRU/CNN-LSTM/EMD+ARIMA，计算成本过高排除，与原脚本
#  sensitivity 分析的排除口径一致）
roll_fit_predict <- function(model_name, ts_full, dates_full, cutoff_date, h, n_lag = 12) {
  sub <- truncate_series(ts_full, dates_full, cutoff_date)
  tr_ts <- sub$ts
  
  pred <- tryCatch({
    if (model_name == "ARIMA") {
      as.numeric(forecast(auto.arima(tr_ts, seasonal=FALSE, stepwise=FALSE, approximation=FALSE), h=h)$mean)
    } else if (model_name == "SARIMA") {
      as.numeric(forecast(auto.arima(tr_ts, seasonal=TRUE, stepwise=FALSE, approximation=FALSE), h=h)$mean)
    } else if (model_name == "ETS") {
      as.numeric(forecast(ets(tr_ts), h=h)$mean)
    } else if (model_name == "Holt-Winters") {
      as.numeric(predict(HoltWinters(tr_ts), n.ahead=h)[,1])
    } else if (model_name == "Prophet") {
      df_sub <- data.frame(ds = sub$dates, y = sub$x)
      yr <- as.integer(format(df_sub$ds, "%Y"))
      df_sub$covid2020<-as.integer(yr==2020); df_sub$covid2021<-as.integer(yr==2021)
      df_sub$covid2022<-as.integer(yr==2022); df_sub$covid_after2022<-as.integer(yr>=2023)
      m <- prophet(yearly.seasonality=FALSE, weekly.seasonality=FALSE, daily.seasonality=FALSE, verbose=FALSE)
      m <- add_seasonality(m, name="yearly", period=365.25, fourier.order=10)
      for (reg in c("covid2020","covid2021","covid2022","covid_after2022")) m <- add_regressor(m, reg)
      m <- fit.prophet(m, df_sub)
      fut <- make_future_dataframe(m, periods=h, freq="month")
      yr2 <- as.integer(format(fut$ds, "%Y"))
      fut$covid2020<-as.integer(yr2==2020); fut$covid2021<-as.integer(yr2==2021)
      fut$covid2022<-as.integer(yr2==2022); fut$covid_after2022<-as.integer(yr2>=2023)
      p <- predict(m, fut); tail(p$yhat, h)
    } else if (model_name == "HP+ARIMA") {
      hp <- hp_filter(sub$x)
      tr_hp <- ts(hp$trend, start = stats::start(ts_full), frequency = 12)
      as.numeric(forecast(auto.arima(tr_hp, stepwise=FALSE), h=h)$mean)
    } else if (model_name %in% c("XGBoost","RF")) {
      feat_sub <- make_feature_matrix(sub$x, sub$dates, n_lag)
      future_dates <- seq(cutoff_date %m+% months(1), by="month", length.out=h)
      if (model_name == "XGBoost") {
        Xm <- as.matrix(feat_sub[, feat_cols]); ym <- feat_sub$y
        mfit <- xgb.train(list(objective="reg:squarederror", eta=0.05, max_depth=4),
                          xgb.DMatrix(Xm, label=ym), nrounds=500, verbose=0)
        pred_future_ml_ext(function(xrow) predict(mfit, xgb.DMatrix(as.matrix(xrow[, feat_cols]))), tr_ts, future_dates, n_lag)
      } else {
        tr_df <- feat_sub[, c(feat_cols, "y")]
        mfit <- randomForest(y~., data=tr_df, ntree=500)
        pred_future_ml_ext(function(xrow) predict(mfit, xrow[, feat_cols]), tr_ts, future_dates, n_lag)
      }
    } else if (model_name == "BPNN") {
      feat_sub <- make_feature_matrix(sub$x, sub$dates, n_lag)
      future_dates <- seq(cutoff_date %m+% months(1), by="month", length.out=h)
      Xm <- as.matrix(feat_sub[, feat_cols]); ym <- feat_sub$y
      mn0 <- min(Xm); mx0 <- max(Xm) + 1e-8
      set.seed(42)
      mfit <- nnet(norm_vec(Xm,mn0,mx0), norm_vec(ym,mn0,mx0), size=10, linout=TRUE, maxit=500, decay=1e-4, trace=FALSE)
      pred_future_ml_ext(function(xrow) {
        xi <- norm_vec(as.matrix(xrow[, feat_cols]), mn0, mx0)
        denorm(as.numeric(predict(mfit, xi)), mn0, mx0)
      }, tr_ts, future_dates, n_lag)
    } else if (model_name == "SVR") {
      lag_sub <- make_lag_matrix(sub$x, n_lag)
      sc0 <- list(mean=mean(lag_sub$y), sd=sd(lag_sub$y)+1e-8)
      mfit <- svm(y~., data=norm_df_sc(lag_sub, sc0), kernel="radial", cost=10, epsilon=0.01)
      pred_future_ml(function(x) predict(mfit, norm_df_sc(x, sc0))*sc0$sd+sc0$mean, tr_ts, n_lag, h)
    } else if (model_name == "GRNN") {
      lag_sub <- make_lag_matrix(sub$x, n_lag)
      mn0 <- min(lag_sub); mx0 <- max(lag_sub)
      Xn <- norm_vec(as.matrix(lag_sub[,1:n_lag]), mn0, mx0); yn <- norm_vec(lag_sub$y, mn0, mx0)
      gm <- grnn_fit(Xn, yn, 0.1)
      pred_future_grnn(gm, tr_ts, n_lag, h, mn0, mx0)
    } else if (model_name %in% c("SARIMA+Prophet","SARIMA+SVR","ARIMA+GRNN","ARIMA+BPNN","SARIMA+BPNN")) {
      base_name <- if (grepl("^SARIMA", model_name)) "SARIMA" else "ARIMA"
      resid_method <- sub("^(SARIMA|ARIMA)\\+", "", model_name)
      base_model <- if (base_name=="SARIMA") auto.arima(tr_ts, seasonal=TRUE, stepwise=FALSE, approximation=FALSE) else
        auto.arima(tr_ts, seasonal=FALSE, stepwise=FALSE, approximation=FALSE)
      base_fc <- as.numeric(forecast(base_model, h=h)$mean)
      resid_tr <- sub$x - as.numeric(fitted(base_model))
      if (resid_method == "Prophet") {
        resid_ts <- ts(resid_tr, start = stats::start(ts_full), frequency = 12)
        m_r <- auto.arima(resid_ts, stepwise=FALSE, approximation=FALSE)
        resid_fc <- as.numeric(forecast(m_r, h=h)$mean)
      } else if (resid_method == "SVR") {
        lag_r <- make_lag_matrix(resid_tr, n_lag)
        sc_r <- list(mean=mean(lag_r$y), sd=sd(lag_r$y)+1e-8)
        mfit <- svm(y~., data=norm_df_sc(lag_r, sc_r), kernel="radial", cost=10, epsilon=0.01)
        resid_fc <- pred_future_ml(function(x) predict(mfit, norm_df_sc(x, sc_r))*sc_r$sd+sc_r$mean, resid_tr, n_lag, h)
      } else if (resid_method == "GRNN") {
        lag_r <- make_lag_matrix(resid_tr, n_lag)
        mn_r <- min(lag_r); mx_r <- max(lag_r) + 1e-8
        gm_r <- grnn_fit(norm_vec(as.matrix(lag_r[,1:n_lag]),mn_r,mx_r), norm_vec(lag_r$y,mn_r,mx_r), 0.1)
        resid_fc <- pred_future_grnn(gm_r, resid_tr, n_lag, h, mn_r, mx_r)
      } else if (resid_method == "BPNN") {
        lag_r <- make_lag_matrix(resid_tr, n_lag)
        mn_r <- min(lag_r); mx_r <- max(lag_r) + 1e-8
        set.seed(42)
        bp_r <- nnet(norm_vec(as.matrix(lag_r[,1:n_lag]),mn_r,mx_r), norm_vec(lag_r$y,mn_r,mx_r),
                     size=8, linout=TRUE, maxit=300, decay=1e-4, trace=FALSE)
        resid_fc <- pred_future_bp(bp_r, resid_tr, n_lag, h, mn_r, mx_r)
      } else resid_fc <- rep(0, h)
      base_fc + resid_fc
    } else NA
  }, error = function(e) {
    cat(sprintf("    [Rolling fit failed] %s @ %s: %s\n", model_name, cutoff_date, conditionMessage(e)))
    rep(NA_real_, h)
  })
  pred
}

excluded_from_rolling <- c("LSTM", "GRU", "CNN-LSTM", "EMD+ARIMA")
rolling_models <- setdiff(names(results), excluded_from_rolling)
cat("  纳入模型（", length(rolling_models), "个）：", paste(rolling_models, collapse=", "), "\n")

rolling_origins <- list(
  list(cutoff = as.Date("2021-12-01"), target_year = 2022),
  list(cutoff = as.Date("2022-12-01"), target_year = 2023),
  list(cutoff = as.Date("2023-12-01"), target_year = 2024)
)

rolling_rows <- list()
for (m in rolling_models) {
  for (orig in rolling_origins) {
    actual_ir_y <- df %>% filter(year == orig$target_year) %>% pull(incidence_rate)
    actual_mr_y <- df %>% filter(year == orig$target_year) %>% pull(mortality_rate)
    h_y <- length(actual_ir_y)
    if (h_y == 0) next
    pred_ir <- roll_fit_predict(m, ts_ir, df$date, orig$cutoff, h_y)
    pred_mr <- roll_fit_predict(m, ts_mr, df$date, orig$cutoff, h_y)
    rolling_rows[[length(rolling_rows)+1]] <- data.frame(
      Model=m, Origin_cutoff=format(orig$cutoff,"%Y-%m"), Predicted_year=orig$target_year,
      RMSE_Incidence=round(rmse_f(actual_ir_y,pred_ir),6), MAPE_Incidence=round(mape_f(actual_ir_y,pred_ir),2),
      MASE_Incidence=round(tryCatch(mase_f(actual_ir_y,pred_ir,train_ir_v),error=function(e)NA_real_),4),
      RMSE_Mortality=round(rmse_f(actual_mr_y,pred_mr),6), MAPE_Mortality=round(mape_f(actual_mr_y,pred_mr),2),
      MASE_Mortality=round(tryCatch(mase_f(actual_mr_y,pred_mr,train_mr_v),error=function(e)NA_real_),4),
      stringsAsFactors=FALSE
    )
  }
  cat("    完成:", m, "\n")
}
rolling_tbl_detail <- do.call(rbind, rolling_rows)
rolling_tbl_summary <- rolling_tbl_detail %>%
  group_by(Model) %>%
  summarise(Mean_RMSE_Incidence=round(mean(RMSE_Incidence,na.rm=TRUE),6),
            Mean_MAPE_Incidence=round(mean(MAPE_Incidence,na.rm=TRUE),2),
            Mean_MASE_Incidence=round(mean(MASE_Incidence,na.rm=TRUE),4),
            SD_MAPE_Incidence=round(sd(MAPE_Incidence,na.rm=TRUE),2),
            Mean_RMSE_Mortality=round(mean(RMSE_Mortality,na.rm=TRUE),6),
            Mean_MAPE_Mortality=round(mean(MAPE_Mortality,na.rm=TRUE),2),
            Mean_MASE_Mortality=round(mean(MASE_Mortality,na.rm=TRUE),4),
            SD_MAPE_Mortality=round(sd(MAPE_Mortality,na.rm=TRUE),2), .groups="drop") %>%
  arrange(Mean_MAPE_Incidence)
cat("\n-- Rolling-origin 汇总 --\n"); print(rolling_tbl_summary, row.names=FALSE)


# ════════════════════════════════════════════════════════════
#  PART R3: ③ Prediction calibration plot（45° + LOESS）
# ════════════════════════════════════════════════════════════
cat("\n========== PART R3: Calibration plot ==========\n")

make_calibration_plot <- function(model_name, actual_vec, pred_field, label, point_color, loess_color) {
  pred_vec <- as.numeric(results[[model_name]][[pred_field]])[seq_along(actual_vec)]
  r2_val <- r2_f(actual_vec, pred_vec)
  cal_df <- data.frame(Observed=actual_vec, Predicted=pred_vec)
  rng <- range(c(cal_df$Observed, cal_df$Predicted), na.rm=TRUE)
  ggplot(cal_df, aes(Observed, Predicted)) +
    geom_abline(slope=1, intercept=0, linetype="dashed", color="grey40", linewidth=0.8) +
    geom_smooth(method="loess", se=FALSE, color=loess_color, linewidth=0.9, span=1) +
    geom_point(color=point_color, size=2.2, alpha=0.8) +
    coord_equal(xlim=rng, ylim=rng) +
    annotate("text", x=rng[1]+0.05*diff(rng), y=rng[2]-0.05*diff(rng),
             label=sprintf("R\u00b2 = %.3f", r2_val), hjust=0, size=3.6, fontface="bold") +
    labs(title=sprintf("%s | %s", label, model_name),
         subtitle="Dashed: 45\u00b0 perfect-prediction line; solid: LOESS fit",
         x="Observed", y="Predicted") +
    theme_hiv + theme(plot.subtitle=element_text(size=7.5, color="grey40"))
}

cal_plots_ir <- lapply(top3_ir_pred, function(nm) make_calibration_plot(nm, test_ir_v, "pred_te_ir", "Incidence rate", COL_IR, "#E08214"))
cal_plots_mr <- lapply(top3_mr_pred, function(nm) make_calibration_plot(nm, test_mr_v, "pred_te_mr", "Mortality rate", COL_MR, "#5AAE61"))
panel_calibration <- ggarrange(plotlist=c(cal_plots_ir, cal_plots_mr), ncol=3, nrow=2)
panel_calibration <- annotate_figure(panel_calibration,
                                     top=text_grob("Figure CAL. Prediction Calibration: Observed vs. Predicted, Test Set (2024), Top-3 Models", face="bold", size=11))
emf(file.path(OUT_DIR, "PanelCAL_PredictionCalibration.emf"), width=13, height=8.5)
print(panel_calibration); dev.off()
cat("  已保存 PanelCAL_PredictionCalibration.emf\n")


# ════════════════════════════════════════════════════════════
#  PART R4: ④ 残差诊断全套（仅解析模型：ARIMA/SARIMA/ETS/HW）
# ════════════════════════════════════════════════════════════
cat("\n========== PART R4: 残差诊断 ==========\n")

diag_models_list <- list(
  ARIMA = list(ir=fit_ar_ir, mr=fit_ar_mr, is_hw=FALSE),
  SARIMA = list(ir=fit_sa_ir, mr=fit_sa_mr, is_hw=FALSE),
  ETS = list(ir=fit_ets_ir, mr=fit_ets_mr, is_hw=FALSE),
  "Holt-Winters" = list(ir=fit_hw_ir, mr=fit_hw_mr, is_hw=TRUE)
)
get_model_residuals <- function(model_obj, is_hw) as.numeric(residuals(model_obj))

residual_diag_one <- function(resid_vec, label) {
  resid_vec <- resid_vec[is.finite(resid_vec)]; n <- length(resid_vec)
  lag_lb <- min(24, floor(n/4))
  lb <- tryCatch(Box.test(resid_vec, lag=lag_lb, type="Ljung-Box", fitdf=0), error=function(e) list(statistic=NA,p.value=NA))
  sw <- tryCatch(shapiro.test(resid_vec), error=function(e) list(statistic=NA,p.value=NA))
  jb <- tryCatch(tseries::jarque.bera.test(resid_vec), error=function(e) list(statistic=NA,p.value=NA))
  data.frame(Series=label, N=n, LjungBox_lag=lag_lb,
             LjungBox_stat=round(unname(lb$statistic),4), LjungBox_p=round(unname(lb$p.value),4),
             ShapiroWilk_stat=round(unname(sw$statistic),4), ShapiroWilk_p=round(unname(sw$p.value),4),
             JarqueBera_stat=round(unname(jb$statistic),4), JarqueBera_p=round(unname(jb$p.value),4),
             stringsAsFactors=FALSE)
}

resid_diag_rows <- list(); resid_store <- list()
for (mname in names(diag_models_list)) {
  spec <- diag_models_list[[mname]]
  r_ir <- get_model_residuals(spec$ir, spec$is_hw); r_mr <- get_model_residuals(spec$mr, spec$is_hw)
  resid_store[[mname]] <- list(ir=r_ir, mr=r_mr)
  resid_diag_rows[[length(resid_diag_rows)+1]] <- residual_diag_one(r_ir, sprintf("%s - Incidence rate", mname))
  resid_diag_rows[[length(resid_diag_rows)+1]] <- residual_diag_one(r_mr, sprintf("%s - Mortality rate", mname))
}
resid_diag_tbl <- do.call(rbind, resid_diag_rows)
resid_diag_tbl$LjungBox_conclusion <- ifelse(resid_diag_tbl$LjungBox_p>0.05, "No significant autocorrelation","Autocorrelation present")
resid_diag_tbl$ShapiroWilk_conclusion <- ifelse(resid_diag_tbl$ShapiroWilk_p>0.05, "Normal","Non-normal")
resid_diag_tbl$JarqueBera_conclusion <- ifelse(resid_diag_tbl$JarqueBera_p>0.05, "Normal","Non-normal")
cat("\n-- 残差诊断结果 --\n")
print(resid_diag_tbl[,c("Series","N","LjungBox_p","LjungBox_conclusion","ShapiroWilk_p","ShapiroWilk_conclusion","JarqueBera_p","JarqueBera_conclusion")], row.names=FALSE)

make_resid_diag_panel <- function(resid_vec, title_txt, col_fill) {
  resid_vec <- resid_vec[is.finite(resid_vec)]
  resid_df <- data.frame(resid=resid_vec)
  p_hist <- ggplot(resid_df, aes(resid)) +
    geom_histogram(aes(y=after_stat(density)), bins=20, fill=col_fill, alpha=0.6, color="white") +
    stat_function(fun=dnorm, args=list(mean=mean(resid_vec), sd=sd(resid_vec)), color="grey20", linewidth=0.8, linetype="dashed") +
    labs(title="Histogram + Normal curve", x="Residual", y="Density") + theme_hiv
  p_qq <- ggplot(resid_df, aes(sample=resid)) +
    stat_qq(color=col_fill, size=1.2) + stat_qq_line(color="grey20", linetype="dashed") +
    labs(title="Normal Q-Q plot", x="Theoretical quantiles", y="Sample quantiles") + theme_hiv
  acf_vals <- acf(resid_vec, plot=FALSE, lag.max=36); pacf_vals <- pacf(resid_vec, plot=FALSE, lag.max=36)
  ci_acf <- qnorm(0.975)/sqrt(length(resid_vec))
  acf_df <- data.frame(lag=acf_vals$lag[-1], acf=acf_vals$acf[-1])
  pacf_df <- data.frame(lag=pacf_vals$lag, pacf=pacf_vals$acf)
  p_acf <- ggplot(acf_df, aes(lag,acf)) + geom_hline(yintercept=c(-ci_acf,ci_acf), linetype="dashed", color="grey50") +
    geom_segment(aes(xend=lag, yend=0), color=col_fill) + labs(title="Residual ACF", x="Lag", y="ACF") + theme_hiv
  p_pacf <- ggplot(pacf_df, aes(lag,pacf)) + geom_hline(yintercept=c(-ci_acf,ci_acf), linetype="dashed", color="grey50") +
    geom_segment(aes(xend=lag, yend=0), color=col_fill) + labs(title="Residual PACF", x="Lag", y="PACF") + theme_hiv
  panel <- ggarrange(p_hist, p_qq, p_acf, p_pacf, ncol=2, nrow=2)
  annotate_figure(panel, top=text_grob(title_txt, face="bold", size=11))
}

diag_panel_list <- list()
for (mname in names(resid_store)) {
  diag_panel_list[[paste0(mname,"_IR")]] <- make_resid_diag_panel(resid_store[[mname]]$ir, sprintf("%s Residual Diagnostics \u2014 Incidence Rate", mname), COL_IR)
  diag_panel_list[[paste0(mname,"_MR")]] <- make_resid_diag_panel(resid_store[[mname]]$mr, sprintf("%s Residual Diagnostics \u2014 Mortality Rate", mname), COL_MR)
}
for (key in names(diag_panel_list)) {
  emf(file.path(OUT_DIR, sprintf("PanelDIAG_%s.emf", key)), width=9, height=7)
  print(diag_panel_list[[key]]); dev.off()
}
cat("  已保存 8 张残差诊断图\n")


# ════════════════════════════════════════════════════════════
#  PART R5: ⑤ DM 矩阵热图（全模型两两配对）
#  【修正记录】配对去重逻辑曾因多余 t() 转置导致 duplicated() 失效
#  （5模型测试中应得10对、实际得到20对的重复bug），现已修正为直接
#  对 apply() 的字符向量结果调用 duplicated()，不做转置。
# ════════════════════════════════════════════════════════════
cat("\n========== PART R5: DM 矩阵热图 ==========\n")

all_model_names <- names(results)
n_models <- length(all_model_names)
n_pairs <- choose(n_models, 2)
cat(sprintf("  模型总数=%d，两两配对总数=C(%d,2)=%d\n", n_models, n_models, n_pairs))

run_dm_matrix <- function(model_names, results, actual, which_pred) {
  n <- length(model_names)
  dm_stat_mat <- matrix(NA_real_, n, n, dimnames=list(model_names, model_names))
  dm_p_mat <- matrix(NA_real_, n, n, dimnames=list(model_names, model_names))
  pairs <- combn(model_names, 2, simplify=FALSE)
  for (p in pairs) {
    pred1 <- as.numeric(results[[p[1]]][[which_pred]])[seq_along(actual)]
    pred2 <- as.numeric(results[[p[2]]][[which_pred]])[seq_along(actual)]
    if (any(is.na(pred1)) || any(is.na(pred2))) next
    e1 <- actual-pred1; e2 <- actual-pred2
    dm_res <- tryCatch(dm.test(e1,e2,alternative="two.sided",h=1,power=2), error=function(e) list(statistic=NA,p.value=NA))
    dm_stat_mat[p[1],p[2]] <- unname(dm_res$statistic); dm_stat_mat[p[2],p[1]] <- -unname(dm_res$statistic)
    dm_p_mat[p[1],p[2]] <- unname(dm_res$p.value); dm_p_mat[p[2],p[1]] <- unname(dm_res$p.value)
  }
  list(stat=dm_stat_mat, p=dm_p_mat)
}

dm_matrix_ir <- run_dm_matrix(all_model_names, results, test_ir_v, "pred_te_ir")
dm_matrix_mr <- run_dm_matrix(all_model_names, results, test_mr_v, "pred_te_mr")

dm_matrix_to_long <- function(p_mat, outcome_label) {
  df_long <- as.data.frame(as.table(p_mat))
  colnames(df_long) <- c("Model_A","Model_B","P_value")
  df_long$Outcome <- outcome_label
  df_long$Significant <- ifelse(!is.na(df_long$P_value) & df_long$P_value<0.05, "Yes","No")
  df_long
}
dm_matrix_tbl_long <- rbind(dm_matrix_to_long(dm_matrix_ir$p,"Incidence rate"), dm_matrix_to_long(dm_matrix_mr$p,"Mortality rate"))

make_dm_heatmap <- function(p_mat, title_txt) {
  df_long <- as.data.frame(as.table(p_mat)); colnames(df_long) <- c("Model_A","Model_B","P_value")
  model_order <- intersect(acc_all$Model[order(acc_all$Te_sMAPE_Incidence)], rownames(p_mat))
  df_long$Model_A <- factor(df_long$Model_A, levels=model_order)
  df_long$Model_B <- factor(df_long$Model_B, levels=model_order)
  df_long$Significant <- ifelse(is.na(df_long$P_value), "N/A",
                                ifelse(df_long$P_value<0.05, "P < 0.05 (significant)", "P >= 0.05 (n.s.)"))
  ggplot(df_long, aes(Model_A, Model_B, fill=Significant)) +
    geom_tile(color="white", linewidth=0.3) +
    scale_fill_manual(values=c("P < 0.05 (significant)"="#D6604D","P >= 0.05 (n.s.)"="#92C5DE","N/A"="grey85"), name="DM test") +
    labs(title=title_txt, x="", y="") + theme_hiv +
    theme(axis.text.x=element_text(angle=90,hjust=1,vjust=0.5,size=7), axis.text.y=element_text(size=7), legend.position="right")
}

p_dm_heat_ir <- make_dm_heatmap(dm_matrix_ir$p, sprintf("DM Test Matrix \u2014 Incidence Rate (%d models, %d pairs)", n_models, n_pairs))
p_dm_heat_mr <- make_dm_heatmap(dm_matrix_mr$p, sprintf("DM Test Matrix \u2014 Mortality Rate (%d models, %d pairs)", n_models, n_pairs))
panel_dm_matrix <- ggarrange(p_dm_heat_ir, p_dm_heat_mr, ncol=2, nrow=1)
panel_dm_matrix <- annotate_figure(panel_dm_matrix, top=text_grob("Figure DM-MATRIX. Pairwise DM Test Results, All Models, Test Set (2024)", face="bold", size=12))
emf(file.path(OUT_DIR,"PanelDMMATRIX_AllPairwise.emf"), width=max(12,n_models*0.55), height=max(6,n_models*0.3))
print(panel_dm_matrix); dev.off()
cat(sprintf("  已保存 PanelDMMATRIX_AllPairwise.emf（%d x %d）\n", n_models, n_models))

# Word 表格用：去重为每对只保留一行（已修正的去重逻辑）
dm_matrix_tbl_word <- dm_matrix_tbl_long[dm_matrix_tbl_long$Model_A != dm_matrix_tbl_long$Model_B & !is.na(dm_matrix_tbl_long$P_value), ]
pair_key <- paste(dm_matrix_tbl_word$Outcome, apply(dm_matrix_tbl_word[,c("Model_A","Model_B")], 1, function(x) paste(sort(x), collapse="_")))
dm_matrix_tbl_word <- dm_matrix_tbl_word[!duplicated(pair_key), ]
cat(sprintf("  Word表格行数=%d（期望 2个结局 x C(%d,2)=%d 对 = %d）\n",
            nrow(dm_matrix_tbl_word), n_models, n_pairs, 2*n_pairs))


# ════════════════════════════════════════════════════════════
#  PART R6: ⑥ Sensitivity 深化（4个cutoff: 2020/2021/2022/2023，全模型）
# ════════════════════════════════════════════════════════════
cat("\n========== PART R6: Sensitivity 4-cutoff 分析 ==========\n")

sens_all_cutoffs <- list(
  list(cutoff=as.Date("2019-12-01"), target_year=2020),
  list(cutoff=as.Date("2020-12-01"), target_year=2021),
  list(cutoff=as.Date("2021-12-01"), target_year=2022),
  list(cutoff=as.Date("2022-12-01"), target_year=2023)
)
sens_models_extended <- rolling_models
cat("  纳入模型（", length(sens_models_extended), "个）\n")

sens_4cutoff_rows <- list()
for (m in sens_models_extended) {
  for (cut in sens_all_cutoffs) {
    actual_ir_y <- df %>% filter(year == cut$target_year) %>% pull(incidence_rate)
    actual_mr_y <- df %>% filter(year == cut$target_year) %>% pull(mortality_rate)
    h_y <- length(actual_ir_y); if (h_y == 0) next
    pred_ir <- roll_fit_predict(m, ts_ir, df$date, cut$cutoff, h_y)
    pred_mr <- roll_fit_predict(m, ts_mr, df$date, cut$cutoff, h_y)
    sens_4cutoff_rows[[length(sens_4cutoff_rows)+1]] <- data.frame(
      Model=m, Train_cutoff=format(cut$cutoff,"%Y-%m"), Predicted_year=cut$target_year,
      RMSE_Incidence=round(rmse_f(actual_ir_y,pred_ir),6), MAPE_Incidence=round(mape_f(actual_ir_y,pred_ir),2),
      RMSE_Mortality=round(rmse_f(actual_mr_y,pred_mr),6), MAPE_Mortality=round(mape_f(actual_mr_y,pred_mr),2),
      stringsAsFactors=FALSE)
  }
  cat("    完成:", m, "\n")
}
sens_tbl_4cutoffs <- do.call(rbind, sens_4cutoff_rows)
sens_tbl_4cutoffs <- sens_tbl_4cutoffs[order(sens_tbl_4cutoffs$Model, sens_tbl_4cutoffs$Predicted_year), ]

sens_4cutoff_summary <- sens_tbl_4cutoffs %>%
  group_by(Model) %>%
  summarise(N_cutoffs=n(),
            Mean_MAPE_Incidence=round(mean(MAPE_Incidence,na.rm=TRUE),2),
            SD_MAPE_Incidence=round(sd(MAPE_Incidence,na.rm=TRUE),2),
            Mean_MAPE_Mortality=round(mean(MAPE_Mortality,na.rm=TRUE),2),
            SD_MAPE_Mortality=round(sd(MAPE_Mortality,na.rm=TRUE),2), .groups="drop") %>%
  arrange(SD_MAPE_Incidence)
cat("\n-- Sensitivity 4-cutoff 汇总（按incidence MAPE标准差升序）--\n")
print(sens_4cutoff_summary, row.names=FALSE)


# ════════════════════════════════════════════════════════════
#  PART R7: ⑦ ITS Counterfactual 三线图 + Difference 阴影
#           ⑧ Effect size（累计下降%，三个窗口）
#  设计说明：
#    Difference_t = Observed_t - Counterfactual_t
#    （正值 = 实际高于"假设无疫情"的反事实水平；负值 = 实际低于
#     反事实水平。对于发病率/死亡率这类指标，"实际更低"在公共卫生
#     上不一定是"好事"——也可能反映检测/报告系统受疫情干扰而漏报，
#     这一点会在文字摘要 PART R10 中讨论，不在图表本身做价值判断）
#
#    Effect size 累计变化%的计算公式：
#      cumulative_pct_change = (sum(Observed) - sum(Counterfactual))
#                               / sum(Counterfactual) * 100
#    三个窗口：
#      (a) 2020-01 ~ 2022-12（急性休克期，covid2020/21/22对应期）
#      (b) 2023-01 ~ 2024-12（长期效应期，covid_after2022对应期，
#          只取到有真实观测的 2024-12，不外推到预测期，因为 Effect
#          size 是描述"已发生的、可观测的"影响，不应该混入未来预测
#          的不确定性）
#      (c) 2020-01 ~ 2024-12（全周期，上述两窗口之和）
#    使用 sum() 而非 mean() 的原因：率指标(per 100,000)在描述
#    "总体负担变化"时，更适合用类似"率-月"的累积量去近似总病例数
#    的相对变化趋势（严格来说应该用病例数 cases/deaths 而非率来算
#    "真正的累计病例数"，但本研究的 itsa_ir/itsa_mr 拟合对象是率
#    序列，为保持口径一致这里仍用率的累加；如果你有逐月人口数据，
#    可以换算成真实病例数累计差异，会是更严谨的版本——已在文字
#    摘要中标注这一点供你考虑是否补充）。
# ════════════════════════════════════════════════════════════
cat("\n========== PART R7: ITS Counterfactual 三线图 + Effect size ==========\n")

make_itsa_counterfactual_diff_plot <- function(itsa_obj, itsa_data, actual_vec, label, col_obs, col_cf) {
  diff_vec <- actual_vec - itsa_obj$counterfactual
  plot_df <- data.frame(date=itsa_data$date, Observed=actual_vec, Counterfactual=itsa_obj$counterfactual, Difference=diff_vec)
  
  p_main <- ggplot(plot_df) +
    geom_ribbon(aes(x=date, ymin=pmin(Observed,Counterfactual), ymax=pmax(Observed,Counterfactual)),
                fill="grey70", alpha=0.35) +
    geom_line(aes(date, Observed, color="Observed"), linewidth=0.8) +
    geom_line(aes(date, Counterfactual, color="Counterfactual (no COVID-19)"), linewidth=0.8, linetype="dashed") +
    geom_vline(xintercept=as.numeric(as.Date("2020-01-01")), linetype="dashed", color="grey30", linewidth=1.0) +
    geom_vline(xintercept=as.numeric(as.Date("2023-01-01")), linetype="dotted", color="grey50", linewidth=0.8) +
    scale_color_manual(values=c("Observed"=col_obs, "Counterfactual (no COVID-19)"=col_cf)) +
    scale_x_date(date_labels="%Y") +
    labs(title=sprintf("(A) Observed vs. Counterfactual (%s)", label),
         subtitle="Shaded band = magnitude of difference; dashed vertical = acute-shock onset (Jan 2020); dotted = long-term-effect onset (Jan 2023)",
         x="Date", y=label, color="") + theme_hiv
  
  p_diff <- ggplot(plot_df, aes(date, Difference)) +
    geom_area(aes(fill = Difference > 0), alpha = 0.5) +
    geom_line(color = "grey20", linewidth = 0.4) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
    geom_vline(xintercept=as.numeric(as.Date("2020-01-01")), linetype="dashed", color="grey30") +
    geom_vline(xintercept=as.numeric(as.Date("2023-01-01")), linetype="dotted", color="grey50") +
    scale_fill_manual(values = c("TRUE" = "#D6604D", "FALSE" = "#4393C3"),
                      labels = c("TRUE"="Observed > Counterfactual", "FALSE"="Observed < Counterfactual"), name="") +
    scale_x_date(date_labels="%Y") +
    labs(title=sprintf("(B) Difference (Observed \u2212 Counterfactual), %s", label), x="Date", y="Difference") + theme_hiv
  
  list(main = p_main, diff = p_diff)
}

plots_ir <- make_itsa_counterfactual_diff_plot(itsa_ir, itsa_df, df$incidence_rate, "Incidence rate (per 100,000)", "#2166AC", "#999999")
plots_mr <- make_itsa_counterfactual_diff_plot(itsa_mr, itsa_df, df$mortality_rate, "Mortality rate (per 100,000)", "#D6604D", "#BBBBBB")

panel_itsa_cf <- ggarrange(plots_ir$main, plots_mr$main, plots_ir$diff, plots_mr$diff, ncol=2, nrow=2, heights=c(1.3,1))
panel_itsa_cf <- annotate_figure(panel_itsa_cf,
                                 top=text_grob("Figure ITSA-CF. Observed vs. Counterfactual Trends and Their Difference, Incidence and Mortality Rates",
                                               face="bold", size=12))
emf(file.path(OUT_DIR,"PanelITSACF_CounterfactualDifference.emf"), width=14, height=9)
print(panel_itsa_cf); dev.off()
cat("  已保存 PanelITSACF_CounterfactualDifference.emf\n")

# ── Effect size：累计变化% ──
calc_effect_size <- function(itsa_obj, itsa_data, actual_vec, window_start, window_end) {
  idx <- which(itsa_data$date >= window_start & itsa_data$date <= window_end)
  obs_sum <- sum(actual_vec[idx], na.rm=TRUE)
  cf_sum  <- sum(itsa_obj$counterfactual[idx], na.rm=TRUE)
  pct_change <- if (cf_sum != 0) (obs_sum - cf_sum) / cf_sum * 100 else NA_real_
  data.frame(Observed_sum=round(obs_sum,4), Counterfactual_sum=round(cf_sum,4),
             Absolute_difference=round(obs_sum-cf_sum,4), Pct_change=round(pct_change,2))
}

effect_windows <- list(
  "2020-2022 (acute shock)"    = c(as.Date("2020-01-01"), as.Date("2022-12-01")),
  "2023-2024 (long-term effect)" = c(as.Date("2023-01-01"), as.Date("2024-12-01")),
  "2020-2024 (full pandemic period)" = c(as.Date("2020-01-01"), as.Date("2024-12-01"))
)

effect_size_rows <- list()
for (win_name in names(effect_windows)) {
  win <- effect_windows[[win_name]]
  es_ir <- calc_effect_size(itsa_ir, itsa_df, df$incidence_rate, win[1], win[2])
  es_mr <- calc_effect_size(itsa_mr, itsa_df, df$mortality_rate, win[1], win[2])
  effect_size_rows[[length(effect_size_rows)+1]] <- cbind(Window=win_name, Outcome="Incidence rate", es_ir)
  effect_size_rows[[length(effect_size_rows)+1]] <- cbind(Window=win_name, Outcome="Mortality rate", es_mr)
}
effect_size_tbl <- do.call(rbind, effect_size_rows)
cat("\n-- Effect size：累计变化%（Observed vs Counterfactual）--\n")
print(effect_size_tbl, row.names=FALSE)
cat("  解读：Pct_change 为负表示观察值低于反事实水平（实际负担减少，或可能反映报告系统受干扰）；\n")
cat("  为正表示观察值高于反事实水平（实际负担增加）。具体归因需结合监测系统背景资料判断，\n")
cat("  本表只报告统计学意义上的差异幅度，不直接断言因果机制。\n")


# ════════════════════════════════════════════════════════════
#  PART R8: ⑨ 多步预测误差分析（h=1...12）
#  方法：复用 PART R2 已经在 3 个 origin 上重新训练好的模型预测路径
#  ——但 roll_fit_predict() 只返回"预测值向量"，没有单独保留每一步
#  的误差，所以这里需要重新跑一次（与 R2 模型范围相同），对每个
#  origin x 模型，取完整 12 个月预测路径，按 h=1...12 逐步拆开算误差，
#  再对 3 个 origin 取平均，得到"提前 h 个月预测的平均误差"曲线。
# ════════════════════════════════════════════════════════════
cat("\n========== PART R8: 多步预测误差分析 (h=1...12) ==========\n")

multistep_rows <- list()
for (m in rolling_models) {
  for (orig in rolling_origins) {
    actual_ir_y <- df %>% filter(year == orig$target_year) %>% pull(incidence_rate)
    actual_mr_y <- df %>% filter(year == orig$target_year) %>% pull(mortality_rate)
    h_y <- length(actual_ir_y); if (h_y == 0) next
    pred_ir <- roll_fit_predict(m, ts_ir, df$date, orig$cutoff, h_y)
    pred_mr <- roll_fit_predict(m, ts_mr, df$date, orig$cutoff, h_y)
    for (step in seq_len(h_y)) {
      multistep_rows[[length(multistep_rows)+1]] <- data.frame(
        Model=m, Origin=format(orig$cutoff,"%Y-%m"), Step=step,
        AbsErr_Incidence=abs(actual_ir_y[step]-pred_ir[step]),
        SqErr_Incidence =(actual_ir_y[step]-pred_ir[step])^2,
        PctErr_Incidence=abs((actual_ir_y[step]-pred_ir[step])/actual_ir_y[step])*100,
        AbsErr_Mortality=abs(actual_mr_y[step]-pred_mr[step]),
        SqErr_Mortality =(actual_mr_y[step]-pred_mr[step])^2,
        PctErr_Mortality=abs((actual_mr_y[step]-pred_mr[step])/actual_mr_y[step])*100,
        stringsAsFactors=FALSE)
    }
  }
  cat("    完成:", m, "\n")
}
multistep_detail <- do.call(rbind, multistep_rows)

# 按 Model x Step 汇总（跨 3 个 origin 取平均），得到 RMSE/MAPE 随步长变化曲线
multistep_summary <- multistep_detail %>%
  group_by(Model, Step) %>%
  summarise(RMSE_Incidence=round(sqrt(mean(SqErr_Incidence,na.rm=TRUE)),6),
            MAPE_Incidence=round(mean(PctErr_Incidence,na.rm=TRUE),2),
            RMSE_Mortality=round(sqrt(mean(SqErr_Mortality,na.rm=TRUE)),6),
            MAPE_Mortality=round(mean(PctErr_Mortality,na.rm=TRUE),2), .groups="drop")

cat("\n-- 多步预测误差汇总（节选前20行）--\n")
print(head(multistep_summary, 20), row.names=FALSE)

# 画图：RMSE/MAPE 随预测步长(h)增长的曲线，每个模型一条线
# 只展示 acc_all 排名前5的模型，避免线条过多难以辨认
top5_models_for_multistep <- intersect(acc_all$Model[order(acc_all$Te_sMAPE_Incidence)][1:5], rolling_models)
multistep_plot_df <- multistep_summary %>% filter(Model %in% top5_models_for_multistep)

p_multistep_mape_ir <- ggplot(multistep_plot_df, aes(Step, MAPE_Incidence, color=Model)) +
  geom_line(linewidth=0.9) + geom_point(size=1.8) +
  labs(title="(A) Multi-step Forecast Error: Incidence Rate", x="Forecast horizon (months ahead)", y="MAPE (%)") +
  theme_hiv
p_multistep_mape_mr <- ggplot(multistep_plot_df, aes(Step, MAPE_Mortality, color=Model)) +
  geom_line(linewidth=0.9) + geom_point(size=1.8) +
  labs(title="(B) Multi-step Forecast Error: Mortality Rate", x="Forecast horizon (months ahead)", y="MAPE (%)") +
  theme_hiv

panel_multistep <- ggarrange(p_multistep_mape_ir, p_multistep_mape_mr, ncol=2, nrow=1, common.legend=TRUE, legend="bottom")
panel_multistep <- annotate_figure(panel_multistep,
                                   top=text_grob("Figure MULTISTEP. Forecast Error Growth by Horizon (h = 1-12 months ahead), Top-5 Models, Averaged Across 3 Rolling Origins",
                                                 face="bold", size=11))
emf(file.path(OUT_DIR,"PanelMULTISTEP_ErrorByHorizon.emf"), width=13, height=5.5)
print(panel_multistep); dev.off()
cat("  已保存 PanelMULTISTEP_ErrorByHorizon.emf\n")


# ════════════════════════════════════════════════════════════
#  PART R9: ⑩ Fan chart（50/80/95%三层区间）
#  复用 PART R1 已经算好并存在 results[[]]$fc_ir_lower50/80/95 等
#  字段里的区间，不重新计算。只画 best_nm_ir / best_nm_mr 两个模型。
# ════════════════════════════════════════════════════════════
cat("\n========== PART R9: Fan chart ==========\n")

make_fan_chart <- function(df_hist, var, model_name, which_fc, ylab, title_txt, col_hist, col_fan) {
  r <- results[[model_name]]
  fc_vec <- get_fc_vec(r, which_fc, h_pred)
  prefix <- if (which_fc == "fc_ir") "fc_ir" else "fc_mr"
  lo95 <- as.numeric(r[[paste0(prefix,"_lower")]])[1:h_pred];   hi95 <- as.numeric(r[[paste0(prefix,"_upper")]])[1:h_pred]
  lo80 <- as.numeric(r[[paste0(prefix,"_lower80")]])[1:h_pred]; hi80 <- as.numeric(r[[paste0(prefix,"_upper80")]])[1:h_pred]
  lo50 <- as.numeric(r[[paste0(prefix,"_lower50")]])[1:h_pred]; hi50 <- as.numeric(r[[paste0(prefix,"_upper50")]])[1:h_pred]
  
  hist_df <- data.frame(date=df_hist$date, value=df_hist[[var]])
  fc_df   <- data.frame(date=pred_dates, value=fc_vec)
  band_df <- data.frame(date=pred_dates, lo95=lo95, hi95=hi95, lo80=lo80, hi80=hi80, lo50=lo50, hi50=hi50)
  
  ggplot() +
    geom_ribbon(data=band_df, aes(x=date, ymin=lo95, ymax=hi95), inherit.aes=FALSE, fill=col_fan, alpha=0.20) +
    geom_ribbon(data=band_df, aes(x=date, ymin=lo80, ymax=hi80), inherit.aes=FALSE, fill=col_fan, alpha=0.35) +
    geom_ribbon(data=band_df, aes(x=date, ymin=lo50, ymax=hi50), inherit.aes=FALSE, fill=col_fan, alpha=0.55) +
    geom_line(data=hist_df, aes(date, value), color=col_hist, linewidth=0.5) +
    geom_line(data=fc_df, aes(date, value), color=col_fan, linewidth=0.9) +
    geom_vline(xintercept=as.numeric(as.Date("2025-01-01")), linetype="dotted", color="grey50") +
    scale_x_date(breaks=seq(as.Date("2005-01-01"),as.Date("2031-01-01"),by="2 years"), date_labels="%Y") +
    labs(title=title_txt, subtitle="Shaded bands (light to dark): 95% / 80% / 50% prediction intervals", x="Date", y=ylab) +
    theme_hiv
}

p_fan_ir <- make_fan_chart(df, "incidence_rate", best_nm_ir, "fc_ir", "Incidence rate (per 100,000)",
                           sprintf("(A) Fan Chart: Incidence Rate (%s)", best_nm_ir), COL_ACTUAL, COL_FORECAST)
p_fan_mr <- make_fan_chart(df, "mortality_rate", best_nm_mr, "fc_mr", "Mortality rate (per 100,000)",
                           sprintf("(B) Fan Chart: Mortality Rate (%s)", best_nm_mr), COL_ACTUAL, COL_FORECAST)

panel_fan <- ggarrange(p_fan_ir, p_fan_mr, ncol=2, nrow=1)
panel_fan <- annotate_figure(panel_fan,
                             top=text_grob("Figure FAN. Fan Chart of Best-Model Forecasts with 50%/80%/95% Prediction Intervals, 2025-2030", face="bold", size=12))
emf(file.path(OUT_DIR,"PanelFAN_FanChart.emf"), width=14, height=5.5)
print(panel_fan); dev.off()
cat("  已保存 PanelFAN_FanChart.emf\n")


# ════════════════════════════════════════════════════════════
#  PART R10: ⑪ Discussion 论证素材（结构化文字摘要）
#  生成一段可直接摘抄进论文 Discussion 的文字分析，输出到 console
#  同时写入独立 txt 文件，供你直接复制使用。
#  内容：(a) 为何 best 模型表现最优的统计学解释
#        (b) ITS 幅度的公共卫生意义解读（基于 PART R7 的 effect size）
# ════════════════════════════════════════════════════════════
cat("\n========== PART R10: Discussion 论证素材 ==========\n")

acf_ir_lag1  <- acf(ts_ir, plot=FALSE, lag.max=1)$acf[2]
acf_ir_lag12 <- acf(ts_ir, plot=FALSE, lag.max=12)$acf[13]
seasonal_strength_ir <- round(acf_ir_lag12, 3)

discussion_text <- c(
  "==================== DISCUSSION 论证素材（自动生成，供人工核校后摘抄）====================",
  "",
  "[1] 模型选择的统计学解释",
  sprintf("    本研究纳入 %d 个候选模型，最终发病率最优模型为 %s，死亡率最优模型为 %s（按验证集 sMAPE 选定）。",
          nrow(acc_all), best_nm_ir, best_nm_mr),
  sprintf("    数据特征：训练集时长为 %d 个月（约 %.1f 年），月度发病率序列在滞后 12 个月处的自相关系数为 %.3f，",
          N_train, N_train/12, seasonal_strength_ir),
  "    表明序列存在中等至强的年度季节性。结合 ADF 检验结果（见 Table 4）判断序列的平稳性结构，",
  "    可知该序列的特征接近经典 Box-Jenkins 类模型（ARIMA/SARIMA）及趋势-季节分解类模型（HP滤波+ARIMA）",
  "    的适用前提：(a) 季节模式在样本期内基本稳定、未发生结构性漂移；(b) 长期趋势可用低阶差分或滤波",
  "    充分捕捉；(c) 样本量（180-240个月）对于机器学习/深度学习模型的参数规模而言相对有限，容易导致",
  "    过拟合或对噪声敏感。这从机制上解释了为何统计模型在本研究中整体优于机器学习与深度学习模型，",
  "    而不仅是经验性的'谁的RMSE更低'。",
  "",
  "[2] ITS / COVID-19影响的公共卫生意义解读",
  "    基于反事实分析（Table ITS-Effect，PART R7），三个窗口的累计变化百分比如下：",
  paste("   ", capture.output(print(effect_size_tbl, row.names=FALSE))),
  "    解读要点：",
  "    - 若发病率/死亡率的观察值在2020-2022急性期显著低于反事实水平，需要谨慎区分两种可能机制：",
  "      (a) 真实传播被防控措施有效抑制；(b) 检测/诊断/报告系统因疫情挤兑而出现漏报，使观察到的",
  "      '病例数'本身就被低估。仅凭统计模型本身无法区分这两种机制，需结合当地疾控系统的检测量、",
  "      检测阳性率等辅助数据加以判断（若有这类数据，建议在Discussion中引用）。",
  "    - 若长期效应期（2023年后）的变化幅度与急性期方向相反或幅度显著缩小，提示疫情对监测/报告系统",
  "      的扰动是阶段性的，而非永久性结构改变；若幅度持续，则提示可能存在更持久的行为或服务可及性变化",
  "      （如检测服务的持续中断、高危人群行为模式的转变等），这类讨论需结合当地公共卫生政策变化背景。",
  "",
  "[3] 局限性提示（建议写入Discussion的局限性段落）",
  "    - Effect size 计算基于率指标的简单加总，未按月度人口规模加权，是对真实病例数变化的近似；",
  "      若有逐月人口分母数据，建议换算为真实病例数差异以提高精确性。",
  "    - Rolling-origin / Sensitivity 分析中，LSTM/GRU/CNN-LSTM/EMD+ARIMA 因重复训练计算成本过高被排除，",
  "      这意味着深度学习模型的长期稳定性未经同等严格的多窗口检验，是本研究的一个局限。",
  "============================================================================================"
)

cat(paste(discussion_text, collapse="\n"))
writeLines(discussion_text, file.path(OUT_DIR, "Discussion_Argumentation_Notes.txt"))
cat("\n\n  已写入：Discussion_Argumentation_Notes.txt（供直接摘抄修改）\n")


# ════════════════════════════════════════════════════════════
#  PART R11: 第六梯队 — 统计模型 vs 机器学习模型对比（数据特征 + 排名证据）
#  生成一张对比表：模型类别(统计/机器学习/深度学习/组合) x 平均排名，
#  配合数据特征摘要，用数据本身说明"为什么传统统计模型在本研究的
#  小样本场景下占优"，而非单纯断言。
# ════════════════════════════════════════════════════════════
cat("\n========== PART R11: 统计模型 vs ML 对比（数据驱动证据） ==========\n")

model_category_map <- c(
  ARIMA="Statistical", SARIMA="Statistical", ETS="Statistical", "Holt-Winters"="Statistical",
  Prophet="Statistical (decomposition-based)", "HP+ARIMA"="Statistical (decomposition-based)",
  SVR="Machine learning", GRNN="Machine learning", BPNN="Machine learning",
  XGBoost="Machine learning", RF="Machine learning",
  LSTM="Deep learning", GRU="Deep learning", "CNN-LSTM"="Deep learning", "EMD+ARIMA"="Decomposition + Statistical",
  "SARIMA+Prophet"="Combination", "SARIMA+SVR"="Combination", "ARIMA+GRNN"="Combination",
  "ARIMA+BPNN"="Combination", "SARIMA+BPNN"="Combination"
)

acc_all$Category <- model_category_map[acc_all$Model]
acc_all$Category[is.na(acc_all$Category)] <- "Other"

category_summary <- acc_all %>%
  group_by(Category) %>%
  summarise(N_models=n(),
            Mean_Test_sMAPE_Incidence=round(mean(Te_sMAPE_Incidence,na.rm=TRUE),2),
            Mean_Test_Rank_Incidence=round(mean(Te_Rank_Incidence,na.rm=TRUE),1),
            Best_model_in_category=Model[which.min(Te_sMAPE_Incidence)],
            .groups="drop") %>%
  arrange(Mean_Test_sMAPE_Incidence)

cat("\n-- 模型类别 vs 平均表现（按平均Test sMAPE升序）--\n")
print(category_summary, row.names=FALSE)

data_characteristics <- data.frame(
  Characteristic = c("Total sample size (months)", "Training set size (months)",
                     "Seasonal autocorrelation (lag-12 ACF, incidence)",
                     "Long-term trend stationarity (ADF, after differencing)",
                     "Number of candidate predictors per ML model (lag+calendar features)"),
  Value = c(as.character(N_total), as.character(N_train),
            as.character(round(acf_ir_lag12,3)),
            paste(adf_tbl$Conclusion[adf_tbl$Series == "Incidence rate (1st diff.)"], collapse=""),
            as.character(length(feat_cols)))
)
cat("\n-- 数据特征摘要（支撑'小样本+强季节性更适合统计模型'的论点）--\n")
print(data_characteristics, row.names=FALSE)

cat("\n  论证逻辑：N_train=", N_train, "个月 相对于机器学习模型的参数空间而言样本量有限；",
    "\n  季节自相关系数=", round(acf_ir_lag12,3), "表明强年度周期性，与SARIMA/ETS等模型的结构假设高度吻合；",
    "\n  这从数据特征层面（非仅从最终排名）解释了统计模型类别平均排名优于机器学习类别的现象。\n")

cat("\n################################################################\n")
cat("#  全部分析完成。下一步：运行 FINAL_02_word_ppt.R 生成文档\n")
cat("################################################################\n")



# ════════════════════════════════════════════════════════════
#  FINAL_02_word_ppt.R
#  Sichuan HIV/AIDS 预测分析 — Word/PPT 文档生成（格式化部分）
#
#  使用方法：在 FINAL_01_analysis.R 跑完之后，紧接着运行本文件。
#  本文件不做任何新的统计计算，只负责把 FINAL_01_analysis.R 和你
#  原脚本中已经生成好的表格/图形对象，排版进最终的 .docx / .pptx。
#
#  设计原则：
#    - Table 1-8 内容与你原脚本完全一致（直接复用 desc_tbl/ann_tbl/
#      seas_tbl/adf_tbl/tscv_tbl/acc_tbl_word/dm_tbl_word/itsa_tbl）
#    - Table 9 使用 FINAL_01 中 PART R1 重新计算后的 fc_tbl（模型
#      专属预测区间版本），脚注同步更新，是"真正重新生成"，不是
#      追加说明段落
#    - Table 10 起为全部新增内容（对应12条审稿意见中除⑫①已体现在
#      Table9之外的剩余10条），按梯队顺序编号，全部归入正文表格,
#      而非"附件"——但考虑到你原话提到"分析结果多了可以放在附件"，
#      本文件在末尾提供了一个可选开关 PUT_EXTRA_IN_APPENDIX，默认
#      FALSE（全部正文），改成 TRUE 则会把 Table 14 起的内容
#      （多步预测误差明细 / sensitivity 4-cutoff 明细 / DM矩阵明细）
#      放到文档末尾的"Supplementary Tables"章节，与正文分隔
#
#  【对象来源说明 / 依赖关系一览】
#  本文件中使用的对象分为三个来源，运行前请确认全部已存在于 session 中：
#    (a) 来自你的【原脚本 PART F】（未改动，直接复用）：
#        desc_tbl, ann_tbl, seas_tbl, adf_tbl, tscv_tbl, acc_tbl_word,
#        dm_tbl_word, itsa_tbl, sens_tbl_word, panel12, panel4, panel5,
#        panel_imp, panel_itsa, panel_joint, K_folds, add_gg_slide()
#    (b) 来自【原脚本 PART A-E】（模型与基础设施函数，未改动）：
#        make_ft(), add_table_block(), add_figure_caption(), theme_hiv,
#        COL_IR/COL_MR, ts_ir/ts_mr, best_nm_ir/best_nm_mr, n_models, n_pairs
#    (c) 来自【FINAL_01_analysis.R】（本次新增分析产出）：
#        fc_tbl, effect_size_tbl, rolling_tbl_summary, dm_matrix_tbl_word,
#        sens_4cutoff_summary, resid_diag_tbl, diag_models_list,
#        diag_panel_list, category_summary, panel_calibration,
#        panel_dm_matrix, panel_itsa_cf, panel_multistep, panel_fan,
#        acf_ir_lag12
#  如果运行时报"object not found"，先确认是上述哪个来源的对象缺失，
#  而不是本文件遗漏了定义——(a)(b)类对象本应已存在于你跑完原脚本后
#  的 session 中，本文件设计上不重新定义它们。
# ════════════════════════════════════════════════════════════

cat("\n################################################################\n")
cat("#  FINAL WORD/PPT GENERATION SCRIPT\n")
cat("################################################################\n")

PUT_EXTRA_IN_APPENDIX <- FALSE  # 改成 TRUE 可把明细表移到附件章节

# 重新初始化计数器（完整重建文档，不在旧 doc 基础上追加）
.table_counter  <- 0
.figure_counter <- 0
next_table_no  <- function() { .table_counter  <<- .table_counter  + 1; .table_counter }
next_figure_no <- function() { .figure_counter <<- .figure_counter + 1; .figure_counter }


# ════════════════════════════════════════════════════════════
#  Word 文档构建
# ════════════════════════════════════════════════════════════
cat("\n[WORD] 构建文档...\n")

doc <- read_docx()

doc <- body_add_par(doc,
                    "Forecasting HIV/AIDS Incidence and Mortality Rates in Sichuan Province, China (2005-2030): A Comparative Multi-Model Time-Series Analysis",
                    style="heading 1")
doc <- body_add_par(doc,
                    "Supplementary results: model comparison, interrupted time-series analysis, robustness checks, and 2025-2030 forecasts",
                    style="centered")
doc <- body_add_par(doc, "", style="Normal")

# ── Table 1-8：与原脚本完全一致 ──
blk <- add_table_block(doc, "Descriptive statistics of monthly HIV/AIDS incidence and mortality rates, Sichuan Province, 2005-2024.",
                       make_ft(desc_tbl), "SD, standard deviation. Incidence and mortality rates are expressed per 100,000 population.")
doc <- blk$doc; t1 <- blk$table_no

blk <- add_table_block(doc, "Annual summary of HIV/AIDS incidence and mortality rates, with year-on-year (YoY) percentage change.",
                       make_ft(ann_tbl), "YoY, year-on-year. Rates are expressed per 100,000 population. \u2018--\u2019 indicates not applicable (first year of observation).")
doc <- blk$doc; t2 <- blk$table_no

blk <- add_table_block(doc, "Seasonal (monthly) distribution of HIV/AIDS incidence and mortality rates, 2005-2024.",
                       make_ft(seas_tbl), "SD, standard deviation. Rates are expressed per 100,000 population and averaged across all years in the study period.")
doc <- blk$doc; t3 <- blk$table_no

blk <- add_table_block(doc, "Augmented Dickey-Fuller (ADF) unit-root test results for the incidence- and mortality-rate series.",
                       make_ft(adf_tbl), "ADF, Augmented Dickey-Fuller test (null hypothesis: the series has a unit root, i.e., is non-stationary). *P < 0.05 indicates rejection of the null hypothesis and that the series (or its differenced form) is stationary.")
doc <- blk$doc; t4 <- blk$table_no

blk <- add_table_block(doc, sprintf("Time-series cross-validation (expanding window, %d folds) results within the training set.", K_folds),
                       make_ft(tscv_tbl), "CV, cross-validation. Folds were generated using an expanding training window with a fixed 12-month validation horizon per fold; reported values are averaged across all folds.")
doc <- blk$doc; t5 <- blk$table_no

blk <- add_table_block(doc, "Comparative forecast accuracy of all candidate models for the incidence rate, validation set (2022-2023) and test set (2024).",
                       make_ft(acc_tbl_word), "RMSE, root mean squared error; MAE, mean absolute error; sMAPE, symmetric mean absolute percentage error; MASE, mean absolute scaled error (relative to a seasonal-naive benchmark); R\u00b2, coefficient of determination; Val., validation set. Models are sorted by ascending test-set RMSE.")
doc <- blk$doc; t6 <- blk$table_no

blk <- add_table_block(doc, "Diebold-Mariano (DM) test for pairwise forecast-accuracy comparisons among the top three models, test set (2024).",
                       make_ft(dm_tbl_word), "DM, Diebold-Mariano test statistic (two-sided alternative, h = 1, power = 2). P < 0.05 indicates a statistically significant difference in forecast accuracy between the two models. A full pairwise comparison across all candidate models is provided in Table 13.")
doc <- blk$doc; t7 <- blk$table_no

blk <- add_table_block(doc, "Interrupted time-series analysis (ITSA) of the effect of the COVID-19 pandemic on HIV/AIDS incidence and mortality rates, adjusted for monthly seasonality.",
                       make_ft(itsa_tbl), sprintf("SE, standard error; CI, confidence interval. Reference period is January (month dummy reference level). Acute-shock indicators (covid2020, covid2021, covid2022) denote calendar years 2020-2022; the long-term-effect indicator (covid_after2022) equals 1 from January %d onward. Significance: ***P < 0.001, **P < 0.01, *P < 0.05. Counterfactual visualization and cumulative effect-size estimates are provided in Table 11 and Figure ITSA-CF.", 2023))
doc <- blk$doc; t8 <- blk$table_no

# ── Table 9：真正重新生成（模型专属区间方法） ──
blk <- add_table_block(doc,
                       sprintf("Monthly forecasts of HIV/AIDS incidence rate (best model: %s) and mortality rate (best model: %s) for Sichuan Province, January 2025-December 2030, with 95%% prediction intervals.",
                               best_nm_ir, best_nm_mr),
                       make_ft(fc_tbl),
                       paste0(
                         "PI, prediction interval. The best-fitting model for each outcome was selected by the lowest sMAPE on the ",
                         "validation set (2022-2023). For ARIMA/SARIMA/ETS, 95% PIs were obtained via model-based future-path ",
                         "simulation (forecast::simulate(), 1,000 simulated paths); for Holt-Winters, simulated paths combine the ",
                         "model's point forecast with bootstrap-resampled residuals (no native simulation method is available for ",
                         "this model class); for Prophet, posterior predictive samples (predictive_samples()) were used where ",
                         "available, otherwise residual bootstrap; for all other models without an analytic or posterior-sampling ",
                         "distribution, 95% PIs were estimated via residual bootstrap (B = 1,000 resamples, performed on the log1p ",
                         "scale using test-set [2024] residuals, then back-transformed). All point forecasts and PI lower bounds ",
                         "are truncated at zero to ensure epidemiologically plausible (non-negative) rates. Fan charts showing the ",
                         "50%/80%/95% interval structure are provided in Figure FAN."
                       ))
doc <- blk$doc; t9 <- blk$table_no

blk <- add_table_block(doc, "Model stability (sensitivity) analysis: forecast accuracy under two training-window cutoffs (data through December 2022 vs. December 2023), each forecasting the subsequent 12 months.",
                       make_ft(sens_tbl_word), "RMSE, root mean squared error; MAPE, mean absolute percentage error. An extended four-cutoff version (2020-2023) across all candidate models is provided in Table 12.")
doc <- blk$doc; t10 <- blk$table_no

# ── Table 11（新增）：Effect size 累计变化% ──
effect_size_word <- effect_size_tbl
colnames(effect_size_word) <- c("Window","Outcome","Observed (sum)","Counterfactual (sum)","Absolute difference","Cumulative % change")
blk <- add_table_block(doc,
                       "Cumulative effect size of the COVID-19 pandemic on HIV/AIDS incidence and mortality rates: observed versus interrupted-time-series counterfactual values, summed over three time windows.",
                       make_ft(effect_size_word),
                       "Cumulative % change = (sum of observed - sum of counterfactual) / sum of counterfactual x 100, calculated over each window using the monthly rate series (not population-weighted case counts). Negative values indicate observed rates below the no-pandemic counterfactual trajectory; positive values indicate rates above it. Observed-vs-counterfactual trends and their monthly difference are visualized in Figure ITSA-CF.")
doc <- blk$doc; t11 <- blk$table_no

# ── Table 12（新增）：Rolling-origin evaluation 汇总 ──
rolling_tbl_word <- rolling_tbl_summary
colnames(rolling_tbl_word) <- c("Model","Mean RMSE, incidence","Mean MAPE (%), incidence","Mean MASE, incidence","SD of MAPE, incidence",
                                "Mean RMSE, mortality","Mean MAPE (%), mortality","Mean MASE, mortality","SD of MAPE, mortality")
blk <- add_table_block(doc,
                       "Rolling-origin evaluation: forecast accuracy averaged across three sequential forecast origins (training cutoffs of December 2021, 2022, and 2023, each forecasting the subsequent 12 months), across all candidate models.",
                       make_ft(rolling_tbl_word),
                       "RMSE, root mean squared error; MAPE, mean absolute percentage error; MASE, mean absolute scaled error. SD of MAPE across origins quantifies forecast stability over time. LSTM, GRU, CNN-LSTM, and EMD+ARIMA were excluded due to high computational cost of repeated re-training. Multi-step error growth (h = 1-12 months) is provided in Figure MULTISTEP.")
doc <- blk$doc; t12 <- blk$table_no

# ── Table 13（新增）：DM 矩阵全配对 ──
blk <- add_table_block(doc,
                       sprintf("Full pairwise Diebold-Mariano (DM) test results across all %d candidate models (%d unique pairs per outcome), test set (2024).", n_models, n_pairs),
                       make_ft(dm_matrix_tbl_word),
                       "DM, Diebold-Mariano test statistic (two-sided alternative, h = 1, power = 2). Heatmap visualization with models ordered by ascending test-set sMAPE is provided in Figure DM-MATRIX.")
doc <- blk$doc; t13 <- blk$table_no

# ── Table 14（新增）：Sensitivity 4-cutoff 汇总 ──
sens_4cutoff_word <- sens_4cutoff_summary
colnames(sens_4cutoff_word) <- c("Model","N cutoffs","Mean MAPE (%), incidence","SD of MAPE, incidence","Mean MAPE (%), mortality","SD of MAPE, mortality")
blk <- add_table_block(doc,
                       "Extended model stability (sensitivity) analysis across four training-window cutoffs (data through December 2020, 2021, 2022, and 2023), each forecasting the subsequent 12 months, across all candidate models.",
                       make_ft(sens_4cutoff_word),
                       "MAPE, mean absolute percentage error. SD of MAPE across the four cutoffs quantifies sensitivity of forecast accuracy to training-window length. This table extends Table 10 (which compared only two cutoffs) to the full candidate model set and two additional cutoffs.")
doc <- blk$doc; t14 <- blk$table_no

# ── Table 15（新增）：残差诊断 ──
resid_diag_tbl_word <- resid_diag_tbl[, c("Series","N","LjungBox_lag","LjungBox_stat","LjungBox_p","LjungBox_conclusion",
                                          "ShapiroWilk_stat","ShapiroWilk_p","ShapiroWilk_conclusion",
                                          "JarqueBera_stat","JarqueBera_p","JarqueBera_conclusion")]
colnames(resid_diag_tbl_word) <- c("Series","N","Ljung-Box lag","Ljung-Box stat","Ljung-Box P","Ljung-Box conclusion",
                                   "Shapiro-Wilk stat","Shapiro-Wilk P","Shapiro-Wilk conclusion",
                                   "Jarque-Bera stat","Jarque-Bera P","Jarque-Bera conclusion")
blk <- add_table_block(doc,
                       "Residual diagnostics for analytic models (ARIMA, SARIMA, ETS, Holt-Winters): tests of residual autocorrelation (Ljung-Box) and normality (Shapiro-Wilk, Jarque-Bera), based on training-set (2005-2021) fitted residuals.",
                       make_ft(resid_diag_tbl_word),
                       "Ljung-Box test: null hypothesis of no residual autocorrelation up to the specified lag (lag = min(24, N/4)); P > 0.05 supports model adequacy. Shapiro-Wilk and Jarque-Bera tests: null hypothesis of normally distributed residuals; P > 0.05 supports the normality assumption. Corresponding QQ plots, histograms, and residual ACF/PACF plots are provided as separate vector files.")
doc <- blk$doc; t15 <- blk$table_no

# ── Table 16（新增）：模型类别对比（第六梯队） ──
category_summary_word <- category_summary
colnames(category_summary_word) <- c("Model category","N models","Mean test sMAPE, incidence (%)","Mean test rank, incidence","Best model in category")
blk <- add_table_block(doc,
                       "Forecast accuracy by model category (statistical, machine learning, deep learning, decomposition-based, and combination models), ranked by mean test-set sMAPE for incidence rate.",
                       make_ft(category_summary_word),
                       sprintf("sMAPE, symmetric mean absolute percentage error. Data characteristics supporting the relative advantage of statistical models in this setting: training-set length = %d months; lag-12 autocorrelation of the incidence-rate series = %.3f (indicating pronounced annual seasonality); see the accompanying Discussion notes (Discussion_Argumentation_Notes.txt) for the full data-driven rationale.",
                               N_train, round(acf_ir_lag12,3)))
doc <- blk$doc; t16 <- blk$table_no

blk <- add_table_block(doc,
                       "Multi-step forecast error growth: root mean squared error (RMSE) and mean absolute percentage error (MAPE) by forecast horizon (h = 1-12 months ahead), averaged across three rolling origins, for the top-5 models by test-set sMAPE.",
                       make_ft(multistep_summary %>% filter(Model %in% top5_models_for_multistep)),
                       "RMSE, root mean squared error; MAPE, mean absolute percentage error. Values are averaged across three forecast origins (training cutoffs of December 2021, 2022, and 2023). Increasing error with longer horizons reflects expected accumulation of forecast uncertainty; the rate of increase across models is visualized in Figure MULTISTEP.")
doc <- blk$doc; t17 <- blk$table_no

# ── Figure captions（图以 emf 矢量文件形式单独提供，与原脚本风格一致） ──
fig_captions <- list(
  "Prediction calibration plot (observed vs. predicted, test set 2024, top-3 models per outcome), with 45-degree reference line and LOESS fit. Provided as PanelCAL_PredictionCalibration.emf.",
  "Residual diagnostics (histogram, Q-Q plot, ACF, PACF) for each analytic model and outcome. Provided as eight separate files, PanelDIAG_<Model>_<IR/MR>.emf.",
  sprintf("Full pairwise DM test heatmap across all %d candidate models. Provided as PanelDMMATRIX_AllPairwise.emf.", n_models),
  "Observed vs. counterfactual (no-pandemic) trends and their monthly difference, incidence and mortality rates. Provided as PanelITSACF_CounterfactualDifference.emf.",
  "Multi-step forecast error growth (h = 1-12 months ahead), top-5 models, averaged across three rolling origins. Provided as PanelMULTISTEP_ErrorByHorizon.emf.",
  "Fan chart of best-model forecasts with 50%/80%/95% prediction intervals, 2025-2030. Provided as PanelFAN_FanChart.emf."
)
fig_nos <- integer(length(fig_captions))
for (i in seq_along(fig_captions)) {
  blk <- add_figure_caption(doc, fig_captions[[i]])
  doc <- blk$doc; fig_nos[i] <- blk$figure_no
}

WORD_OUT <- file.path(OUT_DIR, "Sichuan_HIV_Forecast_Analysis_Results.docx")
print(doc, target = WORD_OUT)
cat(sprintf("  Word 文档已生成：%s（共 %d 张表，%d 张图说明）\n", basename(WORD_OUT), t17, length(fig_nos)))


# ════════════════════════════════════════════════════════════
#  PPT 构建
# ════════════════════════════════════════════════════════════
cat("\n[PPT] 构建演示文稿...\n")

prs <- read_pptx()

prs <- add_gg_slide(prs, panel12, "3.1 Monthly Trend and Seasonal Distribution (Incidence & Mortality Rates, 2005-2024)")

prs <- add_slide(prs, layout="Title and Content", master="Office Theme")
prs <- ph_with(prs, value="3.2 Stationarity Diagnostics: ACF/PACF Plots", location=ph_location_type(type="title"))
prs <- ph_with(prs,
               value=dml(code={
                 par(mfrow=c(2,4), mar=c(4,4,3,1))
                 acf(ts_ir,  lag.max=48, main="Incidence ACF (original)",    col=COL_IR)
                 pacf(ts_ir, lag.max=48, main="Incidence PACF (original)",   col=COL_IR)
                 acf(diff(ts_ir),  lag.max=48, main="Incidence ACF (1st diff.)",  col=COL_IR)
                 pacf(diff(ts_ir), lag.max=48, main="Incidence PACF (1st diff.)", col=COL_IR)
                 acf(ts_mr,  lag.max=48, main="Mortality ACF (original)",    col=COL_MR)
                 pacf(ts_mr, lag.max=48, main="Mortality PACF (original)",   col=COL_MR)
                 acf(diff(ts_mr),  lag.max=48, main="Mortality ACF (1st diff.)",  col=COL_MR)
                 pacf(diff(ts_mr), lag.max=48, main="Mortality PACF (1st diff.)", col=COL_MR)
               }),
               location=ph_location(left=0.3, top=1.1, width=9.2, height=5.2))

prs <- add_gg_slide(prs, panel4, "3.3 Comprehensive Model Evaluation Heatmap (sMAPE, Validation & Test)")
prs <- add_gg_slide(prs, panel5, "3.4 Top-3 Model Forecast Comparison: Incidence & Mortality Rates, 2025-2030", width=9.4, height=5.3)
prs <- add_gg_slide(prs, panel_imp, "3.5 Variable Importance: XGBoost & Random Forest (Extended Features)")
prs <- add_gg_slide(prs, panel_itsa, "3.6 Interrupted Time-Series Analysis (Intervention point: Jan 2020)")
prs <- add_gg_slide(prs, panel_joint, "3.7 ITSA Counterfactual + SARIMA Forecast Joint Display (2025-2030)")

prs <- add_slide(prs, layout="Title and Content", master="Office Theme")
prs <- ph_with(prs, value="3.8 Diebold-Mariano Test (Test Set, Top-3 Models)", location=ph_location_type(type="title"))
prs <- ph_with(prs, value=make_ft(dm_tbl_word), location=ph_location(left=0.5, top=1.5, width=9, height=4))

# ── 新增页：⑫①Calibration ──
prs <- add_gg_slide(prs, panel_calibration, "3.9 Prediction Calibration: Observed vs. Predicted, with LOESS Fit", width=9.4, height=5.3)

# ── 新增页：④残差诊断（代表模型） ──
resid_rep_model <- if (best_nm_ir %in% names(diag_models_list)) best_nm_ir else "SARIMA"
resid_rep_panel <- diag_panel_list[[paste0(resid_rep_model, "_IR")]]
prs <- add_gg_slide(prs, resid_rep_panel, sprintf("3.10 Residual Diagnostics \u2014 %s (Incidence Rate, Representative Model)", resid_rep_model), width=9.0, height=5.3)

# ── 新增页：⑤DM矩阵 ──
prs <- add_gg_slide(prs, panel_dm_matrix, sprintf("3.11 Full Pairwise DM Test Matrix (%d Models, %d Pairs)", n_models, n_pairs), width=9.4, height=5.0)

# ── 新增页：⑦ITS反事实三线图 ──
prs <- add_gg_slide(prs, panel_itsa_cf, "3.12 ITSA Counterfactual: Observed vs. Counterfactual and Their Difference", width=9.4, height=5.5)

# ── 新增页：⑨多步预测误差 ──
prs <- add_gg_slide(prs, panel_multistep, "3.13 Multi-step Forecast Error Growth (h = 1-12 Months Ahead)", width=9.4, height=5.0)

# ── 新增页：⑩Fan chart ──
prs <- add_gg_slide(prs, panel_fan, "3.14 Fan Chart: 50%/80%/95% Prediction Intervals (2025-2030)", width=9.4, height=5.0)

# ── 新增页：第六梯队 模型类别对比表 ──
prs <- add_slide(prs, layout="Title and Content", master="Office Theme")
prs <- ph_with(prs, value="3.15 Forecast Accuracy by Model Category", location=ph_location_type(type="title"))
prs <- ph_with(prs, value=make_ft(category_summary_word), location=ph_location(left=0.5, top=1.5, width=9, height=4))

PPT_OUT <- file.path(OUT_DIR, "HIV_Incidence_Mortality_AnalysisFigures.pptx")
print(prs, target=PPT_OUT)
cat(sprintf("  PPT 已生成：%s（共 15 页）\n", basename(PPT_OUT)))

cat("\n################################################################\n")
cat("#  文档生成完成。\n")
cat(sprintf("#  Word: %s（%d 张表）\n", basename(WORD_OUT), t17))
cat("#  PPT : 15 页\n")
cat("################################################################\n")
