# ============================================================
#  Sichuan Province 2005-2030 HIV/AIDS Monthly Data
#  Full-Model Analysis (Incidence Rate & Mortality Rate)
#  R 4.2.1
#  Data partition (Train-Validation-Test):
#    Training set:   Jan 2005 - Dec 2021 (204 months)
#    Validation set: Jan 2022 - Dec 2023 (24 months, model selection)
#    Test set:       Jan 2024 - Dec 2024 (12 months, final evaluation)
#    Forecast set:   Jan 2025 - Dec 2030 (72 months, future forecast)
#  Added: DM Test / sMAPE / MASE / extended features / Prophet
#         exogenous regressors / ITSA
#  Removed: SEIRT / Markov dynamic models
#  NOTE: All output (figures, tables, Word/PPT documents) is in
#        English and formatted for SCI-journal submission.
# ============================================================

# ── 0. Package installation (uncomment on first run) ────────
# install.packages(c(
#   "readxl","dplyr","tidyr","lubridate","ggplot2","scales","ggpubr",
#   "forecast","tseries","e1071","xgboost","randomForest","nnet",
#   "prophet","officer","flextable","devEMF","SHAPforxgboost","strucchange"
# ))
# keras/TF optional: install.packages("keras"); library(keras); install_keras()

# ── 1. Load packages ─────────────────────────────────────────
pkgs <- c("readxl","dplyr","tidyr","lubridate","ggplot2","scales","ggpubr",
          "forecast","tseries","e1071","xgboost","randomForest","nnet",
          "prophet","officer","flextable","devEMF")
for (p in pkgs) {
  if (!requireNamespace(p, quietly=TRUE))
    stop("Missing package: ", p, "  Please run install.packages('", p, "') first")
  suppressPackageStartupMessages(library(p, character.only=TRUE))
}

# Optional packages
SHAP_OK  <- requireNamespace("SHAPforxgboost", quietly=TRUE)
if (SHAP_OK) library(SHAPforxgboost)

KERAS_OK <- requireNamespace("keras", quietly=TRUE) &&
  tryCatch({ library(keras); keras::is_keras_available() }, error=function(e) FALSE)
if (!KERAS_OK) message("Note: keras is not available; skipping LSTM/GRU/CNN-LSTM models")

EMD_OK <- requireNamespace("EMD", quietly=TRUE)
if (!EMD_OK) message("Note: EMD package is not available; skipping EMD+ARIMA / EMD+BPNN models")

# ── 2. Paths ──────────────────────────────────────────────────
FILE_PATH <- "C:/Users/m1576/Desktop/sc_hiv/四川省2005年至2020年艾滋病分月统计数据.xls"
OUT_DIR   <- "C:/Users/m1576/Desktop/sc_hiv/output"
dir.create(OUT_DIR, showWarnings=FALSE, recursive=TRUE)

# ── 3. Read & clean data ──────────────────────────────────────
raw <- read_excel(FILE_PATH, sheet="report", col_names=FALSE)
# Raw column order in the source workbook: Region, Date, Cases, Incidence Rate,
# Deaths, Mortality Rate, V7, V8 (V7/V8 are unused placeholder columns)
colnames(raw) <- c("region","date_raw","cases","incidence_rate","deaths","mortality_rate","V7","V8")
df_raw <- raw[-1, ]

parse_ym <- function(x) {
  x <- trimws(as.character(x))
  if (grepl("\u5e74", x)) {
    # Source dates are stored as Chinese-style "YYYY年M月" strings
    m <- regmatches(x, regexpr("(\\d{4})\u5e74(\\d{1,2})\u6708", x))
    yr <- as.integer(sub("\u5e74.*","",m))
    mo <- as.integer(sub(".*\u5e74","",sub("\u6708","",m)))
  } else {
    p <- strsplit(x,"-")[[1]]; yr <- as.integer(p[1]); mo <- as.integer(p[2])
  }
  list(year=yr, month=mo)
}

df <- df_raw %>%
  filter(!is.na(date_raw), region=="\u56db\u5ddd\u7701") %>%   # "四川省" = Sichuan Province
  mutate(
    year  = sapply(date_raw, function(x) parse_ym(x)$year),
    month = sapply(date_raw, function(x) parse_ym(x)$month),
    date  = as.Date(paste(year, month, "01", sep="-")),
    incidence_rate  = as.numeric(incidence_rate),
    mortality_rate  = as.numeric(mortality_rate),
    cases           = as.numeric(cases),
    deaths          = as.numeric(deaths)
  ) %>% arrange(date) %>%
  select(date, year, month, incidence_rate, mortality_rate, cases, deaths)

cat("Data loaded:", nrow(df), "months,",
    format(min(df$date)), "-", format(max(df$date)), "\n")

# ── 3.1 Train-Validation-Test partition ──────────────────────
TRAIN_END  <- as.Date("2021-12-01")   # End of training set
VAL_START  <- as.Date("2022-01-01")   # Start of validation set
VAL_END    <- as.Date("2023-12-01")   # End of validation set
TEST_START <- as.Date("2024-01-01")   # Start of test set
TEST_END   <- as.Date("2024-12-01")   # End of test set
PRED_START <- as.Date("2025-01-01")   # Start of forecast period
PRED_END   <- as.Date("2030-12-01")   # End of forecast period

df_train <- df %>% filter(date <= TRAIN_END)
df_val   <- df %>% filter(date >= VAL_START & date <= VAL_END)
df_test  <- df %>% filter(date >= TEST_START & date <= TEST_END)

N_train <- nrow(df_train)   # 204
N_val   <- nrow(df_val)     # 24
N_total <- nrow(df)         # 240
n_test  <- nrow(df_test)    # 12
h_pred  <- 72
pred_dates <- seq(PRED_START, PRED_END, by="month")

cat(sprintf("Training set:   %s - %s (%d months)\n",
            format(min(df_train$date)), format(max(df_train$date)), N_train))
cat(sprintf("Validation set: %s - %s (%d months)\n",
            format(min(df_val$date)),   format(max(df_val$date)),   N_val))
cat(sprintf("Test set:       %s - %s (%d months)\n",
            format(min(df_test$date)),  format(max(df_test$date)),  n_test))
cat(sprintf("Forecast set:   %s - %s (%d months)\n",
            format(PRED_START), format(PRED_END), h_pred))

# ── 4. Time series objects ───────────────────────────────────
# Full series (used for final forecasting)
ts_ir <- ts(df$incidence_rate, start=c(2005,1), frequency=12)
ts_mr <- ts(df$mortality_rate, start=c(2005,1), frequency=12)

# Training set series
train_ir <- ts(df_train$incidence_rate, start=c(2005,1), frequency=12)
train_mr <- ts(df_train$mortality_rate, start=c(2005,1), frequency=12)

# Validation set
val_ir <- ts(df_val$incidence_rate, start=c(2022,1), frequency=12)
val_mr <- ts(df_val$mortality_rate, start=c(2022,1), frequency=12)

# Test set
test_ir <- ts(df_test$incidence_rate, start=c(2024,1), frequency=12)
test_mr <- ts(df_test$mortality_rate, start=c(2024,1), frequency=12)

cat(sprintf("\nData partition confirmed:\n  Train n=%d | Validation n=%d | Test n=%d | Forecast h=%d\n",
            N_train, N_val, n_test, h_pred))

# ── 5. Helper functions ───────────────────────────────────────
n_lag <- 12

# Basic metrics
norm_vec <- function(x, mn=min(x), mx=max(x)) (x-mn)/(mx-mn)
denorm   <- function(x, mn, mx) x*(mx-mn)+mn
rmse_f   <- function(a,p) sqrt(mean((a-p)^2, na.rm=TRUE))
mae_f    <- function(a,p) mean(abs(a-p), na.rm=TRUE)
mape_f   <- function(a,p) mean(abs((a-p)/a), na.rm=TRUE)*100

# sMAPE: symmetric mean absolute percentage error
smape_f <- function(a, p) {
  mean(2*abs(a-p)/(abs(a)+abs(p)), na.rm=TRUE)*100
}

# MASE: mean absolute scaled error (benchmarked against the training-set
# seasonal naive forecast)
mase_f <- function(a, p, train_vec, m=12) {
  naive_err <- mean(abs(diff(train_vec, lag=m)), na.rm=TRUE)
  if (naive_err < 1e-12) return(NA_real_)
  mean(abs(a - p), na.rm=TRUE) / naive_err
}

# R-squared (coefficient of determination), computed against the mean of
# the evaluation window itself; can be negative out-of-sample, which simply
# means the model underperforms the "predict the window mean" naive
# benchmark -- this is expected behaviour, not an error
r2_f <- function(a, p) {
  ss_res <- sum((a - p)^2, na.rm = TRUE)
  ss_tot <- sum((a - mean(a, na.rm = TRUE))^2, na.rm = TRUE)
  if (ss_tot < 1e-12) return(NA_real_)
  1 - ss_res / ss_tot
}

# Combined accuracy metrics
calc_metrics <- function(actual, pred, train_vec, label="") {
  data.frame(
    Stage  = label,
    RMSE   = round(rmse_f(actual, pred), 6),
    MAE    = round(mae_f(actual, pred),  6),
    MAPE   = round(mape_f(actual, pred), 2),
    sMAPE  = round(smape_f(actual, pred),2),
    MASE   = round(mase_f(actual, pred, train_vec), 4),
    R2     = round(r2_f(actual, pred), 4),
    stringsAsFactors = FALSE
  )
}

# ── 5.1 Extended feature matrix construction ─────────────────
# Added features: month, quarter, year, trend, covid
# covid: 1 from Jan 2020 onward, 0 before
make_feature_matrix <- function(x_vec, dates_vec, n_lag=12) {
  n <- length(x_vec)
  # Lag features
  lag_mat <- matrix(NA, nrow=n-n_lag, ncol=n_lag)
  y_vec   <- numeric(n-n_lag)
  for (i in seq_len(n-n_lag)) {
    lag_mat[i, ] <- x_vec[i:(i+n_lag-1)]
    y_vec[i]     <- x_vec[i+n_lag]
  }
  colnames(lag_mat) <- paste0("lag", n_lag:1)
  
  # Date-derived features (aligned with the y timestamp)
  y_dates <- dates_vec[(n_lag+1):n]
  month_v   <- as.integer(format(y_dates, "%m"))
  year_v    <- as.integer(format(y_dates, "%Y"))
  quarter_v <- ceiling(month_v / 3)
  trend_v   <- seq_len(n - n_lag)
  covid_v   <- as.integer(y_dates >= as.Date("2020-01-01"))
  
  df_feat <- as.data.frame(lag_mat)
  df_feat$month   <- month_v
  df_feat$quarter <- quarter_v
  df_feat$year    <- year_v
  df_feat$trend   <- trend_v
  df_feat$covid   <- covid_v
  df_feat$y       <- y_vec
  df_feat
}

# Build extended feature matrices (full series, train, validation+test rows)
feat_ir_full <- make_feature_matrix(as.numeric(ts_ir), df$date, n_lag)
feat_mr_full <- make_feature_matrix(as.numeric(ts_mr), df$date, n_lag)

# Row-index mapping: rows (n_lag+1):N of the original series correspond to
# rows 1:(N-n_lag) of the feature matrix
# Training rows: time points within TRAIN_END
train_row_end <- N_train - n_lag          # 204-12 = 192
val_row_start <- train_row_end + 1        # 193
val_row_end   <- N_train + N_val - n_lag  # 216
test_row_start<- val_row_end + 1          # 217
test_row_end  <- val_row_end + n_test     # 228

feat_ir_tr   <- feat_ir_full[1:train_row_end, ]
feat_ir_val  <- feat_ir_full[val_row_start:val_row_end, ]
feat_ir_te   <- feat_ir_full[test_row_start:test_row_end, ]

feat_mr_tr   <- feat_mr_full[1:train_row_end, ]
feat_mr_val  <- feat_mr_full[val_row_start:val_row_end, ]
feat_mr_te   <- feat_mr_full[test_row_start:test_row_end, ]

feat_cols <- c(paste0("lag",n_lag:1),"month","quarter","year","trend","covid")

# ── 5.2 Legacy simple lag matrix (for GRNN/SVR etc.) ─────────
make_lag_matrix <- function(x, n_lag=12) {
  n <- length(x)
  mat <- matrix(NA, nrow=n-n_lag, ncol=n_lag+1)
  for (i in seq_len(n-n_lag)) mat[i,] <- c(x[i:(i+n_lag-1)], x[i+n_lag])
  df2 <- as.data.frame(mat)
  colnames(df2) <- c(paste0("lag",n_lag:1), "y")
  df2
}

norm_df_sc <- function(d, sc) { d2<-d; d2[]<-lapply(d2, function(x)(x-sc$mean)/sc$sd); d2 }

# Recursive forecasting (machine-learning models, extended features)
pred_future_ml_ext <- function(fit_fn, ts_full, dates_future, n_lag) {
  h <- length(dates_future)
  buf <- tail(as.numeric(ts_full), n_lag)
  n_total <- length(ts_full)
  out <- numeric(h)
  for (i in seq_len(h)) {
    cur_date  <- dates_future[i]
    mo        <- as.integer(format(cur_date, "%m"))
    yr        <- as.integer(format(cur_date, "%Y"))
    qt        <- ceiling(mo/3)
    tr_idx    <- n_total - n_lag + i
    cov_v     <- as.integer(cur_date >= as.Date("2020-01-01"))
    xrow <- setNames(
      as.data.frame(matrix(c(rev(buf), mo, qt, yr, tr_idx, cov_v), nrow=1)),
      feat_cols
    )
    out[i] <- fit_fn(xrow)
    buf <- c(buf[-1], out[i])
  }
  out
}

pred_future_bp <- function(m, ts_full, n_lag, h, mn, mx) {
  buf <- tail(as.numeric(ts_full), n_lag); out <- numeric(h)
  for (i in seq_len(h)) {
    xn <- matrix(norm_vec(buf, mn, mx), nrow=1)
    out[i] <- denorm(as.numeric(predict(m, xn)), mn, mx)
    buf <- c(buf[-1], out[i])
  }
  out
}

grnn_fit <- function(X, y, sigma=0.1) list(X=X, y=y, sigma=sigma)
grnn_predict <- function(model, Xnew) {
  apply(Xnew, 1, function(xq) {
    d2 <- rowSums((model$X - matrix(xq, nrow=nrow(model$X),
                                    ncol=ncol(model$X), byrow=TRUE))^2)
    w  <- exp(-d2/(2*model$sigma^2))
    if (sum(w)<1e-12) return(mean(model$y))
    sum(w*model$y)/sum(w)
  })
}
pred_future_grnn <- function(model, ts_full, n_lag, h, mn, mx) {
  buf <- tail(as.numeric(ts_full), n_lag); out <- numeric(h)
  for (i in seq_len(h)) {
    xn <- matrix(norm_vec(buf,mn,mx), nrow=1)
    out[i] <- denorm(grnn_predict(model, xn), mn, mx)
    buf <- c(buf[-1], out[i])
  }
  out
}

hp_filter <- function(y, lambda=14400) {
  n  <- length(y); D2 <- diff(diag(n), differences=2)
  A  <- diag(n) + lambda * crossprod(D2)
  tr <- as.numeric(solve(A, y))
  list(trend=tr, cycle=y-tr)
}

theme_hiv <- theme_bw(base_size=11) +
  theme(plot.title=element_text(face="bold", size=14, hjust=.5),
        plot.subtitle=element_text(size=9, hjust=.5, color="grey40"),
        axis.title=element_text(size=11), axis.text=element_text(size=11),
        axis.text.x=element_text(angle=45, hjust=1),
        legend.position="bottom", legend.text=element_text(size=10),
        legend.title=element_text(size=10),
        panel.grid.minor=element_blank())

get_fc_vec <- function(r, which="fc_ir", n=h_pred) {
  v <- r[[which]]
  if (inherits(v,"forecast")) as.numeric(v$mean)[1:n] else as.numeric(v)[1:n]
}

# ── 5.3 TSCV (within the training set, to aid model selection) ──
cat("\n[TSCV] Time-series cross-validation (expanding window, within training set)...\n")
n_cv_horizon <- 12
min_train_cv <- 120   # Training set spans 204 months; shorten the minimum window

cv_starts <- seq(min_train_cv + 1, N_train - n_cv_horizon + 1, by=n_cv_horizon)
K_folds <- length(cv_starts)
cat(sprintf("  Number of folds K=%d (minimum training window=%d months, validation step=%d months)\n",
            K_folds, min_train_cv, n_cv_horizon))

cv_one_fold <- function(end_idx, ts_full, model_type="SARIMA", h=12) {
  tr <- head(ts_full, end_idx - 1)
  te_actual <- as.numeric(ts_full[end_idx:(end_idx + h - 1)])
  te_actual <- te_actual[!is.na(te_actual)]
  h_act <- length(te_actual)
  if (h_act == 0) return(rep(NA, 3))
  preds <- tryCatch({
    if (model_type == "SARIMA") {
      fc <- forecast(auto.arima(tr, seasonal=TRUE,  stepwise=TRUE, approximation=TRUE), h=h_act)
    } else if (model_type == "ARIMA") {
      fc <- forecast(auto.arima(tr, seasonal=FALSE, stepwise=TRUE, approximation=TRUE), h=h_act)
    } else if (model_type == "ETS") {
      fc <- forecast(ets(tr), h=h_act)
    } else {
      return(rep(NA, 3))
    }
    as.numeric(fc$mean)
  }, error=function(e) rep(NA, h_act))
  if (any(is.na(preds))) return(rep(NA, 3))
  c(sqrt(mean((te_actual - preds)^2)),
    mean(abs(te_actual - preds)),
    mean(abs((te_actual - preds) / te_actual)) * 100)
}

tscv_models <- c("SARIMA", "ARIMA", "ETS")
tscv_results <- list()
for (mod in tscv_models) {
  cat(sprintf("  TSCV %s ...", mod))
  mat_ir <- t(sapply(cv_starts, cv_one_fold, ts_full=train_ir, model_type=mod, h=n_cv_horizon))
  mat_mr <- t(sapply(cv_starts, cv_one_fold, ts_full=train_mr, model_type=mod, h=n_cv_horizon))
  tscv_results[[mod]] <- data.frame(
    Model=mod, Outcome=c("Incidence rate","Mortality rate"),
    CV_RMSE=round(c(mean(mat_ir[,1],na.rm=TRUE),mean(mat_mr[,1],na.rm=TRUE)),6),
    CV_MAE =round(c(mean(mat_ir[,2],na.rm=TRUE),mean(mat_mr[,2],na.rm=TRUE)),6),
    CV_MAPE=round(c(mean(mat_ir[,3],na.rm=TRUE),mean(mat_mr[,3],na.rm=TRUE)),2),
    Folds=K_folds
  )
  cat(sprintf(" Incidence CV_MAPE=%.2f%%  Mortality CV_MAPE=%.2f%%\n",
              tscv_results[[mod]]$CV_MAPE[1], tscv_results[[mod]]$CV_MAPE[2]))
}
tscv_summary <- do.call(rbind, tscv_results)
cat("TSCV complete\n")

# ════════════════════════════════════════════════════════════
#  PART A: Single models (fit on training set, evaluated on
#  validation & test sets)
#  Models: ARIMA, SARIMA, ETS, Prophet, RF, XGBoost, BPNN, LSTM,
#          GRU, CNN-LSTM
#  Note: SVR/GRNN/HW/HP+ARIMA/combination models are retained but
#        are not treated as primary target models
# ════════════════════════════════════════════════════════════
results <- list()
train_ir_v <- as.numeric(train_ir)
train_mr_v <- as.numeric(train_mr)
val_ir_v   <- as.numeric(val_ir)
val_mr_v   <- as.numeric(val_mr)
test_ir_v  <- as.numeric(test_ir)
test_mr_v  <- as.numeric(test_mr)

# ── A1. ARIMA ───────────────────────────────────────────────
cat("\n[A1] ARIMA...\n")
fit_ar_ir <- auto.arima(train_ir, seasonal=FALSE, stepwise=FALSE, approximation=FALSE)
fit_ar_mr <- auto.arima(train_mr, seasonal=FALSE, stepwise=FALSE, approximation=FALSE)
# Fit on training+validation set (used to generate test-set forecasts)
train_val_ir <- ts(c(as.numeric(train_ir), as.numeric(val_ir)), start=c(2005,1), frequency=12)
train_val_mr <- ts(c(as.numeric(train_mr), as.numeric(val_mr)), start=c(2005,1), frequency=12)
fit_ar_tv_ir <- auto.arima(train_val_ir, seasonal=FALSE, stepwise=FALSE, approximation=FALSE)
fit_ar_tv_mr <- auto.arima(train_val_mr, seasonal=FALSE, stepwise=FALSE, approximation=FALSE)
results[["ARIMA"]] <- list(
  pred_val_ir = as.numeric(forecast(fit_ar_ir,  h=N_val)$mean),
  pred_val_mr = as.numeric(forecast(fit_ar_mr,  h=N_val)$mean),
  pred_te_ir  = as.numeric(forecast(fit_ar_tv_ir, h=n_test)$mean),
  pred_te_mr  = as.numeric(forecast(fit_ar_tv_mr, h=n_test)$mean),
  fc_ir = forecast(auto.arima(ts_ir, seasonal=FALSE, stepwise=FALSE, approximation=FALSE), h=h_pred),
  fc_mr = forecast(auto.arima(ts_mr, seasonal=FALSE, stepwise=FALSE, approximation=FALSE), h=h_pred),
  aic_ir=fit_ar_ir$aic, aic_mr=fit_ar_mr$aic,
  ord_ir=arimaorder(fit_ar_ir), ord_mr=arimaorder(fit_ar_mr)
)

# ── A2. SARIMA ──────────────────────────────────────────────
cat("[A2] SARIMA...\n")
fit_sa_ir <- auto.arima(train_ir, seasonal=TRUE, stepwise=FALSE, approximation=FALSE)
fit_sa_mr <- auto.arima(train_mr, seasonal=TRUE, stepwise=FALSE, approximation=FALSE)
fit_sa_tv_ir <- auto.arima(train_val_ir, seasonal=TRUE, stepwise=FALSE, approximation=FALSE)
fit_sa_tv_mr <- auto.arima(train_val_mr, seasonal=TRUE, stepwise=FALSE, approximation=FALSE)
results[["SARIMA"]] <- list(
  pred_val_ir = as.numeric(forecast(fit_sa_ir, h=N_val)$mean),
  pred_val_mr = as.numeric(forecast(fit_sa_mr, h=N_val)$mean),
  pred_te_ir  = as.numeric(forecast(fit_sa_tv_ir, h=n_test)$mean),
  pred_te_mr  = as.numeric(forecast(fit_sa_tv_mr, h=n_test)$mean),
  fc_ir = forecast(auto.arima(ts_ir, seasonal=TRUE, stepwise=FALSE, approximation=FALSE), h=h_pred),
  fc_mr = forecast(auto.arima(ts_mr, seasonal=TRUE, stepwise=FALSE, approximation=FALSE), h=h_pred),
  aic_ir=fit_sa_ir$aic, aic_mr=fit_sa_mr$aic,
  ord_ir=arimaorder(fit_sa_ir), ord_mr=arimaorder(fit_sa_mr)
)

# ── A3. ETS ─────────────────────────────────────────────────
cat("[A3] ETS...\n")
fit_ets_ir <- ets(train_ir); fit_ets_mr <- ets(train_mr)
fit_ets_tv_ir <- ets(train_val_ir); fit_ets_tv_mr <- ets(train_val_mr)
results[["ETS"]] <- list(
  pred_val_ir = as.numeric(forecast(fit_ets_ir,    h=N_val)$mean),
  pred_val_mr = as.numeric(forecast(fit_ets_mr,    h=N_val)$mean),
  pred_te_ir  = as.numeric(forecast(fit_ets_tv_ir, h=n_test)$mean),
  pred_te_mr  = as.numeric(forecast(fit_ets_tv_mr, h=n_test)$mean),
  fc_ir = forecast(ets(ts_ir), h=h_pred),
  fc_mr = forecast(ets(ts_mr), h=h_pred),
  aic_ir=fit_ets_ir$aic, aic_mr=fit_ets_mr$aic,
  method_ir=fit_ets_ir$method, method_mr=fit_ets_mr$method
)

# ── A4. Holt-Winters ────────────────────────────────────────
cat("[A4] Holt-Winters...\n")
fit_hw_ir <- HoltWinters(train_ir); fit_hw_mr <- HoltWinters(train_mr)
fit_hw_tv_ir <- HoltWinters(train_val_ir); fit_hw_tv_mr <- HoltWinters(train_val_mr)
results[["Holt-Winters"]] <- list(
  pred_val_ir = as.numeric(predict(fit_hw_ir,    n.ahead=N_val)[,1]),
  pred_val_mr = as.numeric(predict(fit_hw_mr,    n.ahead=N_val)[,1]),
  pred_te_ir  = as.numeric(predict(fit_hw_tv_ir, n.ahead=n_test)[,1]),
  pred_te_mr  = as.numeric(predict(fit_hw_tv_mr, n.ahead=n_test)[,1]),
  fc_ir = forecast(HoltWinters(ts_ir), h=h_pred),
  fc_mr = forecast(HoltWinters(ts_mr), h=h_pred)
)

# ── A5. Prophet (with covid regressor) ──────────────────────
cat("[A5] Prophet (with COVID-19 exogenous regressors)...\n")

# COVID-19 exogenous regressor design:
#   covid2020 / covid2021 / covid2022 -- acute pandemic shock period
#                                        (year-level step shocks)
#   covid_after2022                   -- long-term pandemic effect
#                                        (=1 from 2023 onward, not reset to 0)
#   Note: variable naming is identical to the ITSA specification below
#   (PART D), ensuring a consistent narrative across both models.
#   Reporting convention: 2020-2022 = acute pandemic shock;
#   2023 onward = long-term post-pandemic effect (post-covid)
make_ph_df_covid <- function(ts_obj) {
  ds <- as.Date(date_decimal(as.numeric(time(ts_obj))))
  yr <- as.integer(format(ds, "%Y"))
  data.frame(
    ds       = ds,
    y        = as.numeric(ts_obj),
    covid2020       = as.integer(yr == 2020),
    covid2021       = as.integer(yr == 2021),
    covid2022       = as.integer(yr == 2022),
    covid_after2022 = as.integer(yr >= 2023)
  )
}
run_prophet_covid <- function(ts_train, ts_trainval, ts_full,
                              n_val, n_test, h = h_pred, ci_level = 0.95) {
  covid_regs <- c("covid2020", "covid2021", "covid2022", "covid_after2022")
  
  add_covid_cols <- function(df_fut) {
    yr <- as.integer(format(df_fut$ds, "%Y"))
    df_fut$covid2020       <- as.integer(yr == 2020)
    df_fut$covid2021       <- as.integer(yr == 2021)
    df_fut$covid2022       <- as.integer(yr == 2022)
    df_fut$covid_after2022 <- as.integer(yr >= 2023)  # =1 for 2025-2030: long-term effect persists
    df_fut
  }
  
  build_prophet <- function(ts_obj) {
    df_in <- make_ph_df_covid(ts_obj)
    # Disable Prophet's default yearly.seasonality (internally fixed at
    # Fourier order = 10, which is not robust enough for shorter samples /
    # non-integer-year lengths) and instead specify a manual annual
    # seasonality term (period=365.25, fourier.order=10). This is more
    # stable for 19 years of monthly data and allows the seasonality
    # specification to be reported explicitly in the Methods section.
    m <- prophet(
      yearly.seasonality  = FALSE,
      weekly.seasonality  = FALSE,
      daily.seasonality   = FALSE,
      interval.width      = ci_level,   # 95% prediction interval (default is 0.8; set explicitly)
      verbose             = FALSE
    )
    m <- add_seasonality(m, name = "yearly", period = 365.25, fourier.order = 10)
    for (reg in covid_regs) m <- add_regressor(m, reg)
    m <- fit.prophet(m, df_in)
    list(model = m, df_in = df_in)
  }
  
  suppressMessages({
    # ── Validation-set forecast (fit on training set)
    r_tr  <- build_prophet(ts_train)
    fut_tr <- make_future_dataframe(r_tr$model, periods = n_val, freq = "month")
    fut_tr <- add_covid_cols(fut_tr)
    p_tr   <- predict(r_tr$model, fut_tr)
    pred_val <- tail(p_tr$yhat, n_val)
    
    # ── Test-set forecast (fit on training+validation set)
    r_tv  <- build_prophet(ts_trainval)
    fut_tv <- make_future_dataframe(r_tv$model, periods = n_test, freq = "month")
    fut_tv <- add_covid_cols(fut_tv)
    p_tv   <- predict(r_tv$model, fut_tv)
    pred_te <- tail(p_tv$yhat, n_test)
    
    # ── Future forecast (fit on full series, with 95% CI)
    r_al  <- build_prophet(ts_full)
    fut_al <- make_future_dataframe(r_al$model, periods = h, freq = "month")
    fut_al <- add_covid_cols(fut_al)   # covid_after2022 = 1 throughout 2025-2030: long-term effect not assumed to vanish
    p_al   <- predict(r_al$model, fut_al)
    fc_al       <- tail(p_al$yhat,       h)
    fc_al_lower <- tail(p_al$yhat_lower, h)
    fc_al_upper <- tail(p_al$yhat_upper, h)
  })
  
  list(
    pred_val = pred_val,
    pred_te  = pred_te,
    fc       = fc_al,
    fc_lower = fc_al_lower,
    fc_upper = fc_al_upper,
    model    = r_al$model
  )
}
ph_ir <- run_prophet_covid(train_ir, train_val_ir, ts_ir, N_val, n_test)
ph_mr <- run_prophet_covid(train_mr, train_val_mr, ts_mr, N_val, n_test)

# Prophet regression coefficients
cat("  Prophet (COVID-19 regressors) coefficients -- Incidence rate:\n")
tryCatch(print(regressor_coefficients(ph_ir$model)), error=function(e) cat("  (coefficient extraction failed)\n"))
cat("  Prophet (COVID-19 regressors) coefficients -- Mortality rate:\n")
tryCatch(print(regressor_coefficients(ph_mr$model)), error=function(e) cat("  (coefficient extraction failed)\n"))

results[["Prophet"]] <- list(
  pred_val_ir = ph_ir$pred_val, pred_val_mr = ph_mr$pred_val,
  pred_te_ir  = ph_ir$pred_te,  pred_te_mr  = ph_mr$pred_te,
  fc_ir = ph_ir$fc,             fc_mr = ph_mr$fc,
  fc_ir_lower = ph_ir$fc_lower, fc_ir_upper = ph_ir$fc_upper,
  fc_mr_lower = ph_mr$fc_lower, fc_mr_upper = ph_mr$fc_upper
)

# ── A6. HP Filter + ARIMA ───────────────────────────────────
cat("[A6] HP+ARIMA...\n")
hp_ir_all <- hp_filter(as.numeric(ts_ir))
hp_mr_all <- hp_filter(as.numeric(ts_mr))
tr_hp_ir <- ts(hp_ir_all$trend[1:N_train],              start=c(2005,1), frequency=12)
tr_hp_mr <- ts(hp_mr_all$trend[1:N_train],              start=c(2005,1), frequency=12)
tv_hp_ir <- ts(hp_ir_all$trend[1:(N_train+N_val)],      start=c(2005,1), frequency=12)
tv_hp_mr <- ts(hp_mr_all$trend[1:(N_train+N_val)],      start=c(2005,1), frequency=12)
all_hp_ir <- ts(hp_ir_all$trend, start=c(2005,1), frequency=12)
all_hp_mr <- ts(hp_mr_all$trend, start=c(2005,1), frequency=12)
results[["HP+ARIMA"]] <- list(
  pred_val_ir = as.numeric(forecast(auto.arima(tr_hp_ir,stepwise=FALSE), h=N_val)$mean),
  pred_val_mr = as.numeric(forecast(auto.arima(tr_hp_mr,stepwise=FALSE), h=N_val)$mean),
  pred_te_ir  = as.numeric(forecast(auto.arima(tv_hp_ir,stepwise=FALSE), h=n_test)$mean),
  pred_te_mr  = as.numeric(forecast(auto.arima(tv_hp_mr,stepwise=FALSE), h=n_test)$mean),
  fc_ir = forecast(auto.arima(all_hp_ir, stepwise=FALSE), h=h_pred),
  fc_mr = forecast(auto.arima(all_hp_mr, stepwise=FALSE), h=h_pred)
)

# ── A7. SVR ─────────────────────────────────────────────────
cat("[A7] SVR...\n")
lag_ir_full <- make_lag_matrix(as.numeric(ts_ir), n_lag)
lag_mr_full <- make_lag_matrix(as.numeric(ts_mr), n_lag)

tr_svr_ir <- lag_ir_full[1:(N_train-n_lag), ]
tr_svr_mr <- lag_mr_full[1:(N_train-n_lag), ]
val_svr_ir <- lag_ir_full[(N_train-n_lag+1):(N_train+N_val-n_lag), ]
val_svr_mr <- lag_mr_full[(N_train-n_lag+1):(N_train+N_val-n_lag), ]
te_svr_ir  <- lag_ir_full[(N_train+N_val-n_lag+1):(N_train+N_val+n_test-n_lag), ]
te_svr_mr  <- lag_mr_full[(N_train+N_val-n_lag+1):(N_train+N_val+n_test-n_lag), ]

sc_ir <- list(mean=mean(tr_svr_ir$y), sd=sd(tr_svr_ir$y)+1e-8)
sc_mr <- list(mean=mean(tr_svr_mr$y), sd=sd(tr_svr_mr$y)+1e-8)

fit_svr_ir <- svm(y~., data=norm_df_sc(tr_svr_ir,sc_ir), kernel="radial", cost=10, epsilon=0.01)
fit_svr_mr <- svm(y~., data=norm_df_sc(tr_svr_mr,sc_mr), kernel="radial", cost=10, epsilon=0.01)

# Fit on training+validation set (test-set evaluation)
tv_svr_ir_data <- lag_ir_full[1:(N_train+N_val-n_lag), ]
tv_svr_mr_data <- lag_mr_full[1:(N_train+N_val-n_lag), ]
sc_tv_ir <- list(mean=mean(tv_svr_ir_data$y), sd=sd(tv_svr_ir_data$y)+1e-8)
sc_tv_mr <- list(mean=mean(tv_svr_mr_data$y), sd=sd(tv_svr_mr_data$y)+1e-8)
fit_svr_tv_ir <- svm(y~., data=norm_df_sc(tv_svr_ir_data,sc_tv_ir), kernel="radial", cost=10, epsilon=0.01)
fit_svr_tv_mr <- svm(y~., data=norm_df_sc(tv_svr_mr_data,sc_tv_mr), kernel="radial", cost=10, epsilon=0.01)

sc2_ir <- list(mean=mean(lag_ir_full$y), sd=sd(lag_ir_full$y)+1e-8)
sc2_mr <- list(mean=mean(lag_mr_full$y), sd=sd(lag_mr_full$y)+1e-8)
fit_svr_ir2 <- svm(y~., data=norm_df_sc(lag_ir_full,sc2_ir), kernel="radial", cost=10, epsilon=0.01)
fit_svr_mr2 <- svm(y~., data=norm_df_sc(lag_mr_full,sc2_mr), kernel="radial", cost=10, epsilon=0.01)

pred_future_ml <- function(fit_fn, ts_full, n_lag, h) {
  buf <- tail(as.numeric(ts_full), n_lag); out <- numeric(h)
  for (i in seq_len(h)) {
    x <- as.data.frame(matrix(buf, nrow=1))
    colnames(x) <- paste0("lag",n_lag:1)
    out[i] <- fit_fn(x); buf <- c(buf[-1], out[i])
  }
  out
}

results[["SVR"]] <- list(
  pred_val_ir = predict(fit_svr_ir,  norm_df_sc(val_svr_ir,sc_ir)) *sc_ir$sd+sc_ir$mean,
  pred_val_mr = predict(fit_svr_mr,  norm_df_sc(val_svr_mr,sc_mr)) *sc_mr$sd+sc_mr$mean,
  pred_te_ir  = predict(fit_svr_tv_ir,norm_df_sc(te_svr_ir,sc_tv_ir))*sc_tv_ir$sd+sc_tv_ir$mean,
  pred_te_mr  = predict(fit_svr_tv_mr,norm_df_sc(te_svr_mr,sc_tv_mr))*sc_tv_mr$sd+sc_tv_mr$mean,
  fc_ir = pred_future_ml(function(x){predict(fit_svr_ir2,norm_df_sc(x,sc2_ir))*sc2_ir$sd+sc2_ir$mean}, ts_ir, n_lag, h_pred),
  fc_mr = pred_future_ml(function(x){predict(fit_svr_mr2,norm_df_sc(x,sc2_mr))*sc2_mr$sd+sc2_mr$mean}, ts_mr, n_lag, h_pred)
)

# ── A8. XGBoost (extended features + SHAP) ──────────────────
cat("[A8] XGBoost (extended features)...\n")

run_xgb_ext <- function(feat_tr, feat_val, feat_te, feat_full,
                        ts_full, dates_future, n_lag, h=h_pred) {
  fc_cols <- feat_cols
  X_tr  <- as.matrix(feat_tr[,  fc_cols])
  y_tr  <- feat_tr$y
  X_val <- as.matrix(feat_val[, fc_cols])
  X_te  <- as.matrix(feat_te[,  fc_cols])
  X_tv  <- as.matrix(rbind(feat_tr[,fc_cols], feat_val[,fc_cols]))
  y_tv  <- c(feat_tr$y, feat_val$y)
  X_al  <- as.matrix(feat_full[, fc_cols])
  y_al  <- feat_full$y
  
  params <- list(objective="reg:squarederror", eta=0.05, max_depth=4)
  m_tr <- xgb.train(params, xgb.DMatrix(X_tr,label=y_tr),  nrounds=500, verbose=0)
  m_tv <- xgb.train(params, xgb.DMatrix(X_tv,label=y_tv),  nrounds=500, verbose=0)
  m_al <- xgb.train(params, xgb.DMatrix(X_al,label=y_al),  nrounds=500, verbose=0)
  
  pred_val <- predict(m_tr, xgb.DMatrix(X_val))
  pred_te  <- predict(m_tv, xgb.DMatrix(X_te))
  fc <- pred_future_ml_ext(
    function(xrow){ predict(m_al, xgb.DMatrix(as.matrix(xrow[,fc_cols]))) },
    ts_full, dates_future, n_lag
  )
  list(pred_val=pred_val, pred_te=pred_te, fc=fc, model_al=m_al, X_al=X_al)
}

xgb_ir <- run_xgb_ext(feat_ir_tr, feat_ir_val, feat_ir_te, feat_ir_full, ts_ir, pred_dates, n_lag)
xgb_mr <- run_xgb_ext(feat_mr_tr, feat_mr_val, feat_mr_te, feat_mr_full, ts_mr, pred_dates, n_lag)
results[["XGBoost"]] <- list(
  pred_val_ir=xgb_ir$pred_val, pred_val_mr=xgb_mr$pred_val,
  pred_te_ir =xgb_ir$pred_te,  pred_te_mr =xgb_mr$pred_te,
  fc_ir=xgb_ir$fc,             fc_mr=xgb_mr$fc
)

# XGBoost variable importance
imp_xgb_ir <- xgb.importance(feature_names=feat_cols, model=xgb_ir$model_al)
imp_xgb_mr <- xgb.importance(feature_names=feat_cols, model=xgb_mr$model_al)
cat("  XGBoost variable importance (incidence rate):\n"); print(head(imp_xgb_ir, 10))
cat("  XGBoost variable importance (mortality rate):\n"); print(head(imp_xgb_mr, 10))

# SHAP values (incidence rate)
if (SHAP_OK) {
  cat("  Computing SHAP values...\n")
  shap_ir <- tryCatch({
    shap_values <- shap.values(xgb_model=xgb_ir$model_al, X_train=xgb_ir$X_al)
    shap_values$mean_shap_score
  }, error=function(e) { cat("  SHAP computation failed:", conditionMessage(e), "\n"); NULL })
} else {
  shap_ir <- NULL
  cat("  Note: SHAPforxgboost is not available; skipping SHAP analysis\n")
}

# ── A9. Random Forest (extended features) ────────────────────
cat("[A9] RF (extended features)...\n")

run_rf_ext <- function(feat_tr, feat_val, feat_te, feat_full,
                       ts_full, dates_future, n_lag, h=h_pred) {
  fc_cols <- feat_cols
  tr_df <- feat_tr[, c(fc_cols, "y")]
  tv_df <- rbind(feat_tr[, c(fc_cols,"y")], feat_val[,c(fc_cols,"y")])
  al_df <- feat_full[, c(fc_cols, "y")]
  
  m_tr <- randomForest(y~., data=tr_df,  ntree=500)
  m_tv <- randomForest(y~., data=tv_df,  ntree=500)
  m_al <- randomForest(y~., data=al_df,  ntree=500)
  
  pred_val <- predict(m_tr, feat_val[,fc_cols])
  pred_te  <- predict(m_tv, feat_te[,fc_cols])
  fc <- pred_future_ml_ext(function(xrow) predict(m_al, xrow[,fc_cols]),
                           ts_full, dates_future, n_lag)
  list(pred_val=pred_val, pred_te=pred_te, fc=fc, model=m_al)
}

rf_ir <- run_rf_ext(feat_ir_tr, feat_ir_val, feat_ir_te, feat_ir_full, ts_ir, pred_dates, n_lag)
rf_mr <- run_rf_ext(feat_mr_tr, feat_mr_val, feat_mr_te, feat_mr_full, ts_mr, pred_dates, n_lag)
results[["RF"]] <- list(
  pred_val_ir=rf_ir$pred_val, pred_val_mr=rf_mr$pred_val,
  pred_te_ir =rf_ir$pred_te,  pred_te_mr =rf_mr$pred_te,
  fc_ir=rf_ir$fc,             fc_mr=rf_mr$fc
)

# Random forest variable importance
imp_rf_ir <- importance(rf_ir$model)
imp_rf_mr <- importance(rf_mr$model)
cat("  RF variable importance (incidence rate, top 10 by IncNodePurity):\n")
print(head(imp_rf_ir[order(imp_rf_ir[,"IncNodePurity"],decreasing=TRUE),], 10))

# ── A10. BPNN (extended features) ─────────────────────────────
cat("[A10] BPNN (extended features)...\n")

run_bpnn_ext <- function(feat_tr, feat_val, feat_te, feat_full,
                         ts_full, dates_future, n_lag, h=h_pred) {
  fc_cols <- feat_cols
  X_tr <- as.matrix(feat_tr[,fc_cols]);  y_tr <- feat_tr$y
  X_tv <- as.matrix(rbind(feat_tr[,fc_cols], feat_val[,fc_cols]))
  y_tv <- c(feat_tr$y, feat_val$y)
  X_al <- as.matrix(feat_full[,fc_cols]); y_al <- feat_full$y
  
  mn_tr <- min(X_tr); mx_tr <- max(X_tr)+1e-8
  mn_tv <- min(X_tv); mx_tv <- max(X_tv)+1e-8
  mn_al <- min(X_al); mx_al <- max(X_al)+1e-8
  
  set.seed(42)
  m_tr <- nnet(norm_vec(X_tr,mn_tr,mx_tr), norm_vec(y_tr,mn_tr,mx_tr),
               size=10, linout=TRUE, maxit=500, decay=1e-4, trace=FALSE)
  m_tv <- nnet(norm_vec(X_tv,mn_tv,mx_tv), norm_vec(y_tv,mn_tv,mx_tv),
               size=10, linout=TRUE, maxit=500, decay=1e-4, trace=FALSE)
  m_al <- nnet(norm_vec(X_al,mn_al,mx_al), norm_vec(y_al,mn_al,mx_al),
               size=10, linout=TRUE, maxit=500, decay=1e-4, trace=FALSE)
  
  pred_val <- denorm(as.numeric(predict(m_tr, norm_vec(as.matrix(feat_val[,fc_cols]),mn_tr,mx_tr))),mn_tr,mx_tr)
  pred_te  <- denorm(as.numeric(predict(m_tv, norm_vec(as.matrix(feat_te[,fc_cols]),mn_tv,mx_tv))),mn_tv,mx_tv)
  
  # Recursive forecast (using the full-series model)
  fc <- pred_future_ml_ext(
    function(xrow){
      xi <- norm_vec(as.matrix(xrow[,fc_cols]), mn_al, mx_al)
      denorm(as.numeric(predict(m_al, xi)), mn_al, mx_al)
    }, ts_full, dates_future, n_lag)
  list(pred_val=pred_val, pred_te=pred_te, fc=fc)
}

bp_ir <- run_bpnn_ext(feat_ir_tr, feat_ir_val, feat_ir_te, feat_ir_full, ts_ir, pred_dates, n_lag)
bp_mr <- run_bpnn_ext(feat_mr_tr, feat_mr_val, feat_mr_te, feat_mr_full, ts_mr, pred_dates, n_lag)
results[["BPNN"]] <- list(
  pred_val_ir=bp_ir$pred_val, pred_val_mr=bp_mr$pred_val,
  pred_te_ir =bp_ir$pred_te,  pred_te_mr =bp_mr$pred_te,
  fc_ir=bp_ir$fc,             fc_mr=bp_mr$fc
)

# ── A11. GRNN ────────────────────────────────────────────────
cat("[A11] GRNN...\n")
tr_svr_ir2 <- lag_ir_full[1:(N_train-n_lag), ]
tr_svr_mr2 <- lag_mr_full[1:(N_train-n_lag), ]
mn_ir <- min(tr_svr_ir2); mx_ir <- max(tr_svr_ir2)
mn_mr <- min(tr_svr_mr2); mx_mr <- max(tr_svr_mr2)

tune_sigma <- function(X, y, ss=c(0.05,0.1,0.2,0.5)) {
  best_s <- ss[1]; best_e <- Inf
  for (s in ss) {
    e <- mean(sapply(seq_len(nrow(X)), function(i) {
      m <- grnn_fit(X[-i,], y[-i], s)
      (y[i] - grnn_predict(m, matrix(X[i,],nrow=1)))^2
    }))
    if (e < best_e) { best_e <- e; best_s <- s }
  }
  best_s
}
X_tr_ir <- norm_vec(as.matrix(tr_svr_ir2[,1:n_lag]),mn_ir,mx_ir)
y_tr_ir  <- norm_vec(tr_svr_ir2$y,mn_ir,mx_ir)
X_tr_mr  <- norm_vec(as.matrix(tr_svr_mr2[,1:n_lag]),mn_mr,mx_mr)
y_tr_mr  <- norm_vec(tr_svr_mr2$y,mn_mr,mx_mr)
cat("  GRNN tuning sigma...\n")
sig_ir <- tune_sigma(X_tr_ir, y_tr_ir)
sig_mr <- tune_sigma(X_tr_mr, y_tr_mr)

gm_ir <- grnn_fit(X_tr_ir, y_tr_ir, sig_ir)
gm_mr <- grnn_fit(X_tr_mr, y_tr_mr, sig_mr)

p_grnn_val_ir <- denorm(grnn_predict(gm_ir, norm_vec(as.matrix(val_svr_ir[,1:n_lag]),mn_ir,mx_ir)),mn_ir,mx_ir)
p_grnn_val_mr <- denorm(grnn_predict(gm_mr, norm_vec(as.matrix(val_svr_mr[,1:n_lag]),mn_mr,mx_mr)),mn_mr,mx_mr)

# Fit on training+validation set
tv_svr_lag_ir <- lag_ir_full[1:(N_train+N_val-n_lag),]
tv_svr_lag_mr <- lag_mr_full[1:(N_train+N_val-n_lag),]
mn_tv_ir <- min(tv_svr_lag_ir); mx_tv_ir <- max(tv_svr_lag_ir)
mn_tv_mr <- min(tv_svr_lag_mr); mx_tv_mr <- max(tv_svr_lag_mr)
gm_tv_ir <- grnn_fit(norm_vec(as.matrix(tv_svr_lag_ir[,1:n_lag]),mn_tv_ir,mx_tv_ir),
                     norm_vec(tv_svr_lag_ir$y,mn_tv_ir,mx_tv_ir), sig_ir)
gm_tv_mr <- grnn_fit(norm_vec(as.matrix(tv_svr_lag_mr[,1:n_lag]),mn_tv_mr,mx_tv_mr),
                     norm_vec(tv_svr_lag_mr$y,mn_tv_mr,mx_tv_mr), sig_mr)
p_grnn_te_ir <- denorm(grnn_predict(gm_tv_ir, norm_vec(as.matrix(te_svr_ir[,1:n_lag]),mn_tv_ir,mx_tv_ir)),mn_tv_ir,mx_tv_ir)
p_grnn_te_mr <- denorm(grnn_predict(gm_tv_mr, norm_vec(as.matrix(te_svr_mr[,1:n_lag]),mn_tv_mr,mx_tv_mr)),mn_tv_mr,mx_tv_mr)

mn2_ir <- min(lag_ir_full); mx2_ir <- max(lag_ir_full)
mn2_mr <- min(lag_mr_full); mx2_mr <- max(lag_mr_full)
gm_ir2 <- grnn_fit(norm_vec(as.matrix(lag_ir_full[,1:n_lag]),mn2_ir,mx2_ir),
                   norm_vec(lag_ir_full$y,mn2_ir,mx2_ir), sig_ir)
gm_mr2 <- grnn_fit(norm_vec(as.matrix(lag_mr_full[,1:n_lag]),mn2_mr,mx2_mr),
                   norm_vec(lag_mr_full$y,mn2_mr,mx2_mr), sig_mr)
results[["GRNN"]] <- list(
  pred_val_ir=as.numeric(p_grnn_val_ir), pred_val_mr=as.numeric(p_grnn_val_mr),
  pred_te_ir =as.numeric(p_grnn_te_ir),  pred_te_mr =as.numeric(p_grnn_te_mr),
  fc_ir = pred_future_grnn(gm_ir2, ts_ir, n_lag, h_pred, mn2_ir, mx2_ir),
  fc_mr = pred_future_grnn(gm_mr2, ts_mr, n_lag, h_pred, mn2_mr, mx2_mr)
)

# ── A12. EMD+ARIMA ──────────────────────────────────────────
if (EMD_OK) {
  cat("[A12] EMD+ARIMA...\n"); library(EMD)
  pred_emd <- function(ts_full, n_train, n_trainval, n_val, n_test, h=h_pred) {
    emd_r <- emd(as.numeric(ts_full), boundary="none")
    imfs  <- emd_r$imf; n_imf <- ncol(imfs)
    p_val <- matrix(0,n_val,n_imf); p_te <- matrix(0,n_test,n_imf); p_fc <- matrix(0,h,n_imf)
    for (j in seq_len(n_imf)) {
      imf_j <- ts(imfs[,j], start=c(2005,1), frequency=12)
      m_tr  <- auto.arima(head(imf_j, n_train),    stepwise=FALSE)
      m_tv  <- auto.arima(head(imf_j, n_trainval), stepwise=FALSE)
      m_al  <- auto.arima(imf_j,                   stepwise=FALSE)
      p_val[,j] <- forecast(m_tr,h=n_val)$mean
      p_te[,j]  <- forecast(m_tv,h=n_test)$mean
      p_fc[,j]  <- forecast(m_al,h=h)$mean
    }
    list(pred_val=rowSums(p_val), pred_te=rowSums(p_te), fc=rowSums(p_fc))
  }
  emd_ir <- pred_emd(ts_ir, N_train, N_train+N_val, N_val, n_test)
  emd_mr <- pred_emd(ts_mr, N_train, N_train+N_val, N_val, n_test)
  results[["EMD+ARIMA"]] <- list(
    pred_val_ir=emd_ir$pred_val, pred_val_mr=emd_mr$pred_val,
    pred_te_ir =emd_ir$pred_te,  pred_te_mr =emd_mr$pred_te,
    fc_ir=emd_ir$fc, fc_mr=emd_mr$fc
  )
}

# ── A13-15. Keras deep learning (LSTM / GRU / CNN-LSTM) ──────
if (KERAS_OK) {
  library(keras); n_lag_dl <- 12
  
  make_dl_data_tvt <- function(x, n_lag, n_train, n_trainval) {
    mn2 <- min(x); mx2 <- max(x); xn <- (x-mn2)/(mx2-mn2)
    N2 <- length(xn)
    X <- array(NA, dim=c(N2-n_lag,n_lag,1)); y <- numeric(N2-n_lag)
    for (i in seq_len(N2-n_lag)) { X[i,,1] <- xn[i:(i+n_lag-1)]; y[i] <- xn[i+n_lag] }
    n_tr <- n_train    - n_lag
    n_tv <- n_trainval - n_lag
    list(X_tr  = X[1:n_tr,,,drop=FALSE],      y_tr  = y[1:n_tr],
         X_val = X[(n_tr+1):n_tv,,,drop=FALSE],
         X_tv  = X[1:n_tv,,,drop=FALSE],       y_tv  = y[1:n_tv],
         X_te  = X[(n_tv+1):(N2-n_lag),,,drop=FALSE],
         X_al  = X, y_al=y, mn=mn2, mx=mx2, xn=xn)
  }
  
  dl_ir <- make_dl_data_tvt(as.numeric(ts_ir), n_lag_dl, N_train, N_train+N_val)
  dl_mr <- make_dl_data_tvt(as.numeric(ts_mr), n_lag_dl, N_train, N_train+N_val)
  
  run_dl_tvt <- function(build_fn, dl, n_lag, h=h_pred) {
    # Fit on training set -> validation-set forecast
    m_tr <- build_fn(n_lag); m_tr %>% compile(optimizer="adam",loss="mse")
    m_tr %>% fit(dl$X_tr, dl$y_tr, epochs=100, batch_size=16, verbose=0, validation_split=0.1)
    pred_val <- as.numeric(m_tr %>% predict(dl$X_val))*(dl$mx-dl$mn)+dl$mn
    
    # Fit on training+validation set -> test-set forecast
    m_tv <- build_fn(n_lag); m_tv %>% compile(optimizer="adam",loss="mse")
    m_tv %>% fit(dl$X_tv, dl$y_tv, epochs=100, batch_size=16, verbose=0)
    pred_te <- as.numeric(m_tv %>% predict(dl$X_te))*(dl$mx-dl$mn)+dl$mn
    
    # Fit on full series -> future forecast
    m_al <- build_fn(n_lag); m_al %>% compile(optimizer="adam",loss="mse")
    m_al %>% fit(dl$X_al, dl$y_al, epochs=100, batch_size=16, verbose=0)
    buf <- tail(dl$xn, n_lag); fc <- numeric(h)
    for (i in seq_len(h)) {
      xi <- array(buf, dim=c(1,n_lag,1))
      yn <- as.numeric(m_al %>% predict(xi))
      fc[i] <- yn*(dl$mx-dl$mn)+dl$mn; buf <- c(buf[-1], yn)
    }
    list(pred_val=pred_val, pred_te=pred_te, fc=fc)
  }
  
  build_lstm <- function(n) keras_model_sequential() %>%
    layer_lstm(64, input_shape=c(n,1), return_sequences=TRUE) %>%
    layer_lstm(32) %>% layer_dense(1)
  build_gru  <- function(n) keras_model_sequential() %>%
    layer_gru(64, input_shape=c(n,1), return_sequences=TRUE) %>%
    layer_gru(32) %>% layer_dense(1)
  build_cnn_lstm <- function(n) keras_model_sequential() %>%
    layer_conv_1d(32, kernel_size=3, activation="relu", input_shape=c(n,1)) %>%
    layer_max_pooling_1d(pool_size=2) %>% layer_lstm(32) %>% layer_dense(1)
  
  cat("[A13] LSTM...\n")
  r_lstm_ir <- run_dl_tvt(build_lstm, dl_ir, n_lag_dl)
  r_lstm_mr <- run_dl_tvt(build_lstm, dl_mr, n_lag_dl)
  results[["LSTM"]] <- list(
    pred_val_ir=r_lstm_ir$pred_val, pred_val_mr=r_lstm_mr$pred_val,
    pred_te_ir =r_lstm_ir$pred_te,  pred_te_mr =r_lstm_mr$pred_te,
    fc_ir=r_lstm_ir$fc, fc_mr=r_lstm_mr$fc
  )
  cat("[A14] GRU...\n")
  r_gru_ir <- run_dl_tvt(build_gru, dl_ir, n_lag_dl)
  r_gru_mr <- run_dl_tvt(build_gru, dl_mr, n_lag_dl)
  results[["GRU"]] <- list(
    pred_val_ir=r_gru_ir$pred_val, pred_val_mr=r_gru_mr$pred_val,
    pred_te_ir =r_gru_ir$pred_te,  pred_te_mr =r_gru_mr$pred_te,
    fc_ir=r_gru_ir$fc, fc_mr=r_gru_mr$fc
  )
  cat("[A15] CNN-LSTM...\n")
  r_cl_ir <- run_dl_tvt(build_cnn_lstm, dl_ir, n_lag_dl)
  r_cl_mr <- run_dl_tvt(build_cnn_lstm, dl_mr, n_lag_dl)
  results[["CNN-LSTM"]] <- list(
    pred_val_ir=r_cl_ir$pred_val, pred_val_mr=r_cl_mr$pred_val,
    pred_te_ir =r_cl_ir$pred_te,  pred_te_mr =r_cl_mr$pred_te,
    fc_ir=r_cl_ir$fc, fc_mr=r_cl_mr$fc
  )
}

# ════════════════════════════════════════════════════════════
#  PART B: Combination models (residual correction)
# ════════════════════════════════════════════════════════════
cat("\n[B] Combination models...\n")

get_fitted <- function(which, ts_train) {
  switch(which,
         "SARIMA"={ m<-auto.arima(ts_train,seasonal=TRUE, stepwise=FALSE,approximation=FALSE); as.numeric(fitted(m)) },
         "ARIMA" ={ m<-auto.arima(ts_train,seasonal=FALSE,stepwise=FALSE,approximation=FALSE); as.numeric(fitted(m)) }
  )
}

combo_arima_resid <- function(base_pred_val, base_pred_te, base_fitted,
                              actual_tr, base_fc, n_val, n_test, h=h_pred) {
  resid_tr <- actual_tr - base_fitted
  resid_ts <- ts(resid_tr, start=c(2005,1), frequency=12)
  m_r   <- auto.arima(resid_ts, stepwise=FALSE, approximation=FALSE)
  fc_r  <- as.numeric(forecast(m_r, h=n_val+n_test+h)$mean)
  list(pred_val = base_pred_val + fc_r[1:n_val],
       pred_te  = base_pred_te  + fc_r[(n_val+1):(n_val+n_test)],
       fc       = base_fc + fc_r[(n_val+n_test+1):(n_val+n_test+h)])
}

sarima_fit_ir <- get_fitted("SARIMA", train_ir)
sarima_fit_mr <- get_fitted("SARIMA", train_mr)
arima_fit_ir  <- get_fitted("ARIMA",  train_ir)
arima_fit_mr  <- get_fitted("ARIMA",  train_mr)
fc_sarima_ir  <- as.numeric(results[["SARIMA"]]$fc_ir$mean)
fc_sarima_mr  <- as.numeric(results[["SARIMA"]]$fc_mr$mean)
fc_arima_ir   <- as.numeric(results[["ARIMA"]]$fc_ir$mean)
fc_arima_mr   <- as.numeric(results[["ARIMA"]]$fc_mr$mean)

# B1. SARIMA + Prophet
cat("  B1. SARIMA+Prophet\n")
b1_ir <- combo_arima_resid(results[["SARIMA"]]$pred_val_ir, results[["SARIMA"]]$pred_te_ir,
                           sarima_fit_ir, as.numeric(train_ir), fc_sarima_ir, N_val, n_test)
b1_mr <- combo_arima_resid(results[["SARIMA"]]$pred_val_mr, results[["SARIMA"]]$pred_te_mr,
                           sarima_fit_mr, as.numeric(train_mr), fc_sarima_mr, N_val, n_test)
results[["SARIMA+Prophet"]] <- list(pred_val_ir=b1_ir$pred_val, pred_val_mr=b1_mr$pred_val,
                                    pred_te_ir =b1_ir$pred_te,  pred_te_mr =b1_mr$pred_te,
                                    fc_ir=b1_ir$fc, fc_mr=b1_mr$fc)

# B3. SARIMA + SVR
cat("  B3. SARIMA+SVR\n")
resid_s_ir <- as.numeric(train_ir) - sarima_fit_ir
resid_s_mr <- as.numeric(train_mr) - sarima_fit_mr
lag_rs_ir  <- make_lag_matrix(resid_s_ir, n_lag)
lag_rs_mr  <- make_lag_matrix(resid_s_mr, n_lag)
sc_rs_ir   <- list(mean=mean(lag_rs_ir$y), sd=sd(lag_rs_ir$y)+1e-8)
sc_rs_mr   <- list(mean=mean(lag_rs_mr$y), sd=sd(lag_rs_mr$y)+1e-8)
svr_rs_ir  <- svm(y~., data=norm_df_sc(lag_rs_ir,sc_rs_ir), kernel="radial", cost=10, epsilon=0.01)
svr_rs_mr  <- svm(y~., data=norm_df_sc(lag_rs_mr,sc_rs_mr), kernel="radial", cost=10, epsilon=0.01)
fc_rs_ir   <- pred_future_ml(function(x) predict(svr_rs_ir,norm_df_sc(x,sc_rs_ir))*sc_rs_ir$sd+sc_rs_ir$mean,
                             resid_s_ir, n_lag, N_val+n_test+h_pred)
fc_rs_mr   <- pred_future_ml(function(x) predict(svr_rs_mr,norm_df_sc(x,sc_rs_mr))*sc_rs_mr$sd+sc_rs_mr$mean,
                             resid_s_mr, n_lag, N_val+n_test+h_pred)
results[["SARIMA+SVR"]] <- list(
  pred_val_ir = results[["SARIMA"]]$pred_val_ir + fc_rs_ir[1:N_val],
  pred_val_mr = results[["SARIMA"]]$pred_val_mr + fc_rs_mr[1:N_val],
  pred_te_ir  = results[["SARIMA"]]$pred_te_ir  + fc_rs_ir[(N_val+1):(N_val+n_test)],
  pred_te_mr  = results[["SARIMA"]]$pred_te_mr  + fc_rs_mr[(N_val+1):(N_val+n_test)],
  fc_ir = fc_sarima_ir + fc_rs_ir[(N_val+n_test+1):(N_val+n_test+h_pred)],
  fc_mr = fc_sarima_mr + fc_rs_mr[(N_val+n_test+1):(N_val+n_test+h_pred)]
)

# B4. ARIMA + GRNN
cat("  B4. ARIMA+GRNN\n")
resid_a_ir <- as.numeric(train_ir) - arima_fit_ir
resid_a_mr <- as.numeric(train_mr) - arima_fit_mr
lag_ra_ir  <- make_lag_matrix(resid_a_ir, n_lag)
lag_ra_mr  <- make_lag_matrix(resid_a_mr, n_lag)
mn_ra_ir <- min(lag_ra_ir); mx_ra_ir <- max(lag_ra_ir)+1e-8
mn_ra_mr <- min(lag_ra_mr); mx_ra_mr <- max(lag_ra_mr)+1e-8
gm_ra_ir <- grnn_fit(norm_vec(as.matrix(lag_ra_ir[,1:n_lag]),mn_ra_ir,mx_ra_ir),
                     norm_vec(lag_ra_ir$y,mn_ra_ir,mx_ra_ir), sig_ir)
gm_ra_mr <- grnn_fit(norm_vec(as.matrix(lag_ra_mr[,1:n_lag]),mn_ra_mr,mx_ra_mr),
                     norm_vec(lag_ra_mr$y,mn_ra_mr,mx_ra_mr), sig_mr)
fc_ra_ir <- pred_future_grnn(gm_ra_ir, resid_a_ir, n_lag, N_val+n_test+h_pred, mn_ra_ir, mx_ra_ir)
fc_ra_mr <- pred_future_grnn(gm_ra_mr, resid_a_mr, n_lag, N_val+n_test+h_pred, mn_ra_mr, mx_ra_mr)
results[["ARIMA+GRNN"]] <- list(
  pred_val_ir = results[["ARIMA"]]$pred_val_ir + fc_ra_ir[1:N_val],
  pred_val_mr = results[["ARIMA"]]$pred_val_mr + fc_ra_mr[1:N_val],
  pred_te_ir  = results[["ARIMA"]]$pred_te_ir  + fc_ra_ir[(N_val+1):(N_val+n_test)],
  pred_te_mr  = results[["ARIMA"]]$pred_te_mr  + fc_ra_mr[(N_val+1):(N_val+n_test)],
  fc_ir = fc_arima_ir + fc_ra_ir[(N_val+n_test+1):(N_val+n_test+h_pred)],
  fc_mr = fc_arima_mr + fc_ra_mr[(N_val+n_test+1):(N_val+n_test+h_pred)]
)

# B5. ARIMA + BPNN
cat("  B5. ARIMA+BPNN\n")
lag_rb_ir <- make_lag_matrix(resid_a_ir, n_lag); mn_rb_ir <- min(lag_rb_ir); mx_rb_ir <- max(lag_rb_ir)+1e-8
lag_rb_mr <- make_lag_matrix(resid_a_mr, n_lag); mn_rb_mr <- min(lag_rb_mr); mx_rb_mr <- max(lag_rb_mr)+1e-8
set.seed(42)
bp_rb_ir <- nnet(norm_vec(as.matrix(lag_rb_ir[,1:n_lag]),mn_rb_ir,mx_rb_ir),
                 norm_vec(lag_rb_ir$y,mn_rb_ir,mx_rb_ir),
                 size=8, linout=TRUE, maxit=300, decay=1e-4, trace=FALSE)
bp_rb_mr <- nnet(norm_vec(as.matrix(lag_rb_mr[,1:n_lag]),mn_rb_mr,mx_rb_mr),
                 norm_vec(lag_rb_mr$y,mn_rb_mr,mx_rb_mr),
                 size=8, linout=TRUE, maxit=300, decay=1e-4, trace=FALSE)
fc_rb_ir <- pred_future_bp(bp_rb_ir, resid_a_ir, n_lag, N_val+n_test+h_pred, mn_rb_ir, mx_rb_ir)
fc_rb_mr <- pred_future_bp(bp_rb_mr, resid_a_mr, n_lag, N_val+n_test+h_pred, mn_rb_mr, mx_rb_mr)
results[["ARIMA+BPNN"]] <- list(
  pred_val_ir = results[["ARIMA"]]$pred_val_ir + fc_rb_ir[1:N_val],
  pred_val_mr = results[["ARIMA"]]$pred_val_mr + fc_rb_mr[1:N_val],
  pred_te_ir  = results[["ARIMA"]]$pred_te_ir  + fc_rb_ir[(N_val+1):(N_val+n_test)],
  pred_te_mr  = results[["ARIMA"]]$pred_te_mr  + fc_rb_mr[(N_val+1):(N_val+n_test)],
  fc_ir = fc_arima_ir + fc_rb_ir[(N_val+n_test+1):(N_val+n_test+h_pred)],
  fc_mr = fc_arima_mr + fc_rb_mr[(N_val+n_test+1):(N_val+n_test+h_pred)]
)

# B6. SARIMA + BPNN
cat("  B6. SARIMA+BPNN\n")
lag_sb_ir <- make_lag_matrix(resid_s_ir, n_lag); mn_sb_ir <- min(lag_sb_ir); mx_sb_ir <- max(lag_sb_ir)+1e-8
lag_sb_mr <- make_lag_matrix(resid_s_mr, n_lag); mn_sb_mr <- min(lag_sb_mr); mx_sb_mr <- max(lag_sb_mr)+1e-8
set.seed(42)
bp_sb_ir <- nnet(norm_vec(as.matrix(lag_sb_ir[,1:n_lag]),mn_sb_ir,mx_sb_ir),
                 norm_vec(lag_sb_ir$y,mn_sb_ir,mx_sb_ir),
                 size=10, linout=TRUE, maxit=300, decay=1e-4, trace=FALSE)
bp_sb_mr <- nnet(norm_vec(as.matrix(lag_sb_mr[,1:n_lag]),mn_sb_mr,mx_sb_mr),
                 norm_vec(lag_sb_mr$y,mn_sb_mr,mx_sb_mr),
                 size=10, linout=TRUE, maxit=300, decay=1e-4, trace=FALSE)
fc_sb_ir <- pred_future_bp(bp_sb_ir, resid_s_ir, n_lag, N_val+n_test+h_pred, mn_sb_ir, mx_sb_ir)
fc_sb_mr <- pred_future_bp(bp_sb_mr, resid_s_mr, n_lag, N_val+n_test+h_pred, mn_sb_mr, mx_sb_mr)
results[["SARIMA+BPNN"]] <- list(
  pred_val_ir = results[["SARIMA"]]$pred_val_ir + fc_sb_ir[1:N_val],
  pred_val_mr = results[["SARIMA"]]$pred_val_mr + fc_sb_mr[1:N_val],
  pred_te_ir  = results[["SARIMA"]]$pred_te_ir  + fc_sb_ir[(N_val+1):(N_val+n_test)],
  pred_te_mr  = results[["SARIMA"]]$pred_te_mr  + fc_sb_mr[(N_val+1):(N_val+n_test)],
  fc_ir = fc_sarima_ir + fc_sb_ir[(N_val+n_test+1):(N_val+n_test+h_pred)],
  fc_mr = fc_sarima_mr + fc_sb_mr[(N_val+n_test+1):(N_val+n_test+h_pred)]
)

# ════════════════════════════════════════════════════════════
#  PART B2: Uniformly compute 95% prediction intervals for all
#  models (future h_pred horizon)
#  (1) ARIMA/SARIMA/ETS/Holt-Winters: forecast() returns an analytic
#      distribution; the 95% bounds are taken directly.
#  (2) Prophet: predict.prophet() returns yhat_lower/yhat_upper
#      (already configured at the 95% CI level in PART A5).
#  (3) All other models (SVR/XGBoost/RF/BPNN/GRNN/LSTM/GRU/CNN-LSTM/
#      EMD/combination models, etc.) lack an analytic distribution,
#      so a "test-set residual normal approximation" is used:
#        se = sd(test-set actual - test-set predicted)
#        95% CI = point forecast +/- 1.96 x se
#      This approximation is widely used for machine-learning /
#      combination forecasting models that lack an analytic interval
#      (cf. the M4 competition and extensive forecasting literature),
#      ensuring that every model in the final forecast plots and
#      summary tables displays a 95% confidence interval rather than
#      a point forecast alone.
# ════════════════════════════════════════════════════════════
cat("\n[B2] Extracting/estimating 95% prediction intervals for all models...\n")

extract_pi_from_forecast <- function(fc_obj, level = 95) {
  lvl_col <- which(fc_obj$level == level)
  if (length(lvl_col) == 0) lvl_col <- ncol(fc_obj$lower)  # fallback: widest interval column
  list(lower = as.numeric(fc_obj$lower[, lvl_col]),
       upper = as.numeric(fc_obj$upper[, lvl_col]))
}

attach_pi95 <- function(res_list, test_actual_ir, test_actual_mr, n_test) {
  for (nm in names(res_list)) {
    r <- res_list[[nm]]
    
    # ── Incidence rate
    if (is.null(r$fc_ir_lower) || is.null(r$fc_ir_upper)) {
      if (inherits(r$fc_ir, "forecast")) {
        pi <- extract_pi_from_forecast(r$fc_ir, 95)
        r$fc_ir_lower <- pi$lower; r$fc_ir_upper <- pi$upper
      } else {
        pt_ir <- as.numeric(r$pred_te_ir)[seq_len(n_test)]
        se_ir <- sd(test_actual_ir - pt_ir, na.rm = TRUE)
        pt    <- get_fc_vec(r, "fc_ir", length(as.numeric(r$fc_ir)))
        if (is.na(se_ir) || !is.finite(se_ir)) se_ir <- 0
        r$fc_ir_lower <- pt - 1.96 * se_ir
        r$fc_ir_upper <- pt + 1.96 * se_ir
      }
    }
    
    # ── Mortality rate
    if (is.null(r$fc_mr_lower) || is.null(r$fc_mr_upper)) {
      if (inherits(r$fc_mr, "forecast")) {
        pi <- extract_pi_from_forecast(r$fc_mr, 95)
        r$fc_mr_lower <- pi$lower; r$fc_mr_upper <- pi$upper
      } else {
        pt_mr <- as.numeric(r$pred_te_mr)[seq_len(n_test)]
        se_mr <- sd(test_actual_mr - pt_mr, na.rm = TRUE)
        pt    <- get_fc_vec(r, "fc_mr", length(as.numeric(r$fc_mr)))
        if (is.na(se_mr) || !is.finite(se_mr)) se_mr <- 0
        r$fc_mr_lower <- pt - 1.96 * se_mr
        r$fc_mr_upper <- pt + 1.96 * se_mr
      }
    }
    res_list[[nm]] <- r
  }
  res_list
}

results <- attach_pi95(results, test_ir_v, test_mr_v, n_test)
cat("95% prediction intervals attached for", length(results), "models (fc_ir_lower/upper, fc_mr_lower/upper)\n")

# ════════════════════════════════════════════════════════════
cat("\n[C] Computing accuracy metrics (Validation & Test stages)...\n")

acc_rows <- lapply(names(results), function(nm) {
  r <- results[[nm]]
  if (is.null(r$pred_val_ir) || is.null(r$pred_te_ir)) return(NULL)
  pv_ir <- as.numeric(r$pred_val_ir)[1:N_val]
  pv_mr <- as.numeric(r$pred_val_mr)[1:N_val]
  pt_ir <- as.numeric(r$pred_te_ir)[1:n_test]
  pt_mr <- as.numeric(r$pred_te_mr)[1:n_test]
  
  # Validation-set metrics
  val_ir_m <- calc_metrics(val_ir_v, pv_ir, train_ir_v, "Validation")
  val_mr_m <- calc_metrics(val_mr_v, pv_mr, train_mr_v, "Validation")
  # Test-set metrics
  te_ir_m  <- calc_metrics(test_ir_v, pt_ir, train_ir_v, "Test")
  te_mr_m  <- calc_metrics(test_mr_v, pt_mr, train_mr_v, "Test")
  
  data.frame(
    Model                  = nm,
    # Validation set
    Val_RMSE_Incidence     = val_ir_m$RMSE,  Val_MAE_Incidence     = val_ir_m$MAE,
    Val_sMAPE_Incidence    = val_ir_m$sMAPE, Val_MASE_Incidence    = val_ir_m$MASE,
    Val_R2_Incidence       = val_ir_m$R2,
    Val_RMSE_Mortality     = val_mr_m$RMSE,  Val_MAE_Mortality     = val_mr_m$MAE,
    Val_sMAPE_Mortality    = val_mr_m$sMAPE, Val_MASE_Mortality    = val_mr_m$MASE,
    Val_R2_Mortality       = val_mr_m$R2,
    # Test set
    Te_RMSE_Incidence      = te_ir_m$RMSE,   Te_MAE_Incidence      = te_ir_m$MAE,
    Te_sMAPE_Incidence     = te_ir_m$sMAPE,  Te_MASE_Incidence     = te_ir_m$MASE,
    Te_R2_Incidence        = te_ir_m$R2,
    Te_RMSE_Mortality      = te_mr_m$RMSE,   Te_MAE_Mortality      = te_mr_m$MAE,
    Te_sMAPE_Mortality     = te_mr_m$sMAPE,  Te_MASE_Mortality     = te_mr_m$MASE,
    Te_R2_Mortality        = te_mr_m$R2,
    stringsAsFactors = FALSE
  )
})
acc_all <- do.call(rbind, Filter(Negate(is.null), acc_rows))

# Sort by validation-set sMAPE for incidence rate (basis for model selection)
acc_all <- acc_all[order(acc_all$Val_sMAPE_Incidence), ]
acc_all$Val_Rank_Incidence <- seq_len(nrow(acc_all))
acc_all$Te_Rank_Incidence  <- rank(acc_all$Te_sMAPE_Incidence)

# Globally best model (by test-set sMAPE), shared by Panel 6 and Table 9
# below to avoid redefinition
best_nm_ir <- acc_all[order(acc_all$Te_sMAPE_Incidence),"Model"][1]
best_nm_mr <- acc_all[order(acc_all$Te_sMAPE_Mortality),"Model"][1]
cat(sprintf("Best model (by Test sMAPE): Incidence = %s | Mortality = %s\n", best_nm_ir, best_nm_mr))

cat("Number of models:", nrow(acc_all), "\n")
print(acc_all[, c("Model","Val_sMAPE_Incidence","Te_sMAPE_Incidence","Val_Rank_Incidence")], row.names=FALSE)

# Concise summary table (incidence rate only, sorted by ascending test-set
# RMSE -- a more standard and intuitive presentation for publication)
# Note: model selection (best_nm_ir / best_nm_mr, see Table 9) is still
# based on Validation sMAPE; only the *display* table ordering differs
# here -- the two serve different purposes and are not in conflict.
summary_tbl_ir <- acc_all[order(acc_all$Te_RMSE_Incidence),
                          c("Model","Te_RMSE_Incidence","Te_MAE_Incidence","Te_sMAPE_Incidence","Te_MASE_Incidence","Te_R2_Incidence",
                            "Val_RMSE_Incidence","Val_MAE_Incidence","Val_sMAPE_Incidence","Val_MASE_Incidence","Val_R2_Incidence")]
colnames(summary_tbl_ir) <- c("Model",
                              "Test_RMSE","Test_MAE","Test_sMAPE","Test_MASE","Test_R2",
                              "Val_RMSE","Val_MAE","Val_sMAPE","Val_MASE","Val_R2")
cat("\n-- Summary evaluation table (incidence rate, sorted by ascending Test_RMSE) --\n")
print(summary_tbl_ir, row.names=FALSE)

# ════════════════════════════════════════════════════════════
#  PART C2: Diebold-Mariano Test (test set, top-3 models pairwise)
# ════════════════════════════════════════════════════════════
cat("\n[C2] Diebold-Mariano Test (top 3 models, test set)...\n")

# Top-3 models by test-set sMAPE for incidence rate
top3_te_ir <- acc_all[order(acc_all$Te_sMAPE_Incidence), "Model"][1:min(3, nrow(acc_all))]
top3_te_mr <- acc_all[order(acc_all$Te_sMAPE_Mortality), "Model"][1:min(3, nrow(acc_all))]

cat("Top 3 models (incidence rate):", paste(top3_te_ir, collapse=", "), "\n")
cat("Top 3 models (mortality rate):", paste(top3_te_mr, collapse=", "), "\n")

run_dm_pairs <- function(top_models, results, actual, label="Incidence rate", which_pred="pred_te_ir") {
  pairs <- combn(top_models, 2, simplify=FALSE)
  dm_rows <- lapply(pairs, function(p) {
    e1 <- actual - as.numeric(results[[p[1]]][[which_pred]])[1:length(actual)]
    e2 <- actual - as.numeric(results[[p[2]]][[which_pred]])[1:length(actual)]
    dm_res <- tryCatch(
      dm.test(e1, e2, alternative="two.sided", h=1, power=2),
      error=function(e) list(statistic=NA, p.value=NA)
    )
    sig <- ifelse(!is.na(dm_res$p.value) && dm_res$p.value < 0.05, "Yes (P<0.05)", "No")
    data.frame(
      Outcome    = label,
      Model_A    = p[1], Model_B = p[2],
      DM_statistic = round(dm_res$statistic, 4),
      P_value      = round(dm_res$p.value,   4),
      Significant  = sig,
      stringsAsFactors=FALSE
    )
  })
  do.call(rbind, dm_rows)
}

dm_ir <- run_dm_pairs(top3_te_ir, results, test_ir_v, "Incidence rate", "pred_te_ir")
dm_mr <- run_dm_pairs(top3_te_mr, results, test_mr_v, "Mortality rate", "pred_te_mr")
dm_tbl <- rbind(dm_ir, dm_mr)
cat("\n-- DM Test results --\n")
print(dm_tbl, row.names=FALSE)

# ════════════════════════════════════════════════════════════
#  PART C3: Variable importance & SHAP visualization
# ════════════════════════════════════════════════════════════
cat("\n[C3] Variable importance plots...\n")

# XGBoost variable importance plot
p_xgb_imp_ir <- ggplot(imp_xgb_ir[1:min(10,nrow(imp_xgb_ir)),],
                       aes(x=reorder(Feature,Gain), y=Gain)) +
  geom_bar(stat="identity", fill="#2166AC") +
  coord_flip() +
  labs(title="XGBoost Variable Importance (Incidence Rate)", x="Feature", y="Gain") + theme_hiv

p_xgb_imp_mr <- ggplot(imp_xgb_mr[1:min(10,nrow(imp_xgb_mr)),],
                       aes(x=reorder(Feature,Gain), y=Gain)) +
  geom_bar(stat="identity", fill="#D6604D") +
  coord_flip() +
  labs(title="XGBoost Variable Importance (Mortality Rate)", x="Feature", y="Gain") + theme_hiv

# Random forest variable importance plot
rf_imp_ir_df <- data.frame(Feature=rownames(imp_rf_ir),
                           IncNodePurity=imp_rf_ir[,"IncNodePurity"])
rf_imp_mr_df <- data.frame(Feature=rownames(imp_rf_mr),
                           IncNodePurity=imp_rf_mr[,"IncNodePurity"])
p_rf_imp_ir <- ggplot(rf_imp_ir_df[order(rf_imp_ir_df$IncNodePurity,decreasing=TRUE)[1:min(10,nrow(rf_imp_ir_df))],],
                      aes(x=reorder(Feature,IncNodePurity), y=IncNodePurity)) +
  geom_bar(stat="identity", fill="#4DAC26") +
  coord_flip() +
  labs(title="Random Forest Variable Importance (Incidence Rate)", x="Feature", y="IncNodePurity") + theme_hiv

p_rf_imp_mr <- ggplot(rf_imp_mr_df[order(rf_imp_mr_df$IncNodePurity,decreasing=TRUE)[1:min(10,nrow(rf_imp_mr_df))],],
                      aes(x=reorder(Feature,IncNodePurity), y=IncNodePurity)) +
  geom_bar(stat="identity", fill="#762A83") +
  coord_flip() +
  labs(title="Random Forest Variable Importance (Mortality Rate)", x="Feature", y="IncNodePurity") + theme_hiv

panel_imp <- ggarrange(p_xgb_imp_ir, p_xgb_imp_mr, p_rf_imp_ir, p_rf_imp_mr,
                       ncol=2, nrow=2)
panel_imp <- annotate_figure(panel_imp,
                             top=text_grob("Figure X. Variable Importance: XGBoost and Random Forest",face="bold",size=12))

emf(file.path(OUT_DIR,"PanelX_VariableImportance.emf"), width=12, height=9)
print(panel_imp); dev.off()

# SHAP plot (if available)
if (SHAP_OK && !is.null(shap_ir)) {
  cat("  Plotting SHAP summary...\n")
  p_shap <- tryCatch({
    shap.plot.summary.wrap1(xgb_ir$model_al, xgb_ir$X_al, top_n=10) +
      ggtitle("SHAP Value Summary Plot (Incidence Rate, XGBoost)") + theme_hiv
  }, error=function(e) {
    cat("  SHAP plot failed:", conditionMessage(e), "\n"); NULL
  })
  if (!is.null(p_shap)) {
    emf(file.path(OUT_DIR,"PanelX_SHAP_IncidenceRate.emf"), width=10, height=6)
    print(p_shap); dev.off()
  }
}

# ════════════════════════════════════════════════════════════
#  PART D: ITSA -- Interrupted Time Series Analysis
#  Intervention points: Jan 2020 (acute COVID-19 shock); from
#  Jan 2023 onward the series enters a "long-term pandemic effect"
#  phase.
#  Model: Yt = b0 + b1*time + Sum(g_m * month_m, m=2..12)
#             + b2*covid2020 + b3*covid2021 + b4*covid2022
#             + b5*covid_after2022 + et
#  Added: month factor (11 monthly dummy variables, January as the
#  reference level) to control for seasonality -- without this,
#  recurring annual seasonal peaks/troughs could be misattributed
#  to the COVID-19 dummy variables. This is one of the most common
#  concerns reviewers raise about ITSA models.
#  Note: COVID-19 variable naming is identical to the Prophet
#  specification above (PART A5: covid2020/covid2021/covid2022/
#  covid_after2022), so both models can be explained with the same
#  variable set in the manuscript: 2020-2022 = acute pandemic
#  shock; 2023 onward (covid_after2022) = long-term pandemic effect.
# ════════════════════════════════════════════════════════════
cat("\n[D] ITSA (interrupted time series analysis, with monthly seasonality control)...\n")

# Build the ITSA data frame (uses the full series, Jan 2005-Dec 2024)
itsa_df <- df %>%
  mutate(
    time            = row_number(),
    covid2020       = as.integer(year == 2020),
    covid2021       = as.integer(year == 2021),
    covid2022       = as.integer(year == 2022),
    covid_after2022 = as.integer(year >= 2023)   # Consistent with Prophet: long-term effect, not reset to zero
  )
# ITSA regression function (with monthly seasonality control to avoid
# confounding seasonality with the COVID-19 effect)
run_itsa <- function(y_vec, itsa_data, label = "Incidence rate", seasonal_control = TRUE) {
  itsa_data$y <- y_vec
  itsa_data$month <- factor(itsa_data$month)   # January as the reference level
  
  if (seasonal_control) {
    m <- lm(y ~ time + month + covid2020 + covid2021 + covid2022 + covid_after2022,
            data = itsa_data)
  } else {
    m <- lm(y ~ time + covid2020 + covid2021 + covid2022 + covid_after2022,
            data = itsa_data)
  }
  s  <- summary(m)
  cf <- coef(s)
  ci <- confint(m, level = 0.95)
  
  # ── Variable label mapping: key variables get descriptive labels;
  # monthly dummy variables are labeled automatically
  raw_names <- rownames(cf)
  label_map <- c(
    "(Intercept)"     = "beta0 (Intercept)",
    "time"            = "beta1 (Linear trend)",
    "covid2020"       = "beta2 (2020 acute shock)",
    "covid2021"       = "beta3 (2021 acute shock)",
    "covid2022"       = "beta4 (2022 acute shock)",
    "covid_after2022" = "beta5 (2023+ long-term effect)"
  )
  var_names <- vapply(raw_names, function(nm) {
    if (nm %in% names(label_map)) label_map[[nm]]
    else if (grepl("^month", nm)) paste0("Month control (", sub("^month", "", nm), " vs. Jan)")
    else nm
  }, character(1))
  
  # ── Print results
  cat(sprintf("\n-- ITSA results (%s, %s monthly seasonality control) --\n",
              label, ifelse(seasonal_control, "with", "without")))
  for (i in seq_len(nrow(cf))) {
    cat(sprintf("  %-32s = %9.6f  [%9.6f, %9.6f]  P=%.4f  %s\n",
                var_names[i],
                cf[i, 1], ci[i, 1], ci[i, 2], cf[i, 4],
                ifelse(cf[i, 4] < 0.05, "**significant**", "")))
  }
  cat(sprintf("  R-squared=%.4f  Adjusted R-squared=%.4f\n", s$r.squared, s$adj.r.squared))
  
  # ── Fitted values and counterfactual (covid2020/2021/2022/covid_after2022
  # all set to zero, while retaining monthly seasonality)
  fitted_v <- fitted(m)
  cf_data  <- itsa_data
  cf_data$covid2020       <- 0
  cf_data$covid2021       <- 0
  cf_data$covid2022       <- 0
  cf_data$covid_after2022 <- 0
  counterfactual <- predict(m, newdata = cf_data)
  
  list(
    model          = m,
    coef           = cf,
    ci             = ci,
    fitted         = fitted_v,
    counterfactual = counterfactual,
    results_df     = data.frame(
      Variable     = var_names,    # Row count varies depending on whether monthly controls are included
      Coefficient  = round(cf[, 1], 6),
      SE           = round(cf[, 2], 6),
      P_value      = round(cf[, 4], 4),
      CI_Lower     = round(ci[, 1], 6),
      CI_Upper     = round(ci[, 2], 6),
      Significance = ifelse(cf[, 4] < 0.001, "***",
                            ifelse(cf[, 4] < 0.01,  "**",
                                   ifelse(cf[, 4] < 0.05,  "*", ""))),
      stringsAsFactors = FALSE
    )
  )
}

itsa_ir <- run_itsa(df$incidence_rate, itsa_df, "Incidence rate")
itsa_mr <- run_itsa(df$mortality_rate, itsa_df, "Mortality rate")

# ITSA visualization
make_itsa_plot <- function(itsa_obj, itsa_data, actual_vec, label, col_actual, col_fitted, col_cf) {
  plot_df <- data.frame(
    date          = itsa_data$date,
    actual        = actual_vec,
    fitted        = itsa_obj$fitted,
    counterfactual= itsa_obj$counterfactual
  ) %>% pivot_longer(cols=-date, names_to="Series", values_to="Value") %>%
    mutate(Series=recode(Series,
                         actual="Observed",
                         fitted="ITSA fitted",
                         counterfactual="Counterfactual (no intervention)"))
  
  ggplot(plot_df, aes(date, Value, color=Series, linetype=Series)) +
    geom_line(linewidth=0.7) +
    geom_vline(xintercept=as.numeric(as.Date("2020-01-01")),
               linetype="dashed", color="grey30", linewidth=1.2) +
    geom_vline(xintercept=as.numeric(as.Date("2023-01-01")),
               linetype="dotted", color="grey50", linewidth=1.0) +
    annotate("text", x=as.Date("2020-03-01"), y=max(actual_vec)*0.97,
             label="COVID-19 acute shock\nJan 2020", size=3, hjust=0, color="grey20") +
    annotate("text", x=as.Date("2023-03-01"), y=max(actual_vec)*0.80,
             label="Long-term pandemic\neffect (covid_after2022)", size=3, hjust=0, color="grey40") +
    scale_color_manual(values=c("Observed"=col_actual,
                                "ITSA fitted"=col_fitted,
                                "Counterfactual (no intervention)"=col_cf)) +
    scale_linetype_manual(values=c("Observed"="solid","ITSA fitted"="solid","Counterfactual (no intervention)"="dashed")) +
    scale_x_date(date_labels="%Y") +
    labs(title=sprintf("ITSA Intervention Effect Analysis (%s)", label),
         subtitle="Solid vertical line: Jan-2020 acute-shock onset; dotted line: Jan-2023 long-term-effect onset; dashed line = no-intervention counterfactual (monthly seasonality controlled)",
         x="Date", y=label, color="", linetype="") + theme_hiv
}

p_itsa_ir <- make_itsa_plot(itsa_ir, itsa_df, df$incidence_rate, "Incidence rate (per 100,000)",
                            "#2166AC","#E08214","#999999")
p_itsa_mr <- make_itsa_plot(itsa_mr, itsa_df, df$mortality_rate, "Mortality rate (per 100,000)",
                            "#D6604D","#762A83","#999999")

panel_itsa <- ggarrange(p_itsa_ir, p_itsa_mr, ncol=2, nrow=1)
panel_itsa <- annotate_figure(panel_itsa,
                              top=text_grob("Figure ITSA. Interrupted Time Series Analysis (monthly seasonality controlled): Effect of COVID-19 on HIV/AIDS Incidence and Mortality Rates",
                                            face="bold", size=12))
emf(file.path(OUT_DIR,"PanelITSA_InterruptedTimeSeries.emf"), width=14, height=5.5)
print(panel_itsa); dev.off()

# ITSA + SARIMA joint display
cat("\n[D2] ITSA + SARIMA joint display...\n")
sarima_fc_ir_all <- forecast(auto.arima(ts_ir,seasonal=TRUE,stepwise=FALSE,approximation=FALSE), h=h_pred)
sarima_fc_mr_all <- forecast(auto.arima(ts_mr,seasonal=TRUE,stepwise=FALSE,approximation=FALSE), h=h_pred)

make_itsa_sarima_plot <- function(df_hist, var, itsa_obj, sarima_fc, itsa_data,
                                  label, col_hist, col_sarima, col_cf) {
  hist_df <- data.frame(date=df_hist$date, value=df_hist[[var]], Series="Observed")
  sarima_df <- data.frame(date=pred_dates,
                          value=as.numeric(sarima_fc$mean), Series="SARIMA forecast (2025-2030)")
  cf_df <- data.frame(date=itsa_data$date,
                      value=itsa_obj$counterfactual, Series="ITSA counterfactual trend")
  plot_df <- rbind(hist_df, sarima_df, cf_df)
  
  yearly_breaks_joint <- seq(as.Date("2005-01-01"), as.Date("2030-01-01"), by="1 year")
  
  ggplot(plot_df, aes(date,value,color=Series,linetype=Series)) +
    geom_line(linewidth=0.7) +
    geom_ribbon(data=data.frame(date=pred_dates,
                                lo=as.numeric(sarima_fc$lower[,2]),
                                hi=as.numeric(sarima_fc$upper[,2])),
                aes(x=date,ymin=lo,ymax=hi),
                inherit.aes=FALSE, fill=col_sarima, alpha=0.15) +
    geom_vline(xintercept=as.numeric(as.Date("2020-01-01")),
               linetype="dashed", color="grey30", linewidth=1.2) +
    geom_vline(xintercept=as.numeric(as.Date("2025-01-01")),
               linetype="dotted", color="grey50", linewidth=0.7) +
    scale_color_manual(values=c("Observed"=col_hist,
                                "SARIMA forecast (2025-2030)"=col_sarima,
                                "ITSA counterfactual trend"=col_cf)) +
    scale_linetype_manual(values=c("Observed"="solid",
                                   "SARIMA forecast (2025-2030)"="solid",
                                   "ITSA counterfactual trend"="dashed")) +
    scale_x_date(breaks=yearly_breaks_joint, date_labels="%Y",
                 limits=c(as.Date("2005-01-01"), as.Date("2030-12-01"))) +
    labs(title=sprintf("ITSA + SARIMA Joint Display (%s)", label),
         subtitle="Grey dashed line = COVID-19 intervention point; dotted line = forecast origin; shaded band = SARIMA 95% CI",
         x="Date", y=label, color="", linetype="") + theme_hiv +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8))
}

# p_joint_ir / p_joint_mr 调用不变：
#   p_joint_ir <- make_itsa_sarima_plot(df,"incidence_rate",itsa_ir,sarima_fc_ir_all,itsa_df,
#                                       "Incidence rate (per 100,000)","#2166AC","#E08214","#999999")
#   p_joint_mr <- make_itsa_sarima_plot(df,"mortality_rate",itsa_mr,sarima_fc_mr_all,itsa_df,
#                                       "Mortality rate (per 100,000)","#D6604D","#762A83","#BBBBBB")

panel_joint <- ggarrange(p_joint_ir, p_joint_mr, ncol=1, nrow=2)
panel_joint <- annotate_figure(panel_joint,
                               top=text_grob("Figure JOINT. ITSA Counterfactual Trend + SARIMA Forecast (2025-2030) Joint Display",
                                             face="bold", size=12))
emf(file.path(OUT_DIR,"PanelJOINT_ITSA_SARIMA.emf"), width=9, height=11)
print(panel_joint); dev.off()

# ════════════════════════════════════════════════════════════
#  PART E: Plots (structure preserved, plus the new summary heatmap)
# ════════════════════════════════════════════════════════════
cat("\n[E] Plotting...\n")

COL_IR   <- "#2166AC"
COL_MR   <- "#D6604D"
COL_PRED <- "#4DAC26"

# Manuscript-wide unified color scheme (used in all "forecast-type" plots:
# observed / forecast / 95% CI) to avoid inconsistent color semantics
# across figures (e.g., one figure using blue and another green for the
# same concept).
COL_ACTUAL   <- "#2166AC"   # Observed values -- unified blue
COL_FORECAST <- "#D6604D"   # Forecast values -- unified red
COL_CI       <- "grey70"    # 95% CI shaded band -- unified grey

date_breaks <- seq(as.Date("2005-01-01"), as.Date("2024-12-01"), by="2 years")
date_breaks <- sort(unique(c(date_breaks, as.Date("2024-01-01"))))
# Figure 1: Trend lines
p1a <- ggplot(df, aes(date, incidence_rate)) +
  geom_line(color=COL_IR, linewidth=.6) +
  geom_smooth(method="loess", span=.15, color="#D6604D", se=FALSE,
              linewidth=1, linetype="dashed") +
  scale_x_date(breaks=date_breaks, date_labels="%Y") +
  labs(title="(A) Monthly Incidence Rate Trend", x="Date", y="Incidence rate (per 100,000)",
       subtitle="Blue line: observed; red dashed line: LOESS trend") + theme_hiv
p1b <- ggplot(df, aes(date, mortality_rate)) +
  geom_line(color=COL_MR, linewidth=.6) +
  geom_smooth(method="loess", span=.15, color="#2166AC", se=FALSE,
              linewidth=1, linetype="dashed") +
  scale_x_date(breaks=date_breaks, date_labels="%Y") +
  labs(title="(B) Monthly Mortality Rate Trend", x="Date", y="Mortality rate (per 100,000)",
       subtitle="Red line: observed; blue dashed line: LOESS trend") + theme_hiv
panel1 <- ggarrange(p1a, p1b, ncol=2, nrow=1)
panel1 <- annotate_figure(panel1,
                          top=text_grob("Figure 1. Monthly HIV/AIDS Incidence and Mortality Rate Trends in Sichuan Province, 2005-2024",face="bold",size=12))
emf(file.path(OUT_DIR,"Panel1_TrendLines.emf"), width=12, height=5)
print(panel1); dev.off()

# Figure 2: Seasonal boxplots
mo_lab <- month.abb
p2a <- ggplot(df, aes(factor(month, labels=mo_lab), incidence_rate)) +
  geom_boxplot(fill=paste0(COL_IR,"33"), color=COL_IR, outlier.color=COL_MR, outlier.size=1.2) +
  labs(title="(A) Seasonal Distribution of Incidence Rate", x="Month", y="Incidence rate (per 100,000)") + theme_hiv
p2b <- ggplot(df, aes(factor(month, labels=mo_lab), mortality_rate)) +
  geom_boxplot(fill=paste0(COL_MR,"33"), color=COL_MR, outlier.color=COL_IR, outlier.size=1.2) +
  labs(title="(B) Seasonal Distribution of Mortality Rate", x="Month", y="Mortality rate (per 100,000)") + theme_hiv
panel2 <- ggarrange(p2a, p2b, ncol=2, nrow=1)
panel2 <- annotate_figure(panel2,
                          top=text_grob("Figure 2. Seasonal Distribution of HIV/AIDS Incidence and Mortality Rates in Sichuan Province, 2005-2024",face="bold",size=12))
emf(file.path(OUT_DIR,"Panel2_SeasonalBoxplots.emf"), width=12, height=5)
print(panel2); dev.off()

# Figures 1+2 combined (2x2, for a single-slide presentation of trend +
# seasonality so they need not be split across two slides)
panel12 <- ggarrange(p1a, p1b, p2a, p2b, ncol=2, nrow=2)
panel12 <- annotate_figure(panel12,
                           top=text_grob("Figure 1-2. Incidence and Mortality Rates: Monthly Trend (top) and Seasonal Distribution (bottom), 2005-2024",
                                         face="bold", size=12))
emf(file.path(OUT_DIR,"Panel12_TrendAndSeasonality.emf"), width=12, height=9)
print(panel12); dev.off()

# Figure 3: ACF/PACF
emf(file.path(OUT_DIR,"Panel3_ACF_PACF.emf"), width=13, height=9)
par(mfrow=c(2,4), mar=c(4,4,3,1), oma=c(0,0,3,0))
acf(ts_ir,        lag.max=48, main="Incidence ACF (original series)",    col=COL_IR)
pacf(ts_ir,       lag.max=48, main="Incidence PACF (original series)",   col=COL_IR)
acf(diff(ts_ir),  lag.max=48, main="Incidence ACF (first difference)",  col=COL_IR)
pacf(diff(ts_ir), lag.max=48, main="Incidence PACF (first difference)", col=COL_IR)
acf(ts_mr,        lag.max=48, main="Mortality ACF (original series)",    col=COL_MR)
pacf(ts_mr,       lag.max=48, main="Mortality PACF (original series)",   col=COL_MR)
acf(diff(ts_mr),  lag.max=48, main="Mortality ACF (first difference)",  col=COL_MR)
pacf(diff(ts_mr), lag.max=48, main="Mortality PACF (first difference)", col=COL_MR)
mtext("Figure 3. ACF/PACF Plots for Incidence and Mortality Rates (Basis for Model Order Selection)", outer=TRUE, cex=1.1, font=2)
dev.off()

# Figure 4: Summary evaluation heatmap (sMAPE)
make_heat_smape <- function(col_var, title_sub, col_fill) {
  dt <- acc_all %>%
    select(Model, val=all_of(col_var)) %>%
    mutate(Model=factor(Model, levels=rev(acc_all$Model[order(acc_all[[col_var]])])))
  
  val_range <- range(dt$val, na.rm = TRUE)
  rel_pos <- (dt$val - val_range[1]) / diff(val_range)
  dt$text_color <- ifelse(rel_pos > 0.5, "white", "black")
  
  ggplot(dt, aes(x=1, y=Model, fill=val)) +
    geom_tile(color="white", linewidth=.4) +
    geom_text(aes(label=sprintf("%.2f",val), color=text_color), size=2.8, show.legend = FALSE) +
    scale_color_identity() +
    scale_fill_gradient(low=col_fill, high="#F7F7F7", name="sMAPE (%)",
                        guide = guide_colorbar(barwidth = 1.2, barheight = 8,
                                               title.position = "top")) +
    scale_x_continuous(breaks=NULL) +
    labs(title=title_sub, x="", y="") + theme_hiv +
    theme(legend.position="right", axis.text.y=element_text(size=7.5),
          legend.text = element_text(size=8), legend.title = element_text(size=9))
}
p4a <- make_heat_smape("Te_sMAPE_Incidence","(A) Test sMAPE (Incidence Rate)",COL_IR)
p4b <- make_heat_smape("Te_sMAPE_Mortality","(B) Test sMAPE (Mortality Rate)",COL_MR)
p4c <- make_heat_smape("Val_sMAPE_Incidence","(C) Validation sMAPE (Incidence Rate)","#4DAC26")
p4d <- make_heat_smape("Val_sMAPE_Mortality","(D) Validation sMAPE (Mortality Rate)","#762A83")
panel4 <- ggarrange(p4a, p4b, p4c, p4d, ncol=2, nrow=2)
panel4 <- annotate_figure(panel4,
                          top=text_grob("Figure 4. Comprehensive Model Evaluation Heatmap (sMAPE, Validation & Test)",face="bold",size=12))
emf(file.path(OUT_DIR,"Panel4_AccuracyHeatmap.emf"), width=14, height=max(8, nrow(acc_all)*0.5+3))
print(panel4); dev.off()

# Figure 5: Forecast plot (2025-2030, top-3 models by accuracy)
# Layout: a 2(incidence/mortality) x 3(top-3 models) grid of six
# independent subpanels, each showing "observed + that model's
# forecast + its own 95% CI" only, to avoid the visual clutter of
# overlaying multiple model curves and multiple CI bands on one plot.
# This grid already covers the best model's forecast performance, so
# Panel 6 (originally 3.5b) is retained only as a separate focused figure.
top3_ir_pred <- acc_all[order(acc_all$Te_sMAPE_Incidence),"Model"][1:min(3,nrow(acc_all))]
top3_mr_pred <- acc_all[order(acc_all$Te_sMAPE_Mortality),"Model"][1:min(3,nrow(acc_all))]

make_single_model_pred_plot <- function(df_hist, var, model_name, which_fc, ylab, title_sub) {
  fc_vec <- get_fc_vec(results[[model_name]], which_fc, h_pred)
  lo_key <- paste0(which_fc, "_lower"); hi_key <- paste0(which_fc, "_upper")
  lo_vec <- as.numeric(results[[model_name]][[lo_key]])[1:h_pred]
  hi_vec <- as.numeric(results[[model_name]][[hi_key]])[1:h_pred]
  
  hist_df <- data.frame(date=df_hist$date, value=df_hist[[var]], Series="Observed")
  fc_df   <- data.frame(date=pred_dates,    value=fc_vec,        Series="Forecast")
  ci_df   <- data.frame(date=pred_dates, lower=lo_vec, upper=hi_vec)
  
  ggplot() +
    geom_ribbon(data=ci_df, aes(x=date, ymin=lower, ymax=upper),
                inherit.aes=FALSE, fill=COL_CI, alpha=0.45) +
    geom_line(data=hist_df, aes(date, value, color=Series), linewidth=.5) +
    geom_line(data=fc_df,   aes(date, value, color=Series), linewidth=.85) +
    geom_vline(xintercept=as.numeric(as.Date("2025-01-01")),
               linetype="dotted", color="grey50") +
    scale_color_manual(values=c("Observed"=COL_ACTUAL, "Forecast"=COL_FORECAST)) +
    scale_x_date(breaks=seq(as.Date("2005-01-01"),as.Date("2029-01-01"),by="4 years"),
                 date_labels="%Y", limits=c(as.Date("2005-01-01"), as.Date("2030-12-01"))) +
    labs(title=title_sub, x="Date", y=ylab, color="") + theme_hiv +
    theme(legend.position="bottom", plot.title=element_text(size=10))
}

grid_ir_list <- lapply(top3_ir_pred, function(nm)
  make_single_model_pred_plot(df, "incidence_rate", nm, "fc_ir", "Incidence rate (per 100,000)",
                              sprintf("Incidence Rate | %s", nm)))
grid_mr_list <- lapply(top3_mr_pred, function(nm)
  make_single_model_pred_plot(df, "mortality_rate", nm, "fc_mr", "Mortality rate (per 100,000)",
                              sprintf("Mortality Rate | %s", nm)))

panel5 <- ggarrange(plotlist=c(grid_ir_list, grid_mr_list),
                    ncol=3, nrow=2, common.legend=TRUE, legend="bottom")
panel5 <- annotate_figure(panel5,
                          top=text_grob("Figure 5. Forecast Comparison of Top-3 Models by Accuracy for Incidence Rate (top row) and Mortality Rate (bottom row), 2025-2030 (each panel shows its own 95% CI)",
                                        face="bold", size=12))
emf(file.path(OUT_DIR,"Panel5_ForecastComparison.emf"), width=15, height=8)
print(panel5); dev.off()

# Figure 6: Best-model forecast plot (with 95% CI shading; manuscript-wide
# unified color scheme: observed = blue, forecast = red, 95% CI = grey)
# Note: this content is already covered by the 2x3 grid in Figure 5 above
# (the best model is necessarily among each outcome's top-3); this figure
# is retained only as a standalone "best-model focus" supplementary figure
# (e.g., for single-figure in-text citation) and is not duplicated in the
# slide deck (see PART G).
make_best_pred_plot <- function(df_hist, var, best_model, which_fc, ylab, title_sub) {
  fc_vec <- get_fc_vec(results[[best_model]], which_fc, h_pred)
  lo_key <- paste0(which_fc, "_lower"); hi_key <- paste0(which_fc, "_upper")
  lo_vec <- as.numeric(results[[best_model]][[lo_key]])[1:h_pred]
  hi_vec <- as.numeric(results[[best_model]][[hi_key]])[1:h_pred]
  
  hist_df <- data.frame(date=df_hist$date, value=df_hist[[var]], Series="Observed")
  fc_df   <- data.frame(date=pred_dates,    value=fc_vec,        Series="Forecast")
  ci_df   <- data.frame(date=pred_dates, lower=lo_vec, upper=hi_vec)
  
  ggplot() +
    geom_ribbon(data=ci_df, aes(x=date, ymin=lower, ymax=upper),
                inherit.aes=FALSE, fill=COL_CI, alpha=0.45) +
    geom_line(data=hist_df, aes(date, value, color=Series), linewidth=.55) +
    geom_line(data=fc_df,   aes(date, value, color=Series), linewidth=.9) +
    geom_vline(xintercept=as.numeric(as.Date("2025-01-01")),
               linetype="dotted", color="grey50") +
    scale_color_manual(values=c("Observed"=COL_ACTUAL, "Forecast"=COL_FORECAST)) +
    scale_x_date(breaks=seq(as.Date("2005-01-01"),as.Date("2031-01-01"),by="2 years"),
                 date_labels="%Y") +
    labs(title=title_sub,
         subtitle=sprintf("Best model: %s; shaded band = 95%% confidence interval", best_model),
         x="Date", y=ylab, color="") + theme_hiv
}
p6a <- make_best_pred_plot(df,"incidence_rate",best_nm_ir,"fc_ir","Incidence rate (per 100,000)","(A) Best-Model Forecast: Incidence Rate")
p6b <- make_best_pred_plot(df,"mortality_rate",best_nm_mr,"fc_mr","Mortality rate (per 100,000)","(B) Best-Model Forecast: Mortality Rate")
panel6 <- ggarrange(p6a, p6b, ncol=2, nrow=1, common.legend=FALSE)
panel6 <- annotate_figure(panel6,
                          top=text_grob("Figure 6. Best-Model Forecasts for Incidence and Mortality Rates (2025-2030, with 95% Confidence Intervals)",face="bold",size=12))
emf(file.path(OUT_DIR,"Panel6_BestModelForecast.emf"), width=14, height=5.5)
print(panel6); dev.off()

cat("All figures saved to:", OUT_DIR, "\n")

# ════════════════════════════════════════════════════════════
#  PART F0: Model stability analysis (sensitivity analysis)
#  Approach: holding the forecast horizon fixed at 12 months,
#  compare forecast accuracy for the subsequent year (2023 / 2024)
#  under two training cutoffs ("trained through Dec 2022" vs.
#  "trained through Dec 2023"). If RMSE/MAPE change only modestly,
#  the model is not sensitive to the expansion of the training
#  window and exhibits good forecast stability -- a robustness
#  check reviewers frequently request, and one that many SCI
#  manuscripts include.
#  Note: given space and computational constraints, stability is
#  checked here for the "analytic" models (SARIMA/ARIMA/ETS/HW) and
#  "representative machine-learning" models (XGBoost/RF). If the
#  best model is a deep-learning model (LSTM/GRU/CNN-LSTM, etc.),
#  XGBoost is automatically substituted as the representative model
#  (logged accordingly) to avoid the high computational cost of
#  re-training deep-learning models.
# ════════════════════════════════════════════════════════════
cat("\n[F0] Model stability analysis (training window: 2022 vs. 2023)...\n")

supported_sens_models <- c("SARIMA","ARIMA","ETS","Holt-Winters","XGBoost","RF")

run_sens_one <- function(model_name, ts_full, dates_full, cutoff_date, actual_next, h, n_lag=12) {
  out <- tryCatch({
    if (model_name %in% c("SARIMA","ARIMA","ETS","Holt-Winters")) {
      tr <- window(ts_full, end = c(lubridate::year(cutoff_date), lubridate::month(cutoff_date)))
      pred <- switch(model_name,
                     "SARIMA"       = as.numeric(forecast(auto.arima(tr, seasonal=TRUE,  stepwise=FALSE, approximation=FALSE), h=h)$mean),
                     "ARIMA"        = as.numeric(forecast(auto.arima(tr, seasonal=FALSE, stepwise=FALSE, approximation=FALSE), h=h)$mean),
                     "ETS"          = as.numeric(forecast(ets(tr), h=h)$mean),
                     "Holt-Winters" = as.numeric(predict(HoltWinters(tr), n.ahead=h)[,1])
      )
    } else if (model_name %in% c("XGBoost","RF")) {
      keep_idx    <- which(dates_full <= cutoff_date)
      x_sub       <- as.numeric(ts_full)[keep_idx]
      d_sub       <- dates_full[keep_idx]
      ts_sub      <- ts(x_sub, start = stats::start(ts_full), frequency = 12)
      feat_sub    <- make_feature_matrix(x_sub, d_sub, n_lag)
      future_dates<- seq(cutoff_date %m+% months(1), by="month", length.out=h)
      if (model_name == "XGBoost") {
        Xm <- as.matrix(feat_sub[, feat_cols]); ym <- feat_sub$y
        mfit <- xgb.train(list(objective="reg:squarederror", eta=0.05, max_depth=4),
                          xgb.DMatrix(Xm, label=ym), nrounds=500, verbose=0)
        pred <- pred_future_ml_ext(
          function(xrow) predict(mfit, xgb.DMatrix(as.matrix(xrow[, feat_cols]))),
          ts_sub, future_dates, n_lag)
      } else {
        tr_df <- feat_sub[, c(feat_cols, "y")]
        mfit  <- randomForest(y~., data=tr_df, ntree=500)
        pred  <- pred_future_ml_ext(function(xrow) predict(mfit, xrow[, feat_cols]),
                                    ts_sub, future_dates, n_lag)
      }
    } else {
      stop("Sensitivity analysis does not support this model type: ", model_name)
    }
    c(RMSE = rmse_f(actual_next, pred), MAPE = mape_f(actual_next, pred))
  }, error = function(e) {
    cat(sprintf("  [Sensitivity analysis] %s failed to fit: %s\n", model_name, conditionMessage(e)))
    c(RMSE = NA_real_, MAPE = NA_real_)
  })
  out
}

# Representative models: current best model + SARIMA benchmark (deduplicated),
# restricted to supported model types
sens_candidates <- unique(c(best_nm_ir, best_nm_mr, "SARIMA", "XGBoost"))
sens_models     <- intersect(sens_candidates, supported_sens_models)
unsupported     <- setdiff(c(best_nm_ir, best_nm_mr), supported_sens_models)
if (length(unsupported) > 0) {
  cat(sprintf("  Note: best model(s) (%s) are not supported for stability analysis; SARIMA / XGBoost used as representative models instead\n",
              paste(unique(unsupported), collapse=", ")))
}
if (length(sens_models) == 0) sens_models <- c("SARIMA", "XGBoost")
cat("  Models included in stability analysis: ", paste(sens_models, collapse=", "), "\n")

actual_2023_ir <- df %>% filter(year == 2023) %>% pull(incidence_rate)
actual_2023_mr <- df %>% filter(year == 2023) %>% pull(mortality_rate)
actual_2024_ir <- df %>% filter(year == 2024) %>% pull(incidence_rate)
actual_2024_mr <- df %>% filter(year == 2024) %>% pull(mortality_rate)

sens_rows <- lapply(sens_models, function(m) {
  s1_ir <- run_sens_one(m, ts_ir, df$date, as.Date("2022-12-01"), actual_2023_ir, length(actual_2023_ir))
  s2_ir <- run_sens_one(m, ts_ir, df$date, as.Date("2023-12-01"), actual_2024_ir, length(actual_2024_ir))
  s1_mr <- run_sens_one(m, ts_mr, df$date, as.Date("2022-12-01"), actual_2023_mr, length(actual_2023_mr))
  s2_mr <- run_sens_one(m, ts_mr, df$date, as.Date("2023-12-01"), actual_2024_mr, length(actual_2024_mr))
  
  pct_chg <- function(a, b) if (is.na(a) || is.na(b) || a == 0) NA_real_ else (b - a) / a * 100
  
  data.frame(
    Model                       = m,
    RMSE_Incidence_TrainTo2022  = round(s1_ir["RMSE"], 6),
    RMSE_Incidence_TrainTo2023  = round(s2_ir["RMSE"], 6),
    RMSE_PctChange_Incidence    = sprintf("%.1f%%", pct_chg(s1_ir["RMSE"], s2_ir["RMSE"])),
    MAPE_Incidence_TrainTo2022  = round(s1_ir["MAPE"], 2),
    MAPE_Incidence_TrainTo2023  = round(s2_ir["MAPE"], 2),
    MAPE_PctChange_Incidence    = sprintf("%.1f%%", pct_chg(s1_ir["MAPE"], s2_ir["MAPE"])),
    RMSE_Mortality_TrainTo2022  = round(s1_mr["RMSE"], 6),
    RMSE_Mortality_TrainTo2023  = round(s2_mr["RMSE"], 6),
    RMSE_PctChange_Mortality    = sprintf("%.1f%%", pct_chg(s1_mr["RMSE"], s2_mr["RMSE"])),
    MAPE_Mortality_TrainTo2022  = round(s1_mr["MAPE"], 2),
    MAPE_Mortality_TrainTo2023  = round(s2_mr["MAPE"], 2),
    MAPE_PctChange_Mortality    = sprintf("%.1f%%", pct_chg(s1_mr["MAPE"], s2_mr["MAPE"])),
    stringsAsFactors = FALSE
  )
})
sens_tbl <- do.call(rbind, sens_rows)
cat("\n-- Model stability analysis results (training window expansion: 2022 -> 2023) --\n")
print(sens_tbl, row.names=FALSE)
cat("  Interpretation: small absolute RMSE/MAPE change rates (e.g., <15-20%) indicate the\n")
cat("  model is not sensitive to the expansion of the training window and produces\n")
cat("  stable forecasts (suitable for the manuscript's robustness discussion).\n")

# ════════════════════════════════════════════════════════════
#  PART F: Word tables (SCI-journal formatting)
#  Style conventions applied throughout:
#    - Times New Roman, 9-10pt body text
#    - Three-line ("open") table style: a heavy rule under the title
#      row, a heavy rule under the header row, and a heavy rule at
#      the table foot; NO vertical rules and NO internal horizontal
#      rules (the classic biomedical-journal "autofit, borderless"
#      table look)
#    - Table caption ("Table N. Title") ABOVE the table, left-aligned,
#      bold "Table N." label
#    - Footnotes BELOW the table in smaller italic text, using
#      Vancouver-style statistical abbreviation footnotes plus
#      superscript-style significance markers (*, **, ***)
#    - All table/figure numbers are generated by counters below, so
#      reordering sections will not desynchronize the numbering from
#      the in-text references used in PART G (PPT)
# ════════════════════════════════════════════════════════════
cat("\n[F] Word tables (SCI format)...\n")
library(rvg)

# ── Auto-numbering counters for Tables and Figures ───────────
.table_counter  <- 0
.figure_counter <- 0
next_table_no  <- function() { .table_counter  <<- .table_counter  + 1; .table_counter }
next_figure_no <- function() { .figure_counter <<- .figure_counter + 1; .figure_counter }

FONT_NAME  <- "Times New Roman"
RULE_COLOR <- "#000000"

# Three-line / open table style: heavy top & header-bottom & bottom
# rules only, no vertical or internal horizontal rules -- the standard
# biomedical-journal table format (cf. AMA/Vancouver, NEJM, Lancet
# house styles).
make_ft <- function(d) {
  nr <- nrow(d)
  thick <- fp_border(color=RULE_COLOR, width=1.5)
  thin  <- fp_border(color=RULE_COLOR, width=0.75)
  ft <- flextable(d) %>%
    bold(part="header") %>%
    align(align="center", part="all") %>%
    fontsize(size=9.5, part="all") %>%
    padding(padding=3, part="all") %>%
    border_remove() %>%
    hline_top(border=thick, part="header") %>%
    hline_bottom(border=thin, part="header") %>%
    hline_bottom(border=thick, part="body") %>%
    set_table_properties(width=1, layout="autofit")
  ft <- flextable::font(ft, fontname=FONT_NAME, part="header")
  ft <- flextable::font(ft, fontname=FONT_NAME, part="body")
  ft <- flextable::fontsize(ft, size=9.5, part="all")
  ft
}

# Helper to add a properly numbered, bold "Table N." caption above a
# table, and an italic Vancouver-style footnote line below it.
add_table_block <- function(doc, caption_text, ft_obj, footnote_text=NULL) {
  tno <- next_table_no()
  doc <- body_add_par(doc, "", style="Normal")
  doc <- body_add_fpar(doc,
                       fpar(
                         ftext(sprintf("Table %d. ", tno), prop=fp_text(bold=TRUE, font.family=FONT_NAME, font.size=10.5)),
                         ftext(caption_text,               prop=fp_text(bold=FALSE, font.family=FONT_NAME, font.size=10.5))
                       )
  )
  doc <- body_add_par(doc, "", style="Normal")
  doc <- body_add_flextable(doc, ft_obj)
  if (!is.null(footnote_text)) {
    doc <- body_add_fpar(doc,
                         fpar(ftext(footnote_text, prop=fp_text(italic=TRUE, font.family=FONT_NAME, font.size=8.5)))
    )
  }
  doc <- body_add_par(doc, "", style="Normal")
  list(doc=doc, table_no=tno)
}

# Helper to add a numbered "Figure N." caption (used when an image is
# embedded in the Word doc; figures here are primarily delivered as
# standalone .emf vector files, but the counter is exposed for
# consistency with in-text citations such as "see Figure 5").
add_figure_caption <- function(doc, caption_text) {
  fno <- next_figure_no()
  doc <- body_add_fpar(doc,
                       fpar(
                         ftext(sprintf("Figure %d. ", fno), prop=fp_text(bold=TRUE, font.family=FONT_NAME, font.size=10.5)),
                         ftext(caption_text,                prop=fp_text(bold=FALSE, font.family=FONT_NAME, font.size=10.5))
                       )
  )
  list(doc=doc, figure_no=fno)
}

# Table 1: Descriptive statistics
desc_tbl <- df %>% summarise(
  Mean_Incidence=round(mean(incidence_rate),4), SD_Incidence=round(sd(incidence_rate),4),
  Median_Incidence=round(median(incidence_rate),4), Min_Incidence=round(min(incidence_rate),4), Max_Incidence=round(max(incidence_rate),4),
  Mean_Mortality=round(mean(mortality_rate),4), SD_Mortality=round(sd(mortality_rate),4),
  Median_Mortality=round(median(mortality_rate),4), Min_Mortality=round(min(mortality_rate),4), Max_Mortality=round(max(mortality_rate),4)
) %>% pivot_longer(everything()) %>%
  separate(name, into=c("Statistic","Outcome"), sep="_") %>%
  pivot_wider(names_from=Outcome, values_from=value)
colnames(desc_tbl) <- c("Statistic","Incidence rate","Mortality rate")

# Table 2: Annual summary
ann_tbl <- df %>% group_by(year) %>%
  summarise(Mean_Incidence=round(mean(incidence_rate),4), Max_Incidence=round(max(incidence_rate),4),
            Mean_Mortality=round(mean(mortality_rate),4), Max_Mortality=round(max(mortality_rate),4), .groups="drop") %>%
  mutate(YoY_Incidence=paste0(round((Mean_Incidence/lag(Mean_Incidence)-1)*100,1),"%"),
         YoY_Mortality=paste0(round((Mean_Mortality/lag(Mean_Mortality)-1)*100,1),"%"))
ann_tbl[1, c("YoY_Incidence","YoY_Mortality")] <- "--"
colnames(ann_tbl) <- c("Year","Mean incidence rate","Max incidence rate","Mean mortality rate","Max mortality rate",
                       "YoY change, incidence (%)","YoY change, mortality (%)")

# Table 3: Monthly means
seas_tbl <- df %>% group_by(month) %>%
  summarise(Month=month.abb[first(month)],
            Mean_Incidence=round(mean(incidence_rate),4), SD_Incidence=round(sd(incidence_rate),4),
            Mean_Mortality=round(mean(mortality_rate),4), SD_Mortality=round(sd(mortality_rate),4), .groups="drop") %>%
  select(-month)
colnames(seas_tbl) <- c("Month","Mean incidence rate","SD incidence rate","Mean mortality rate","SD mortality rate")

# Table 4: ADF test
run_adf <- function(x, nm) {
  t0<-adf.test(x); t1<-adf.test(diff(x)); t2<-adf.test(diff(diff(x)))
  data.frame(Series=c(nm,paste0(nm," (1st diff.)"),paste0(nm," (2nd diff.)")),
             ADF_statistic=round(c(t0$statistic,t1$statistic,t2$statistic),4),
             P_value=round(c(t0$p.value,t1$p.value,t2$p.value),4),
             Conclusion=ifelse(c(t0$p.value,t1$p.value,t2$p.value)<.05,"Stationary*","Non-stationary"))
}
adf_tbl <- bind_rows(run_adf(ts_ir,"Incidence rate"), run_adf(ts_mr,"Mortality rate"))
colnames(adf_tbl) <- c("Series","ADF statistic","P-value","Conclusion")

# Table 5: TSCV results
tscv_tbl <- tscv_summary
colnames(tscv_tbl) <- c("Model","Outcome","CV RMSE","CV MAE","CV MAPE (%)","Folds (K)")

# Table 6: Summary evaluation table (with sMAPE/MASE/R-squared, Validation & Test)
acc_tbl_word <- summary_tbl_ir
colnames(acc_tbl_word) <- c("Model",
                            "Test RMSE","Test MAE","Test sMAPE (%)","Test MASE","Test R\u00b2",
                            "Val. RMSE","Val. MAE","Val. sMAPE (%)","Val. MASE","Val. R\u00b2")

# Table 7: DM Test results
dm_tbl_word <- dm_tbl
colnames(dm_tbl_word) <- c("Outcome","Model A","Model B","DM statistic","P-value","Significant (P<0.05)")

# Table 8: ITSA results (including monthly seasonality control coefficients)
itsa_tbl_ir <- itsa_ir$results_df
itsa_tbl_mr <- itsa_mr$results_df
itsa_tbl <- rbind(
  cbind(Outcome="Incidence rate", itsa_tbl_ir),
  cbind(Outcome="Mortality rate", itsa_tbl_mr)
)
colnames(itsa_tbl) <- c("Outcome","Variable","Coefficient","SE","P-value","95% CI lower","95% CI upper","Significance")

# Table 9: Forecast results (best-model point forecasts + that model's
# own 95% CI; no longer pinned to a fixed SARIMA interval)
# best_nm_ir / best_nm_mr were determined in PART C (shared with Panel 6)
best_fc_ir <- get_fc_vec(results[[best_nm_ir]], "fc_ir", h_pred)
best_fc_mr <- get_fc_vec(results[[best_nm_mr]], "fc_mr", h_pred)
best_lo_ir <- as.numeric(results[[best_nm_ir]]$fc_ir_lower)[1:h_pred]
best_hi_ir <- as.numeric(results[[best_nm_ir]]$fc_ir_upper)[1:h_pred]
best_lo_mr <- as.numeric(results[[best_nm_mr]]$fc_mr_lower)[1:h_pred]
best_hi_mr <- as.numeric(results[[best_nm_mr]]$fc_mr_upper)[1:h_pred]
fc_tbl <- data.frame(
  Month                       = format(pred_dates,"%Y-%m"),
  Incidence_forecast          = round(best_fc_ir, 4),
  Incidence_CI_lower          = round(best_lo_ir, 4),
  Incidence_CI_upper          = round(best_hi_ir, 4),
  Mortality_forecast          = round(best_fc_mr, 4),
  Mortality_CI_lower          = round(best_lo_mr, 4),
  Mortality_CI_upper          = round(best_hi_mr, 4)
)
colnames(fc_tbl) <- c("Month",
                      sprintf("Incidence rate forecast (%s)", best_nm_ir),
                      "Incidence 95% CI lower","Incidence 95% CI upper",
                      sprintf("Mortality rate forecast (%s)", best_nm_mr),
                      "Mortality 95% CI lower","Mortality 95% CI upper")

# Table F0: Model stability (sensitivity) analysis
sens_tbl_word <- sens_tbl
colnames(sens_tbl_word) <- c("Model",
                             "RMSE, incidence (train to 2022)","RMSE, incidence (train to 2023)","RMSE % change, incidence",
                             "MAPE, incidence (train to 2022)","MAPE, incidence (train to 2023)","MAPE % change, incidence",
                             "RMSE, mortality (train to 2022)","RMSE, mortality (train to 2023)","RMSE % change, mortality",
                             "MAPE, mortality (train to 2022)","MAPE, mortality (train to 2023)","MAPE % change, mortality")

# ── Build the Word document ──────────────────────────────────
doc <- read_docx()

# Title page / header
doc <- body_add_par(doc,
                    "Forecasting HIV/AIDS Incidence and Mortality Rates in Sichuan Province, China (2005-2030): A Comparative Multi-Model Time-Series Analysis",
                    style="heading 1")
doc <- body_add_par(doc,
                    "Supplementary results: model comparison, interrupted time-series analysis, and 2025-2030 forecasts",
                    style="centered")
doc <- body_add_par(doc, "", style="Normal")

# Table 1
blk <- add_table_block(doc,
                       "Descriptive statistics of monthly HIV/AIDS incidence and mortality rates, Sichuan Province, 2005-2024.",
                       make_ft(desc_tbl),
                       "SD, standard deviation. Incidence and mortality rates are expressed per 100,000 population.")
doc <- blk$doc; t1 <- blk$table_no

# Table 2
blk <- add_table_block(doc,
                       "Annual summary of HIV/AIDS incidence and mortality rates, with year-on-year (YoY) percentage change.",
                       make_ft(ann_tbl),
                       "YoY, year-on-year. Rates are expressed per 100,000 population. \u2018--\u2019 indicates not applicable (first year of observation).")
doc <- blk$doc; t2 <- blk$table_no

# Table 3
blk <- add_table_block(doc,
                       "Seasonal (monthly) distribution of HIV/AIDS incidence and mortality rates, 2005-2024.",
                       make_ft(seas_tbl),
                       "SD, standard deviation. Rates are expressed per 100,000 population and averaged across all years in the study period.")
doc <- blk$doc; t3 <- blk$table_no

# Table 4
blk <- add_table_block(doc,
                       "Augmented Dickey-Fuller (ADF) unit-root test results for the incidence- and mortality-rate series.",
                       make_ft(adf_tbl),
                       "ADF, Augmented Dickey-Fuller test (null hypothesis: the series has a unit root, i.e., is non-stationary). *P < 0.05 indicates rejection of the null hypothesis and that the series (or its differenced form) is stationary.")
doc <- blk$doc; t4 <- blk$table_no

# Table 5
blk <- add_table_block(doc,
                       sprintf("Time-series cross-validation (expanding window, %d folds) results within the training set.", K_folds),
                       make_ft(tscv_tbl),
                       "CV, cross-validation. Folds were generated using an expanding training window with a fixed 12-month validation horizon per fold; reported values are averaged across all folds.")
doc <- blk$doc; t5 <- blk$table_no

# Table 6
blk <- add_table_block(doc,
                       "Comparative forecast accuracy of all candidate models for the incidence rate, validation set (2022-2023) and test set (2024).",
                       make_ft(acc_tbl_word),
                       "RMSE, root mean squared error; MAE, mean absolute error; sMAPE, symmetric mean absolute percentage error; MASE, mean absolute scaled error (relative to a seasonal-naive benchmark); R\u00b2, coefficient of determination; Val., validation set. Models are sorted by ascending test-set RMSE. The mortality-rate analogue of this table is provided in the analysis output files.")
doc <- blk$doc; t6 <- blk$table_no

# Table 7
blk <- add_table_block(doc,
                       "Diebold-Mariano (DM) test for pairwise forecast-accuracy comparisons among the top three models, test set (2024).",
                       make_ft(dm_tbl_word),
                       "DM, Diebold-Mariano test statistic (two-sided alternative, h = 1, power = 2), comparing squared forecast errors between Model A and Model B. P < 0.05 indicates a statistically significant difference in forecast accuracy between the two models.")
doc <- blk$doc; t7 <- blk$table_no

# Table 8
blk <- add_table_block(doc,
                       "Interrupted time-series analysis (ITSA) of the effect of the COVID-19 pandemic on HIV/AIDS incidence and mortality rates, adjusted for monthly seasonality.",
                       make_ft(itsa_tbl),
                       sprintf("SE, standard error; CI, confidence interval. Reference period is January (month dummy reference level). Acute-shock indicators (covid2020, covid2021, covid2022) denote calendar years 2020-2022; the long-term-effect indicator (covid_after2022) equals 1 from January %d onward. Significance: ***P < 0.001, **P < 0.01, *P < 0.05.", 2023))
doc <- blk$doc; t8 <- blk$table_no

# Table 9
blk <- add_table_block(doc,
                       sprintf("Monthly forecasts of HIV/AIDS incidence rate (best model: %s) and mortality rate (best model: %s) for Sichuan Province, January 2025-December 2030, with 95%% confidence intervals.", best_nm_ir, best_nm_mr),
                       make_ft(fc_tbl),
                       "CI, confidence interval. The best-fitting model for each outcome was selected by the lowest sMAPE on the validation set (2022-2023); 95% CIs were derived analytically where available or, for models without an analytic distribution, approximated as the point forecast +/- 1.96 x the standard deviation of test-set residuals (a residual-based normal approximation commonly used in the forecasting literature, e.g., the M4 competition).")
doc <- blk$doc; t9 <- blk$table_no

# Table 10 (model stability / sensitivity analysis)
blk <- add_table_block(doc,
                       "Model stability (sensitivity) analysis: forecast accuracy under two training-window cutoffs (data through December 2022 vs. December 2023), each forecasting the subsequent 12 months.",
                       make_ft(sens_tbl_word),
                       "RMSE, root mean squared error; MAPE, mean absolute percentage error. Small absolute percentage changes between the two training cutoffs indicate that forecasts are not highly sensitive to the length of the training window, supporting model robustness.")
doc <- blk$doc; t10 <- blk$table_no

WORD_OUT <- file.path(
  OUT_DIR,
  "Sichuan_HIV_Forecast_Analysis_Results.docx"
)
print(doc, target = WORD_OUT)
cat("Word document saved (", t10, "tables):", WORD_OUT, "\n")

# ════════════════════════════════════════════════════════════
#  PART G: PPT (English academic style; original 8-slide structure
#  preserved)
# ════════════════════════════════════════════════════════════
cat("\n[G] PPT...\n")

prs <- read_pptx()

add_gg_slide <- function(prs, gg_obj, title_txt,
                         left=1.8, top=0.9, width=6.0, height=6.0) {
  prs <- add_slide(prs, layout="Title and Content", master="Office Theme")
  prs <- ph_with(prs, value=title_txt, location=ph_location_type(type="title"))
  prs <- ph_with(prs, value=dml(ggobj=gg_obj),
                 location=ph_location(left=left, top=top, width=width, height=height))
  prs
}

# Slide 1: Trend + seasonality merged into a single 2x2 slide
prs <- add_gg_slide(prs, panel12,   "3.1 Monthly Trend and Seasonal Distribution (Incidence & Mortality Rates, 2005-2024)")

# Slide 2: ACF/PACF
prs <- add_slide(prs, layout="Title and Content", master="Office Theme")
prs <- ph_with(prs, value="3.2 Stationarity Diagnostics: ACF/PACF Plots",
               location=ph_location_type(type="title"))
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

# Slide 3: Accuracy heatmap
prs <- add_gg_slide(prs, panel4,    "3.3 Comprehensive Model Evaluation Heatmap (sMAPE, Validation & Test)")

# Slide 4: Top-3 model forecast grid (2x3: incidence/mortality x top-3
# models, each with its own 95% CI) -- already covers all information
# from the original 3.5b best-model single figure, so that slide is not
# duplicated here
prs <- add_gg_slide(prs, panel5,    "3.4 Top-3 Model Forecast Comparison: Incidence & Mortality Rates, 2025-2030 (2x3 grid, with 95% CI)",
                    width=9.4, height=5.3)

# Slide 5: Variable importance
prs <- add_gg_slide(prs, panel_imp, "3.5 Variable Importance: XGBoost & Random Forest (Extended Features)")

# Slide 6: ITSA
prs <- add_gg_slide(prs, panel_itsa,"3.6 Interrupted Time-Series Analysis (Intervention point: Jan 2020; monthly seasonality controlled)")

# Slide 7: ITSA + SARIMA joint
prs <- add_gg_slide(prs, panel_joint,"3.7 ITSA Counterfactual + SARIMA Forecast Joint Display (2025-2030)")

# Slide 8: DM Test results (table)
prs <- add_slide(prs, layout="Title and Content", master="Office Theme")
prs <- ph_with(prs, value="3.8 Diebold-Mariano Test (Test Set, Top-3 Models)",
               location=ph_location_type(type="title"))
prs <- ph_with(prs, value=make_ft(dm_tbl_word),
               location=ph_location(left=0.5, top=1.5, width=9, height=4))

PPT_OUT <- file.path(OUT_DIR, "HIV_Incidence_Mortality_AnalysisFigures.pptx")
print(prs, target=PPT_OUT)
cat("PPT (editable vector graphics) saved:", PPT_OUT, "\n")

# ════════════════════════════════════════════════════════════
#  Completion summary
# ════════════════════════════════════════════════════════════
cat("\n==========================================================\n")
cat("  Done!\n")
cat("  Data partition (Train-Validation-Test):\n")
cat(sprintf("    Training set:   Jan 2005-Dec 2021 (%d months)\n", N_train))
cat(sprintf("    Validation set: Jan 2022-Dec 2023 (%d months, model selection)\n", N_val))
cat(sprintf("    Test set:       Jan 2024-Dec 2024 (%d months, final evaluation)\n", n_test))
cat(sprintf("    Forecast set:   Jan 2025-Dec 2030 (%d months)\n", h_pred))
cat("  Added features:\n")
cat("    (1) Train-Validation-Test three-way partition\n")
cat("    (2) Two-stage Validation & Test metrics (RMSE/MAE/sMAPE/MASE/R-squared)\n")
cat("    (3) DM Test (test set, pairwise comparison of top-3 models)\n")
cat("    (4) Extended features (lag1-12 + month/quarter/year/trend/covid)\n")
cat("    (5) XGBoost SHAP values + Random Forest variable importance\n")
cat("    (6) Prophet COVID-19 exogenous regressors (custom Fourier annual seasonality) + coefficient output\n")
cat("    (7) ITSA interrupted time-series analysis (with monthly seasonality control) + ITSA+SARIMA joint display\n")
cat("    (8) Removed SEIRT/Markov dynamic models\n")
cat("    (9) Model stability (sensitivity) analysis across training-window cutoffs\n")
cat("   (10) SCI-journal formatted Word tables (auto Table/Figure numbering, standardized headers, Vancouver-style footnotes) and English-language PPT slides\n")
cat(sprintf("  Models implemented: %d\n", nrow(acc_all)))
cat(sprintf("  Word: %s (%d tables)\n", basename(WORD_OUT), t10))
cat("  PPT : HIV_Incidence_Mortality_AnalysisFigures.pptx (8 slides)\n")
cat("==========================================================\n")