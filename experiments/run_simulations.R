library("crsurvlearners")

disable_multithreading <- function() {
  # Disable OpenMP threading (C/C++ level)
  Sys.setenv(
    RF_CORES = "1",
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    NUMEXPR_NUM_THREADS = "1",
    RCPP_PARALLEL_NUM_THREADS = "1"
  )

  # Disable randomForestSRC internal parallelization
  options(rf.cores = 1L)

  # Disable R-side parallelization
  options(mc.cores = 1L)

  invisible(NULL)
}

disable_multithreading()


# Censoring distribution is a Weibull with shape 1, i.e. we have a constant hazard
# throughout all experiments.

# Specify the experiment number for the simulations
number = as.integer(Sys.getenv("PBS_ARRAYID"))

# Ensure reproducibility. If the environmental
# variable is not set, the seed_number equals 0.

# Run this script for PBS_ARRAYID = 1-3300
# Numbers 1-100 refer to identifier 1, 101-200 to identifier 2, ...
seed_coeff = ifelse(is.na(number), 0, number)
set.seed(seed_coeff)

identifier = ((number-1) %/% 100) + 1
repnr = ((number-1) %% 100) + 1

# Full Design of Experiments:
t0 = 1.2 # 0.2
Y.max = 12 # 2
n_train = 5000 # 5k
n_test = 5000 # 5k
n_true_CATE = 10000 # 10k
forest_size = 250 # 250

base_grid = data.frame(type_R = c(rep('linear', 3), rep('nonlinear', 6)),
                       type_tau = c(rep('linear', 6), rep('nonlinear', 3)),
                       p_R = rep(c(1, 25, 25), 3),
                       p_tau = rep(c(1, 1, 25), 3), p = 25,
                       theta = 0.5, gamma_1 = 0.5, e = 0.5,
                       c_scale = 0.1, c_shape = 1, t0 = t0, n_true_CATE = n_true_CATE,
                       n_test = n_test, Y.max = Y.max,
                       log_reg_offset = 0, n_train = n_train,
                       p_bin=0, pctgs_bin="0")

df = data.frame(type_R = c(rep('linear', 2), rep('nonlinear', 4)),
                type_tau = c(rep('linear', 4), rep('nonlinear', 2)),
                p_R = 25, p_tau = 1, p = 25, theta = 0.5, gamma_1 = 0.5, e = 0.5,
                c_scale = 0.1, c_shape = 1, t0 = t0, n_true_CATE = n_true_CATE,
                n_test = n_test, Y.max = Y.max,
                log_reg_offset = 0, n_train = n_train,
                p_bin=0, pctgs_bin="0")

grid = rbind(base_grid, df, df, df, df)

grid[10:15,]$theta = c(1, 2, 1, 2, 1, 2) * 1/3
grid[16:21,]$gamma_1 = c(0, 1, 0, 1, 0, 1)
grid[22:27,]$e = rep(c(0.08, 'logreg'))
grid[28:33,]$c_scale = rep(c(0.3, 1))

# Extract current experiment setting:
g = grid[identifier, ]

# Generate training and test data base
DB_train = generate_data(g, train = T)

DB_test = generate_data(g, train = F, true_CATE = T)

# Considered meta-learners
meta_learners = c("SC_", "SS_", "SC_*",
                  "TC_", "TS_", "TC_*",
                  "XCE", "XCR", "XSE", "XSR", "XCE*", "XCR*",
                  "DCE", "DCR", "DSE", "DSR", "DCE*", "DCR*",
                  "RCE", "RCR", "RSE", "RSR", "RCE*", "RCR*",
                  "M_E", "M_R"
)

n_ml = length(meta_learners)

# Data frame to store statistics and results
results = data.frame("learner_name" = meta_learners,
                     # placeholders for evaluation metrics:
                     "Kendalls_tau" = numeric(n_ml),
                     "RMSE" = numeric(n_ml),
                     "RRMSE" = numeric(n_ml),
                     "MAE" = numeric(n_ml),
                     # standard deviation of true CATEs (test data):
                     "SD_true_CATE" = sd(DB_test$true_CATE),
                     # experiment configuration
                     "configuration" = identifier,
                     # relative frequencies of values in the training data:
                     "Y_0" = length(which(DB_train$Y == 0))/g$n_train,
                     "Y_1" = length(which(DB_train$Y == 1))/g$n_train,
                     "Y_NA" = length(which(is.na(DB_train$Y)))/g$n_train,
                     "event_0" = mean(DB_train$event == 0),
                     "event_1" = mean(DB_train$event == 1),
                     "event_2"= mean(DB_train$event == 2),
                     "W_0" = 1-mean(as.numeric(as.character(DB_train$W))),
                     "W_1" = mean(as.numeric(as.character(DB_train$W))),
                     # experiment iteration ID
                     "run" = seed_coeff,
                     "n_outside_bounds" = 0)

update_results = function(lrn_name, results, preds, gts){
  results$n_outside_bounds[which(results$learner_name == lrn_name)] = sum(preds > 1 | preds < -1)
  Bias = -preds+gts
  RMSE = sqrt(mean(Bias^2))
  results$MAE[which(results$learner_name == lrn_name)] = mean(abs(Bias))
  results$RMSE[which(results$learner_name == lrn_name)] = RMSE
  results$RRMSE[which(results$learner_name == lrn_name)] = RMSE/results$SD_true_CATE[1]
  results$Kendalls_tau[which(results$learner_name == lrn_name)] = cor(preds, gts,
                                                                      method = "kendall")
  print(lrn_name)
  return(results)
}

covs = c("z1","z2","z3","z4","z5","z6","z7","z8","z9","z10","z11","z12",
         "z13","z14","z15","z16","z17","z18","z19","z20","z21","z22",
         "z23","z24","z25")
gts = DB_test$true_CATE

# S-Learners:

## SC_:
model = cr_sl_cox(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                  event=DB_train$event, t0=t0, cause=1,
                  new.args.CSC=list(ties = "breslow"))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("SC_", results, preds, gts)


## SC_*:
model = cr_sl_coxlasso(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                       event=DB_train$event, t0=t0, cause=1)
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("SC_*", results, preds, gts)

## SS_:
model = cr_sl_rsf(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                  event=DB_train$event, t0=t0, do.tune=TRUE, cause=1,
                  cause.specific.splits = FALSE,
                  new.args.tune.rfsrc = list(ntime=750),
                  new.args.rfsrc = list(ntime=750, ntree=forest_size))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("SS_", results, preds, gts)

rm(model, preds)
gc()
# T-Learners:

## TC_:
model = cr_tl_cox(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                  event=DB_train$event, t0=t0, cause=1,
                  new.args.CSC=list(ties = "breslow"))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("TC_", results, preds, gts)

## TC_*:
model = cr_tl_coxlasso(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                       event=DB_train$event, t0=t0, cause=1)
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("TC_*", results, preds, gts)

## TS_:
model = cr_tl_rsf(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                  event=DB_train$event, t0=t0, do.tune=TRUE, cause=1,
                  cause.specific.splits = FALSE,
                  new.args.tune.rfsrc = list(ntime=750),
                  new.args.rfsrc = list(ntime=750, ntree=forest_size))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("TS_", results, preds, gts)

rm(model, preds)
gc()

# X-Learners:

## XCE
model = cr_xl_cox_elnet(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                        event=DB_train$event, t0=t0, cause = 1,
                        new.args.CSC=list(ties = "breslow"),
                        n_folds_IPCW = 10)
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("XCE", results, preds, gts)
rm(model, preds)
gc()

## XCR
model = cr_xl_cox_rf(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                     event=DB_train$event, t0=t0, cause = 1,
                     new.args.CSC=list(ties = "breslow"),
                     n_folds_IPCW = 10,
                     new.args.grf.model=list(num.trees=forest_size, num.threads=1))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("XCR", results, preds, gts)
rm(model, preds)
gc()

## XCE*
model = cr_xl_coxlasso_elnet(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                             event=DB_train$event, t0=t0, cause = 1,
                             n_folds_IPCW = 10)
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("XCE*", results, preds, gts)
rm(model, preds)
gc()

## XCR*
model = cr_xl_coxlasso_rf(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                          event=DB_train$event, t0=t0, cause = 1,
                          n_folds_IPCW = 10,
                          new.args.grf.model=list(num.trees=forest_size, num.threads=1))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("XCR*", results, preds, gts)
rm(model, preds)
gc()

## XSE
model = cr_xl_rsf_elnet(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                        event=DB_train$event, t0=t0, cause = 1,
                        cause.specific.splits = FALSE,
                        new.args.tune.rfsrc = list(ntime=750),
                        new.args.rfsrc = list(ntime=750, ntree=forest_size),
                        n_folds_IPCW = 10)
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("XSE", results, preds, gts)
rm(model, preds)
gc()

## XSR
model = cr_xl_rsf_rf(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                     event=DB_train$event, t0=t0, cause = 1,
                     cause.specific.splits = FALSE,
                     new.args.tune.rfsrc = list(ntime=750),
                     new.args.rfsrc = list(ntime=750, ntree=forest_size),
                     n_folds_IPCW = 10,
                     new.args.grf.model=list(num.trees=forest_size, num.threads=1))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("XSR", results, preds, gts)
rm(model, preds)
gc()

# DR-Learners:

## DCE
model = cr_drl_cox_elnet(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                         event=DB_train$event, t0=t0, cause = 1,
                         new.args.CSC=list(ties = "breslow"),
                         n_folds_IPCW = 10)
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("DCE", results, preds, gts)
rm(model, preds)
gc()

## DCR
model = cr_drl_cox_rf(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                      event=DB_train$event, t0=t0, cause = 1,
                      new.args.CSC=list(ties = "breslow"),
                      n_folds_IPCW = 10,
                      new.args.grf.model=list(num.trees=forest_size, num.threads=1))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("DCR", results, preds, gts)
rm(model, preds)
gc()

## DCE*
model = cr_drl_coxlasso_elnet(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                              event=DB_train$event, t0=t0, cause = 1,
                              n_folds_IPCW = 10)
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("DCE*", results, preds, gts)
rm(model, preds)
gc()

## DCR*
model = cr_drl_coxlasso_rf(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                           event=DB_train$event, t0=t0, cause = 1,
                           n_folds_IPCW = 10,
                           new.args.grf.model=list(num.trees=forest_size, num.threads=1))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("DCR*", results, preds, gts)
rm(model, preds)
gc()

## DSE
model = cr_drl_rsf_elnet(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                         event=DB_train$event, t0=t0, cause = 1,
                         cause.specific.splits = FALSE,
                         new.args.tune.rfsrc = list(ntime=750),
                         new.args.rfsrc = list(ntime=750, ntree=forest_size),
                         n_folds_IPCW = 10)
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("DSE", results, preds, gts)
rm(model, preds)
gc()

## DSR
model = cr_drl_rsf_rf(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                      event=DB_train$event, t0=t0, cause = 1,
                      cause.specific.splits = FALSE,
                      new.args.tune.rfsrc = list(ntime=750),
                      new.args.rfsrc = list(ntime=750, ntree=forest_size),
                      n_folds_IPCW = 10,
                      new.args.grf.model=list(num.trees=forest_size, num.threads=1))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("DSR", results, preds, gts)
rm(model, preds)
gc()

# R-Learners:

## RCE
model = cr_rl_cox_elnet(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                        event=DB_train$event, t0=t0, cause = 1,
                        new.args.CSC=list(ties = "breslow"),
                        n_oob_folds = 10, n_folds_IPCW = 10)
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("RCE", results, preds, gts)
rm(model, preds)
gc()

## RCR
model = cr_rl_cox_rf(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                     event=DB_train$event, t0=t0, cause = 1,
                     new.args.CSC=list(ties = "breslow"),
                     n_oob_folds = 10, n_folds_IPCW = 10,
                     new.args.grf.model=list(num.trees=forest_size, num.threads=1))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("RCR", results, preds, gts)
rm(model, preds)
gc()

## RCE*
model = cr_rl_coxlasso_elnet(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                             event=DB_train$event, t0=t0, cause = 1,
                             n_oob_folds = 10, n_folds_IPCW = 10)
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("RCE*", results, preds, gts)
rm(model, preds)
gc()

## RCR*
model = cr_rl_coxlasso_rf(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                          event=DB_train$event, t0=t0, cause = 1,
                          n_oob_folds = 10, n_folds_IPCW = 10,
                          new.args.grf.model=list(num.trees=forest_size, num.threads=1))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("RCR*", results, preds, gts)
rm(model, preds)
gc()

## RSE
model = cr_rl_rsf_elnet(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                        event=DB_train$event, t0=t0, cause = 1,
                        cause.specific.splits = FALSE,
                        new.args.tune.rfsrc = list(ntime=750),
                        new.args.rfsrc = list(ntime=750, ntree=forest_size),
                        n_oob_folds = 10, n_folds_IPCW = 10)
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("RSE", results, preds, gts)
rm(model, preds)
gc()

## RSR
model = cr_rl_rsf_rf(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                     event=DB_train$event, t0=t0, cause = 1,
                     cause.specific.splits = FALSE,
                     new.args.tune.rfsrc = list(ntime=750),
                     new.args.rfsrc = list(ntime=750, ntree=forest_size),
                     n_oob_folds = 10, n_folds_IPCW = 10,
                     new.args.grf.model=list(num.trees=forest_size, num.threads=1))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("RSR", results, preds, gts)
rm(model, preds)
gc()

# M-Learners

## M_E
model = cr_ml_elnet(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                    event=DB_train$event, t0=t0, cause = 1,
                    n_oob_folds = 10, n_folds_IPCW = 10)
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("M_E", results, preds, gts)
rm(model, preds)
gc()

## M_R
model = cr_ml_rf(Z=DB_train[,covs], W=DB_train$W, time=DB_train$time,
                 event=DB_train$event, t0=t0, cause = 1,
                 n_oob_folds = 10, n_folds_IPCW = 10,
                 new.args.grf.model=list(num.trees=forest_size, num.threads=1))
preds = predict(model, newdata=DB_test)$tau.hat
results = update_results("M_R", results, preds, gts)
rm(model, preds)
gc()


# Save results:
# A subfolder for every row of the grid:
folder_path <- paste0("simresults/simu", as.character(identifier))
if (!dir.exists(folder_path)) {
  dir.create(folder_path, recursive = TRUE)
}
file_name <- paste0(folder_path, "/exp_", as.character(identifier), "_", repnr, ".RData")

save(results, file = file_name)




