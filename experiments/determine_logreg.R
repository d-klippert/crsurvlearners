# Calculate AUC
# How good is the log reg at predicting in the covariate-dependent case?
library(pROC)

learn_prop_oob <- function(Z, W, n_oob_folds, new.args.mlr.tuning = list(), invisible=TRUE){
  if(n_oob_folds < 2){
    stop("At least 2 folds required!")
  }
  if(is.null(Z)){
    # constant predictions without covariates
    N = length(W)
    folds = caret::createFolds(1:N, k = n_oob_folds, list = F)
    e = numeric(N)
    W_num = as.numeric(as.character(W))
    for(i in 1:n_oob_folds){
      idx_i = which(folds == i)
      idx_train = which(folds != i)
      e[idx_i] = mean(W_num[idx_train])
    }
    return(list(e=e, folds=folds))
  }

  if(dim(Z)[2] == 1){
    df = data.frame(W=W, Z)
    N = length(df$W)
    folds = caret::createFolds(1:N, k = n_oob_folds, list = F)
    e = numeric(N)
    for(i in 1:n_oob_folds){
      idx_i = which(folds == i)
      idx_train = which(folds != i)

      task_e = mlr3::TaskClassif$new(id = "ps", backend = df[idx_train, , drop=FALSE], target = "W")
      learner_e = mlr3::lrn("classif.log_reg", predict_type = "prob")
      learner_e$train(task=task_e)

      # final propensity score estimates for the current fold
      e[idx_i] = learner_e$predict_newdata(df[idx_i,])$prob[,"1"]
    }
    return(list(e=e, folds=folds))
  }
  else{
    df = data.frame(W=W, Z)
    N = length(df$W)
    folds = caret::createFolds(1:N, k = n_oob_folds, list = F)
    e = numeric(N)

    # Specify tuning
    args.mlr.tuning = list(tnr=mlr3tuning::tnr("random_search"), rsmp=mlr3::rsmp("cv", folds=5),
                           msr=mlr3::msr("classif.logloss"), trm=mlr3tuning::trm("evals", n_evals=100),
                           ps=mlr3verse::ps(
                             lambda = mlr3verse::p_dbl(-2, 2, trafo = function(x) 10^x),
                             alpha = mlr3verse::p_dbl(0, 1)
                           ))
    args.mlr.tuning[names(new.args.mlr.tuning)] = new.args.mlr.tuning
    trm_e = args.mlr.tuning$trm
    msr_e = args.mlr.tuning$msr
    param_set_e = args.mlr.tuning$ps
    rsmp_e = args.mlr.tuning$rsmp

    # Estimating the propensity scores
    for(i in 1:n_oob_folds){
      idx_i = which(folds == i)
      idx_train = which(folds != i)
      task_e = mlr3::TaskClassif$new(id = "e", backend = df[idx_train,], target = "W")
      learner_e = mlr3::lrn("classif.glmnet", predict_type = "prob")
      tuner_e = args.mlr.tuning$tnr
      instance_e = mlr3tuning::TuningInstanceBatchSingleCrit$new(task = task_e,
                                                                 learner = learner_e,
                                                                 resampling = rsmp_e,
                                                                 measure = msr_e,
                                                                 terminator = trm_e,
                                                                 search_space = param_set_e,
                                                                 store_models = TRUE)
      if(invisible){
        requireNamespace("lgr")
        logger = lgr::get_logger("mlr3")
        logger$set_threshold("warn")
        lgr::get_logger("bbotk")$set_threshold("warn")
        invisible(tuner_e$optimize(instance_e))
      } else{
        tuner_e$optimize(instance_e)
      }
      result_e = instance_e$result_x_domain # save optimal parameters
      learner_e$param_set$values$alpha <- result_e$alpha
      learner_e$param_set$values$lambda <- result_e$lambda
      learner_e$train(task_e, row_ids = 1:length(idx_train))

      # final propensity score estimates for the current fold
      e[idx_i] = learner_e$predict_newdata(df[idx_i,])$prob[,"1"]
    }
    return(list(e=e, folds=folds))
  }
}


simulate_auc <- function(n=5000, p=25, scale=0.5,
                         beta_linear=0, beta_abs=6, beta_inter=4, beta_ind=4, beta_quad=3,
                         seed=5) {
  if (!is.null(seed)) set.seed(seed)
  Z <- matrix(rnorm(n * p), nrow = n, ncol = p)
  z1 <- Z[,1]; z2 <- Z[,2]; z3 <- Z[,3]; z4 <- Z[,4]; z5 <- Z[,5]; z6 <- Z[,6]
  offset <- 0
  eta <- offset + beta_linear * (z1) +
    beta_abs * ((abs(z5) > qnorm(0.75))) + #(abs(z1) > qnorm(0.75))) + # qnorm(0.75) = 0.6744898
    beta_inter * (z2 * z3) +
    beta_ind * ((z4 > 0) - 1) +
    beta_quad * (z5^2 - 1)
  eta <- scale * eta
  p_treat <- 1 / (1 + exp(-eta))
  hist(p_treat, breaks=30)
  W <- rbinom(n, 1, p_treat)
  preds = learn_prop_oob(Z, as.factor(W), n_oob_folds = 10)$e
  rocobj <- roc(W, preds, quiet=TRUE)
  print(as.numeric(auc(rocobj)))
  MAE_true  <- mean(abs(preds - p_treat))
  print(MAE_true)
}

simulate_auc()

# [1] 0.5884527 - AUC
# [1] 0.3686426 - MAE

