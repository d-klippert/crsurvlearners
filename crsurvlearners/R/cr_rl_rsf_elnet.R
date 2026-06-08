#' @title R-Learner with Random Survival Forest Risk Model and Elastic Net CATE Model
#' for CATE Estimation in Competing Risks Survival Settings with Binary Treatment
#'
#' @description This function trains the R-Learner with competing risks random survival forest
#' as risk model (fit via `randomForestSRC::rfsrc`) and elastic net CATE model based
#' on the implementation in `glmnet`. Kaplan-Meier
#' IPCW are used and propensity scores are estimated using the `learn_prop_oob` function.
#'
#' @param Z A data frame or matrix of numeric covariates to be included in the model.
#' @param W A factor (0 or 1) representing the treatment group.
#' @param time A numeric vector of event/censoring times.
#' @param event A numeric vector indicating the event status (0 for censoring, 1, 2, ... for the competing events).
#' @param t0 A numeric value specifying the time point of interest at which absolute risks are estimated.
#' @param cause A numeric value specifying the cause of interest (default is 1).
#' @param model.causes A list of causes (numeric) for which CATE models should be estimated.
#' @param cause.specific.splits A boolean indicating whether RSF splits should be made
#' w.r.t. the cause of interest (TRUE) or not (FALSE). Default is FALSE.
#' @param do.tune A boolean value specifying whether the parameters `mtry` and `nodesize`
#'                for the function `randomForestSRC::rfsrc` should be tuned (default is TRUE).
#' @param new.args.tune.rfsrc A list of additional arguments to pass to the `randomForestSRC::tune.rfsrc` function.
#' Only relevant if do.tune == TRUE.
#' @param new.args.rfsrc A list of additional arguments to pass to the `randomForestSRC::rfsrc` function.
#' @param new.args.elnet.model A list of additional arguments used for tuning the elastic net function
#' using the `mlr3` packages. If not specified differently in this input list, the following arguments are used:
#' list(tnr=mlr3tuning::tnr("random_search"), rsmp=mlr3::rsmp("cv", folds=5),
#'      msr=mlr3::msr("regr.mse"), trm=mlr3tuning::trm("evals", n_evals=100),
#'      ps=mlr3verse::ps(lambda = mlr3verse::p_dbl(-2, 2, trafo = function(x) 10^x),
#'                       alpha = mlr3verse::p_dbl(0, 1)
#'                       )
#'      )
#' @param n_oob_folds An integer value > 1 specifying the number of folds used
#' to estimate the propensity scores (default = 10).
#' @param new.args.prop.tuning A list of additional arguments to pass to tuning
#' of the propensity score model. For more information, see the `learn_prop_oob` function.
#' @param n_folds_IPCW An integer value > 1 specifying the number of folds used
#' to estimate the IPCW (default = 10).
#' @param ipcw.method A string, either "prodlim" (default) or "rsf", indicating whether IPCW
#'               should be estimated via the regular product limit estimator or via
#'               random survival forest (covariate-dependent).
#' @param new.args.ipcw.rfsrc Named list passed to the `learn_IPCW` function. Per default
#'               new.args.ipcw.rfsrc=list(do.tune = TRUE, new.args.tune.rfsrc = list(),
#'               new.args.rfsrc = list()) are used. This allows to specify parameters
#'               used within tuning or fitting the final random survival forests when
#'               `ipcw.method == rsf`.
#'
#' @return A named list of class `cr_rl_rsf_elnet` containing:
#' \item{elnet.models}{Named list of estimated CATE models w.r.t. the different causes.}
#' \item{data}{The data used in fitting the model as a data.frame.}
#' \item{covariates}{Names of covariates used in the model.}
#' \item{t0}{The time point for risk estimation.}
#' \item{tau.hats}{List of estimated CATEs at time t0 w.r.t. all causes.}
#' \item{tau.hat}{Estimated CATE at time t0 w.r.t. the cause of interest.}
#' \item{cause}{The cause of interest.}
#' \item{all.causes}{Numeric vector specifying all causes present.}
#' \item{model.causes}{The list of causes for which a CATE model was estimated.}
#' \item{W}{The treatments of the observations.}
#' \item{e}{The estimated propensity scores.}
#' \item{args.elnet.model}{The list of additional arguments passed to the `grf::causal_forest` function.}
#' \item{rfsrc.models.1}{A list of the risk models for treatment group 1.}
#' \item{rfsrc.models.0}{A list of the risk models for treatment group 0.}
#' \item{n_oob_folds}{The integer value > 1 specifying the number of folds used
#' to estimate the propensity scores.}
#' \item{N}{The number of training observations.}
#' \item{n_folds_IPCW}{Same as input `n_folds_IPCW`.}
#' \item{ipcw.method}{IPCW method being used.}
#' \item{args.ipcw.rfsrc}{List of arguments specified for IPCW estimation using rfsrc.}
#'
#' @examples
#' library(dplyr)
#' data(hd, package = "randomForestSRC")
#' hd <- hd %>%
#'   rename(event = status) %>%
#'   mutate(clinstg = factor(clinstg))
#' Z <- data.frame(age=hd$age, sex=hd$sex)
#' Z$sex <- recode(Z$sex, F=0, M=1)
#' W <- recode(hd$trtgiven, CMT = "0", RT = "1")
#' result <- cr_rl_rsf_rf(Z, W, hd$time, hd$event, t0=20, cause=1, n_oob_folds = 3)
#'
#' # Predicted CATEs on training data w.r.t. cause of interest
#' print(result$tau.hat)
#' @export
cr_rl_rsf_elnet <- function(Z, W, time, event, t0, cause = 1,
                         model.causes = list(), do.tune.RSF = TRUE,
                         cause.specific.splits = FALSE, new.args.tune.rfsrc = list(),
                         new.args.rfsrc = list(),
                         new.args.elnet.model = list(),
                         n_oob_folds = 10, new.args.prop.tuning = list(),
                         n_folds_IPCW = 10, ipcw.method = "prodlim",
                         new.args.ipcw.rfsrc = list()){
  if(!is.null(Z) && dim(Z)[2] > 1){
    covariates = names(Z)
    str_formula = paste("Surv(time, event) ~", paste(covariates, collapse=" + "))
    standard_formula = as.formula(str_formula)

    data_combined = data.frame(time = time, event = event, W = W, Z)
  }
  else{
    stop("At least 2 covariates required for glmnet!")
  }
  if(length(model.causes) == 0){
    model.causes = list(cause)
  } else{
    if(!(cause %in% model.causes)){
      model.causes = append(model.causes, cause)
    }
  }
  # Propensity score estimates
  e_folds = learn_prop_oob(Z=Z, W=W, n_oob_folds=n_oob_folds,
                             new.args.mlr.tuning=new.args.prop.tuning, invisible=TRUE)
  e = e_folds$e
  folds = e_folds$folds
  # IPCW estimates:
  args.ipcw.rfsrc = list(do.tune = TRUE,
                         new.args.tune.rfsrc = list(),
                         new.args.rfsrc = list())
  args.ipcw.rfsrc[names(new.args.ipcw.rfsrc)] = new.args.ipcw.rfsrc
  K = do.call(learn_IPCW,
              c(list(time = time, event = event, t0 = t0, n_folds_IPCW = n_folds_IPCW,
                     method = ipcw.method, Z = Z), args.ipcw.rfsrc)
  )
  # Estimate RSF models:
  N = length(W)
  if(is.null(folds)){
    folds = caret::createFolds(1:N, k = n_oob_folds, list = F)
  }
  # Estimate the risk in out-of-sample fashion
  mu0_oob = list()
  mu1_oob = list()
  rfsrc.models.0 = list()
  rfsrc.models.1 = list()
  causes = sort(unique(event[event > 0]))
  for(current_cause in causes){
    mu1_oob[[current_cause]] = numeric(N)
    mu0_oob[[current_cause]] = numeric(N)
  }
  for(i in 1:n_oob_folds){
    data1 <- data_combined[which(data_combined$W == 1 & folds != i),]
    data0 <- data_combined[which(data_combined$W == 0 & folds != i),]
    if(do.tune.RSF){
      args.tune.rfsrc.1 <- list(formula = standard_formula,
                                data = data1,
                                splitrule = "logrankCR",
                                nodesizeTry = unique(c(5, 10, 100, sample(15:95, size = 6), sample(105:150, 4))),
                                maxIter = 6
      )
      args.tune.rfsrc.0 <- list(formula = standard_formula,
                                data = data0,
                                splitrule = "logrankCR",
                                nodesizeTry = unique(c(5, 10, 100, sample(15:95, size = 6), sample(105:150, 4))),
                                maxIter = 6
      )
      if(cause.specific.splits){
        args.tune.rfsrc.1[["cause"]] = cause
        args.tune.rfsrc.0[["cause"]] = cause
      }
      args.tune.rfsrc.1[names(new.args.tune.rfsrc)] <- new.args.tune.rfsrc
      args.tune.rfsrc.0[names(new.args.tune.rfsrc)] <- new.args.tune.rfsrc

      tuning.results.rfsrc.1 = do.call(randomForestSRC::tune.rfsrc, args.tune.rfsrc.1)
      tuning.results.rfsrc.0 = do.call(randomForestSRC::tune.rfsrc, args.tune.rfsrc.0)

      nodesize.1 = tuning.results.rfsrc.1$optimal['nodesize']
      mtry.1 = tuning.results.rfsrc.1$optimal['mtry']
      nodesize.0 = tuning.results.rfsrc.0$optimal['nodesize']
      mtry.0 = tuning.results.rfsrc.0$optimal['mtry']
    }
    else{
      # this will lead to the respective default values in rfsrc
      nodesize.1 = NULL
      mtry.1 = NULL
      nodesize.0 = NULL
      mtry.0 = NULL
    }

    args.rfsrc.1 <- list(formula = standard_formula,
                         data = data1,
                         splitrule = "logrankCR",
                         nodesize = nodesize.1,
                         mtry = mtry.1,
                         ntree = 250
    )
    args.rfsrc.0 <- list(formula = standard_formula,
                         data = data0,
                         splitrule = "logrankCR",
                         nodesize = nodesize.0,
                         mtry = mtry.0,
                         ntree = 250
    )
    if(cause.specific.splits){
      args.rfsrc.1[["cause"]] = cause
      args.rfsrc.0[["cause"]] = cause
    }
    args.rfsrc.1[names(new.args.rfsrc)] <- new.args.rfsrc
    args.rfsrc.0[names(new.args.rfsrc)] <- new.args.rfsrc

    # Train the two models
    rfsrc.model.1 = do.call(randomForestSRC::rfsrc, args.rfsrc.1)
    rfsrc.model.0 = do.call(randomForestSRC::rfsrc, args.rfsrc.0)

    rfsrc.models.1[[i]] = rfsrc.model.1
    rfsrc.models.0[[i]] = rfsrc.model.0

    for(current_cause in causes){
      if(current_cause %in% model.causes){
        p1 = predict(rfsrc.model.1, newdata=data_combined[which(folds==i), , drop=FALSE])
        index1 = max(which(as.numeric(p1$time.interest <= t0) == 1))
        mu1_oob[[current_cause]][which(folds==i)] <- p1$cif[, index1, current_cause]
        p0 = predict(rfsrc.model.0, newdata=data_combined[which(folds==i), , drop=FALSE])
        index0 = max(which(as.numeric(p0$time.interest <= t0) == 1))
        mu0_oob[[current_cause]][which(folds==i)] <- p0$cif[, index0, current_cause]
      }
    }
  }
  # Determine complete observations:
  complete = which(time > t0 | ((time <= t0) & (event != 0)))
  W_complete = as.numeric(as.character(W[complete]))
  e_complete = e[complete]

  # Arguments for mlr3 elnet tuning
  args.mlr.tuning = list(tnr=mlr3tuning::tnr("random_search"), rsmp=mlr3::rsmp("cv", folds=5),
                         msr=mlr3::msr("regr.mse"), trm=mlr3tuning::trm("evals", n_evals=100),
                         ps=mlr3verse::ps(
                           lambda = mlr3verse::p_dbl(-2, 2, trafo = function(x) 10^x),
                           alpha = mlr3verse::p_dbl(0, 1)
                         ))
  args.mlr.tuning[names(new.args.elnet.model)] = new.args.elnet.model
  args.mlr.tuning$IPCW = K

  # Prevent tuning console output
  requireNamespace("lgr")
  logger = lgr::get_logger("mlr3")
  logger$set_threshold("warn")
  lgr::get_logger("bbotk")$set_threshold("warn")

  elnet.models = list()
  tau.hats = list()
  m_R = list()
  for(current_cause in causes){
    if(!(current_cause %in% model.causes)){
      tau.hats[[current_cause]] = numeric(0)
      elnet.models[[current_cause]] = NULL
      m_R[[current_cause]] = numeric(0)
    } else{
      # Compute M
      m_R[[current_cause]] <- e*mu1_oob[[current_cause]] + (1-e)*mu0_oob[[current_cause]]

      # Determine event indicator Y w.r.t. current cause
      Y = ifelse(time[complete] <= t0 & event[complete] == current_cause, 1, 0)

      # Tune Elnet model:
      DB_train = data_combined[complete, covariates, drop=FALSE]
      DB_train$CATE = (Y-m_R[[current_cause]][complete])/(W_complete-e_complete)
      DB_train$K = K[complete]
      task_elnet <- TaskRegr$new(id = "task_R", backend = DB_train, target = "CATE")
      task_elnet$set_col_roles("K", roles = "weight")
      learner_elnet <- lrn("regr.glmnet")
      tuner_elnet = args.mlr.tuning$tnr

      trm_elnet = args.mlr.tuning$trm
      msr_elnet = args.mlr.tuning$msr
      param_set_elnet = args.mlr.tuning$ps
      rsmp_elnet = args.mlr.tuning$rsmp

      inst_elnet <- mlr3tuning::TuningInstanceBatchSingleCrit$new(task = task_elnet, learner = learner_elnet,
                                                                  resampling = rsmp_elnet, measure =  msr_elnet,
                                                                  terminator =  trm_elnet, search_space = param_set_elnet,
                                                                  store_models = TRUE)
      invisible(tuner_elnet$optimize(inst_elnet))
      result_elnet <- inst_elnet$result_x_domain

      learner_elnet$param_set$values$lambda <- result_elnet$lambda
      learner_elnet$param_set$values$alpha <- result_elnet$alpha

      learner_elnet$train(task_elnet)
      elnet.models[[current_cause]] = learner_elnet

      # Predictions:
      tau.hats[[current_cause]] = learner_elnet$predict_newdata(newdata = data_combined[,covariates, drop=FALSE])$response
    }
  }

  result = list(elnet.models = elnet.models,
                data = data_combined,
                covariates = covariates,
                t0 = t0,
                tau.hats = tau.hats,
                tau.hat = tau.hats[[cause]],
                cause = cause,
                all.causes = causes,
                model.causes = model.causes,
                W = W,
                e = e,
                args.elnet.model = args.mlr.tuning,
                rfsrc.models.1 = rfsrc.models.1,
                rfsrc.models.0 = rfsrc.models.0,
                n_oob_folds = n_oob_folds,
                folds = folds,
                N = N,
                n_folds_IPCW = n_folds_IPCW,
                ipcw.method = ipcw.method,
                args.ipcw.rfsrc = args.ipcw.rfsrc
  )
  class(result) = "cr_rl_rsf_elnet"
  return(result)
}


#' @title Predict CATEs from cr_rl_cox_rf Model
#'
#' @description This function predicts the CATE based on the R-Learner with
#' competing risks random survival forest as risk model and elastic net CATE model.
#'
#' @param object A fitted `cr_rl_rsf_elnet` model object returned by the `cr_rl_rsf_elnet` function.
#' @param newdata A data frame containing new observations for which predictions are to be made.
#' It must include the covariate columns used in the model.
#' @param t0 A numeric value specifying the time point of interest.
#' If NULL, it defaults to the value stored in the model object.
#' @param cause A numeric value indicating the cause of interest for prediction.
#' If NULL, it defaults to the cause stored in the model object.
#' @param predict.model.causes A boolean value specifying whether predictions
#' should be made w.r.t. all causes that were modeled for the `cr_rl_rsf_elnet` object.
#'
#' @return A list containing:
#' \item{tau.hat}{Estimated CATE at time t0 w.r.t. the cause of interest.}
#' \item{tau.hats}{List of estimated CATEs at time t0 w.r.t. all causes.}
#'
#' @examples
#' library(dplyr)
#' data(hd, package = "randomForestSRC")
#' hd <- hd %>%
#'   rename(event = status) %>%
#'   mutate(clinstg = factor(clinstg))
#' Z <- data.frame(age=hd$age, sex=hd$sex)
#' Z$sex <- recode(Z$sex, F=0, M=1)
#' W <- recode(hd$trtgiven, CMT = "0", RT = "1")
#' result <- cr_rl_rsf_elnet(Z, W, hd$time, hd$event, t0=20, cause=1, model.causes=list(1,2), n_oob_folds = 3)
#'
#' new_data <- data.frame(
#' age = c(55, 60),
#' sex = c(0,1)
#' )
#' p = predict(result, newdata=new_data, cause=1, t0 = 15, predict.model.causes = FALSE)
#' @export
predict.cr_rl_rsf_elnet <- function(object, newdata = NULL, t0 = NULL, cause = NULL,
                                 predict.model.causes = TRUE){
  if(is.null(t0)){
    t0 = object$t0
  }
  if(is.null(cause)){
    cause = object$cause
  }
  if(!(cause %in% object$model.causes)){
    stop("cause was not modeled in the learner object")
  }
  if(predict.model.causes){
    model.causes = object$model.causes
  } else{
    model.causes = as.list(cause)
  }
  covariates = object$covariates

  if(t0 == object$t0){
    if(is.null(newdata)){ # no new prediction
      tau.hats = object$tau.hats
      tau.hat = tau.hats[[cause]]
    } else{ # Predictions for already trained models
      tau.hats = list()
      if (!all(covariates %in% colnames(newdata))) {
        stop("newdata must contain columns: ", paste(covariates, collapse = ", "))
      }
      elnet.models = object$elnet.models
      for(current_cause in object$all.causes){
        if(!(current_cause %in% model.causes)){
          tau.hats[[current_cause]] = numeric(0)
        } else{ # Use pretrained models:
          tau.hats[[current_cause]] = elnet.models[[current_cause]]$predict_newdata(newdata = newdata[,object$covariates, drop=FALSE])$response
        }
      }
      tau.hat = tau.hats[[cause]]
    }
  } else{ # t0 != object$t0 requires new models for all the causes
    if(is.null(newdata)){
      newdata = object$data
    } else{
      if (!all(covariates %in% colnames(newdata))) {
        stop("newdata must contain columns: ", paste(covariates, collapse = ", "))
      }
    }
    # Prevent tuning console output
    requireNamespace("lgr")
    logger = lgr::get_logger("mlr3")
    logger$set_threshold("warn")
    lgr::get_logger("bbotk")$set_threshold("warn")

    tau.hats = list()
    elnet.models = list()
    m_R = list()
    args.mlr.tuning = object$args.elnet.model
    time = object$data$time
    event = object$data$event
    folds = object$folds

    # Compute mu0_oob and mu1_oob:
    mu0_oob = list()
    mu1_oob = list()
    rfsrc.models.0 = object$rfsrc.models.0
    rfsrc.models.1 = object$rfsrc.models.1
    N = object$N
    for(current_cause in object$all.causes){
      mu1_oob[[current_cause]] = numeric(N)
      mu0_oob[[current_cause]] = numeric(N)
    }

    for(i in 1:object$n_oob_folds){
      data1 <- object$data[which(object$data$W == 1 & folds != i),]
      data0 <- object$data[which(object$data$W == 0 & folds != i),]

      rfsrc.model.1 = rfsrc.models.1[[i]]
      rfsrc.model.0 = rfsrc.models.0[[i]]


      for(current_cause in object$all.causes){
        if(current_cause %in% model.causes){
          p1 = predict(rfsrc.model.1, newdata=object$data[which(folds==i), , drop=FALSE])
          index1 = max(which(as.numeric(p1$time.interest <= t0) == 1))
          mu1_oob[[current_cause]][which(folds==i)] <- p1$cif[, index1, current_cause]
          p0 = predict(rfsrc.model.0, newdata=object$data[which(folds==i), , drop=FALSE])
          index0 = max(which(as.numeric(p0$time.interest <= t0) == 1))
          mu0_oob[[current_cause]][which(folds==i)] <- p0$cif[, index0, current_cause]
        }
      }
    }

    complete = which(time > t0 | ((time <= t0) & (event != 0)))
    W_complete = as.numeric(as.character(object$W[complete]))
    e_complete = object$e[complete]
    # new IPCW:
    K = do.call(learn_IPCW,
                c(list(time = time, event = event, t0 = t0, n_folds_IPCW = object$n_folds_IPCW,
                       method = object$ipcw.method, Z = object$data[, object$covariates, drop=FALSE]), object$args.ipcw.rfsrc)
    )
    args.mlr.tuning$IPCW = K

    for(current_cause in object$all.causes){
      if(!(current_cause %in% model.causes)){
        tau.hats[[current_cause]] = numeric(0)
        elnet.models[[current_cause]] = NULL
        m_R[[current_cause]] = numeric(0)
      } else{
        # Compute M
        m_R[[current_cause]] <- e_complete*mu1_oob[[current_cause]][complete] + (1-e_complete)*mu0_oob[[current_cause]][complete]

        # Determine event indicator Y w.r.t. current cause
        Y = ifelse(time[complete] <= t0 & event[complete] == current_cause, 1, 0)

        # Tune Elnet model:
        DB_train = object$data[complete, covariates, drop=FALSE]
        DB_train$CATE = (Y-m_R[[current_cause]])/(W_complete-e_complete)
        DB_train$K = args.mlr.tuning$IPCW[complete]
        task_elnet <- TaskRegr$new(id = "task_R", backend = DB_train, target = "CATE")
        task_elnet$set_col_roles("K", roles = "weight")
        learner_elnet <- lrn("regr.glmnet")
        tuner_elnet = args.mlr.tuning$tnr

        trm_elnet = args.mlr.tuning$trm
        msr_elnet = args.mlr.tuning$msr
        param_set_elnet = args.mlr.tuning$ps
        rsmp_elnet = args.mlr.tuning$rsmp

        inst_elnet <- mlr3tuning::TuningInstanceBatchSingleCrit$new(task = task_elnet, learner = learner_elnet,
                                                                    resampling = rsmp_elnet, measure =  msr_elnet,
                                                                    terminator =  trm_elnet, search_space = param_set_elnet,
                                                                    store_models = TRUE)
        invisible(tuner_elnet$optimize(inst_elnet))
        result_elnet <- inst_elnet$result_x_domain

        learner_elnet$param_set$values$lambda <- result_elnet$lambda
        learner_elnet$param_set$values$alpha <- result_elnet$alpha

        learner_elnet$train(task_elnet)
        elnet.models[[current_cause]] = learner_elnet

        # Predictions:
        tau.hats[[current_cause]] = learner_elnet$predict_newdata(newdata = newdata[,covariates, drop=FALSE])$response
      }
    }
    tau.hat = tau.hats[[cause]]
  }
  return(list(tau.hat=tau.hat, tau.hats=tau.hats))
}




