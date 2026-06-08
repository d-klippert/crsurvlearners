#' Modified Cause-Specific Cox Function
#'
#' This function constructs cause-specific Cox models. It is a modified version
#' of the function `CSC()` of the riskRegression R-package, which allows for
#' cause-specific init(ial) coefficient values. Only fitter = "coxph" can be used.
#'
#' @param formula A formula object as in the original `CSC()` function.
#' @param data A data frame as in the original `CSC()` function.
#' @param cause The cause of interest as in the original `CSC()` function.
#' @param surv.type Either "hazard" (the default) or "survival"
#'                  as in the original `CSC()` function.
#' @param fitter Routine to fit the Cox regression models as in the original
#'               `CSC()` function.
#' @param init Optional list of initial coefficient values for each cause submitted
#'             to the fitting algorithm.
#' @param ... Additional arguments passed to the fitting function.
#'
#' @return A list containing (adapted from the original `CSC()` function):
#' \item{call}{The matched call for this function.}
#' \item{models}{A list of fitted Cox models for each cause.}
#' \item{response}{The event history response.}
#' \item{eventTimes}{The sorted (unique) event times.}
#' \item{surv.type}{The value of surv.type.}
#' \item{fitter}{The fitting method used for modeling.}
#' \item{theCause}{The cause of interest.}
#' \item{causes}{The other causes.}
#'
#' @references
#' Gerds T, Ohlendorff J, Ozenne B (2023). _riskRegression: Risk Regression Models and Prediction Scores for
#'   Survival Analysis with Competing Risks_. R package version 2023.12.21,
#'   <https://CRAN.R-project.org/package=riskRegression>.
#'
#' Gerds T, Kattan M (2021). _Medical Risk Prediction Models: With Ties to Machine Learning (1st ed.)_.
#'   Chapman and Hall/CRC. doi:10.1201/9781138384484 <https://doi.org/10.1201/9781138384484>.
myCSC <- function (formula, data, cause, surv.type = "hazard", fitter = "coxph", init = NULL,
                   ...)
{
  fitter <- match.arg(fitter, c("coxph", "cph", "phreg"))
  surv.type <- match.arg(surv.type, c("hazard", "survival"))
  if (inherits(x = formula, what = "formula"))
    formula <- list(formula)
  call <- match.call()
  Rform <- update(formula[[1]], ".~1")
  response <- eval(Rform[[2]], envir = data)
  if (any(is.na(response)))
    stop("Event history response may not contain missing values")
  time <- response[, "time"]
  status <- response[, "status"]
  event <- prodlim::getEvent(response)
  if ("entry" %in% colnames(response))
    entry <- response[, "entry"]
  else {
    if (fitter == "phreg") {
      entry <- 0
    }
    else {
      entry <- NULL
    }
  }
  if (any(entry > time))
    stop("entry > time detected. Entry time into the study must be strictly greater than outcome time.")
  if (any((this <- match(all.vars(Rform), names(data), nomatch = 0)) >
          0)) {
    if (data.table::is.data.table(data))
      data <- data[, -this, with = FALSE]
    else data <- data[, -this]
  }
  eventTimes <- unique(sort(as.numeric(time[status != 0])))
  causes <- prodlim::getStates(response)
  if (surv.type == "hazard")
    NC <- length(causes)
  else NC <- 2
  if (length(formula) != NC[1] && length(formula) > 1)
    stop("Wrong number of formulae. Should be one for each cause ",
         NC, ".")
  if (length(formula) == 1) {
    formula <- lapply(1:NC, function(x) formula[[1]])
  }
  if (missing(cause)) {
    theCause <- causes[1]
  }
  else {
    if ((foundCause <- match(as.character(cause), causes,
                             nomatch = 0)) == 0)
      stop(paste0("Cannot find all requested cause(s) ...\n\n",
                  "Requested cause(s): ", paste0(cause, collapse = ", "),
                  "\n Available causes: ", paste(causes, collapse = ", "),
                  "\n"))
    else {
      theCause <- causes[foundCause]
    }
  }
  otherCauses <- causes[-match(theCause, causes)]
  if (surv.type == "hazard") {
    nmodels <- NC
  }
  else {
    nmodels <- 2
  }
  CoxModels <- lapply(1:nmodels, function(x) {
    if (surv.type == "hazard") {
      if (x == 1)
        causeX <- theCause
      else causeX <- otherCauses[x - 1]
    }
    else {
      causeX <- theCause
    }
    if (surv.type == "hazard") {
      statusX <- as.numeric(event == causeX)
    }
    else {
      if (x == 1) {
        statusX <- 1 * (event == causeX)
      }
      else {
        statusX <- response[, "status"]
      }
    }
    if (is.null(entry))
      workData <- data.frame(time = time, status = statusX)
    else workData <- data.frame(time = time, status = statusX,
                                entry = entry)
    if (any(this <- match(names(data), names(workData), nomatch = 0) >
            0)) {
      warning(paste("Variables named", paste(names(data)[this],
                                             collapse = ", "), "in data will be ignored."))
      if (is.data.table(data))
        data <- data[, -this, with = FALSE]
      else data <- data[, -this, drop = FALSE]
    }
    workData <- cbind(workData, data)
    if (is.null(entry))
      survresponse <- "survival::Surv(time, status)"
    else survresponse <- "survival::Surv(entry, time, status)"
    allvars <- all.vars(formula[[x]])
    if (any(grepl("^\\.$", allvars))) {
      formulaXX <- as.formula(paste0(survresponse, "~."))
    }
    else {
      formulaXX <- update(formula[[x]], paste0(survresponse,
                                               "~."))
    }
    args <- list(formulaXX, data = workData)
    # changed the following part of the code from riskRegression package,
    # s.t. a list of init(ial) values is possible, one for each cause
    # Also added survival:: to coxph for fct call
    extra.args <- list(...)
    if (!is.null(init) && length(init) == nmodels) {
      init_coef <- init[[x]]
      if (fitter == "coxph") {
        fit <- do.call(survival::coxph, c(args, list(x = TRUE, y = TRUE, init = init_coef), extra.args))
      } else if (fitter == "cph") {
        fit <- do.call("cph", c(args, list(surv = TRUE, x = TRUE, y = TRUE, init = init_coef), extra.args))
      } else if (fitter == "phreg") {
        fit <- do.call("phreg", c(args, list(init = init_coef), extra.args))
      }
    } else {
      if (fitter == "coxph") {
        fit <- do.call(survival::coxph, c(args, list(x = TRUE, y = TRUE), extra.args))
      } else if (fitter == "cph") {
        fit <- do.call("cph", c(args, list(surv = TRUE, x = TRUE, y = TRUE), extra.args))
      } else if (fitter == "phreg") {
        fit <- do.call("phreg", c(args, extra.args))
      }
    }
    fit$call$formula <- formulaXX
    fit$call$data <- workData
    fit
  })
  if (surv.type == "hazard") {
    names(CoxModels) <- paste("Cause", c(theCause, otherCauses))
  }
  else {
    names(CoxModels) <- c(paste("Cause", theCause), "OverallSurvival")
  }
  out <- list(call = call, models = CoxModels, response = response,
              eventTimes = eventTimes, surv.type = surv.type, fitter = fitter,
              theCause = theCause, causes = c(theCause, otherCauses))
  class(out) <- "CauseSpecificCox"
  out
}


#' Compute Out-Of-Sample Propensity Score Estimates
#'
#' This function estimates a model and computes predictions for the propensity score P(W=1|Z)
#' by fitting a logistic regression to the data. In case of at least two covariates,
#' the models are trained using the `mlr3` and `glmnet` package to fit a logistic
#' regression with Elastic Net penalty. In case of one covariate, a standard
#' logistic regressions are estimated instead, whereas in case of 0 covariates,
#' the share of treatment 1 observations is estimated.
#'
#' @param Z A data frame or matrix of numeric covariates to be included in the model.
#' @param W A factor (0 or 1) representing the treatment group.
#' @param new.args.mlr.tuning A list of additional arguments for the `mlr3` tuning.
#'        If not specified differently in this input list, the following arguments are used:
#'        list(tnr=mlr3tuning::tnr("random_search"), rsmp=mlr3::rsmp("cv", folds=5),
#'          msr=mlr3::msr("classif.logloss"), trm=mlr3tuning::trm("evals", n_evals=100),
#'          ps=mlr3verse::ps(
#'              lambda = mlr3verse::p_dbl(-2, 2, trafo = function(x) 10^x),
#'              alpha = mlr3verse::p_dbl(0, 1)
#'          ))
#' @param invisible A boolean to specify whether tuning information from `mlr3`
#'  should be printed on console, which is the case for invisible=FALSE (default is TRUE).
#'
#' @return A named list of length 2 with `e` being the numeric vector of propensity score
#' estimates for each observation and `learner` corresponding to the model.
#'
#' @examples
#' library(dplyr)
#' data(hd, package = "randomForestSRC")
#' hd <- hd %>%
#'  rename(event = status) %>%
#'  mutate(clinstg = factor(clinstg))
#' Z <- data.frame(age=hd$age, sex=hd$sex)
#' Z$sex <- recode(Z$sex, F=0, M=1)
#' W <- recode(hd$trtgiven, CMT = "0", RT = "1")
#' learn_prop(Z, W)
learn_prop <- function(Z, W, new.args.mlr.tuning = list(), invisible=TRUE){
  if(is.null(Z)){
    # constant predictions without covariates
    N = length(W)
    W_num = as.numeric(as.character(W))
    e = rep(mean(W_num), N)
    return(list(learner = NULL, e = e))
  }

  df = data.frame(W=W, Z)
  N = length(df$W)

  if(dim(Z)[2] == 1){
    task_e = mlr3::TaskClassif$new(id = "ps", backend = df, target = "W")
    learner_e = mlr3::lrn("classif.log_reg", predict_type = "prob")
    learner_e$train(task=task_e)
    return(list(learner = learner_e, e = learner_e$predict_newdata(df)$prob[,"1"]))
  } else{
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

    task_e = mlr3::TaskClassif$new(id = "e", backend = df, target = "W")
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
    learner_e$train(task_e)
    return(list(learner = learner_e, e = learner_e$predict_newdata(df)$prob[,"1"]))
  }
}

#' Compute Out-Of-Sample Propensity Score Estimates
#'
#' This function computes out-of-sample predictions the propensity score P(W=1|Z)
#' by fitting a logistic regression to the data. In case of at least two covariates,
#' the models are trained using the `mlr3` and `glmnet` package to fit a logistic
#' regression with Elastic Net penalty. In case of one covariate, a standard
#' logistic regressions are estimated instead, whereas in case of 0 covariates,
#' the share of treatment 1 observations is estimated.
#'
#' @param Z A data frame or matrix of numeric covariates to be included in the model.
#' @param W A factor (0 or 1) representing the treatment group.
#' @param n_oob_folds An integer > 1 specifying the number of folds for cross-validation..
#' @param new.args.mlr.tuning A list of additional arguments for the `mlr3` tuning.
#'        If not specified differently in this input list, the following arguments are used:
#'        list(tnr=mlr3tuning::tnr("random_search"), rsmp=mlr3::rsmp("cv", folds=5),
#'          msr=mlr3::msr("classif.logloss"), trm=mlr3tuning::trm("evals", n_evals=100),
#'          ps=mlr3verse::ps(
#'              lambda = mlr3verse::p_dbl(-2, 2, trafo = function(x) 10^x),
#'              alpha = mlr3verse::p_dbl(0, 1)
#'          ))
#' @param invisible A boolean to specify whether tuning information from `mlr3`
#'  should be printed on console, which is the case for invisible=FALSE (default is TRUE).
#'
#' @return A named list of length 2 with `e` being the numeric vector of propensity score
#' estimates for each observation and `folds` corresponding to the folds
#' used for computation.
#'
#' @examples
#' library(dplyr)
#' data(hd, package = "randomForestSRC")
#' hd <- hd %>%
#'  rename(event = status) %>%
#'  mutate(clinstg = factor(clinstg))
#' Z <- data.frame(age=hd$age, sex=hd$sex)
#' Z$sex <- recode(Z$sex, F=0, M=1)
#' W <- recode(hd$trtgiven, CMT = "0", RT = "1")
#' learn_prop_oob(Z, W, n_oob_folds=2)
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


#' Compute Out-Of-Sample Inverse Probability Censoring Weights (IPCW)
#'
#' This function computes inverse probability censoring weights (IPCW).
#' It utilizes the `prodlim` package to fit Kaplan-Meier estimates or the `rfsrc`
#' package to fit
#' The estimates are computed
#' via k-fold CV such that each observation's corresponding estimate was not
#' part of the respective training data.
#'
#' @param time A numeric vector of event/censoring times.
#' @param event A numeric vector indicating events (1, 2, ...) and censoring (0).
#' @param t0 A numeric value representing the time point of interest at which to evaluate
#'            the IPCW.
#' @param n_folds_IPCW An integer > 1 specifying the number of folds for cross-validation
#'                     (default is 10).
#' @param method A string, either "prodlim" (default) or "rsf", indicating whether IPCW
#'               should be estimated via the regular product limit estimator or via
#'               random survival forest (covariate-dependent).
#' @param Z A data frame or matrix of numeric covariates to be included in the model,
#'          only relevant when `method == "rsf"`.
#' @param do.tune A boolean value specifying whether the parameters `mtry` and `nodesize`
#'                for the function `randomForestSRC::rfsrc` should be tuned (default TRUE).
#'                Only relevant when `method == "rsf"`.
#' @param new.args.tune.rfsrc A list of additional arguments to pass to the
#'                            `randomForestSRC::tune.rfsrc` function.
#'                            Only relevant when `do.tune == TRUE`.
#' @param new.args.rfsrc A list of additional arguments to pass to the `randomForestSRC::rfsrc` function.
#'                      Only relevant when `method == "rsf"`.
#'
#' @return A numeric vector of IPCW values corresponding to each observation in `time`.
#'
#' @examples
#' # Example usage:
#' set.seed(123)
#' time <- rexp(100, rate = 1)
#' event <- sample(0:2, 100, replace = TRUE)
#' t0 <- 5
#' ipc_weights <- learn_IPCW(time, event, t0)
#'
#' @export
learn_IPCW <- function(time, event, t0, n_folds_IPCW=10,
                       method="prodlim", Z=NULL,
                       do.tune = TRUE,
                       new.args.tune.rfsrc = list(),
                       new.args.rfsrc = list()){
  method = match.arg(method, choices=c("prodlim", "rsf"))
  N = length(time)
  K = numeric(N)
  folds = caret::createFolds(1:N, k=n_folds_IPCW, list=F)
  df = data.frame(time=time, event=event)
  df$censored = as.numeric(df$event == 0)

  if(method == "prodlim"){
    for(j in 1:n_folds_IPCW){
      # current test fold
      idx_j = which(folds == j)
      # fit product limit estimator
      pl = prodlim::prodlim(prodlim::Hist(time,censored)~1,data=df[-idx_j,])
      # compute IPCW
      K[idx_j] = 1/pmax(predict(pl, pmin(t0, df$time[idx_j]), level.chaos=2), 1e-5)
    }
  } else if(method == "rsf"){
    if(!is.null(Z)){
      covariates = names(Z)
      str_formula = paste("Surv(time, event) ~", paste(covariates, collapse=" + "))
      standard_formula = as.formula(str_formula)
      data_combined = data.frame(time = time, event = df$censored, Z)
    }
    else{
      stop("at least one covariate in Z required for rsf") # due to rfsrc
    }

    for(j in 1:n_folds_IPCW){
      # current test fold
      idx_j = which(folds == j)
      # tune rsf
      if(do.tune){
        args.tune.rfsrc <- list(formula = standard_formula,
                                data = data_combined,
                                splitrule = "logrank",
                                nodesizeTry = unique(c(5, 10, 100,
                                                       sample(15:95, size = 6),
                                                       sample(105:150, 4))),
                                maxIter = 6
        )
        args.tune.rfsrc[names(new.args.tune.rfsrc)] <- new.args.tune.rfsrc
        args.tune.rfsrc$data = args.tune.rfsrc$data[-idx_j,]

        tuning.results.rfsrc = do.call(randomForestSRC::tune.rfsrc, args.tune.rfsrc)

        nodesize = tuning.results.rfsrc$optimal['nodesize']
        mtry = tuning.results.rfsrc$optimal['mtry']
      }
      else{
        # this will lead to the respective default values in rfsrc
        nodesize = NULL
        mtry = NULL
      }
      # fit rsf
      args.rfsrc <- list(formula = standard_formula,
                         data = data_combined,
                         splitrule = "logrank",
                         nodesize = nodesize,
                         mtry = mtry,
                         ntree = 250
      )
      args.rfsrc[names(new.args.rfsrc)] <- new.args.rfsrc
      args.rfsrc$data = args.rfsrc$data[-idx_j,]

      rfsrc.model = do.call(randomForestSRC::rfsrc, args.rfsrc)
      # compute IPCW
      rfsrc.preds = predict(rfsrc.model, newdata=data_combined[idx_j,])
      time_eval = pmin(t0, data_combined$time[idx_j])
      time_index = findInterval(time_eval, rfsrc.preds$time.interest)
      # prevent issues when time_eval is smaller than all time.interest
      time_index[time_index == 0] = 1
      G = rfsrc.preds$survival[cbind(1:length(time_index), time_index)]
      #G = vapply(seq_along(time_index), function(i) rfsrc.preds$survival[i, time_index[i]], numeric(1))
      K[idx_j] = 1/pmax(G, 1e-5)
    }
  }
  K[time < t0 & event == 0] = 0
  return(K)
}
