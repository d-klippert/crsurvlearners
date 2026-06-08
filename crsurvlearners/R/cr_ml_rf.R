#' @title M-Learner with Random Forest CATE Model for CATE Estimation in Competing
#' Risks Survival Settings with Binary Treatment
#'
#' @description This function trains the M-Learner based on the random forest
#' implementation in `grf::regression_forest`. Kaplan-Meier
#' IPCW are used and propensity scores are estimated using the `learn_prop_oob` function.
#'
#' @param Z A data frame or matrix of numeric covariates to be included in the model.
#' @param W A factor (0 or 1) representing the treatment group.
#' @param time A numeric vector of event/censoring times.
#' @param event A numeric vector indicating the event status (0 for censoring, 1, 2, ... for the competing events).
#' @param t0 A numeric value specifying the time point of interest at which absolute risks are estimated.
#' @param cause A numeric value specifying the cause of interest (default is 1).
#' @param model.causes A list of causes (numeric) for which CATE models should be estimated.
#' @param new.args.grf.model A list of additional arguments to pass to the `grf::regression_forest` function.
#' It allows to specify the model and tuning parameters.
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
#' @return A named list of class `cr_ml_rf` containing:
#' \item{grf.models}{Named list of estimated CATE models w.r.t. the different causes.}
#' \item{data}{The data used in fitting the model as a data.frame.}
#' \item{covariates}{Names of covariates used in the model.}
#' \item{t0}{The time point for risk estimation.}
#' \item{tau.hats}{List of estimated CATEs at time t0 w.r.t. all causes.}
#' \item{tau.hat}{Estimated CATE at time t0 w.r.t. the cause of interest.}
#' \item{cause}{The cause of interest.}
#' \item{all.causes}{Numeric vector specifying all causes present.}
#' \item{model.causes}{The list of causes for which a CATE model was estimated.}
#' \item{complete}{The indices of the complete cases.}
#' \item{W}{The treatments of the observations.}
#' \item{e}{The estimated propensity scores.}
#' \item{args.grf.model}{The list of additional arguments passed to the `grf::regression_forest` function.}
#' \item{n_folds_IPCW}{Corresponds to input `n_folds_IPCW`.}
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
#' result <- cr_ml_rf(Z, W, hd$time, hd$event, t0=20, cause=1, n_oob_folds = 3)
#'
#' # Predicted CATEs on training data w.r.t. cause of interest
#' print(result$tau.hat)
#' @export
cr_ml_rf <- function(Z, W, time, event, t0, cause = 1,
                     model.causes = list(), new.args.grf.model = list(),
                     n_oob_folds = 10, new.args.prop.tuning = list(),
                     n_folds_IPCW = 10, ipcw.method = "prodlim",
                     new.args.ipcw.rfsrc = list()){
  if(!is.null(Z)){
    covariates = names(Z)

    data_combined = data.frame(time = time, event = event, W = W, Z)
  }
  else{
    stop("Covariates required!")
  }
  if(length(model.causes) == 0){
    model.causes = list(cause)
  } else{
    if(!(cause %in% model.causes)){
      model.causes = append(model.causes, cause)
    }
  }
  # Propensity score estimates
  e = learn_prop_oob(Z=Z, W=W, n_oob_folds=n_oob_folds,
                       new.args.mlr.tuning=new.args.prop.tuning, invisible=TRUE)$e
  # IPCW estimates:
  args.ipcw.rfsrc = list(do.tune = TRUE,
                         new.args.tune.rfsrc = list(),
                         new.args.rfsrc = list())
  args.ipcw.rfsrc[names(new.args.ipcw.rfsrc)] = new.args.ipcw.rfsrc
  K = do.call(learn_IPCW,
              c(list(time = time, event = event, t0 = t0, n_folds_IPCW = n_folds_IPCW,
                     method = ipcw.method, Z = Z), args.ipcw.rfsrc)
  )
  # Determine complete observations:
  complete = which(time > t0 | ((time <= t0) & (event != 0)))
  W_complete = as.numeric(as.character(W[complete]))
  e_complete = e[complete]
  # Arguments for grf::regression_forest
  args.grf.model = list(tune.parameters = c("sample.fraction",
                                            "mtry", "min.node.size"),
                        tune.num.trees = 100,
                        tune.num.reps = 30,
                        num.trees = 250,
                        honesty = FALSE,
                        sample.weights = K[complete])
  args.grf.model[names(new.args.grf.model)] = new.args.grf.model

  grf.models = list()
  tau.hats = list()
  causes = sort(unique(event[event > 0]))
  for(current_cause in causes){
    if(!(current_cause %in% model.causes)){
      tau.hats[[current_cause]] = numeric(0)
      grf.models[[current_cause]] = NULL
    } else{
    # Determine event indicator Y w.r.t. current cause
    Y = ifelse(time[complete] <= t0 & event[complete] == current_cause, 1, 0)
    Y_M = Y * (W_complete/e_complete - (1-W_complete)/(1-e_complete))

    # Fit RF model:
    args.grf.model$X = data_combined[complete, covariates, drop=FALSE]
    args.grf.model$Y = Y_M
    grf.models[[current_cause]] = do.call(grf::regression_forest, args.grf.model)

    # Predictions:
    tau.hats[[current_cause]] = predict(grf.models[[current_cause]],
                                        data_combined[,covariates, drop=FALSE])$predictions
    }
  }

  result = list(grf.models = grf.models,
                data = data_combined,
                covariates = covariates,
                t0 = t0,
                tau.hats = tau.hats,
                tau.hat = tau.hats[[cause]],
                cause = cause,
                all.causes = causes,
                model.causes = model.causes,
                complete = complete,
                W = W,
                e = e,
                args.grf.model = args.grf.model,
                n_folds_IPCW = n_folds_IPCW,
                ipcw.method = ipcw.method,
                args.ipcw.rfsrc = args.ipcw.rfsrc
  )
  class(result) = "cr_ml_rf"
  return(result)
}

#' @title Predict CATEs from cr_ml_rf Model
#'
#' @description This function predicts the CATE based on the M-Learner with random forest
#' CATE model.
#'
#' @param object A fitted `cr_ml_rf` model object returned by the `cr_ml_rf` function.
#' @param newdata A data frame containing new observations for which predictions are to be made.
#' It must include the covariate columns used in the model.
#' @param t0 A numeric value specifying the time point of interest.
#' If NULL, it defaults to the value stored in the model object.
#' @param cause A numeric value indicating the cause of interest for prediction.
#' If NULL, it defaults to the cause stored in the model object.
#' @param predict.model.causes A boolean value specifying whether predictions
#' should be made w.r.t. all causes that were modeled for the `cr_ml_rf` object.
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
#' result <- cr_ml_rf(Z, W, hd$time, hd$event, t0=20, cause=1, n_oob_folds = 3)
#'
#' new_data <- data.frame(
#' age = c(55, 60),
#' sex = c(0,1),
#' medwidsi = factor(c("L", "N"), levels = c("L", "N", "S")),
#' clinstg = factor(c("1", "2"))
#' )
#' p = predict(result, newdata=new_data, cause=1, t0 = 4)
#' @export
predict.cr_ml_rf <- function(object, newdata = NULL, t0 = NULL, cause = NULL,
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
  required_columns = object$covariates

  if(t0 == object$t0){
    if(is.null(newdata)){ # no new prediction
      tau.hats = object$tau.hats
      tau.hat = tau.hats[[cause]]
    } else{ # Predictions for already trained models
      tau.hats = list()
      if (!all(required_columns %in% colnames(newdata))) {
        stop("newdata must contain columns: ", paste(required_columns, collapse = ", "))
      }
      grf.models = object$grf.models
      for(current_cause in object$all.causes){
        if(!(current_cause %in% model.causes)){
          tau.hats[[current_cause]] = numeric(0)
        } else{ # Use pretrained models:
          tau.hats[[current_cause]] = predict(grf.models[[current_cause]],
                                              newdata[,object$covariates, drop=FALSE])$predictions
        }
      }
      tau.hat = tau.hats[[cause]]
    }
  } else{ # t0 != object$t0 requires new models for all the causes
    if(is.null(newdata)){
      newdata = object$data
    } else{
      if (!all(required_columns %in% colnames(newdata))) {
        stop("newdata must contain columns: ", paste(required_columns, collapse = ", "))
      }
    }
    tau.hats = list()
    grf.models = list()
    args.grf.model = object$args.grf.model
    time = object$data$time
    event = object$data$event
    complete = which(time > t0 | ((time <= t0) & (event != 0)))
    W_complete = as.numeric(as.character(object$W[complete]))
    e_complete = object$e[complete]
    # new IPCW:
    K = do.call(learn_IPCW,
                c(list(time = time, event = event, t0 = t0, n_folds_IPCW = object$n_folds_IPCW,
                       method = object$ipcw.method, Z = object$data[, object$covariates, drop=FALSE]), object$args.ipcw.rfsrc)
    )
    args.grf.model$sample.weights = K[complete]

    for(current_cause in object$all.causes){
      if(!(current_cause %in% model.causes)){
        tau.hats[[current_cause]] = numeric(0)
        grf.models[[current_cause]] = NULL
      } else{
        # Determine event indicator Y w.r.t. current cause
        Y = ifelse(time[complete] <= t0 & event[complete] == current_cause, 1, 0)
        Y_M = Y * (W_complete/e_complete - (1-W_complete)/(1-e_complete))

        # Fit RF model:
        args.grf.model$X = object$data[complete, object$covariates, drop=FALSE]
        args.grf.model$Y = Y_M
        grf.models[[current_cause]] = do.call(grf::regression_forest, args.grf.model)

        # Predictions:
        tau.hats[[current_cause]] = predict(grf.models[[current_cause]],
                                            newdata[,object$covariates, drop=FALSE])$predictions
      }
    }
    tau.hat = tau.hats[[cause]]
  }
  return(list(tau.hat=tau.hat, tau.hats=tau.hats))
}


