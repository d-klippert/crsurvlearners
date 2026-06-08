#' @title X-Learner with Cox LASSO Regression Risk Model and Random Forest CATE Model
#' for CATE Estimation in Competing Risks Survival Settings with Binary Treatment
#'
#' @description This function trains the X-Learner with Cox LASSO regression
#' risk model (fit via `glmnet` package) and random forest CATE model based
#' on the random forest implementation in `grf::regression_forest`. Kaplan-Meier
#' IPCW are used and propensity scores are estimated using the `learn_prop` function.
#'
#' @param Z A data frame or matrix of numeric covariates to be included in the model.
#' @param W A factor (0 or 1) representing the treatment group.
#' @param time A numeric vector of event/censoring times.
#' @param event A numeric vector indicating the event status (0 for censoring, 1, 2, ... for the competing events).
#' @param t0 A numeric value specifying the time point of interest at which absolute risks are estimated.
#' @param cause A numeric value specifying the cause of interest (default is 1).
#' @param model.causes A list of causes (numeric) for which CATE models should be estimated.
#' @param lambda_seq A numeric vector specifying a grid for `lambda` in Cox LASSO training using `glmnet::cv.glmnet`.
#' @param new.args.grf.model A list of additional arguments to pass to the `grf:regression_forest` function.
#' It allows to specify the model and tuning parameters.
#' @param new.args.prop.tuning A list of additional arguments to pass to tuning
#' of the propensity score model. For more information, see the `learn_prop` function.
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
#' @return A named list of class `cr_xl_coxlasso_rf` containing:
#' \item{grf.models.1}{Named list of the estimated CATE models w.r.t. the different causes (group 1).}
#' \item{grf.models.0}{Named list of the estimated CATE models w.r.t. the different causes (group 0).}
#' \item{data}{The data used in fitting the model as a data.frame.}
#' \item{covariates}{Names of covariates used in the model.}
#' \item{t0}{The time point for risk estimation.}
#' \item{tau.hats}{List of estimated CATEs at time t0 w.r.t. all causes.}
#' \item{tau.hat}{Estimated CATE at time t0 w.r.t. the cause of interest.}
#' \item{cause}{The cause of interest.}
#' \item{all.causes}{Numeric vector specifying all causes present.}
#' \item{model.causes}{The list of causes for which a CATE model was estimated.}
#' \item{e_learner}{The propensity score learner.}
#' \item{e}{The propensity score estimates.}
#' \item{args.grf.model.1}{The list of additional arguments passed to the `grf::regression_forest` function (group 1).}
#' \item{args.grf.model.0}{The list of additional arguments passed to the `grf::regression_forest` function (group 0).}
#' \item{csc.model.1}{Estimated risk model for treatment group 1.}
#' \item{csc.model.0}{Estimated risk model for treatment group 0.}
#' \item{full_data_standardized.1}{The data without treatment used with standardized covariates w.r.t. treatment arm 1.}
#' \item{full_data_standardized.0}{The data without treatment used with standardized covariates w.r.t. treatment arm 0.}
#' \item{N}{The number of training observations.}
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
#' result <- cr_xl_coxlasso_rf(Z, W, hd$time, hd$event, t0=20, cause=1,
#'                        model.causes = list(1,2))
#'
#' # Predicted CATEs on training data w.r.t. cause of interest
#' print(result$tau.hat)
#' @export
cr_xl_coxlasso_rf <- function(Z, W, time, event, t0, cause = 1,
                         model.causes = list(),
                         lambda_seq = c(0, 10^seq(-2,2,by=0.05)),
                         new.args.grf.model = list(),
                         new.args.prop.tuning = list(),
                         n_folds_IPCW = 10, ipcw.method = "prodlim",
                         new.args.ipcw.rfsrc = list()){
  if(!is.null(Z) && dim(Z)[2] > 1){
    covariates = names(Z)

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
  e_list = learn_prop(Z=Z, W=W, new.args.mlr.tuning = new.args.prop.tuning, invisible=TRUE)
  e_learner = e_list$learner
  e = e_list$e
  # IPCW estimates:
  args.ipcw.rfsrc = list(do.tune = TRUE,
                         new.args.tune.rfsrc = list(),
                         new.args.rfsrc = list())
  args.ipcw.rfsrc[names(new.args.ipcw.rfsrc)] = new.args.ipcw.rfsrc
  K = do.call(learn_IPCW,
              c(list(time = time, event = event, t0 = t0, n_folds_IPCW = n_folds_IPCW,
                     method = ipcw.method, Z = Z), args.ipcw.rfsrc)
  )
  # Estimate Cox models:
  N = length(W)
  causes = sort(unique(event[event > 0]))
  str_formula = paste("prodlim::Hist(time, event) ~", paste(covariates, collapse=" + "))
  standard_formula = as.formula(str_formula)

  data_combined.1 = data_combined[which(data_combined$W == 1),]
  data_combined.0 = data_combined[which(data_combined$W == 0),]

  # dataZ is the not standardized data.frame without time and event columns
  dataZ.1 = data_combined.1[, covariates, drop=FALSE]
  colnames(dataZ.1) = covariates
  dataZ.0 = data_combined.0[, covariates, drop=FALSE]
  colnames(dataZ.0) = covariates

  data_standardized.1 = scale(dataZ.1)
  data_standardized.0 = scale(dataZ.0)

  col_means.1 = attr(data_standardized.1, "scaled:center")
  col_sds.1 = attr(data_standardized.1, "scaled:scale")
  data_standardized.1 = data.frame(data_standardized.1, time = data_combined.1$time, event = data_combined.1$event)

  col_means.0 = attr(data_standardized.0, "scaled:center")
  col_sds.0 = attr(data_standardized.0, "scaled:scale")
  data_standardized.0 = data.frame(data_standardized.0, time = data_combined.0$time, event = data_combined.0$event)

  args.CSC.1 = list(formula = standard_formula,
                    data = data_standardized.1,
                    surv.type = "hazard"
  )
  args.CSC.0 = list(formula = standard_formula,
                    data = data_standardized.0,
                    surv.type = "hazard"
  )

  lasso_coefficients.1 <- list()
  lasso_coefficients.0 <- list()

  for(current_cause in causes){
    current_status.1 = ifelse(args.CSC.1$data$event == current_cause, 1, 0)
    current_status.0 = ifelse(args.CSC.0$data$event == current_cause, 1, 0)

    df_y.1 = data.frame(time = args.CSC.1$data$time, status = current_status.1)
    df_y.0 = data.frame(time = args.CSC.0$data$time, status = current_status.0)

    cv_fit.1 <- glmnet::cv.glmnet(x = as.matrix(dataZ.1), y = survival::Surv(df_y.1$time, df_y.1$status),
                                  family="cox", type.measure="C", alpha=1,
                                  nfolds=5, standardize=T,
                                  lambda=lambda_seq)
    cv_fit.0 <- glmnet::cv.glmnet(x = as.matrix(dataZ.0), y = survival::Surv(df_y.0$time, df_y.0$status),
                                  family="cox", type.measure="C", alpha=1,
                                  nfolds=5, standardize=T,
                                  lambda=lambda_seq)

    final_fit.1 <- glmnet::glmnet(x = as.matrix(data_standardized.1[, c(covariates)]),
                                  y = survival::Surv(df_y.1$time, df_y.1$status),
                                  family="cox", type.measure="C", alpha=1,
                                  standardize=F,
                                  lambda=cv_fit.1$lambda.min)
    final_fit.0 <- glmnet::glmnet(x = as.matrix(data_standardized.0[, c(covariates)]),
                                  y = survival::Surv(df_y.0$time, df_y.0$status),
                                  family="cox", type.measure="C", alpha=1,
                                  standardize=F,
                                  lambda=cv_fit.0$lambda.min)

    lasso_coefficients.1[[current_cause]] = as.vector(coef(final_fit.1))
    lasso_coefficients.0[[current_cause]] = as.vector(coef(final_fit.0))
  }
  # create CSC object based on the estimated cause-specific coefficients
  args.CSC.1[["init"]] = lasso_coefficients.1
  args.CSC.1[["iter.max"]] = 0
  args.CSC.0[["init"]] = lasso_coefficients.0
  args.CSC.0[["iter.max"]] = 0

  csc.model.1 = do.call(myCSC, args.CSC.1)
  csc.model.0 = do.call(myCSC, args.CSC.0)

  full_data_standardized.1 = data_combined
  full_data_standardized.0 = data_combined

  for(cov in covariates){
    full_data_standardized.1[[cov]] <- (full_data_standardized.1[[cov]] - col_means.1[[cov]]) / col_sds.1[[cov]]
    full_data_standardized.0[[cov]] <- (full_data_standardized.0[[cov]] - col_means.0[[cov]]) / col_sds.0[[cov]]
  }

  # Determine complete observations:
  complete0 = which((W==0) & (time > t0 | ((time <= t0) & (event != 0))))
  complete1 = which((W==1) & (time > t0 | ((time <= t0) & (event != 0))))

  tau_Z1 = list()
  tau_Z0 = list()
  Y1 = list()
  Y0 = list()
  # compute tau_Z1 and tau_Z0
  for(current_cause in causes){
    tau_Z1[[current_cause]] = numeric(N)
    tau_Z0[[current_cause]] = numeric(N)
    # construct Y
    Y1[[current_cause]] = ifelse(time[complete1] <= t0 & event[complete1] == current_cause, 1, 0)

    Y0[[current_cause]] = ifelse(time[complete0] <= t0 & event[complete0] == current_cause, 1, 0)

    t0_eff = min(t0, max(csc.model.0$eventTimes))
    tau_Z1[[current_cause]] = Y1[[current_cause]] - riskRegression:::predict.CauseSpecificCox(csc.model.0, newdata = full_data_standardized.0[complete1, ,drop=FALSE],
                                                            times = t0_eff, cause=current_cause)$absRisk
    t0_eff = min(t0, max(csc.model.1$eventTimes))
    tau_Z0[[current_cause]] = riskRegression:::predict.CauseSpecificCox(csc.model.1, newdata = full_data_standardized.1[complete0, ,drop=FALSE],
                                      times = t0_eff, cause=current_cause)$absRisk - Y0[[current_cause]]
  }

  # Arguments for grf::regression_forest
  args.grf.model.1 = list(tune.parameters = c("sample.fraction",
                                              "mtry", "min.node.size"),
                          tune.num.trees = 100,
                          tune.num.reps = 30,
                          num.trees = 250,
                          honesty = FALSE,
                          sample.weights = K[complete1])
  args.grf.model.1[names(new.args.grf.model)] = new.args.grf.model

  args.grf.model.0 = list(tune.parameters = c("sample.fraction",
                                              "mtry", "min.node.size"),
                          tune.num.trees = 100,
                          tune.num.reps = 30,
                          num.trees = 250,
                          honesty = FALSE,
                          sample.weights = K[complete0])
  args.grf.model.0[names(new.args.grf.model)] = new.args.grf.model

  grf.models.1 = list()
  grf.models.0 = list()
  tau.hats = list()
  for(current_cause in causes){
    if(!(current_cause %in% model.causes)){
      tau.hats[[current_cause]] = numeric(0)
      grf.models.1[[current_cause]] = NULL
      grf.models.0[[current_cause]] = NULL
    } else{

      args.grf.model.1$X = data_combined[complete1, covariates, drop=FALSE]
      args.grf.model.0$X = data_combined[complete0, covariates, drop=FALSE]

      args.grf.model.1$Y = tau_Z1[[current_cause]]
      args.grf.model.0$Y = tau_Z0[[current_cause]]

      grf.models.1[[current_cause]] = do.call(grf::regression_forest, args.grf.model.1)
      grf.models.0[[current_cause]] = do.call(grf::regression_forest, args.grf.model.0)

      tauZ1_pred <- predict(grf.models.1[[current_cause]], data_combined[,covariates, drop=FALSE])$predictions
      tauZ0_pred <- predict(grf.models.0[[current_cause]], data_combined[,covariates, drop=FALSE])$predictions
      tau.hats[[current_cause]] <- (1-e) * tauZ1_pred + e * tauZ0_pred
    }
  }

  result = list(grf.models.1 = grf.models.1,
                grf.models.0 = grf.models.0,
                data = data_combined,
                covariates = covariates,
                t0 = t0,
                tau.hats = tau.hats,
                tau.hat = tau.hats[[cause]],
                cause = cause,
                all.causes = causes,
                model.causes = model.causes,
                e_learner = e_learner,
                e = e,
                args.grf.model.1 = args.grf.model.1,
                args.grf.model.0 = args.grf.model.0,
                csc.model.1 = csc.model.1,
                csc.model.0 = csc.model.0,
                full_data_standardized.1 = full_data_standardized.1, # does not contain W
                full_data_standardized.0 = full_data_standardized.0, # does not contain W
                N = N,
                n_folds_IPCW = n_folds_IPCW,
                ipcw.method = ipcw.method,
                args.ipcw.rfsrc = args.ipcw.rfsrc
  )
  class(result) = "cr_xl_coxlasso_rf"
  return(result)
}

#' @title Predict CATEs from cr_xl_coxlasso_rf Model
#'
#' @description This function predicts the CATE based on the X-Learner with Cox LASSO regression
#' risk model and random forest CATE model.
#'
#' @param object A fitted `cr_xl_coxlasso_rf` model object returned by the `cr_xl_coxlasso_rf` function.
#' @param newdata A data frame containing new observations for which predictions are to be made.
#' It must include the covariate columns used in the model.
#' @param t0 A numeric value specifying the time point of interest.
#' If NULL, it defaults to the value stored in the model object.
#' @param cause A numeric value indicating the cause of interest for prediction.
#' If NULL, it defaults to the cause stored in the model object.
#' @param predict.model.causes A boolean value specifying whether predictions
#' should be made w.r.t. all causes that were modeled for the `cr_xl_coxlasso_rf` object.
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
#' result <- cr_xl_coxlasso_rf(Z, W, hd$time, hd$event, t0=20, cause=1,
#'                        model.causes=list(1,2))
#'
#' new_data <- data.frame(
#' age = c(55, 60),
#' sex = c(0,1)
#' )
#' p = predict(result, newdata=new_data, cause=1, t0 = 21, predict.model.causes = FALSE)
#' @export
predict.cr_xl_coxlasso_rf <- function(object, newdata = NULL, t0 = NULL, cause = NULL,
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
      grf.models.1 = object$grf.models.1
      grf.models.0 = object$grf.models.0
      if(is.null(object$e_learner)){
        e = rep(object$e[1], dim(newdata)[1])
      } else{
        e = object$e_learner$predict_newdata(newdata)$prob[,"1"]
      }
      for(current_cause in object$all.causes){
        if(!(current_cause %in% model.causes)){
          tau.hats[[current_cause]] = numeric(0)
        } else{ # Use pretrained models:
          tauZ1_pred <- predict(grf.models.1[[current_cause]], newdata[,covariates, drop=FALSE])$predictions
          tauZ0_pred <- predict(grf.models.0[[current_cause]], newdata[,covariates, drop=FALSE])$predictions
          tau.hats[[current_cause]] <- (1-e) * tauZ1_pred + e * tauZ0_pred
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
    if(is.null(object$e_learner)){
      e = rep(object$e[1], dim(newdata)[1])
    } else{
      e = object$e_learner$predict_newdata(newdata)$prob[,"1"]
    }
    tau.hats = list()
    grf.models.1 = list()
    grf.models.0 = list()

    args.grf.model.1 = object$args.grf.model.1
    args.grf.model.0 = object$args.grf.model.0

    time = object$data$time
    event = object$data$event

    # Determine complete observations w.r.t. new t0:
    complete0 = which((object$data$W==0) & (time > t0 | ((time <= t0) & (event != 0))))
    complete1 = which((object$data$W==1) & (time > t0 | ((time <= t0) & (event != 0))))

    # Adjust IPCW
    K = do.call(learn_IPCW,
                c(list(time = time, event = event, t0 = t0, n_folds_IPCW = object$n_folds_IPCW,
                       method = object$ipcw.method, Z = object$data[, object$covariates, drop=FALSE]), object$args.ipcw.rfsrc)
    )
    args.grf.model.1$sample.weights = K[complete1]
    args.grf.model.0$sample.weights = K[complete0]

    tau_Z1 = list()
    tau_Z0 = list()
    Y1 = list()
    Y0 = list()
    csc.model.0 = object$csc.model.0
    csc.model.1 = object$csc.model.1
    full_data_standardized.0 = object$full_data_standardized.0
    full_data_standardized.1 = object$full_data_standardized.1
    N = object$N
    # compute tau_Z1 and tau_Z0
    for(current_cause in object$all.causes){
      tau_Z1[[current_cause]] = numeric(N)
      tau_Z0[[current_cause]] = numeric(N)
      # construct Y
      Y1[[current_cause]] = ifelse(time[complete1] <= t0 & event[complete1] == current_cause, 1, 0)

      Y0[[current_cause]] = ifelse(time[complete0] <= t0 & event[complete0] == current_cause, 1, 0)

      t0_eff = min(t0, max(csc.model.0$eventTimes))
      tau_Z1[[current_cause]] = Y1[[current_cause]] - riskRegression:::predict.CauseSpecificCox(csc.model.0, newdata = full_data_standardized.0[complete1, ,drop=FALSE],
                                                                                                times = t0_eff, cause=current_cause)$absRisk
      t0_eff = min(t0, max(csc.model.1$eventTimes))
      tau_Z0[[current_cause]] = riskRegression:::predict.CauseSpecificCox(csc.model.1, newdata = full_data_standardized.1[complete0, ,drop=FALSE],
                                                                          times = t0_eff, cause=current_cause)$absRisk - Y0[[current_cause]]
    }

    for(current_cause in object$all.causes){
      if(!(current_cause %in% model.causes)){
        tau.hats[[current_cause]] = numeric(0)
        grf.models.1[[current_cause]] = NULL
        grf.models.0[[current_cause]] = NULL
      } else{

        args.grf.model.1$X = object$data[complete1, covariates, drop=FALSE]
        args.grf.model.0$X = object$data[complete0, covariates, drop=FALSE]

        args.grf.model.1$Y = tau_Z1[[current_cause]]
        args.grf.model.0$Y = tau_Z0[[current_cause]]

        grf.models.1[[current_cause]] = do.call(grf::regression_forest, args.grf.model.1)
        grf.models.0[[current_cause]] = do.call(grf::regression_forest, args.grf.model.0)

        tauZ1_pred <- predict(grf.models.1[[current_cause]], newdata[,covariates, drop=FALSE])$predictions
        tauZ0_pred <- predict(grf.models.0[[current_cause]], newdata[,covariates, drop=FALSE])$predictions
        tau.hats[[current_cause]] <- (1-e) * tauZ1_pred + e * tauZ0_pred
      }
    }
    tau.hat = tau.hats[[cause]]
  }
  return(list(tau.hat=tau.hat, tau.hats=tau.hats))
}

