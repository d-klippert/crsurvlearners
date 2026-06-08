#' @title R-Learner with Cox LASSO Regression Risk Model and Random Forest CATE Model
#' for CATE Estimation in Competing Risks Survival Settings with Binary Treatment
#'
#' @description This function trains the R-Learner with Cox LASSO regression
#' risk model (fit via `glmnet` package) and random forest CATE model based
#' on the random forest implementation in `grf::causal_forest`. Kaplan-Meier
#' IPCW are used and propensity scores are estimated using the `learn_prop_oob` function.
#'
#' @param Z A data frame or matrix of numeric covariates to be included in the model.
#' @param W A factor (0 or 1) representing the treatment group.
#' @param time A numeric vector of event/censoring times.
#' @param event A numeric vector indicating the event status (0 for censoring, 1, 2, ... for the competing events).
#' @param t0 A numeric value specifying the time point of interest at which absolute risks are estimated.
#' @param cause A numeric value specifying the cause of interest (default is 1).
#' @param model.causes A list of causes (numeric) for which CATE models should be estimated.
#' @param lambda_seq A numeric vector specifying a grid for `lambda` in Cox LASSO training using `glmnet::cv.glmnet`.
#' @param new.args.grf.model A list of additional arguments to pass to the `grf::causal_forest` function.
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
#' @return A named list of class `cr_rl_coxlasso_rf` containing:
#' \item{grf.models}{Named list of estimated CATE models w.r.t. the different causes.}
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
#' \item{args.grf.model}{The list of additional arguments passed to the `grf::causal_forest` function.}
#' \item{csc.models.0}{A list of the risk models for treatment group 0.}
#' \item{csc.models.1}{A list of the risk models for treatment group 1.}
#' \item{n_oob_folds}{The integer value > 1 specifying the number of folds used
#' to estimate the propensity scores.}
#' \item{N}{The number of training observations.}
#' \item{n_folds_IPCW}{Same as input `n_folds_IPCW`.}
#' \item{full_data_standardized_list.0}{A list of the standardized training data
#'  for the risk models of treatment arm 0.}
#' \item{full_data_standardized_list.1}{A list of the standardized training data
#'  for the risk models of treatment arm 1.}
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
#' result <- cr_rl_coxlasso_rf(Z, W, hd$time, hd$event, t0=20, cause=1, model.causes = list(1,2), n_oob_folds = 3)
#'
#' # Predicted CATEs on training data w.r.t. cause of interest
#' print(result$tau.hat)
#' @export
cr_rl_coxlasso_rf <- function(Z, W, time, event, t0, cause = 1,
                         model.causes = list(),
                         lambda_seq = c(0, 10^seq(-2,2,by=0.05)),
                         new.args.grf.model = list(),
                         n_oob_folds = 10, new.args.prop.tuning = list(),
                         n_folds_IPCW = 10, ipcw.method = "prodlim",
                         new.args.ipcw.rfsrc = list()){
  if(!is.null(Z) && dim(Z)[2] > 1){
    covariates = names(Z)

    data_combined = data.frame(time = time, event = event, W = W, Z)
  }
  else{
    stop("at least two covariates in Z required - use cr_rl_cox_rf instead")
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
  # Estimate Cox models:
  N = length(W)
  if(is.null(folds)){
    folds = caret::createFolds(1:N, k = n_oob_folds, list = F)
  }
  # Estimate the risk in out-of-sample fashion
  mu0_oob = list()
  mu1_oob = list()
  csc.models.1 = list()
  csc.models.0 = list()
  full_data_standardized_list.1 = list()
  full_data_standardized_list.0 = list()

  causes = sort(unique(event[event > 0]))

  # required for glmnet
  data_combined$W = as.numeric(as.character(data_combined$W))

  for(current_cause in causes){
    mu1_oob[[current_cause]] = numeric(N)
    mu0_oob[[current_cause]] = numeric(N)
  }
  str_formula = paste("prodlim::Hist(time, event) ~", paste(covariates, collapse=" + "))
  standard_formula = as.formula(str_formula)
  for(i in 1:n_oob_folds){
    data_combined.1 = data_combined[which(data_combined$W == 1 & folds != i),]
    data_combined.0 = data_combined[which(data_combined$W == 0 & folds != i),]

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

    args.CSC.1[["init"]] = lasso_coefficients.1
    args.CSC.1[["iter.max"]] = 0
    args.CSC.0[["init"]] = lasso_coefficients.0
    args.CSC.0[["iter.max"]] = 0

    csc.model.1 = do.call(myCSC, args.CSC.1)
    csc.model.0 = do.call(myCSC, args.CSC.0)
    csc.models.1[[i]] = csc.model.1
    csc.models.0[[i]] = csc.model.0

    full_data_standardized.1 = data_combined[which(folds==i), , drop=FALSE]
    full_data_standardized.0 = data_combined[which(folds==i), , drop=FALSE]

    for(cov in covariates){
      full_data_standardized.1[[cov]] <- (full_data_standardized.1[[cov]] - col_means.1[[cov]]) / col_sds.1[[cov]]
      full_data_standardized.0[[cov]] <- (full_data_standardized.0[[cov]] - col_means.0[[cov]]) / col_sds.0[[cov]]
    }

    full_data_standardized_list.0[[i]] = full_data_standardized.0
    full_data_standardized_list.1[[i]] = full_data_standardized.1

    for(current_cause in causes){
      t0_eff = min(t0, max(csc.model.1$eventTimes))
      mu1_oob[[current_cause]][which(folds==i)] = riskRegression:::predict.CauseSpecificCox(csc.model.1, newdata=full_data_standardized.1,
                                                          times=t0_eff, cause=current_cause)$absRisk
      t0_eff = min(t0, max(csc.model.0$eventTimes))
      mu0_oob[[current_cause]][which(folds==i)] = riskRegression:::predict.CauseSpecificCox(csc.model.0, newdata=full_data_standardized.0,
                                                          times=t0_eff, cause=current_cause)$absRisk
    }
  }
  # Determine complete observations:
  complete = which(time > t0 | ((time <= t0) & (event != 0)))
  W_complete = as.numeric(as.character(W[complete]))
  e_complete = e[complete]
  # Arguments for grf::causal_forest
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
  m_R = list()
  for(current_cause in causes){
    if(!(current_cause %in% model.causes)){
      tau.hats[[current_cause]] = numeric(0)
      grf.models[[current_cause]] = NULL
      m_R[[current_cause]] = numeric(0)
    } else{
      # Compute M
      m_R[[current_cause]] <- e*mu1_oob[[current_cause]] + (1-e)*mu0_oob[[current_cause]]

      # Determine event indicator Y w.r.t. current cause
      Y = ifelse(time[complete] <= t0 & event[complete] == current_cause, 1, 0)

      # Fit RF model:
      args.grf.model$X = data_combined[complete, covariates, drop=FALSE]
      args.grf.model$Y = Y
      args.grf.model$W = W_complete
      args.grf.model$Y.hat = m_R[[current_cause]][complete]
      args.grf.model$W.hat = e_complete
      grf.models[[current_cause]] = do.call(grf::causal_forest, args.grf.model)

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
                W = W,
                e = e,
                args.grf.model = args.grf.model,
                csc.models.0 = csc.models.0,
                csc.models.1 = csc.models.1,
                n_oob_folds = n_oob_folds,
                folds = folds,
                N = N,
                n_folds_IPCW = n_folds_IPCW,
                full_data_standardized_list.0 = full_data_standardized_list.0,
                full_data_standardized_list.1 = full_data_standardized_list.1,
                ipcw.method = ipcw.method,
                args.ipcw.rfsrc = args.ipcw.rfsrc
  )
  class(result) = "cr_rl_coxlasso_rf"
  return(result)
}


#' @title Predict CATEs from cr_rl_coxlasso_rf Model
#'
#' @description This function predicts the CATE based on the R-Learner with Cox LASSO regression
#' risk model and random forest CATE model.
#'
#' @param object A fitted `cr_rl_coxlasso_rf` model object returned by the `cr_rl_coxlasso_rf` function.
#' @param newdata A data frame containing new observations for which predictions are to be made.
#' It must include the covariate columns used in the model.
#' @param t0 A numeric value specifying the time point of interest.
#' If NULL, it defaults to the value stored in the model object.
#' @param cause A numeric value indicating the cause of interest for prediction.
#' If NULL, it defaults to the cause stored in the model object.
#' @param predict.model.causes A boolean value specifying whether predictions
#' should be made w.r.t. all causes that were modeled for the `cr_rl_coxlasso_rf` object.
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
#' result <- cr_rl_coxlasso_rf(Z, W, hd$time, hd$event, t0=20, cause=1, model.causes = list(1,2), n_oob_folds = 2)
#' new_data <- data.frame(
#'   age = c(55, 60),
#'   sex = c(0,1)
#' )
#' p = predict(result, newdata=new_data, cause=1, t0 = 14, predict.model.causes=FALSE)
#' @export
predict.cr_rl_coxlasso_rf <- function(object, newdata = NULL, t0 = NULL, cause = NULL,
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
      if (!all(covariates %in% colnames(newdata))) {
        stop("newdata must contain columns: ", paste(required_columns, collapse = ", "))
      }
    }
    tau.hats = list()
    grf.models = list()
    m_R = list()
    args.grf.model = object$args.grf.model
    time = object$data$time
    event = object$data$event
    folds = object$folds

    # Compute mu0_oob and mu1_oob:
    mu0_oob = list()
    mu1_oob = list()
    csc.models.0 = object$csc.models.0
    csc.models.1 = object$csc.models.1
    N = object$N
    for(current_cause in object$all.causes){
      mu1_oob[[current_cause]] = numeric(N)
      mu0_oob[[current_cause]] = numeric(N)
    }

    for(i in 1:object$n_oob_folds){
      full_data_standardized.1 = object$full_data_standardized_list.1[[i]]
      full_data_standardized.0 = object$full_data_standardized_list.0[[i]]

      csc.model.1 = csc.models.1[[i]]
      csc.model.0 = csc.models.0[[i]]

      for(current_cause in object$causes){
        t0_eff = min(t0, max(csc.model.1$eventTimes))
        mu1_oob[[current_cause]][which(folds==i)] = riskRegression:::predict.CauseSpecificCox(csc.model.1, newdata=full_data_standardized.1,
                                                          times=t0_eff, cause=current_cause)$absRisk
        t0_eff = min(t0, max(csc.model.0$eventTimes))
        mu0_oob[[current_cause]][which(folds==i)] = riskRegression:::predict.CauseSpecificCox(csc.model.0, newdata=full_data_standardized.0,
                                                          times=t0_eff, cause=current_cause)$absRisk
      }
    }

    # completeness:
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
        m_R[[current_cause]] = numeric(0)

      } else{
        # Compute M
        m_R[[current_cause]] <- e_complete*mu1_oob[[current_cause]][complete] + (1-e_complete)*mu0_oob[[current_cause]][complete]

        # Determine event indicator Y w.r.t. current cause
        Y = ifelse(time[complete] <= t0 & event[complete] == current_cause, 1, 0)

        # Fit RF model:
        args.grf.model$X = object$data[complete, object$covariates, drop=FALSE]
        args.grf.model$Y = Y
        args.grf.model$W = W_complete
        args.grf.model$Y.hat = m_R[[current_cause]]
        args.grf.model$W.hat = e_complete
        grf.models[[current_cause]] = do.call(grf::causal_forest, args.grf.model)

        # Predictions:
        tau.hats[[current_cause]] = predict(grf.models[[current_cause]],
                                            newdata[,covariates, drop=FALSE])$predictions
      }
    }
    tau.hat = tau.hats[[cause]]
  }
  return(list(tau.hat=tau.hat, tau.hats=tau.hats))
}


