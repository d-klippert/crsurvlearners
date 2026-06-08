#' @title T-Learner with Cox LASSO Regression Model for CATE Estimation in Competing
#' Risks Survival Settings with Binary Treatment
#'
#' @description This function trains the T-Learner with Cox LASSO regression model for competing risks
#' survival data. It fits two sets of Cox models for each cause using the
#' provided covariates and treatment groups to estimate the CATE as the difference
#' in the absolute risk between the treatment arms (for a specified cause of interest).
#' Here, the predicted absolute risk for
#' treatment 0 is subtracted from the absolute risk for treatment 1.
#'
#' @param Z A data frame or matrix of numeric covariates to be included in the model.
#' @param W A factor (0 or 1) representing the treatment group.
#' @param time A numeric vector of event/censoring times.
#' @param event A numeric vector indicating the event status (0 for censoring, 1, 2, ... for the competing events).
#' @param t0 A numeric value specifying the time point of interest at which absolute risks are estimated.
#' @param cause A numeric value specifying the cause of interest (default is 1).
#' @param lambda_seq A numeric vector specifying a grid for `lambda` in Cox LASSO training using `glmnet::cv.glmnet`.
#'
#' @return A named list of class `cr_tl_coxlasso` containing:
#' \item{csc.model.1}{The fitted CSC model object for treatment arm 1.}
#' \item{csc.model.0}{The fitted CSC model object for treatment arm 0.}
#' \item{col_means.1}{Named numeric vector of mean values of covariates for treatment arm 1.}
#' \item{col_means.0}{Named numeric vector of mean values of covariates for treatment arm 0.}
#' \item{col_sds.1}{Named numeric vector of sd values of covariates for treatment arm 1.}
#' \item{col_sds.0}{Named numeric vector of sd values of covariates for treatment arm 0.}
#' \item{t0}{The time point for risk estimation.}
#' \item{cause}{The cause of interest.}
#' \item{all.causes}{Numeric vector specifying all causes present.}
#' \item{covariates}{Names of covariates used in the model.}
#' \item{data}{The data used in fitting the model as a data.frame.}
#' \item{full_data_standardized.1}{The data without treatment used with standardized covariates w.r.t. treatment arm 1.}
#' \item{full_data_standardized.0}{The data without treatment used with standardized covariates w.r.t. treatment arm 0.}
#' \item{tau.hats}{List of estimated CATEs at time t0 w.r.t. all causes.}
#' \item{tau.hat}{Estimated CATE at time t0 w.r.t. the cause of interest.}
#' @examples
#' library(dplyr)
#' # Load example data
#' data(hd, package = "randomForestSRC")
#' # Prepare dataset
#' df <- hd %>%
#'   rename(event = status) %>%
#'   select(age, clinstg, trtgiven, time, event)
#' Z <- df %>%
#'   select(age, clinstg)
#' W <- recode(df$trtgiven, CMT = "0", RT = "1")
#' result <- cr_tl_coxlasso(Z, W, df$time, df$event, t0=20)
#' # Predicted CATEs on training data w.r.t. cause of interest
#' print(result$tau.hat)
#' @export
cr_tl_coxlasso <- function(Z, W, time, event, t0, cause=1,
                           lambda_seq = c(0, 10^seq(-2,2,by=0.05))){
  if(!is.null(Z) && dim(Z)[2] > 1){
    covariates = names(Z)
    str_formula = paste("prodlim::Hist(time, event) ~", paste(covariates, collapse=" + "))
    standard_formula = as.formula(str_formula)

    data_combined = data.frame(time = time, event = event, W = W, Z)
  }
  else{
    stop("at least two covariates in Z required - use cr_tl_cox instead") # due to glmnet
  }
  causes = sort(unique(event[event > 0]))

  data_combined$W = as.numeric(as.character(data_combined$W))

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

  tau.hats = list()

  full_data_standardized.1 = data_combined
  full_data_standardized.0 = data_combined

  for(cov in covariates){
    full_data_standardized.1[[cov]] <- (full_data_standardized.1[[cov]] - col_means.1[[cov]]) / col_sds.1[[cov]]
    full_data_standardized.0[[cov]] <- (full_data_standardized.0[[cov]] - col_means.0[[cov]]) / col_sds.0[[cov]]
  }

  for(current_cause in causes){
    t0_eff = min(t0, max(csc.model.1$eventTimes))
    p1 = riskRegression:::predict.CauseSpecificCox(csc.model.1, newdata=full_data_standardized.1, times=t0_eff, cause=current_cause)$absRisk
    t0_eff = min(t0, max(csc.model.0$eventTimes))
    p0 = riskRegression:::predict.CauseSpecificCox(csc.model.0, newdata=full_data_standardized.0, times=t0_eff, cause=current_cause)$absRisk

    tau.hats[[current_cause]] = p1-p0
  }

  result <- list(
    csc.model.1 = csc.model.1,
    csc.model.0 = csc.model.0,
    col_means.1 = col_means.1,
    col_means.0 = col_means.0,
    col_sds.1 = col_sds.1,
    col_sds.0 = col_sds.0,
    t0 = t0,
    cause = cause,
    all.causes = causes,
    covariates = covariates,
    data = data_combined, # W factor
    full_data_standardized.1 = full_data_standardized.1, # does not contain W
    full_data_standardized.0 = full_data_standardized.0, # does not contain W
    tau.hat = tau.hats[[cause]],
    tau.hats = tau.hats
  )

  class(result) <- "cr_tl_coxlasso"
  return(result)
}

#' @title Predict CATEs from cr_tl_coxlasso Model
#'
#' @description This function predicts the CATE as the difference
#' in the absolute risk between the treatment arms for (a specified cause and)
#' a time point of interest based on the T-Learner with Cox LASSO model.
#' Here, the predicted absolute risk for treatment 0 is subtracted from the absolute
#' risk for treatment 1.
#'
#' @param object A fitted `cr_tl_coxlasso` model object returned by the `cr_tl_coxlasso` function.
#' @param newdata A data frame containing new observations for which predictions are to be made.
#' It must include the covariate columns used in the model.
#' @param t0 A numeric value specifying the time point of interest.
#' If NULL, it defaults to the value stored in the model object.
#' @param cause A numeric value indicating the cause of interest for prediction.
#' If NULL, it defaults to the cause stored in the model object.
#'
#' @return A list containing:
#' \item{tau.hat}{Estimated CATE at time t0 w.r.t. the cause of interest.}
#' \item{tau.hats}{List of estimated CATEs at time t0 w.r.t. all causes.}
#'
#' @examples
#' library(dplyr)
#' # Load example data
#' data(hd, package = "randomForestSRC")
#' # Prepare dataset
#' df <- hd %>%
#'   rename(event = status) %>%
#'   select(age, clinstg, trtgiven, time, event)
#' Z <- df %>%
#'   select(age, clinstg)
#' W <- recode(df$trtgiven, CMT = "0", RT = "1")
#' result <- cr_tl_coxlasso(Z, W, df$time, df$event, t0=20)
#' new_data <- data.frame(
#'   age = c(55, 60), clinstg = c(1,1)
#' )
#' predict(result, newdata = new_data, cause=2)$tau.hat
#' @export
predict.cr_tl_coxlasso <- function(object, newdata = NULL, t0 = NULL, cause = NULL){
  if(is.null(t0)){
    t0 = object$t0
  }
  if(is.null(cause)){
    cause = object$cause
  }
  if(is.null(newdata)){
    if(t0 != object$t0){
      tau.hats = list()

      csc.model.1 = object$csc.model.1
      csc.model.0 = object$csc.model.0

      for(current_cause in object$all.causes){
        t0_eff = min(t0, max(csc.model.1$eventTimes))
        p1 = riskRegression:::predict.CauseSpecificCox(csc.model.1, newdata=object$full_data_standardized.1, times=t0_eff, cause=current_cause)$absRisk
        t0_eff = min(t0, max(csc.model.0$eventTimes))
        p0 = riskRegression:::predict.CauseSpecificCox(csc.model.0, newdata=object$full_data_standardized.0, times=t0_eff, cause=current_cause)$absRisk

        tau.hats[[current_cause]] = p1-p0
      }
      tau.hat = tau.hats[[cause]]
    } else{
      tau.hats = object$tau.hats
      tau.hat = object$tau.hats[[cause]]
    }
  }
  else{
    newdata = data.frame(newdata)

    required_columns <- object$covariates

    if(!all(required_columns %in% colnames(newdata))){
      stop("newdata must contain columns: ", paste(required_columns, collapse = ", "))
    }

    # standardize newdata with respect to both treatment arms
    newdata.1 = newdata
    newdata.0 = newdata

    for(z in object$covariates){
      newdata.1[z] = (newdata.1[z]-object$col_means.1[z])/object$col_sds.1[z]
      newdata.0[z] = (newdata.0[z]-object$col_means.0[z])/object$col_sds.0[z]
    }

    tau.hats <- list()
    csc.model.1 = object$csc.model.1
    csc.model.0 = object$csc.model.0

    for(current_cause in object$all.causes){
      t0_eff = min(t0, max(csc.model.1$eventTimes))
      p1 = riskRegression:::predict.CauseSpecificCox(csc.model.1, newdata=newdata.1, times=t0_eff, cause=current_cause)$absRisk
      t0_eff = min(t0, max(csc.model.0$eventTimes))
      p0 = riskRegression:::predict.CauseSpecificCox(csc.model.0, newdata=newdata.0, times=t0_eff, cause=current_cause)$absRisk

      tau.hats[[current_cause]] = p1-p0
    }

    tau.hat = tau.hats[[cause]]
  }
  return(list(tau.hat=tau.hat, tau.hats=tau.hats))
}

