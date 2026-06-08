#' @title S-Learner with Cox LASSO Regression Model for CATE Estimation in Competing
#' Risks Survival Settings with Binary Treatment
#'
#' @description This function trains the S-Learner with Cox LASSO regression model for competing risks
#' survival data. It fits the LASSO-regularized Cox models for each cause using the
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
#' @return A named list of class `cr_sl_coxlasso` containing:
#' \item{csc.model}{The fitted CSC model object.}
#' \item{col_means}{Named numeric vector of mean values of treatment and covariates.}
#' \item{col_sds}{Named numeric vector of sd values of treatment and covariates.}
#' \item{t0}{The time point for risk estimation.}
#' \item{cause}{The cause of interest.}
#' \item{all.causes}{Numeric vector specifying all causes present.}
#' \item{covariates}{Names of covariates used in the model.}
#' \item{data}{The data used in fitting the model as a data.frame.}
#' \item{data_standardized}{The data used with standardized covariates and treatment.}
#' \item{tau.hats}{List of estimated CATEs at time t0 w.r.t. all causes.}
#' \item{tau.hat}{Estimated CATE at time t0 w.r.t. the cause of interest.}
#' @examples
#' library(dplyr)
#' # Load example data
#' data(hd, package = "randomForestSRC")
#' # Prepare dataset
#' df <- hd %>%
#'   rename(event = status) %>%
#'   select(age, trtgiven, time, event)
#' Z <- df %>%
#'   select(age)
#' W <- recode(df$trtgiven, CMT = "0", RT = "1")
#' result <- cr_sl_coxlasso(Z, W, df$time, df$event, t0=20)
#' # Predicted CATEs on training data w.r.t. cause of interest
#' print(result$tau.hat)
#' @export
cr_sl_coxlasso <- function(Z, W, time, event, t0, cause=1,
                           lambda_seq = c(0, 10^seq(-2,2,by=0.05))){
  if(!is.null(Z)){
    covariates = names(Z)
    str_formula = paste("prodlim::Hist(time, event) ~", "W", "+", paste(covariates, collapse=" + "))
    standard_formula = as.formula(str_formula)

    data_combined = data.frame(time = time, event = event, W = W, Z)
  }
  else{
    stop("at least one covariate in Z required") # due to glmnet
  }

  data_combined$W = as.numeric(as.character(data_combined$W))
  causes = sort(unique(event[event > 0]))

  # data ZW is the not standardized data.frame without time and event columns
  dataZW = data_combined[, c("W", covariates)]
  colnames(dataZW) = c("W", covariates)
  data_standardized = scale(dataZW)
  col_means = attr(data_standardized, "scaled:center")
  col_sds = attr(data_standardized, "scaled:scale")
  data_standardized = data.frame(data_standardized, time, event)

  args.CSC = list(formula = standard_formula,
                  data = data_standardized,
                  surv.type = "hazard"
  )

  lasso_coefficients <- list()

  for(current_cause in causes){
    current_status = ifelse(event == current_cause, 1, 0)
    df_y = data.frame(time = time, status = current_status)

    cv_fit <- glmnet::cv.glmnet(x = as.matrix(dataZW), y = survival::Surv(df_y$time, df_y$status),
                        family="cox", type.measure="C", alpha=1,
                        nfolds=5, standardize=T,
                        lambda=lambda_seq)

    final_fit <- glmnet::glmnet(x = as.matrix(data_standardized[, c("W", covariates)]),
                        y = survival::Surv(df_y$time, df_y$status),
                        family="cox", type.measure="C", alpha=1,
                        standardize=F,
                        lambda=cv_fit$lambda.min)

    lasso_coefficients[[current_cause]] = as.vector(coef(final_fit))
  }
  # create CSC object based on the estimated cause-specific coefficients
  args.CSC[["init"]] = lasso_coefficients
  args.CSC[["iter.max"]] = 0
  csc.model = do.call(myCSC, args.CSC)

  tau.hats = list()
  for(current_cause in causes){
    dataW1 = args.CSC$data
    dataW1$W[1:length(dataW1$W)] <- 1
    dataW1$W = (dataW1$W - col_means["W"])/col_sds["W"]
    t0_eff = min(t0, max(csc.model$eventTimes))
    p1 = riskRegression:::predict.CauseSpecificCox(csc.model, newdata=dataW1, times=t0_eff, cause=current_cause)$absRisk

    dataW0 = args.CSC$data
    dataW0$W[1:length(dataW0$W)] <- 0
    dataW0$W = (dataW0$W - col_means["W"])/col_sds["W"]
    p0 = riskRegression:::predict.CauseSpecificCox(csc.model, newdata=dataW0, times=t0_eff, cause=current_cause)$absRisk

    tau.hats[[current_cause]] = p1-p0
  }

  result <- list(
    csc.model = csc.model,
    col_means = col_means,
    col_sds = col_sds,
    t0 = t0,
    cause = cause,
    all.causes = causes,
    covariates = covariates,
    data = data_combined, # W factor
    data_standardized = data_standardized, # W numeric
    tau.hat = tau.hats[[cause]],
    tau.hats = tau.hats
  )

  class(result) <- "cr_sl_coxlasso"
  return(result)
}


#' @title Predict CATEs from cr_sl_coxlasso Model
#'
#' @description This function predicts the CATE as the difference
#' in the absolute risk between the treatment arms for (a specified cause and) a time point of interest.
#' Here, the predicted absolute risk for treatment 0 is subtracted from the absolute
#' risk for treatment 1.
#'
#' @param object A fitted `cr_sl_coxlasso` model object returned by the `cr_sl_coxlasso` function.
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
#'   select(age, trtgiven, time, event)
#' Z <- df %>%
#'   select(age)
#' W <- recode(df$trtgiven, CMT = "0", RT = "1")
#' result <- cr_sl_coxlasso(Z, W, df$time, df$event, t0=20)
#' new_data <- data.frame(
#'   age = c(55, 60)
#' )
#' predict(result, newdata = new_data, cause=2)$tau.hat
#' @export
predict.cr_sl_coxlasso <- function(object, newdata = NULL, t0 = NULL, cause = NULL){
  if(is.null(t0)){
    t0 = object$t0
  }
  if(is.null(cause)){
    cause = object$cause
  }
  if(is.null(newdata)){
    if(t0 != object$t0){
      tau.hats = list()
      for(current_cause in object$all.causes){
        csc.model = object$csc.model

        dataW1 <- object$data_standardized
        dataW1$W[1:length(dataW1$W)] <- 1
        dataW1$W = (dataW1$W - object$col_means["W"])/object$col_sds["W"]
        t0_eff = min(t0, max(object$csc.model$eventTimes))
        p1 <- riskRegression:::predict.CauseSpecificCox(csc.model, newdata=dataW1, times=t0_eff, cause=current_cause)$absRisk

        dataW0 <- object$data_standardized
        dataW0$W[1:length(dataW0$W)] <- 0
        dataW0$W = (dataW0$W - object$col_means["W"])/object$col_sds["W"]
        p0 <- riskRegression:::predict.CauseSpecificCox(csc.model, newdata=dataW0, times=t0_eff, cause=current_cause)$absRisk

        tau.hats[[current_cause]] <- p1 - p0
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

    if (!all(required_columns %in% colnames(newdata))) {
      stop("newdata must contain columns: ", paste(required_columns, collapse = ", "))
    }

    for(z in object$covariates){
      newdata[z] = (newdata[z]-object$col_means[z])/object$col_sds[z]
    }

    tau.hats <- list()
    for (current_cause in object$all.causes) {
      N = nrow(newdata)

      dataW1 <- newdata
      dataW1$W <- rep(1, N)
      dataW1$W = (dataW1$W - object$col_means["W"])/object$col_sds["W"]
      t0_eff = min(t0, max(object$csc.model$eventTimes))
      p1 <- riskRegression:::predict.CauseSpecificCox(object$csc.model, newdata=dataW1, times=t0_eff, cause=current_cause)$absRisk

      dataW0 <- newdata
      dataW0$W <- rep(0, N)
      dataW0$W = (dataW0$W - object$col_means["W"])/object$col_sds["W"]
      p0 <- riskRegression:::predict.CauseSpecificCox(object$csc.model, newdata=dataW0, times=t0_eff, cause=current_cause)$absRisk

      tau.hats[[current_cause]] <- p1 - p0
    }

    tau.hat = tau.hats[[cause]]
  }
  return(list(tau.hat=tau.hat, tau.hats=tau.hats))
}

