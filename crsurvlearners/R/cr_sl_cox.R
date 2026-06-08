#' @title S-Learner with Cox Regression Model for CATE Estimation in Competing
#' Risks Survival Settings with Binary Treatment
#'
#' @description This function trains the S-Learner with Cox regression model for competing risks
#' survival data. It fits Cox models for each cause using the
#' provided covariates and treatment groups to estimate the CATE as the difference
#' in the absolute risk between the treatment arms (for a specified cause of interest).
#' Here, the predicted absolute risk for
#' treatment 0 is subtracted from the absolute risk for treatment 1.
#'
#' @param Z A data frame or matrix of covariates to be included in the model.
#' @param W A factor (0 or 1) representing the treatment group.
#' @param time A numeric vector of event/censoring times.
#' @param event A numeric vector indicating the event status (0 for censoring, 1, 2, ... for the competing events).
#' @param t0 A numeric value specifying the time point of interest at which absolute risks are estimated.
#' @param cause A numeric value specifying the cause of interest (default is 1).
#' @param new.args.CSC A list of additional arguments to pass to the `riskRegression::CSC` function.
#'        By default, all variables are considered as additive in the model.
#'
#' @return A named list of class `cr_sl_cox` containing:
#' \item{csc.model}{The fitted CSC model object.}
#' \item{data}{The data used in fitting the model as a data.frame.}
#' \item{covariates}{Names of covariates used in the model.}
#' \item{t0}{The time point for risk estimation.}
#' \item{tau.hats}{List of estimated CATEs at time t0 w.r.t. all causes.}
#' \item{tau.hat}{Estimated CATE at time t0 w.r.t. the cause of interest.}
#' \item{cause}{The cause of interest.}
#' \item{all.causes}{Numeric vector specifying all causes present.}
#'
#' @examples
#' library(dplyr)
#'
#' # Load example data
#' data(hd, package = "randomForestSRC")
#' # Prepare dataset
#' hd <- hd %>%
#'   rename(event = status) %>%
#'   mutate(clinstg = factor(clinstg))
#' Z <- hd[, c("age", "sex", "medwidsi", "clinstg")]
#' W <- recode(hd$trtgiven, CMT = "0", RT = "1")
#' result <- cr_sl_cox(Z, W, hd$time, hd$event, t0=20)
#' # Predicted CATEs on training data w.r.t. cause of interest
#' print(result$tau.hat)
#' @export
cr_sl_cox <- function(Z, W, time, event, t0, cause = 1, new.args.CSC = list()){
  if(!is.null(Z)){
    covariates = names(Z)
    str_formula = paste("Hist(time, event) ~", "W", "+", paste(covariates, collapse=" + "))
    standard_formula = as.formula(str_formula)

    data_combined = data.frame(time = time, event = event, W = W, Z)

  }
  else{
    covariates = NULL
    str_formula = paste("Hist(time, event) ~", "W")
    standard_formula = as.formula(str_formula)

    data_combined = data.frame(time = time, event = event, W = W)
  }

  args.CSC = list(formula = standard_formula,
                  data = data_combined,
                  surv.type = "hazard"
                  )

  args.CSC[names(new.args.CSC)] = new.args.CSC

  csc.model = do.call(riskRegression::CSC, args.CSC)

  tau.hats <- list()
  causes = sort(unique(event[event > 0]))
  # Loop over all causes to compute tau.hat for each one
  for(current_cause in causes){
    dataW1 <- args.CSC$data
    dataW1$W[1:length(dataW1$W)] <- 1
    t0_eff = min(t0, max(csc.model$eventTimes))
    p1 <- predict(csc.model, newdata=dataW1, times=t0_eff, cause=current_cause)$absRisk

    dataW0 <- args.CSC$data
    dataW0$W[1:length(dataW0$W)] <- 0
    p0 <- predict(csc.model, newdata=dataW0, times=t0_eff, cause=current_cause)$absRisk

    tau.hats[[current_cause]] <- p1 - p0
  }

  result = list(csc.model = csc.model,
                data = args.CSC$data,
                covariates = covariates,
                t0 = t0,
                tau.hats = tau.hats,
                tau.hat = tau.hats[[cause]],
                cause = cause,
                all.causes = causes
                )

  class(result) = "cr_sl_cox"

  return(result)
}

#' @title Predict CATEs from cr_sl_cox Model
#'
#' @description This function predicts the CATE as the difference
#' in the absolute risk between the treatment arms for (a specified cause and) a time point of interest.
#' Here, the predicted absolute risk for treatment 0 is subtracted from the absolute
#' risk for treatment 1.
#'
#' @param object A fitted `cr_sl_cox` model object returned by the `cr_sl_cox` function.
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
#'
#' # Load example data
#' data(hd, package = "randomForestSRC")
#' hd <- hd %>%
#'   rename(event = status) %>%
#'   mutate(clinstg = factor(clinstg))
#' Z <- hd[, c("age", "sex", "medwidsi", "clinstg")]
#' W <- recode(hd$trtgiven, CMT = "0", RT = "1")
#' result <- cr_sl_cox(Z, W, hd$time, hd$event, t0=20)
#'
#' new_data <- data.frame(
#'   age = c(55, 60),
#'   sex = factor(c("M", "F")),
#'   medwidsi = factor(c("L", "N"), levels = c("L", "N", "S")),
#'   clinstg = factor(c("1", "2"))
#' )
#' predict(result, newdata=new_data)$tau.hat
#' @export
predict.cr_sl_cox <- function(object, newdata = NULL, t0 = NULL, cause = NULL){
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

        dataW1 <- object$data
        dataW1$W[1:length(dataW1$W)] <- 1
        t0_eff = min(t0, max(object$csc.model$eventTimes))
        p1 <- predict(csc.model, newdata=dataW1, times=t0_eff, cause=current_cause)$absRisk

        dataW0 <- object$data
        dataW0$W[1:length(dataW0$W)] <- 0
        p0 <- predict(csc.model, newdata=dataW0, times=t0_eff, cause=current_cause)$absRisk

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

    tau.hats <- list()
    for (current_cause in object$all.causes) {
      N = nrow(newdata)

      dataW1 <- newdata
      dataW1$W <- factor(rep(1, N), levels = c(0, 1))
      t0_eff = min(t0, max(object$csc.model$eventTimes))
      p1 <- predict(object$csc.model, newdata=dataW1, times=t0_eff, cause=current_cause)$absRisk

      dataW0 <- newdata
      dataW0$W <- factor(rep(0, N), levels = c(0, 1))
      p0 <- predict(object$csc.model, newdata=dataW0, times=t0_eff, cause=current_cause)$absRisk

      tau.hats[[current_cause]] <- p1 - p0
    }

    tau.hat = tau.hats[[cause]]
  }
  return(list(tau.hat=tau.hat, tau.hats=tau.hats))
}


