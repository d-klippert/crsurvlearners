#' @title T-Learner with Random Survival Forest for CATE Estimation in Competing
#' Risks Survival Settings with Binary Treatment
#'
#' @description This function trains the T-Learner with random survival forests
#' (Ishwaran et al., 2014) for competing risks survival data. It fits two forest models
#' using the provided covariates and treatment groups to estimate the CATE as the
#' difference in the absolute risk between the treatment arms (for a specified
#' cause of interest). Here, the predicted absolute risk for
#' treatment 0 is subtracted from the absolute risk for treatment 1.
#'
#' @param Z A data frame or matrix of covariates to be included in the model.
#' @param W A factor (0 or 1) representing the treatment group.
#' @param time A numeric vector of event/censoring times.
#' @param event A numeric vector indicating the event status (0 for censoring, 1, 2, ... for the competing events).
#' @param t0 A numeric value specifying the time point of interest at which absolute risks are estimated.
#' @param do.tune A boolean value specifying whether the parameters `mtry` and `nodesize`
#'                for the function `randomForestSRC::rfsrc` should be tuned.
#' @param cause A numeric value specifying the cause of interest (default is 1).
#' To achieve cause-of-interest specific splitting inside the RSF, set `cause.specific.splits=TRUE`.
#' @param cause.specific.splits A boolean indicating whether splits should be made
#' w.r.t. the cause of interest (TRUE) or not (FALSE). Default is FALSE.
#' @param new.args.tune.rfsrc A list of additional arguments to pass to the `randomForestSRC::tune.rfsrc` function.
#' Only relevant if do.tune == TRUE.
#' @param new.args.rfsrc A list of additional arguments to pass to the `randomForestSRC::rfsrc` function.
#'
#' @return A named list of class `cr_tl_rsf` containing:
#' \item{rfsrc.model.1}{The fitted competing risks forest model for treatment arm 1.}
#' \item{rfsrc.model.0}{The fitted competing risks forest model for treatment arm 0.}
#' \item{data}{The data used in fitting the model as a data.frame.}
#' \item{covariates}{Names of covariates used in the model.}
#' \item{t0}{The time point for risk estimation.}
#' \item{tau.hats}{List of estimated CATEs at time t0 w.r.t. all causes.}
#' \item{tau.hat}{Estimated CATE at time t0 w.r.t. the cause of interest.}
#' \item{cause}{The cause of interest.}
#' \item{all.causes}{Numeric vector specifying all causes present.}
#'
#' @references Ishwaran H., T. A. Gerds, U. B. Kogalur, R. D. Moore, S. J. Gange \& B. M. Lau (2014).
#' Random survival forests for competing risks. Biostatistics, 15(4), 757-773.
#'
#' @examples
#' library(randomForestSRC)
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
#' result <- cr_tl_rsf(Z, W, hd$time, hd$event, t0=20, do.tune=FALSE)
#' # Predicted CATEs on training data w.r.t. cause of interest
#' print(result$tau.hat)
#' @export
cr_tl_rsf <- function(Z, W, time, event, t0, do.tune = TRUE, cause = 1,
                      cause.specific.splits = FALSE, new.args.tune.rfsrc = list(),
                      new.args.rfsrc = list()){
  if(!is.null(Z)){
    covariates = names(Z)
    str_formula = paste("Surv(time, event) ~", paste(covariates, collapse=" + "))
    standard_formula = as.formula(str_formula)

    data_combined = data.frame(time = time, event = event, W = W, Z)
  }
  else{
    stop("at least one covariate in Z required") # due to rfsrc
  }

  # create data.frames stratified by treatment:
  data1 <- data_combined[which(data_combined$W == 1),]
  data0 <- data_combined[which(data_combined$W == 0),]
  if(do.tune){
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
  args.rfsrc.0[names(new.args.rfsrc)] <- new.args.rfsrc
  args.rfsrc.1[names(new.args.rfsrc)] <- new.args.rfsrc


  # Train the two models
  rfsrc.model.1 = do.call(randomForestSRC::rfsrc, args.rfsrc.1)
  rfsrc.model.0 = do.call(randomForestSRC::rfsrc, args.rfsrc.0)

  # Obtain predictions
  p1 = predict(rfsrc.model.1, newdata = data_combined)
  p0 = predict(rfsrc.model.0, newdata = data_combined)

  index1 = max(which(as.numeric(p1$time.interest <= t0) == 1))
  index0 = max(which(as.numeric(p0$time.interest <= t0) == 1))

  # Loop over all causes
  causes = sort(unique(event[event > 0]))
  tau.hats <- list()
  for(current_cause in causes){
    tau.hats[[current_cause]] <- p1$cif[, index1, current_cause] - p0$cif[, index0, current_cause]
  }

  result = list(rfsrc.model.1 = rfsrc.model.1,
                rfsrc.model.0 = rfsrc.model.0,
                data = data_combined,
                covariates = covariates,
                t0 = t0,
                tau.hats = tau.hats,
                tau.hat = tau.hats[[cause]],
                cause = cause,
                all.causes = causes
  )
  class(result) <- "cr_tl_rsf"

  return(result)
}

#' @title Predict CATEs from cr_tl_rsf Model
#'
#' @description This function predicts the CATE as the difference
#' in the absolute risk between the treatment arms for (a specified cause and)
#' a time point of interest based on the T-Learner with competing risks random
#' survival forest model.
#' Here, the predicted absolute risk for treatment 0 is subtracted from the absolute
#' risk for treatment 1.
#'
#' @param object A fitted `cr_tl_rsf` model object returned by the `cr_tl_rsf` function.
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
#' result <- cr_tl_rsf(Z, W, hd$time, hd$event, t0=20, do.tune=FALSE)
#'
#' new_data <- data.frame(
#'   age = c(55, 60),
#'   sex = factor(c("M", "F")),
#'   medwidsi = factor(c("L", "N"), levels = c("L", "N", "S")),
#'   clinstg = factor(c("1", "2"))
#' )
#' predict(result, newdata=new_data)$tau.hat
#' @export
predict.cr_tl_rsf <- function(object, newdata = NULL, t0 = NULL, cause = NULL){
  if(is.null(t0)){
    t0 = object$t0
  }
  if(is.null(cause)){
    cause = object$cause
  }
  if(is.null(newdata)){
    if(t0 != object$t0){
      tau.hats = list()

      # Models
      rfsrc.model.1 = object$rfsrc.model.1
      rfsrc.model.0 = object$rfsrc.model.0

      # Obtain predictions
      p1 = predict(rfsrc.model.1, newdata = object$data)
      p0 = predict(rfsrc.model.0, newdata = object$data)

      index1 = max(which(as.numeric(p1$time.interest <= t0) == 1))
      index0 = max(which(as.numeric(p0$time.interest <= t0) == 1))

      for(current_cause in object$all.causes){
        tau.hats[[current_cause]] <- p1$cif[, index1, current_cause] - p0$cif[, index0, current_cause]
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

    # Models
    rfsrc.model.1 = object$rfsrc.model.1
    rfsrc.model.0 = object$rfsrc.model.0

    # Predictions
    p1 <- predict(rfsrc.model.1, newdata=newdata)
    p0 <- predict(rfsrc.model.0, newdata=newdata)

    index1 <- max(which(as.numeric(p1$time.interest <= t0) == 1))
    index0 <- max(which(as.numeric(p0$time.interest <= t0) == 1))

    for (current_cause in object$all.causes) {
      tau.hats[[current_cause]] <- p1$cif[, index1, current_cause] - p0$cif[, index0, current_cause]
    }

    tau.hat = tau.hats[[cause]]
  }
  return(list(tau.hat=tau.hat, tau.hats=tau.hats))
}

