#' @title S-Learner with Random Survival Forest for CATE Estimation in Competing
#' Risks Survival Settings with Binary Treatment
#'
#' @description This function trains the S-Learner with a random survival forest
#' (Ishwaran et al., 2014) for competing risks survival data. It fits the model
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
#' #' To achieve cause-of-interest specific splitting inside the RSF, set `cause.specific.splits=TRUE`.
#' @param cause.specific.splits A boolean indicating whether splits should be made
#' w.r.t. the cause of interest (TRUE) or not (FALSE). Default is FALSE.
#' @param new.args.tune.rfsrc A list of additional arguments to pass to the `randomForestSRC::tune.rfsrc` function.
#'                            Only relevent if do.tune == TRUE
#' @param new.args.rfsrc A list of additional arguments to pass to the `randomForestSRC::rfsrc` function.
#'
#' @return A named list if class `cr_sl_rsf` containing:
#' \item{rfsrc.model}{The fitted competing risks forest model.}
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
#' result <- cr_sl_rsf(Z, W, hd$time, hd$event, t0=20, do.tune=FALSE)
#' # Predicted CATEs on training data w.r.t. cause of interest
#' print(result$tau.hat)
#' @export
cr_sl_rsf <- function(Z, W, time, event, t0, do.tune = TRUE, cause = 1,
                      cause.specific.splits = FALSE, new.args.tune.rfsrc = list(),
                      new.args.rfsrc = list()){
  if(!is.null(Z)){
    covariates = names(Z)
    str_formula = paste("Surv(time, event) ~", "W", "+", paste(covariates, collapse=" + "))
    standard_formula = as.formula(str_formula)

    data_combined = data.frame(time = time, event = event, W = W, Z)
  }
  else{
    stop("at least one covariate in Z required") # due to rfsrc
  }

  if(do.tune){
    args.tune.rfsrc <- list(formula = standard_formula,
                            data = data_combined,
                            splitrule = "logrankCR",
                            nodesizeTry = unique(c(5, 10, 100, sample(15:95, size = 6), sample(105:150, 4))),
                            maxIter = 6
                            )
    if(cause.specific.splits){
      args.tune.rfsrc[["cause"]] = cause
    }
    args.tune.rfsrc[names(new.args.tune.rfsrc)] <- new.args.tune.rfsrc

    tuning.results.rfsrc = do.call(randomForestSRC::tune.rfsrc, args.tune.rfsrc)

    nodesize = tuning.results.rfsrc$optimal['nodesize']
    mtry = tuning.results.rfsrc$optimal['mtry']
  }
  else{
    # this will lead to the respective default values in rfsrc
    nodesize = NULL
    mtry = NULL
  }

  args.rfsrc <- list(formula = standard_formula,
                     data = data_combined,
                     splitrule = "logrankCR",
                     nodesize = nodesize,
                     mtry = mtry,
                     ntree = 250
  )
  if(cause.specific.splits){
    args.rfsrc[["cause"]] = cause
  }
  args.rfsrc[names(new.args.rfsrc)] <- new.args.rfsrc

  rfsrc.model = do.call(randomForestSRC::rfsrc, args.rfsrc)

  # Loop over all causes to compute tau.hat for each one
  causes = sort(unique(event[event > 0]))
  tau.hats <- list()

  dataW1 <- args.rfsrc$data
  dataW1$W[1:length(dataW1$W)] <- 1
  p1 <- predict(rfsrc.model, newdata=dataW1)
  S_index <- max(which(as.numeric(p1$time.interest <= t0) == 1))

  dataW0 <- args.rfsrc$data
  dataW0$W[1:length(dataW0$W)] <- 0
  p0 <- predict(rfsrc.model, newdata=dataW0)
  for(current_cause in causes){
    tau.hats[[current_cause]] <- p1$cif[, S_index, current_cause] - p0$cif[, S_index, current_cause]
  }

  result = list(rfsrc.model = rfsrc.model,
                data = data_combined,
                covariates = covariates,
                t0 = t0,
                tau.hats = tau.hats,
                tau.hat = tau.hats[[cause]],
                cause = cause,
                all.causes = causes
  )
  class(result) <- "cr_sl_rsf"

  return(result)
}

#' @title Predict CATEs from cr_sl_rsf Model
#'
#' @description This function predicts the CATE as the difference
#' in the absolute risk between the treatment arms for (a specified cause and) a time point of interest.
#' Here, the predicted absolute risk for treatment 0 is subtracted from the absolute
#' risk for treatment 1.
#'
#' @param object A fitted `cr_sl_rsf` model object returned by the `cr_sl_rsf` function.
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
#' result <- cr_sl_rsf(Z, W, hd$time, hd$event, t0=20, do.tune=FALSE)
#'
#' new_data <- data.frame(
#'   age = c(55, 60),
#'   sex = factor(c("M", "F")),
#'   medwidsi = factor(c("L", "N"), levels = c("L", "N", "S")),
#'   clinstg = factor(c("1", "2"))
#' )
#' predict(result, newdata=new_data)$tau.hat
#' @export
predict.cr_sl_rsf <- function(object, newdata = NULL, t0 = NULL, cause = NULL){
  if(is.null(t0)){
    t0 = object$t0
  }
  if(is.null(cause)){
    cause = object$cause
  }
  if(is.null(newdata)){
    if(t0 != object$t0){
      tau.hats = list()
      rfsrc.model = object$rfsrc.model

      dataW1 <- object$data
      dataW1$W[1:length(dataW1$W)] <- 1
      p1 <- predict(rfsrc.model, newdata=dataW1)
      S_index <- max(which(as.numeric(p1$time.interest <= t0) == 1))

      dataW0 <- object$data
      dataW0$W[1:length(dataW0$W)] <- 0
      p0 <- predict(rfsrc.model, newdata=dataW0)
      for(current_cause in object$all.causes){ # TODO: we do not have to predict it again and again for each cause.
        tau.hats[[current_cause]] <- p1$cif[, S_index, current_cause] - p0$cif[, S_index, current_cause]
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
    N = nrow(newdata)
    rfsrc.model = object$rfsrc.model

    dataW1 <- newdata
    dataW1$W <- factor(rep(1, N), levels = c(0, 1))
    p1 <- predict(rfsrc.model, newdata=dataW1)
    S_index <- max(which(as.numeric(p1$time.interest <= t0) == 1))

    dataW0 <- newdata
    dataW0$W <- factor(rep(0, N), levels = c(0, 1))
    p0 <- predict(rfsrc.model, newdata=dataW0)
    for (current_cause in object$all.causes) {
      tau.hats[[current_cause]] <- p1$cif[, S_index, current_cause] - p0$cif[, S_index, current_cause]
    }
    tau.hat = tau.hats[[cause]]
  }
  return(list(tau.hat=tau.hat, tau.hats=tau.hats))
}

