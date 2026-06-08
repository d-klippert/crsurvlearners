#' @title CATE Estimation using Meta-Learners in Competing Risks Survival Settings with Binary Treatment
#'
#' @description This function trains a meta-learner of choice
#' (set `ml` to `s`, `t`, `x`, `m`, `r` or `dr`)
#' to estimate CATEs for competing risks survival data with binary treatment.
#' Each learning algorithm requires the additional specification of a risk model and/or CATE model.
#' Possible options for risk models are Cox, Cox LASSO and random survival forests for
#' competing risks (see function input `riskmod`), whereas the CATE can be modeled via
#' random forests or elastic net regression (see function input `catemod`).
#'
#' @param Z A data frame or matrix of covariates to be included in the model.
#' @param W A factor (0 or 1) representing the treatment group.
#' @param time A numeric vector of event/censoring times.
#' @param event A numeric vector indicating the event status (0 for censoring, 1, 2, ... for the competing events).
#' @param t0 A numeric value specifying the time point of interest at which absolute risks are estimated.
#' @param cause A numeric value specifying the cause of interest (default is 1).
#' @param ml A character value indicating the meta-learner, `s` (default), `t`, `x`, `m`, `r` or `dr`.
#' @param riskmod A character value indicating the type of risk model (default is `cox`).
#' Possible options are `cox`, `coxlasso` and `rsf` (competing risks random survival forest).
#' @param catemod A character value indicating the type of CATE model (default is `rf`).
#' Possible options are `rf` (random forest) and `elnet` (elastic net regression).
#' @param silent A boolean value indicating whether meta-learner function name
#' should be printed to the console. Set to FALSE for printing on console (default is TRUE).
#' @param ... Additional arguments passed to the selected meta-learner function.
#'
#' @return A named list of the class corresponding to the chosen meta-learner,
#' e.g. `cr_sl_cox` for the S-Learner with Cox regression risk model.
#'
#' @examples
#' library(dplyr)
#' # Load example data
#' data(hd, package = "randomForestSRC")
#' #' # Prepare dataset
#' hd <- hd %>%
#'   rename(event = status) %>%
#'   mutate(clinstg = factor(clinstg))
#' Z <- hd[, c("age", "sex", "medwidsi", "clinstg")]
#' W <- recode(hd$trtgiven, CMT = "0", RT = "1")
#' result = cr_cate(Z, W, hd$time, hd$event, t0=20, cause=1, ml="s", riskmod="cox",
#'                  silent=F, new.args.CSC = list(ties = "breslow"))
#' # predictions on training data:
#' print(result$tau.hat)
#' # predictions on new data:
#' new_data <- data.frame(
#'   age = c(55, 60),
#'   sex = factor(c("M", "F")),
#'   medwidsi = factor(c("L", "N"), levels = c("L", "N", "S")),
#'   clinstg = factor(c("1", "2"))
#' )
#' predict(result, newdata=new_data)$tau.hat
#' @export
cr_cate <- function(Z, W, time, event, t0, cause = 1,
                    ml = c("s", "t", "x", "m", "r", "dr"),
                    riskmod = c("cox", "coxlasso", "rsf"),
                    catemod = c("rf", "elnet"),
                    silent = TRUE, ...){
  ml = match.arg(ml)
  riskmod = match.arg(riskmod)
  catemod = match.arg(catemod)
  mlname = paste0(ml, "l")
  if(ml %in% c("s", "t")){
    lrn_fct = paste("cr", mlname, riskmod, sep="_")
  } else if(ml == "m"){
    lrn_fct = paste("cr", mlname, catemod, sep="_")
  } else{
    lrn_fct = paste("cr", mlname, riskmod, catemod, sep="_")
  }
  if(!silent){ # print selected learning algorithm
    print(paste("execute", lrn_fct))
  }
  args <- c(list(Z = Z, W = W, time = time, event = event, t0 = t0), list(...))
  result = do.call(lrn_fct, args)
  return(result)
}

