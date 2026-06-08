#' Calculate Baseline Covariate Function
#'
#' This function calculates the baseline covariate function similar to Xu et al. (2022).
#'
#' @param Z A matrix of covariates.
#' @param g A data frame containing model specifications, see `specify_data()`.
#' @param beta_1 A coefficient affecting linear terms (default is 1).
#' @param beta_2 A coefficient affecting nonlinear terms (default is 0.99).
#' @param beta_3 A coefficient affecting interaction terms (default is 0.33).
#' @param p An integer indicating the effective covariate dimensionality (default is 25).
#'
#' @return A numeric vector representing the values of the baseline covariate function..
#'
#' @references Xu, Y., Ignatiadis, N., Sverdrup, E., Fleming, S., Wager, S., &; Shah, N.
#' (2022). Survlearners: Metalearners for survival data (R package version 0.0.1).
f_R <- function(Z, g, beta_1 = 1, beta_2 = 0.99, beta_3 = 0.33){
  # Calculate the baseline covariate function
  if(g$type_R == "linear"){
    if(g$p_R == 1){
      return(beta_1 * Z[,1])
    }
    else{
      p = g$p_R
      return(apply(Z * beta_1, MARGIN = 1, sum)/sqrt(p))
    }
  }
  if(g$type_R == "nonlinear"){
    if(g$p_R == 1){
      return(beta_2 * as.numeric(Z[,1] > 0.5))
    }
    else if(g$p_R == 2){
      return(beta_2 * as.numeric(Z[,1] > 0.5) + beta_2 * as.numeric(Z[,2] > 0.5))
    }
    else{
      if(g$p_R %% 2 == 0){
        pro = (Z[, seq(2, g$p_R-2, by = 2)] > 0.5)*(Z[, seq(3, g$p_R-1, by = 2)] > 0.5)
        return(beta_2 * as.numeric(Z[,1] > 0.5) + beta_3 * apply(pro, MARGIN = 1, sum)
               + beta_2 * as.numeric(Z[,g$p_R] > 0.5))
      }
      else{
        pro = (Z[, seq(2, g$p_R-1, by = 2)] > 0.5)*(Z[, seq(3, g$p_R, by = 2)] > 0.5)
        return(beta_2 * as.numeric(Z[,1] > 0.5) + beta_3 * apply(pro, MARGIN = 1, sum))
      }
    }
    #if(g$p_R == 25){
    #  pro = (Z[, seq(2, 24, by = 2)] > 0.5)*(Z[, seq(3, 25, by = 2)] > 0.5)
    #  return(beta_2 * as.numeric(Z[,1] > 0.5) + beta_3 * apply(pro, MARGIN = 1, sum))
    #}
  }
}

#' Calculate Treatment Covariate Interaction Function
#'
#' This function calculates the treatment covariate interaction function similar to Xu et al. (2022).
#'
#' @param Z A matrix of covariates.
#' @param W A binary treatment indicator vector.
#' @param g A data frame containing model specifications, see `specify_data()`.
#' @param gamma_2 A coefficient affecting nonlinear terms in the nonlinear case
#'                with `g$p` greater than 2 (default is 0.99).
#' @param gamma_3 A coefficient affecting nonlinear covariate-interaction terms
#'                (default is 0.33).
#'
#' @return A numeric vector representing the values of the treatment covariate interaction function.
#'
#' @references Xu, Y., Ignatiadis, N., Sverdrup, E., Fleming, S., Wager, S., &; Shah, N.
#' (2022). Survlearners: Metalearners for survival data (R package version 0.0.1).
f_tau <- function(Z, W, g, gamma_2 = 0.99, gamma_3 = 0.33){
  # Calculate the treatment covariate interaction function
  if(g$type_tau == "linear"){
    if(g$p_tau == 1){
      return((-0.5 - g$gamma_1 * Z[,2])*W)
    }
    else{
      return((-0.5 - apply( g$gamma_1 * Z/sqrt(g$p), MARGIN = 1, sum))*W)
    }
  }
  if(g$type_tau == "nonlinear"){
    if(g$p_tau == 1){
      return((-0.5 - g$gamma_1 * as.numeric(Z[,1] > 0.5))*W)
    }
    else if(g$p_tau == 2){
      return((-0.5 - g$gamma_1 * as.numeric(Z[,1] > 0.5) - gamma_1 * as.numeric(Z[,2] > 0.5))*W)
    }
    else{
      if(g$p_R %% 2 == 0){
        pro = (Z[, seq(2, g$p_tau-2, by = 2)] > 0.5)*(Z[, seq(3, g$p_tau-1, by = 2)] > 0.5)
        return((-0.5 - gamma_2 * as.numeric(Z[,1] > 0.5) - gamma_3 * apply(pro, MARGIN = 1, sum)
                - gamma_2 * as.numeric(Z[,g$p_tau] > 0.5))*W)
      }
      else{
        pro = (Z[, seq(2, g$p_tau-1, by = 2)] > 0.5)*(Z[, seq(3, g$p_tau, by = 2)] > 0.5)
        return((-0.5 - gamma_2 * as.numeric(Z[,1] > 0.5) - gamma_3 * apply(pro, MARGIN = 1, sum))*W)
      }
    }
    # if(g$p_tau == 25){
    #   pro = (Z[, seq(2, 24, by = 2)] > 0.5)*(Z[, seq(3, 25, by = 2)] > 0.5)
    #   return((-0.5 - gamma_2 * as.numeric(Z[,1] > 0.5) - gamma_3 * apply(pro, MARGIN = 1, sum))*W)
    # }
  }
}

#' Calculate Cause-1-Specific Hazard
#'
#' This function calculates cause-1-secific hazard at the time point of interest.
#'
#' @param t Numeric; the time point of interest.
#' @param Z A matrix of covariates.
#' @param W A binary treatment indicator vector.
#' @param g A data frame containing model specifications, see `specify_data()`.
#'
#' @return A numeric vector representing the value of the cause-1-specific hazard.
alpha_1 <- function(t, Z, W, g){
  # Calculates the cause-1-specific hazard
  R = f_R(Z, g)
  tau = f_tau(Z, W, g)
  return(g$theta * sqrt(t)/2 * exp(R+tau))
}

#' Calculate Cause-2-Specific Hazard
#'
#' This function calculates cause-2-specific hazard at the time point of interest.
#'
#' @param t Numeric; the time point of interest.
#' @param Z A matrix of covariates.
#' @param W A binary treatment indicator vector.
#' @param g A data frame containing model specifications, see `specify_data()`.
#'
#' @return A numeric vector representing the value of the cause-2-specific hazard.
alpha_2 <- function(t, Z, W, g){
  # Calculates the cause-2-specific hazard
  R = f_R(Z, g)
  tau = f_tau(Z, W, g)
  return((1-g$theta) * sqrt(t)/2 * exp(R+tau))
}

#' Calculate All-Cause Hazard
#'
#' This function calculates the all-cause hazard at the time point of interest.
#' The all-cause hazard is based on Xu et al. (2022).
#'
#' @param t Numeric; the time point of interest.
#' @param Z A matrix of covariates.
#' @param W A binary treatment indicator vector.
#' @param g A data frame containing model specifications, see `specify_data()`.
#'
#' @return A numeric vector representing the value of the all-cause hazard.
#'
#' @references Xu, Y., Ignatiadis, N., Sverdrup, E., Fleming, S., Wager, S., &; Shah, N.
#' (2022). Survlearners: Metalearners for survival data (R package version 0.0.1).
alpha_all <- function(t, Z, W, g){
  # Calculates the all-cause hazard
  return(alpha_1(t, Z, W, g)+
           alpha_2(t, Z, W, g))
}

#' Generate Survival Times
#'
#' This function samples survival times from a Cox-Weibull model with hazard
#' given by \eqn{\lambda_i(t|Z_i) = l \cdot v \cdot t^{(v−1)} \cdot \exp(Z_i^\top \beta)}.
#'
#' @param n The number of generated samples.
#' @param Z A matrix of covariates.
#' @param W A binary treatment indicator vector.
#' @param g A data frame containing model specifications, see `specify_data()`.
#' @param v Numeric; the shape parameter for the Cox-Weibull model (default is 0.5).
#' @param l Numeric; the scale parameter for the Cox-Weibull model (default is 1).
#'
#' @return A numeric vector representing the sampled survival times.
generate_T <- function(n, Z, W, g, v = 0.5, l = 1){
  # generate survival times for Cox-Weibull with shape v = 0.5 and scale l = 1
  R = f_R(Z, g)
  tau = f_tau(Z, W, g)
  return(pmin((-log(runif(n)) / (l * exp(R + tau)))^(1/v), g$Y.max+rnorm(n, 0, 0.001)))
}

#' Generate Censoring Times
#'
#' This function samples censoring times from a Weibull distribution parametrized
#' with scale `g$c_scale` and shape `g$c_shape` in terms of the parametrization
#' in Bender et al. (2005).
#'
#' @param n The number of generated samples.
#' @param g A data frame containing model specifications, see `specify_data()`.
#'
#' @return A numeric vector representing the sampled censoring times.
#'
#' @references Bender, R., Augustin, T. and Blettner, M. (2005), Generating
#' survival times to simulate Cox proportional hazards models. Statist. Med., 24: 1713-1723.
generate_C <- function(n, g){
  shape_par = g$c_shape
  scale_par = g$c_scale^(-1/shape_par)
  return(rweibull(n, shape = shape_par, scale = scale_par))
}

#' Specify Data Parameters for Simulating Competing Risks Survival Data
#'
#' This function creates a data frame containing model specifications for
#' simulating competing risks survival data with 2 competing events. It allows
#' to define various parameters related to the hazard complexity, the share of
#' type 1 events, the propensity score, the treatment heterogeneity,
#' the censoring rate as well as further data features.
#'
#' @param type_R A character string specifying the type of the baseline covariate
#'               function. Accepted values are "linear" or "nonlinear" (default is "linear").
#' @param type_tau A character string specifying the type of treatment covariate
#'                 interaction function. Accepted values are "linear" or "nonlinear"
#'                 (default is "linear").
#' @param p An integer specifying the number of total covariates (default = 25).
#' @param p_R An integer representing the covariate dimensionality for the
#'            baseline covariate function (default is 1).
#' @param p_tau An integer representing the covariate dimensionality for the
#'              treatment covariate interaction function (default is 1).
#' @param theta Numeric; represents the share of type 1 events compared to the events
#'              of type 2 (default is 0.5).
#' @param gamma_1 Numeric; parameter that governs the treatment heterogeneity
#'                (default is 0.5). A high absolute value corresponds to high
#'                treatment heterogeneity.
#' @param e A numeric value in the interval (0,1) or a character "logreg" to achieve
#'          covariate-dependent treatment assignment (default is e=0.5).
#'          The numeric value correspond to a Bernoulli experiments
#'          to sample treatment 1 with success probability e. If e="logreg" or
#'          not specified as a numeric value, the function automatically models
#'          the success probability through a nonlinear logistic regression.
#' @param c_scale A numeric scale parameter used in generating Weibull censoring times
#'                (default is 0.1). Parametrization according to Bender et al. (2005).
#' @param c_shape A numeric shape parameter used in generating Weibull censoring times
#'                (default is 1). Parametrization according to Bender et al. (2005).
#' @param t0 Numeric; represents the time point of interest for analysis
#'           (default is 1.2).
#' @param n_true_CATE An integer defining how many samples are generated to estimate
#'                    the true underlying CATE values (default is 10000).
#' @param n_train An integer defining the number of training samples to generate
#'                (default is 5000).
#' @param n_test An integer defining the number of test samples to generate
#'               (default is 5000).
#' @param Y.max A numeric value defining the approximate maximum outcome value
#'              allowed in the simulations (default is 12).
#' @param log_reg_offset Numeric; offset parameter used in logistic regression
#'                    treatment assignment (default is 0).
#' @param p_bin A numeric value representing the number of binary covariates
#'              (default is 0).
#' @param pctgs_bin Numeric vector that should be of length p_bin. It contains
#'                  the success probabilities for the binary covariates.
#
#' @return A data frame containing specified parameters for simulating competing
#'         risks survival data.
#'
#' @references Bender, R., Augustin, T. and Blettner, M. (2005), Generating
#' survival times to simulate Cox proportional hazards models. Statist. Med., 24: 1713-1723.
#'
#' @examples
#' # Specify default parameters
#' g <- specify_data()
#'
#' # Specify custom parameters
#' g_custom <- specify_data(type_R = "nonlinear", p = 25, p_R = 25, e = "logreg")
#' @export
specify_data <- function(type_R = "linear", type_tau = "linear", p = 25, p_R = 1,
                         p_tau = 1, theta = 0.5, gamma_1 = 0.5, e = 0.5,
                         c_scale = 0.1, c_shape = 1, t0 = 1.2, n_true_CATE = 10000,
                         n_train = 5000, n_test = 5000, Y.max = 12,
                         log_reg_offset = 0, p_bin=0, pctgs_bin=c(0)){
  type_R = match.arg(type_R, choices = c("linear", "nonlinear"))
  type_tau = match.arg(type_tau, choices = c("linear", "nonlinear"))
  if (!is.numeric(p_R) || length(p_R) != 1 || p_R < 1 || p_R %% 1 != 0) {
    stop("p_R must be a positive integer.")
  }
  if (!is.numeric(p_tau) || length(p_tau) != 1 || p_tau < 1 || p_tau %% 1 != 0) {
    stop("p_tau must be a positive integer.")
  }
  if (!is.numeric(p) || length(p) != 1 || p < 1 || p %% 1 != 0) {
    stop("p must be a positive integer.")
  }
  if(p < p_R | p < p_tau){
    stop("p must be greater than p_R and p_tau.")
  }
  if(!is.numeric(p_bin) || length(p_bin) != 1 || p_bin < 0 || p_bin %% 1 != 0){
    stop("p_bin must be a non-negative integer.")
  }
  if(p_bin > 0 & p_bin != length(pctgs_bin)){
    warning("length(pctgs_bin) should be p_bin - using balanced binaries instead.")
    pctgs_bin = rep(0.5, p_bin)
  }
  pctgs_bin = paste(pctgs_bin, collapse = ",") # save to string
  g = data.frame(type_R, type_tau, p, p_R, p_tau, theta, gamma_1, e, c_scale, c_shape, t0,
                 n_true_CATE, n_train, n_test, Y.max, log_reg_offset, p_bin, pctgs_bin
  )
  return(g)
}

#' Generate Competing Risks Survival Data
#'
#' This function generates a data frame with `g$p` covariate columns, treatment assignment,
#' right-censored survival time, event indicator (two competing events 1, 2 and censoring 0),
#' and optionally ground-truth CATE value based on pre-specified parameters
#' via a data frame `g` as created by the `specify_data()` function.
#'
#' @param g A data frame with parameter specifications as submitted to the
#'        `specify_data()` function. If unspecified, the function defaults to
#'        `g=specify_data()`.
#' @param train Logical; if TRUE (default), training data is generated.
#'              If FALSE, test data is generated, for which ground-truth CATEs
#'              are always simulated.
#' @param true_CATE Logical; if TRUE, the ground-truth CATE is simulated even if
#'                  train = TRUE.
#'
#' @return A data frame with columns:
#' \item{time}{A numeric vector representing right-censored survival times.}
#' \item{event}{The event indicator, where event = 0 indicates censoring and
#' event = 1 and event = 2 indicate the occurrence of the corresponding event type.}
#' \item{W}{A factor indicating treatment assignment (0 or 1).}
#' \item{z_i for i=1,...,p}{Numeric covariate vectors.}
#' \item{Y}{The numeric outcome variable indicating whether the event of interest
#' (event=1) occurred by time `g$t0` (Y=1). If the competing event occurred (event=2),
#' by time `g$t0` of interest Y equals 0. Under censoring or no observed event
#' by time `g$t0`, Y has value NA.}
#' \item{true_CATE}{(Optional) A numeric vector representing the simulated
#' ground-truth CATE values if requested.}
#'
#' @examples
#' # Generate default training data
#' data_train <- generate_data()
#'
#' # Generate test data with ground-truth CATE values
#' data_test <- generate_data(train = FALSE, true_CATE = TRUE)
#' @export
generate_data <- function(g = NULL, train = T, true_CATE = F){
  if(is.null(g)){
    g = specify_data()
  }
  if(train){
    n = g$n_train
  } else{
    n = g$n_test
    true_CATE = T
  }
  if(g$p_bin == 0){
    Z <- matrix(rnorm(g$p*n, 0, 1), nrow=n)
  } else{
    v = as.numeric(strsplit(g$pctgs_bin, ",")[[1]])
    if(length(v) != g$p_bin){
      stop("length of pctgs_bin does not correspond to p_bin")
    }
    if(g$p_bin == g$p){ # only binary variables
      Z <- matrix(sapply(v, function(x) rbinom(n, 1, x)), nrow = n)
    } else{
      Z_num <- matrix(rnorm((g$p-g$p_bin)*n, 0, 1), nrow=n) # numerical part
      Z_bin <- matrix(sapply(v, function(x) rbinom(n, 1, x)), nrow = n)
      Z <- cbind(Z_num, Z_bin)
      # shuffle order of columns:
      Z <- Z[, sample(ncol(Z))]
    }
  }
  colnames(Z) <- paste0("z", seq_len(g$p))
  if(g$e != "logreg"){
    # random treatment assignment with p = g$e
    W <- rbinom(n, 1, as.numeric(g$e))
  } else {
    # random treatment assignment ~ logistic regression
    # in expectation balanced treatment if g$log_reg_offset = 0

    # if at least 4 covariates present:
    if(g$p > 3){
      z1 <- Z[,1]; z2 <- Z[,2]; z3 <- Z[,3]; z4 <- Z[,4];
      beta_abs=3; beta_inter=2; beta_ind=2; beta_quad=1.5
      arg_treat <- g$log_reg_offset +
        beta_inter * (z1 * z2) +
        beta_ind * ((z3 > 0) - 1) +
        beta_abs * ((abs(z4) > qnorm(0.75))) +
        beta_quad * (z4^2 - 1)
    }
    else{ # in case of 1-3 covariates:
      beta_abs=3
      z1 <- Z[,1]
      arg_treat <- g$log_reg_offset + beta_abs * ((abs(z1) > qnorm(0.75)))
    }
    p_treat <- exp(arg_treat) / (1 + exp(arg_treat))
    W <- rbinom(n, 1, p_treat)
  }
  # generate uncensored event times:
  time = generate_T(n, Z, W, g)
  # determine "uncensored event type":
  event = rbinom(n, 1, alpha_2(time, Z, W, g)/alpha_all(time, Z, W, g)) + 1

  C = generate_C(n, g)
  times = pmin(C, time)
  events = ifelse(times == time, event, 0)

  # determine Y
  Y <- ifelse(C > pmin(g$t0, times), ifelse(events == 1 & times <= g$t0, 1, 0), NA)
  data <- data.frame(time = times,
                     event = events,
                     W = as.factor(W),
                     Z,
                     Y = Y,
                     true_CATE = NA
  )
  # generate ground-truth CATEs
  if(true_CATE){
    CATE_simu <- numeric(n)
    for(i in 1:n){
      Z_simu <- matrix(rep(Z[i,], g$n_true_CATE), byrow=T, nrow = g$n_true_CATE)
      W_simu <- rep(1, g$n_true_CATE)
      W_simu[1:floor(g$n_true_CATE/2)] <- 0
      # no censoring when determining the true CATE
      C_simu <- Inf
      # uncensored event times:
      time_simu <- generate_T(g$n_true_CATE, Z_simu, W_simu, g)
      # what actually happens: times_simu <- pmin(C_simu, time_simu)
      times_simu <- time_simu
      # events:
      events_simu = rbinom(n = g$n_true_CATE,
                           size = 1,
                           prob = alpha_2(
                             time_simu,
                             Z_simu,
                             W_simu,
                             g) / alpha_all(
                               time_simu,
                               Z_simu,
                               W_simu,
                               g)) + 1
      # determine Y and true CATE
      Y_simu <- ifelse(C_simu > pmin(g$t0, times_simu),
                       ifelse(events_simu == 1 & times_simu <= g$t0, 1, 0), NA)
      Y1_simu <- mean(Y_simu[(1+floor(g$n_true_CATE/2)):g$n_true_CATE])
      Y0_simu <- mean(Y_simu[1:floor(g$n_true_CATE/2)])
      CATE_simu[i] <- Y1_simu - Y0_simu
    }
    data$true_CATE <- CATE_simu
  }
  return(data)
}

