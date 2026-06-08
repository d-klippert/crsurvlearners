##################################################################################################
# calculate the strength of treatment heterogeneity

##################################################################################################
# calculate the strength of treatment heterogeneity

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

alpha_1 <- function(t, Z, W, g){
  # Calculates the cause-1-specific hazard
  R = f_R(Z, g)
  tau = f_tau(Z, W, g)
  return(g$theta * sqrt(t)/2 * exp(R+tau))
}

alpha_2 <- function(t, Z, W, g){
  # Calculates the cause-2-specific hazard
  R = f_R(Z, g)
  tau = f_tau(Z, W, g)
  return((1-g$theta) * sqrt(t)/2 * exp(R+tau))
}

alpha_all <- function(t, Z, W, g){
  # Calculates the all-cause hazard
  return(alpha_1(t, Z, W, g)+
           alpha_2(t, Z, W, g))
}

generate_T <- function(n, Z, W, g, v = 0.5, l = 1){
  # generate survival times for Cox-Weibull with shape v = 0.5 and scale l = 1
  R = f_R(Z, g)
  tau = f_tau(Z, W, g)
  return(pmin((-log(runif(n)) / (l * exp(R + tau)))^(1/v), g$Y.max+rnorm(n, 0, 0.001)))
}

generate_C <- function(n, g){
  shape_par = g$c_shape
  scale_par = g$c_scale^(-1/shape_par)
  return(rweibull(n, shape = shape_par, scale = scale_par))
}

specify_data <- function(type_R = "linear", type_tau = "linear", p = 25, p_R = 1,
                         p_tau = 1, theta = 0.5, gamma_1 = 0.5, e = 0.5,
                         c_scale = 0.1, c_shape = 1, t0 = 1.2, n_true_CATE = 10000,
                         n_train = 5000, n_test = 5000, Y.max = 12,
                         log_reg_offset = 0){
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
  g = data.frame(type_R, type_tau, p, p_R, p_tau, theta, gamma_1, e, c_scale, c_shape, t0,
                 n_true_CATE, n_train, n_test, Y.max, log_reg_offset
  )
  return(g)
}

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
  Z <- matrix(rnorm(g$p*n, 0, 1), nrow=n)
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
    mu0_simu <- numeric(n)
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
      mu0_simu[i] <- Y0_simu
    }
    data$true_CATE <- CATE_simu
    data$true_mu0 <- mu0_simu
  }
  return(data)
}

library(crsurvlearners)

# Full Design of Experiments:
t0 = 1.2 # 0.2
Y.max = 12 # 2
n_train = 5000 # 5k
n_test = 5000 # 5k
n_true_CATE = 10000 # 10k
forest_size = 250 # 250

base_grid = data.frame(type_R = c(rep('linear', 3), rep('nonlinear', 6)),
                       type_tau = c(rep('linear', 6), rep('nonlinear', 3)),
                       p_R = rep(c(1, 25, 25), 3),
                       p_tau = rep(c(1, 1, 25), 3), p = 25,
                       theta = 0.5, gamma_1 = 0.5, e = 0.5,
                       c_scale = 0.1, c_shape = 1, t0 = t0, n_true_CATE = n_true_CATE,
                       n_test = n_test, Y.max = Y.max,
                       log_reg_offset = 0, n_train = n_train)

df = data.frame(type_R = c(rep('linear', 2), rep('nonlinear', 4)),
                type_tau = c(rep('linear', 4), rep('nonlinear', 2)),
                p_R = 25, p_tau = 1, p = 25, theta = 0.5, gamma_1 = 0.5, e = 0.5,
                c_scale = 0.1, c_shape = 1, t0 = t0, n_true_CATE = n_true_CATE,
                n_test = n_test, Y.max = Y.max,
                log_reg_offset = 0, n_train = n_train)

grid = rbind(base_grid, df, df, df, df)

grid[10:15,]$theta = c(1, 2, 1, 2, 1, 2) * 1/3
grid[16:21,]$gamma_1 = c(0, 1, 0, 1, 0, 1)
grid[22:27,]$e = rep(c(0.08, 'logreg'))
grid[28:33,]$c_scale = rep(c(0.3, 1))

generators = c(2,5,8,16:21)

df_TH = data.frame(configuration = generators, STH = 0)

number = as.integer(Sys.getenv("PBS_ARRAYID")) # 1-9 on SLURM

identifier = generators[number]


sd_mu0 = numeric(100)
sd_CATE = numeric(100)
for(leggo in 1:100){
  set.seed(leggo + (identifier-1)*100)
  g = grid[identifier, ]
  DB_train = generate_data(g, train = T)
  DB_test = generate_data(g, train = F, true_CATE = T)
  sd_mu0[leggo] = sd(DB_test$true_mu0)
  sd_CATE[leggo] = sd(DB_test$true_CATE)
}
print(identifier)
print("is done")
df_TH[df_TH$configuration == identifier,]$STH = mean(sd_CATE/sd_mu0)
print(df_TH)

