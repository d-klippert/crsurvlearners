# Determine the censoring distributions:

identifier = 2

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
                       log_reg_offset = 0, n_train = n_train,
                       p_bin=0, pctgs_bin="0")

df = data.frame(type_R = c(rep('linear', 2), rep('nonlinear', 4)),
                type_tau = c(rep('linear', 4), rep('nonlinear', 2)),
                p_R = 25, p_tau = 1, p = 25, theta = 0.5, gamma_1 = 0.5, e = 0.5,
                c_scale = 0.1, c_shape = 1, t0 = t0, n_true_CATE = n_true_CATE,
                n_test = n_test, Y.max = Y.max,
                log_reg_offset = 0, n_train = n_train,
                p_bin=0, pctgs_bin="0")

grid = rbind(base_grid, df, df, df, df)

grid[10:15,]$theta = c(1, 2, 1, 2, 1, 2) * 1/3
grid[16:21,]$gamma_1 = c(0, 1, 0, 1, 0, 1)
grid[22:27,]$e = rep(c(0.08, 'logreg'))
grid[28:33,]$c_scale = rep(c(0.3, 1.2))

# Extract current experiment setting:
g = grid[identifier, ]

#############################

for(scale in c(0.1, 0.3, 1)){
  g$c_scale = scale
  g$n_train = 100000
  set.seed(scale * 100)
  DB_train = generate_data(g, train = T)
  print(scale)
  print(mean(DB_train$event == 0)) # censoring whole
  print(mean(DB_train$event[which(DB_train$time < t0)] == 0))
  print(mean(DB_train$time < t0))
  print("------")
}

# [1] 0.1
# [1] 0.21479
# [1] 0.09988983
# [1] 0.62629
# [1] "------"
# [1] 0.3
# [1] 0.36545
# [1] 0.2376401
# [1] 0.7051
# [1] "------"
# [1] 1
# [1] 0.51235
# [1] 0.46296
# [1] 0.87176
# [1] "------"

x = seq(0.001, 2, by=0.001)
shape = 1
scale = 0.1^(-1/shape)
haz_values <- dweibull(x, shape = shape, scale = scale)/(1-pweibull(x, shape = shape, scale = scale))

# Plot
plot(x, haz_values, type = "l", lwd = 2,
     xlab = "x", ylab = "Density",
     main = paste0("Weibull hazard (shape=", shape, ", scale=", scale, ")"))
grid()


