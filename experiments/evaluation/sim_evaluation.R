# Evaluation
rm(list = ls())
library("ggplot2")
library("dplyr")
library("stringr") # for dash
library("tidyr")

# Setup -------------------------------------------------------------------

load(paste0("../simresults/simu1/exp_1_",1,".RData"))

df_current = results

for(j in 2:100){
  load(paste0("../simresults/simu1/exp_1_",j,".RData"))
  df_current = rbind(df_current, results)
}

for(k in c(2:33)){
  for(j in 1:100){
    load(paste0("../simresults/simu",k,"/exp_",k,"_",j,".RData"))
    df_current = rbind(df_current, results)
  }
}

learner_names = unique(df_current$learner_name)

df_current$meta_learner <- substr(df_current$learner_name, 1,1)
df_current$meta_learner <- as.factor(df_current$meta_learner)

df_current$learner_name <- as.factor(df_current$learner_name)

# Build the grid:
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
grid$configuration = 1:33

merge_df = merge(grid, df_current, by = "configuration")
merge_df$learner_name <- str_replace_all(merge_df$learner_name, "_", "–")
merge_df$learner_name <- merge_df$learner_name %>%
  str_replace("(C)([A-Z–])\\*", "\\1*\\2")


meta_learning <- function(learner_name){
  return(substr(learner_name, 1,1))
}

# explain bad M-Learner performance, especially for random forest version:
table(df_current$learner_name, df_current$n_outside_bounds>0)
subdf = df_current[which(df_current$learner_name=="M_R" & df_current$n_outside_bounds>0),]
table(subdf$configuration) 
# configs 23, 25, 27 have lots of out of bounds predictions.
subdf$n_outside_bounds[which(subdf$configuration==27)]

sum(df_current$n_outside_bounds[which(df_current$learner_name=="M_R")]/(3300*5000))
# [1] 0.0009246667 % of predictions outside of bounds for M_R


# Calculate the amount of mean censoring in configs 2, 5, 8, 28:33
df_cens = merge_df[which(merge_df$configuration %in% c(2, 5, 8, 28:33)),]
df_cens %>%
  group_by(configuration) %>%
  summarise(mean_event_0 = mean(event_0, na.rm = TRUE))

##################################################
#################### Boxplots ####################
##################################################

# Varying Complexity -----------------------------------------

# Configs 1-9 Complexity
df_temp = merge_df[which(merge_df$configuration %in% 1:9),]
# 2 versions, with and without removal
# with removing learners: save as 13x10 inch pdf
# without removing any learners (Appendix): save as 14x10 inch pdf
df_temp <- df_temp[!(df_temp$learner_name %in% c("M–E", "M–R",
                                                 #"SC–","TC–",
                                                 "XCE", "XCR", "DCE", "DCR", "RCE", "RCR")), , drop = FALSE]

max_values <- df_temp %>%
  group_by(learner_name, type_R, type_tau, p_tau, p_R) %>%
  summarise(max_RRMSE = quantile(RRMSE, 0.90), color = unique(meta_learning(learner_name)))

df_box <- df_temp %>%
  group_by(learner_name, type_R, type_tau, p_tau, p_R) %>%
  summarise(
    ymin  = quantile(RRMSE, 0.10),
    lower = quantile(RRMSE, 0.25),
    middle = quantile(RRMSE, 0.50),
    upper = quantile(RRMSE, 0.75),
    ymax  = quantile(RRMSE, 0.90),
    fill  = unique(meta_learning(learner_name))
  )

ggplot() +
  geom_boxplot(
    data = df_box,
    aes(
      x = learner_name,
      ymin = ymin,
      lower = lower,
      middle = middle,
      upper = upper,
      ymax = ymax,
      fill = fill
    ),
    stat = "identity",
    width = 0.915,
    outlier.shape = NA
  ) +
  geom_text(
    data = max_values,
    aes(y = max_RRMSE, x = learner_name, label = learner_name, colour = color),
    hjust = -0.08, size = 5, angle = 90, vjust = 0.375
  ) +
  facet_grid(
    p_R + p_tau ~ type_R + type_tau,
    labeller = label_bquote(
      cols = f[R] * " = " * .(type_R) * ", " * f[tau] *" = "* .(type_tau),
      rows = p[R] * " = " * .(p_R) * ", " * p[tau] *" = "* .(p_tau)
    )
  ) +
  labs(y = "RRMSE", x = NULL) +
  scale_y_log10(limits = c(NA,  1.8 * max(max_values$max_RRMSE))) + # 
  #scale_y_continuous(limits = c(NA, 1.15 * max(max_values$max_RRMSE))) + # 
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    axis.text.y = element_text(size = 17),
    axis.title.y = element_text(size = 20),
    strip.text = element_text(size = 20),
    legend.position = "none"
  )



# Kendalls tau:
df_temp = merge_df[which(merge_df$configuration %in% 1:9),]

table(is.na(df_temp$Kendalls_tau), df_temp$learner_name)

df_temp <- df_temp %>%
  mutate(Kendalls_tau = replace_na(Kendalls_tau, 0))

max_values <- df_temp %>%
  group_by(learner_name, type_R, type_tau, p_tau, p_R) %>%
  summarise(#nas = sum(is.na(Kendalls_tau)),
            mini = min(Kendalls_tau, na.rm = T),
            max_RRMSE = quantile(Kendalls_tau, 0.9),
            color = unique(meta_learning(learner_name)))

df_box <- df_temp %>%
  group_by(learner_name, type_R, type_tau, p_tau, p_R) %>%
  summarise(
    ymin  = quantile(Kendalls_tau, 0.10),
    lower = quantile(Kendalls_tau, 0.25),
    middle = quantile(Kendalls_tau, 0.50),
    upper = quantile(Kendalls_tau, 0.75),
    ymax  = quantile(Kendalls_tau, 0.90),
    fill  = unique(meta_learning(learner_name))
  )

ggplot()+
  geom_boxplot(
    data = df_box,
    aes(
      x = learner_name,
      ymin = ymin,
      lower = lower,
      middle = middle,
      upper = upper,
      ymax = ymax,
      fill = fill
    ),
    stat = "identity",
    width = 0.915,
    outlier.shape = NA
  ) +
  facet_grid(p_R+ p_tau ~ type_R+ type_tau ,
             labeller = label_bquote(
               cols = f[R] * " = " * .(type_R) * ", " * f[tau] *" = "* .(type_tau),
               rows = p[R] * " = " * .(p_R) * ", " * p[tau] *" = "* .(p_tau)))  +
  labs(y = expression("Kendall's " * tau[b]), x = NULL) +
  geom_text(data = max_values, aes(y=max_RRMSE, x=learner_name, label = learner_name, colour=color),hjust=-0.08, size=5, angle=90, vjust=0.375) +
  scale_y_continuous(limits = c(NA, 1.35*max(max_values$max_RRMSE))) +
  theme(axis.text.x = element_blank(),   # Remove x-axis text
        axis.ticks.x = element_blank(),  # Remove x-axis ticks
        axis.title.x = element_blank(),  # Remove x-axis title
        axis.text.y=element_text(size=17),
        axis.title.y=element_text(size=20),
        strip.text = element_text(size=20),
        legend.position = "none")


# Varying Event Type Distribution -----------------------------------------
# Configs 2,5,8,10:15

df_temp = merge_df[which(merge_df$configuration %in% c(2,5,8,10:15)),]

# Remove or not
df_temp <- df_temp[!(df_temp$learner_name %in% c("M–E", "M–R",
                                                 #"SC–", "TC–",
                                                 "XCE", "XCR", "DCE", "DCR", "RCE", "RCR")), , drop = FALSE]
df_temp$theta = as.numeric(df_temp$theta)
df_temp <- df_temp[order(df_temp$theta), ]

plot_theta = ifelse(as.numeric(df_temp$theta)<0.6, ifelse(as.numeric(df_temp$theta)==0.5, "1/2", "1/3"),"2/3")
df_temp$theta = plot_theta

df_temp <- df_temp %>%
  mutate(theta = factor(theta, levels = c("1/3", "1/2", "2/3")))

max_values <- df_temp %>%
  group_by(learner_name, type_R, type_tau, theta) %>%
  summarise(max_RRMSE = quantile(RRMSE, 0.9), color = unique(meta_learning(learner_name)))

df_box <- df_temp %>%
  group_by(learner_name, type_R, type_tau, theta) %>%
  summarise(
    ymin  = quantile(RRMSE, 0.10),
    lower = quantile(RRMSE, 0.25),
    middle = quantile(RRMSE, 0.50),
    upper = quantile(RRMSE, 0.75),
    ymax  = quantile(RRMSE, 0.90),
    fill  = unique(meta_learning(learner_name))
  )

ggplot() +
  geom_boxplot(
    data = df_box,
    aes(
      x = learner_name,
      ymin = ymin,
      lower = lower,
      middle = middle,
      upper = upper,
      ymax = ymax,
      fill = fill
    ),
    stat = "identity",
    width = 0.915,
    outlier.shape = NA
  ) +
  facet_grid(theta ~ type_R+ type_tau ,
             labeller = label_bquote(
               cols = f[R] * " = " * .(type_R) * ", " * f[tau] *" = "* .(type_tau),
               rows = theta * " = " * .(ifelse(theta=="1/3", "1/3", ifelse(theta=="1/2", "1/2", "2/3")))  ))  +
  labs(y = "RRMSE", x = NULL) +
  geom_text(data = max_values, aes(y=max_RRMSE, x=learner_name, label = learner_name, colour=color),hjust=-0.08, size=5, angle=90, vjust=0.375) +
  #scale_y_continuous(limits = c(NA, 1.15*max(max_values$max_RRMSE))) +
  scale_y_log10(limits=c(NA, 9)) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y=element_text(size=17),
        axis.title.y=element_text(size=20),
        strip.text = element_text(size=20),
        legend.position = "none")


# Kendalls tau:
df_temp = merge_df[which(merge_df$configuration %in% c(2,5,8,10:15)),]

df_temp$theta = as.numeric(df_temp$theta)
df_temp <- df_temp[order(df_temp$theta), ]

plot_theta = ifelse(as.numeric(df_temp$theta)<0.6, ifelse(as.numeric(df_temp$theta)==0.5, "1/2", "1/3"),"2/3")
df_temp$theta = plot_theta

df_temp <- df_temp %>%
  mutate(theta = factor(theta, levels = c("1/3", "1/2", "2/3")))


table(is.na(df_temp$Kendalls_tau), df_temp$learner_name)

df_temp <- df_temp %>%
  mutate(Kendalls_tau = replace_na(Kendalls_tau, 0))

max_values <- df_temp %>%
  group_by(learner_name, type_R, type_tau, theta) %>%
  summarise(#nas = sum(is.na(Kendalls_tau)),
    mini = min(Kendalls_tau, na.rm = T),
    max_RRMSE = quantile(Kendalls_tau, 0.9),
    color = unique(meta_learning(learner_name)))

df_box <- df_temp %>%
  group_by(learner_name, type_R, type_tau, theta) %>%
  summarise(
    ymin  = quantile(Kendalls_tau, 0.10),
    lower = quantile(Kendalls_tau, 0.25),
    middle = quantile(Kendalls_tau, 0.50),
    upper = quantile(Kendalls_tau, 0.75),
    ymax  = quantile(Kendalls_tau, 0.90),
    fill  = unique(meta_learning(learner_name))
  )


ggplot()+
  geom_boxplot(
    data = df_box,
    aes(
      x = learner_name,
      ymin = ymin,
      lower = lower,
      middle = middle,
      upper = upper,
      ymax = ymax,
      fill = fill
    ),
    stat = "identity",
    width = 0.915,
    outlier.shape = NA
  ) +
  facet_grid(theta ~ type_R+ type_tau ,
             labeller = label_bquote(
               cols = f[R] * " = " * .(type_R) * ", " * f[tau] *" = "* .(type_tau),
               rows = theta * " = " * .(ifelse(theta=="1/3", "1/3", ifelse(theta=="1/2", "1/2", "2/3")))  ))  +
  labs(y = expression("Kendall's " * tau[b]), x = NULL) +
  geom_text(data = max_values, aes(y=max_RRMSE, x=learner_name,
                                   label = learner_name, colour=color),
            hjust=-0.08, size=5, angle=90, vjust=0.375) +
  scale_y_continuous(limits = c(NA, 1.3*max(max_values$max_RRMSE))) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y=element_text(size=17),
        axis.title.y=element_text(size=20),
        strip.text = element_text(size=20),
        legend.position = "none")


# Varying Strength of Treatment Heterogeneity -----------------------------

# Configs 2,5,8,16:21
df_temp = merge_df[which(merge_df$configuration %in% c(2,5,8,16:21)),]
# remove M-Learner in df_temp
# 2 versions, with and without removal
df_temp <- df_temp[!(df_temp$learner_name %in% c("M–E", "M–R",
                                                 #"SC–","TC–",
                                                 "XCE", "XCR", "DCE", "DCR", "RCE", "RCR")), , drop = FALSE]
df_temp <- df_temp %>%
  rename(gamgam = gamma_1)

#df_temp$gamgam

max_values <- df_temp %>%
  group_by(learner_name, type_R, type_tau, gamgam) %>%
  summarise(max_RRMSE = quantile(RRMSE, 0.9), color = unique(meta_learning(learner_name)))

df_box <- df_temp %>%
  group_by(learner_name, type_R, type_tau, gamgam) %>%
  summarise(
    ymin  = quantile(RRMSE, 0.10),
    lower = quantile(RRMSE, 0.25),
    middle = quantile(RRMSE, 0.50),
    upper = quantile(RRMSE, 0.75),
    ymax  = quantile(RRMSE, 0.90),
    fill  = unique(meta_learning(learner_name))
  )

ggplot() +
  geom_boxplot(
    data = df_box,
    aes(
      x = learner_name,
      ymin = ymin,
      lower = lower,
      middle = middle,
      upper = upper,
      ymax = ymax,
      fill = fill
    ),
    stat = "identity",
    width = 0.915,
    outlier.shape = NA
  ) +
  facet_grid(gamgam ~ type_R+ type_tau ,
             labeller = label_bquote(
               cols = f[R] * " = " * .(type_R) * ", " * f[tau] *" = "* .(type_tau),
               rows = gamma[1] * " = " * .(gamgam)  ))  +
  labs(y = "RRMSE", x = NULL) +
  geom_text(data = max_values, aes(y=max_RRMSE, x=learner_name, label = learner_name, colour=color),hjust=-0.08, size=5, angle=90, vjust=0.375) +
  #scale_y_continuous(limits = c(0.25,4.5)) +
  scale_y_log10(limits=c(NA,8)) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y=element_text(size=17),
        axis.title.y=element_text(size=20),
        strip.text = element_text(size=20),
        legend.position = "none")



# kendalls tau:
df_temp = merge_df[which(merge_df$configuration %in% c(2,5,8,16:21)),]

table(is.na(df_temp$Kendalls_tau), df_temp$learner_name)
df_temp <- df_temp %>%
  rename(gamgam = gamma_1)

df_temp <- df_temp %>%
  mutate(Kendalls_tau = replace_na(Kendalls_tau, 0))

max_values <- df_temp %>%
  group_by(learner_name, type_R, type_tau, gamgam) %>%
  summarise(#nas = sum(is.na(Kendalls_tau)),
    mini = min(Kendalls_tau, na.rm = T),
    max_RRMSE = quantile(Kendalls_tau, 0.9),
    color = unique(meta_learning(learner_name)))

df_box <- df_temp %>%
  group_by(learner_name, type_R, type_tau, gamgam) %>%
  summarise(
    ymin  = quantile(Kendalls_tau, 0.10),
    lower = quantile(Kendalls_tau, 0.25),
    middle = quantile(Kendalls_tau, 0.50),
    upper = quantile(Kendalls_tau, 0.75),
    ymax  = quantile(Kendalls_tau, 0.90),
    fill  = unique(meta_learning(learner_name))
  )

ggplot() +
  geom_boxplot(
    data = df_box,
    aes(
      x = learner_name,
      ymin = ymin,
      lower = lower,
      middle = middle,
      upper = upper,
      ymax = ymax,
      fill = fill
    ),
    stat = "identity",
    width = 0.915,
    outlier.shape = NA
  ) +
  facet_grid(gamgam ~ type_R+ type_tau ,
             labeller = label_bquote(
               cols = f[R] * " = " * .(type_R) * ", " * f[tau] *" = "* .(type_tau),
               rows = gamma[1] * " = " * .(gamgam)  ))  +
  labs(y = expression("Kendall's " * tau[b]), x = NULL) +
  geom_text(data = max_values, aes(y=max_RRMSE, x=learner_name, label = learner_name, colour=color),hjust=-0.08, size=5, angle=90, vjust=0.375) +
  scale_y_continuous(limits = c(NA, 1)) +
  theme(axis.text.x = element_blank(),   # Remove x-axis text
        axis.ticks.x = element_blank(),  # Remove x-axis ticks
        axis.title.x = element_blank(),  # Remove x-axis title
        axis.text.y=element_text(size=17),
        axis.title.y=element_text(size=20),
        strip.text = element_text(size=20),
        legend.position = "none")


# Varying Treatment Assignment --------------------------------------------

# Configurations 2,5,8,22:27

# remove "DCE", "DCE*", "DCR", "DCR*", "RCE", "RCE*", "RSE"

df_temp = merge_df[which(merge_df$configuration %in% c(2,5,8,22:27)),]
# remove M-Learner in df_temp
# 2 versions, with and without removal
df_temp <- df_temp %>%
  mutate(e = recode(e, "logreg" = "cov.-dep."))

cutoff = 500 # 23 such that only DR extreme values are left and next extreme is 500.
table(df_temp$configuration[df_temp$RRMSE>cutoff], df_temp$learner_name[df_temp$RRMSE>cutoff])

#away = df_temp[df_temp$RRMSE > cutoff,]
#away = away[,c("configuration", "learner_name", "RRMSE")]

#away[order(away$configuration, away$learner_name, away$RRMSE), ]

#df_temp <- df_temp %>%
#  arrange(desc(RRMSE)) %>%   # Arrange in descending order of RRMSE
#  slice(-1:-dim(away)[1])               # Exclude the first two rows

# remove whatever needed:
df_temp <- df_temp[!(df_temp$learner_name %in% c("M–E", "M–R",
                                                 #"SC–","TC–",
                                                 "XCE", "XCR", "DCE", "DCR", "RCE", "RCR")), , drop = FALSE]
# in appendix: remove "DC*E", "DC*R", "DCE", "DCR"
#df_temp <- df_temp[!(df_temp$learner_name %in% c("DCE", "DCR",
#                                                 "DC*E", "DC*R"
#)), , drop = FALSE]

max_values <- df_temp %>%
  group_by(learner_name, type_R, type_tau, e) %>%
  summarise(max_RRMSE = quantile(RRMSE, 0.9), color = unique(meta_learning(learner_name)))

df_box <- df_temp %>%
  group_by(learner_name, type_R, type_tau, e) %>%
  summarise(
    ymin  = quantile(RRMSE, 0.10),
    lower = quantile(RRMSE, 0.25),
    middle = quantile(RRMSE, 0.50),
    upper = quantile(RRMSE, 0.75),
    ymax  = quantile(RRMSE, 0.90),
    fill  = unique(meta_learning(learner_name))
  )

ggplot() +
  geom_boxplot(
    data = df_box,
    aes(
      x = learner_name,
      ymin = ymin,
      lower = lower,
      middle = middle,
      upper = upper,
      ymax = ymax,
      fill = fill
    ),
    stat = "identity",
    width = 0.915,
    outlier.shape = NA
  )+
  scale_y_log10() +
  coord_cartesian(ylim = c(0.27, 35))+ 
  #scale_y_continuous(limits = c(NA, 1.15*max(max_values$max_RRMSE))) +
  facet_grid(e ~ type_R+ type_tau ,
             labeller = label_bquote(
               cols = f[R] * " = " * .(type_R) * ", " * f[tau] *" = "* .(type_tau),
               rows = e * " = " * .(e)  ))  +
  labs(y = "RRMSE", x = NULL) +
  geom_text(data = max_values, aes(y=max_RRMSE, x=learner_name, label = learner_name, colour=color),hjust=-0.08, size=5, angle=90, vjust=0.375) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y=element_text(size=17),
        axis.title.y=element_text(size=20),
        strip.text = element_text(size=20),
        legend.position = "none")


# kendalls tau
df_temp = merge_df[which(merge_df$configuration %in% c(2,5,8,22:27)),]
# remove M-Learner in df_temp
# df_temp <- df_temp[!(df_temp$learner_name %in% c("M–E", "M–R")), , drop = FALSE]

df_temp <- df_temp %>%
  mutate(e = recode(e, "logreg" = "cov.-dep."))

table(is.na(df_temp$Kendalls_tau), df_temp$learner_name)

df_temp <- df_temp %>%
  mutate(Kendalls_tau = replace_na(Kendalls_tau, 0))


max_values <- df_temp %>%
  group_by(learner_name, type_R, type_tau, e) %>%
  summarise(#nas = sum(is.na(Kendalls_tau)),
    mini = min(Kendalls_tau, na.rm = T),
    max_RRMSE = quantile(Kendalls_tau, 0.9),
    color = unique(meta_learning(learner_name)))

df_box <- df_temp %>%
  group_by(learner_name, type_R, type_tau, e) %>%
  summarise(
    ymin  = quantile(Kendalls_tau, 0.10),
    lower = quantile(Kendalls_tau, 0.25),
    middle = quantile(Kendalls_tau, 0.50),
    upper = quantile(Kendalls_tau, 0.75),
    ymax  = quantile(Kendalls_tau, 0.90),
    fill  = unique(meta_learning(learner_name))
  )

ggplot() +
  geom_boxplot(
    data = df_box,
    aes(
      x = learner_name,
      ymin = ymin,
      lower = lower,
      middle = middle,
      upper = upper,
      ymax = ymax,
      fill = fill
    ),
    stat = "identity",
    width = 0.915,
    outlier.shape = NA
  ) +
  facet_grid(e ~ type_R+ type_tau ,
             labeller = label_bquote(
               cols = f[R] * " = " * .(type_R) * ", " * f[tau] *" = "* .(type_tau),
               rows = e * " = " * .(e)  ))  +
  labs(y = expression("Kendall's " * tau[b]), x = NULL) +
  geom_text(data = max_values, aes(y=max_RRMSE, x=learner_name, label = learner_name, colour=color),hjust=-0.08, size=5, angle=90, vjust=0.375) +
  scale_y_continuous(limits = c(NA, 1.3*max(max_values$max_RRMSE))) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y=element_text(size=17),
        axis.title.y=element_text(size=20),
        strip.text = element_text(size=20),
        legend.position = "none")



# Varying Censoring Rates -------------------------------------------------


# Configurations 2,5,8,28:33

df_temp = merge_df[which(merge_df$configuration %in% c(2,5,8,28:33)),]
# remove M-Learner in df_temp
# 2 versions, with and without removal
df_temp <- df_temp[!(df_temp$learner_name %in% c("M–E", "M–R",
                                                 #"SC–","TC–",
                                                 "XCE", "XCR", "DCE", "DCR", "RCE", "RCR")), , drop = FALSE]
# actual mean censoring rates
for(d in c(2,5,8,28:33)){
  crates = merge_df[which(merge_df$configuration %in% c(d)),]
  print(paste(d, ":", mean(crates$event_0)))
}

max_values <- df_temp %>%
  group_by(learner_name, type_R, type_tau, c_scale) %>%
  summarise(max_RRMSE = quantile(RRMSE, 0.9), color = unique(meta_learning(learner_name)))

df_box <- df_temp %>%
  group_by(learner_name, type_R, type_tau, c_scale) %>%
  summarise(
    ymin  = quantile(RRMSE, 0.10),
    lower = quantile(RRMSE, 0.25),
    middle = quantile(RRMSE, 0.50),
    upper = quantile(RRMSE, 0.75),
    ymax  = quantile(RRMSE, 0.90),
    fill  = unique(meta_learning(learner_name))
  )

ggplot() +
  geom_boxplot(
    data = df_box,
    aes(
      x = learner_name,
      ymin = ymin,
      lower = lower,
      middle = middle,
      upper = upper,
      ymax = ymax,
      fill = fill
    ),
    stat = "identity",
    width = 0.915,
    outlier.shape = NA
  ) +
  facet_grid(c_scale ~ type_R+ type_tau ,
             labeller = label_bquote(
               cols = f[R] * " = " * .(type_R) * ", " * f[tau] *" = "* .(type_tau),
               rows = lambda * " = " * .(c_scale)  ))  +
  labs(y = "RRMSE", x = NULL) +
  geom_text(data = max_values, aes(y=max_RRMSE, x=learner_name, label = learner_name, colour=color),hjust=-0.08, size=5, angle=90, vjust=0.375) +
  #scale_y_continuous(limits = c(NA, 1.15*max(max_values$max_RRMSE))) +
  scale_y_log10(limits=c(0.27, 7)) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y=element_text(size=17),
        axis.title.y=element_text(size=20),
        strip.text = element_text(size=20),
        legend.position = "none")


# Kendall
df_temp = merge_df[which(merge_df$configuration %in% c(2,5,8,28:33)),]
# remove M-Learner in df_temp
# df_temp <- df_temp[!(df_temp$learner_name %in% c("M_E", "M_R")), , drop = FALSE]

table(is.na(df_temp$Kendalls_tau), df_temp$learner_name)
df_temp <- df_temp %>%
  mutate(Kendalls_tau = replace_na(Kendalls_tau, 0))


max_values <- df_temp %>%
  group_by(learner_name, type_R, type_tau, c_scale) %>%
  summarise(#nas = sum(is.na(Kendalls_tau)),
    mini = min(Kendalls_tau, na.rm = T),
    max_RRMSE = quantile(Kendalls_tau, 0.9),
    color = unique(meta_learning(learner_name)))

df_box <- df_temp %>%
  group_by(learner_name, type_R, type_tau, c_scale) %>%
  summarise(
    ymin  = quantile(Kendalls_tau, 0.10),
    lower = quantile(Kendalls_tau, 0.25),
    middle = quantile(Kendalls_tau, 0.50),
    upper = quantile(Kendalls_tau, 0.75),
    ymax  = quantile(Kendalls_tau, 0.90),
    fill  = unique(meta_learning(learner_name))
  )

ggplot() +
  geom_boxplot(
    data = df_box,
    aes(
      x = learner_name,
      ymin = ymin,
      lower = lower,
      middle = middle,
      upper = upper,
      ymax = ymax,
      fill = fill
    ),
    stat = "identity",
    width = 0.915,
    outlier.shape = NA
  ) +
  facet_grid(c_scale ~ type_R+ type_tau ,
             labeller = label_bquote(
               cols = f[R] * " = " * .(type_R) * ", " * f[tau] *" = "* .(type_tau),
               rows = lambda * " = " * .(c_scale)  ))  +
  labs(y = expression("Kendall's " * tau[b]), x = NULL) +
  geom_text(data = max_values, aes(y=max_RRMSE, x=learner_name, label = learner_name, colour=color),hjust=-0.08, size=5, angle=90, vjust=0.375) +
  scale_y_continuous(limits = c(NA, 1.3*max(max_values$max_RRMSE))) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y=element_text(size=17),
        axis.title.y=element_text(size=20),
        strip.text = element_text(size=20),
        legend.position = "none")



# Check Domination --------------------------------------------------------
library(tidyr) 

summary_df <- merge_df %>%
  group_by(configuration, learner_name) %>%
  summarise(value = median(RRMSE, na.rm = TRUE), .groups = "drop")

wide_perf <- summary_df %>%
  pivot_wider(names_from = learner_name, values_from = value)

learners <- setdiff(names(wide_perf), "configuration")

dominations <- expand.grid(A = learners, B = learners, stringsAsFactors = FALSE) %>%
  filter(A != B) %>%
  rowwise() %>%
  mutate(
    dominates = all(wide_perf[[A]] < wide_perf[[B]], na.rm = TRUE)
  ) %>%
  ungroup() %>%
  filter(dominates)

print(dominations, n=Inf)

# constant predictions
library(dplyr)

na_table <- merge_df %>%
  group_by(configuration, learner_name) %>%
  summarise(
    n_NA_tau = sum(is.na(Kendalls_tau)),
    .groups = "drop"
  ) %>%
  arrange(configuration, learner_name)

print(na_table, n=1000)

unique(na_table$learner_name[which(na_table$n_NA_tau != 0)])

na_table <- merge_df %>%
  group_by(configuration, learner_name) %>%
  summarise(n_NA_tau = sum(is.na(Kendalls_tau)), .groups = "drop") %>%
  filter(n_NA_tau > 0)

na_table_wide <- na_table %>%
  arrange(learner_name) %>%
  pivot_wider(
    names_from = learner_name,
    values_from = n_NA_tau,
    values_fill = 0
  ) %>%
  arrange(configuration)

na_table_wide

library(knitr)

kable(na_table_wide, format = "latex", booktabs = TRUE)



