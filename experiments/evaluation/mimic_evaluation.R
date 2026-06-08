# Evaluate Mimicking Study
rm(list = ls())
library("ggplot2")
library("dplyr")
library("stringr")
library("tidyr")


# Setup -------------------------------------------------------------------

folder = "../mimic_results"

load(paste0(folder,"/mimic_",1,".RData"))

df_current = results


for(j in 2:100){
  load(paste0(folder,"/mimic_",j,".RData"))
  df_current = rbind(df_current, results)
}


learner_names = unique(df_current$learner_name)

df_current$meta_learner <- substr(df_current$learner_name, 1,1)
df_current$meta_learner <- as.factor(df_current$meta_learner)

df_current$learner_name <- as.factor(df_current$learner_name)

meta_learning <- function(learner_name){
  return(substr(learner_name, 1,1))
}

df_current$learner_name <- str_replace_all(df_current$learner_name, "_", "–")

df_current$learner_name <- df_current$learner_name %>%
  str_replace("(C)([A-Z–])\\*", "\\1*\\2")

############################################################################
df_temp = df_current

# save figures 14 x 4 inch

max_values <- df_temp %>%
  group_by(learner_name) %>%
  summarise(max_RRMSE = quantile(RRMSE, 0.90), color = unique(meta_learning(learner_name)))

df_box <- df_temp %>%
  group_by(learner_name) %>%
  summarise(
    ymin  = quantile(RRMSE, 0.10),
    lower = quantile(RRMSE, 0.25),
    middle = quantile(RRMSE, 0.50),
    upper = quantile(RRMSE, 0.75),
    ymax  = quantile(RRMSE, 0.90),
    fill  = unique(meta_learning(learner_name)),
    avg = mean(RRMSE),
    std = sd(RRMSE)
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
  labs(y = "RRMSE", x = NULL) +
  scale_y_continuous(limits = c(NA, 1.1 * max(max_values$max_RRMSE))) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    axis.text.y = element_text(size = 17),
    axis.title.y = element_text(size = 20),
    strip.text = element_text(size = 20),
    legend.position = "none"
  )


print(arrange(df_box, middle), n = 26)

# Kendalls tau:
df_temp = df_current

table(is.na(df_temp$Kendalls_tau), df_temp$learner_name)

df_temp <- df_temp %>%
  mutate(Kendalls_tau = replace_na(Kendalls_tau, 0))

max_values <- df_temp %>%
  group_by(learner_name) %>%
  summarise(#nas = sum(is.na(Kendalls_tau)),
    mini = min(Kendalls_tau, na.rm = T),
    max_RRMSE = quantile(Kendalls_tau, 0.9),
    color = unique(meta_learning(learner_name)))

df_box <- df_temp %>%
  group_by(learner_name) %>%
  summarise(
    ymin  = quantile(Kendalls_tau, 0.10),
    lower = quantile(Kendalls_tau, 0.25),
    middle = quantile(Kendalls_tau, 0.50),
    upper = quantile(Kendalls_tau, 0.75),
    ymax  = quantile(Kendalls_tau, 0.90),
    fill  = unique(meta_learning(learner_name)),
    avg = mean(Kendalls_tau),
    std = sd(Kendalls_tau)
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
  labs(y = expression("Kendall's " * tau[b]), x = NULL) +
  geom_text(data = max_values, aes(y=max_RRMSE, x=learner_name, label = learner_name, colour=color),hjust=-0.08, size=5, angle=90, vjust=0.375) +
  scale_y_continuous(limits = c(NA, 1.1*max(max_values$max_RRMSE))) +
  theme(axis.text.x = element_blank(),   # Remove x-axis text
        axis.ticks.x = element_blank(),  # Remove x-axis ticks
        axis.title.x = element_blank(),  # Remove x-axis title
        axis.text.y=element_text(size=17),
        axis.title.y=element_text(size=20),
        strip.text = element_text(size=20),
        legend.position = "none")

print(arrange(df_box, desc(middle)), n = 26)

# In terms of RRMSE RCR lead to the smallest medium RRMSE.

