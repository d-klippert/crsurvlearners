# hd analysis:

library(crsurvlearners)
library(caret)
library(pROC)
library(glmnet)
library(randomForestSRC)
library(dplyr)

set.seed(1)
data(hd)
t0 = 20
df = hd

df <- df %>%
  rename(event = status)
df$clinstg = factor(df$clinstg)

# 0) assess the prediction performance of basic logistic regression for treatment:

# use 10-fold CV
folds_LR = createFolds(1:length(hd$age), k=10, list = F)

x_train <- model.matrix( ~ .-1, df[,c(1,2,4,5,6)])
x_train = data.frame(x_train)
x_train = x_train[,-2]
x_train$trtgiven = df$trtgiven

x_train$trtgiven = ifelse(x_train$trtgiven == "RT", 1, 0)
x_train$trtgiven = factor(x_train$trtgiven)

accuracy_i = numeric(10)
auc_i = numeric(10)

for(i in 1:10){
  idx_i = which(folds_LR==i)
  model <- glm(trtgiven ~ ., data = x_train[-idx_i,], family = binomial)
  predicted_probs <- predict(model, x_train[idx_i,], type = "response")
  print(summary(predicted_probs))
  predicted_classes <- ifelse(predicted_probs > 0.5, 1, 0)
  accuracy_i[i] <- mean(predicted_classes == as.numeric(x_train$trtgiven[idx_i])-1)
  roc_obj_i <- roc(as.numeric(x_train$trtgiven[idx_i])-1, predicted_probs)
  auc_i[i] <- auc(roc_obj_i)
}

print(mean(accuracy_i))
print(mean(auc_i))
# > print(mean(accuracy_i))
# [1] 0.7953222
# > print(mean(auc_i))
# [1] 0.7856888

# Moreover, the out-of-sample predictions for the propensity were always between
# 0.05 and 0.95 which can be seen as an indicator for fulfilled positivity assumption

# 1) Fit RCR Learner

data("hd")
df = hd
hd$sex <- ifelse(hd$sex == "M", 1, 0)
hd$clinstg <- ifelse(hd$clinstg == 1, 1, 0)
hd$trtgiven <- as.factor(ifelse(hd$trtgiven == "RT", 1, 0))
hd$extranod <- ifelse(hd$extranod == "Y", 1, 0)
hd$medwidsiL <- ifelse(hd$medwidsi=="L", 1, 0)
hd$medwidsiN <- ifelse(hd$medwidsi=="N", 1, 0)
Z = hd[,c("age","sex","clinstg","extranod","medwidsiL","medwidsiN")]

set.seed(18) 
model <- cr_cate(Z, hd$trtgiven, time = hd$time, event = hd$status, t0 = 20, 
                 cause = 1, ml = "r", riskmod = "cox", catemod = "rf")

# fit the fit using CART

library(rpart)
library(rpart.plot)



df$pred = model$tau.hat
learner <- lrn("regr.rpart")
task = TaskRegr$new(id = "subgroup", 
                    backend = df[,c("age", "sex", "medwidsi", "extranod", "clinstg",  "pred")],
                    target = "pred")
#print(learner$param_set)
learner$param_set$set_values(maxdepth = 30, cp=0.025)
# adjust complexity parameter to get a tree that is still interpretable
learner$train(task)
rpart.plot(learner$model, type = 4, clip.facs = F, extra = 101, under = F, uniform = T,
           clip.right.labs = F, space = 3, yspace = 0, box.palette="Or", round = 1,
           under.percent=1, cex = 1.1)
# save as pdf 11x7 inch

summary(model$tau.hat)

