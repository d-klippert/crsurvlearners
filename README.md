# crsurvlearners

crsurvlearners provides meta-learners for estimating conditional average treatment effects (CATEs) from competing risks data.

## Overview

The package implements meta-learning approaches for CATE estimation for binary treatment in the presence of competing risks and right-censored time-to-event outcomes. Each meta-learning algorithm is, depending on the learner, combined with a risk model and/or a direct CATE model. 

Available meta-learners: S-, T-, X-, DR-, M-, R-Learner [1,2,3,4]. 

Available risk models: Cox (LASSO) regression, random survival forests for competing risks.

Available direct CATE models: Elastic net regression, random forests.

The package is designed for the following use cases in competing risks settings:
1. CATE modeling and CATE estimation
2. Generate synthetic competing risks data for benchmarking

## Example

```{r}
library("crsurvlearners")
g <- specify_data(p=10, n_train=1000, n_test=10)

## Generate training and test data
set.seed(81)
D_train <- generate_data(g, train = TRUE)
D_test  <- generate_data(g, train = FALSE)

## Extract variables
Z <- D_train[,4:13]                             # covariates
W <- D_train$W                                  # treatment
time <- D_train$time                            # event time
event <- D_train$event                          # event type 

## Model fit
model <- cr_cate(Z, W, time, event, 
                 t0=1.2,                        # time of interest 
                 cause = 1,                     # cause of interest
                 ml = c("x"),                   # meta-learner
                 riskmod = c("cox"),            # risk model
                 catemod = c("elnet")           # direct CATE model
)

## Prediction
predict(model, newdata=D_test)$tau.hat          # CATE estimates
```

## Citation

To cite the crsurvlearneres package, please cite:

```{r}
citation("crsurvlearners")
```

## References

[1] S. R. Künzel, J. S. Sekhon, P. J. Bickel, and B. Yu. Metalearners for estimating heterogeneous treatment effects using machine learning. Proceedings of the National Academy of Sciences, 116(10):4156–4165, 2019.

[2] E. H. Kennedy. Towards optimal doubly robust estimation of heterogeneous causal effects. Electronic Journal of Statistics, 17(2):3008–3049, 2023. doi: 10.1214/23-EJS2157.

[3] S. Powers, J. Qian, K. Jung, A. Schuler, N. H. Shah, T. Hastie, and R. Tibshirani. Some methods for heterogeneous treatment effect estimation in high dimensions. Statistics in Medicine, 37(11):1767–1787, 2018.

[4] X. Nie and S. Wager. Quasi-oracle estimation of heterogeneous treatment effects. Biometrika, 108(2):299–319, 2020.