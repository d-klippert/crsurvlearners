#' @title DR-Learner with Competing Risks Random Survival Forest as Risk Model Risk Model and Elastic Net CATE Model
#' for CATE Estimation in Competing Risks Survival Settings with Binary Treatment
#'
#' @description This function trains the DR-Learner with Cox regression
#' risk model (fit via `randomForestSRC::rfsrc`) and elastic net CATE model based
#' on the implementation in `glmnet`. Kaplan-Meier
#' IPCW are used and propensity scores are estimated using the `learn_prop` function.
#'
#' @param Z A data frame or matrix of numeric covariates to be included in the model.
#' @param W A factor (0 or 1) representing the treatment group.
#' @param time A numeric vector of event/censoring times.
#' @param event A numeric vector indicating the event status (0 for censoring, 1, 2, ... for the competing events).
#' @param t0 A numeric value specifying the time point of interest at which absolute risks are estimated.
#' @param cause A numeric value specifying the cause of interest (default is 1).
#' @param model.causes A list of causes (numeric) for which CATE models should be estimated.
#' @param cause.specific.splits A boolean indicating whether splits should be made
#' w.r.t. the cause of interest (TRUE) or not (FALSE). Default is FALSE.
#' @param new.args.tune.rfsrc A list of additional arguments to pass to the `randomForestSRC::tune.rfsrc` function.
#' Only relevant if do.tune == TRUE.
#' @param do.tune A boolean value specifying whether the parameters `mtry` and `nodesize`
#'                for the function `randomForestSRC::rfsrc` should be tuned.
#' @param new.args.rfsrc A list of additional arguments to pass to the `randomForestSRC::rfsrc` function.
#' @param new.args.elnet.model A list of additional arguments used for tuning the elastic net function.
#' @param new.args.prop.tuning A list of additional arguments to pass to tuning
#' of the propensity score model. For more information, see the `learn_prop` function.
#' @param n_folds_IPCW An integer value > 1 specifying the number of folds used
#' to estimate the IPCW (default = 10).
#' @param ipcw.method A string, either "prodlim" (default) or "rsf", indicating whether IPCW
#'               should be estimated via the regular product limit estimator or via
#'               random survival forest (covariate-dependent).
#' @param new.args.ipcw.rfsrc Named list passed to the `learn_IPCW` function. Per default
#'               new.args.ipcw.rfsrc=list(do.tune = TRUE, new.args.tune.rfsrc = list(),
#'               new.args.rfsrc = list()) are used. This allows to specify parameters
#'               used within tuning or fitting the final random survival forests when
#'               `ipcw.method == rsf`.
#'
#' @return A named list of class `cr_drl_cox_elnet` containing:
#' \item{models1}{Named list of estimated models w.r.t. the different causes on cross-fitting split 1.}
#' \item{models2}{Named list of estimated models w.r.t. the different causes on cross-fitting split 2.}
#' \item{data}{The data used in fitting the model as a data.frame.}
#' \item{covariates}{Names of covariates used in the model.}
#' \item{t0}{The time point for risk estimation.}
#' \item{tau.hats}{List of estimated CATEs at time t0 w.r.t. all causes.}
#' \item{tau.hat}{Estimated CATE at time t0 w.r.t. the cause of interest.}
#' \item{cause}{The cause of interest.}
#' \item{all.causes}{Numeric vector specifying all causes present.}
#' \item{model.causes}{The list of causes for which a CATE model was estimated.}
#' \item{new.args.elnet.model}{Same as input `new.args.elnet.model`.}
#' \item{N}{The number of training observations.}
#' \item{n_folds_IPCW}{Same as input `n_folds_IPCW`.}
#' \item{DR_folds}{The folds determining the different cross-fitting splits.}
#' \item{ipcw.method}{IPCW method being used.}
#' \item{args.ipcw.rfsrc}{List of arguments specified for IPCW estimation using rfsrc.}
#'
#' @examples
#' data <- generate_data()
#' data_tr <- data[1:4990,]
#' result <- cr_drl_cox_elnet(Z=data_tr[,4:28], W=data_tr$W, time=data_tr$time, event=data_tr$event,
#'                        t0=12, cause=1, model.causes = list(1,2), cause.specific.splits=T)
#'
#' # Predicted CATEs on training data w.r.t. cause of interest
#' print(result$tau.hat)
#' @export
cr_drl_rsf_elnet <- function(Z, W, time, event, t0, cause = 1,
                             model.causes = list(),
                             cause.specific.splits = FALSE,
                             new.args.tune.rfsrc = list(),
                             do.tune = TRUE,
                             new.args.rfsrc = list(),
                             new.args.elnet.model = list(),
                             new.args.prop.tuning = list(),
                             n_folds_IPCW = 10, ipcw.method = "prodlim",
                             new.args.ipcw.rfsrc = list()){
  if(!is.null(Z) && dim(Z)[2] > 1){
    covariates = names(Z)

    data_combined = data.frame(time = time, event = event, W = W, Z)
  }
  else{
    stop("At least 2 covariates required for glmnet!")
  }
  if(length(model.causes) == 0){
    model.causes = list(cause)
  } else{
    if(!(cause %in% model.causes)){
      model.causes = append(model.causes, cause)
    }
  }
  N = length(W)
  causes = sort(unique(event[event > 0]))
  str_formula = paste("Surv(time, event) ~", paste(covariates, collapse=" + "))
  standard_formula = as.formula(str_formula)
  DR_folds = caret::createFolds(1:N, k = 2, list = F)
  W_num = as.numeric(as.character(W))

  # IPCW estimates:
  args.ipcw.rfsrc = list(do.tune = TRUE,
                         new.args.tune.rfsrc = list(),
                         new.args.rfsrc = list())
  args.ipcw.rfsrc[names(new.args.ipcw.rfsrc)] = new.args.ipcw.rfsrc
  K = do.call(learn_IPCW,
              c(list(time = time, event = event, t0 = t0, n_folds_IPCW = n_folds_IPCW,
                     method = ipcw.method, Z = Z), args.ipcw.rfsrc)
  )

  # complete data indices:
  complete = which(time > t0 | ((time <= t0) & (event != 0)))

  dr_aux_RSF_elnet <- function(fold1_nr, fold2_nr){
    # 1) train propensity score on fold1:
    e_list = learn_prop(Z[which(DR_folds == fold1_nr), , drop=F], W[which(DR_folds == fold1_nr)],
                        new.args.mlr.tuning = new.args.prop.tuning)
    learner_e = e_list$learner

    # 2) train risk models on fold1:
    data1 <- data_combined[which(data_combined$W == 1 & DR_folds == fold1_nr),]
    data0 <- data_combined[which(data_combined$W == 0 & DR_folds == fold1_nr),]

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

    # 3) train CATE model(s) on fold2:
    idx_comp_f2 = which((time > t0 | ((time <= t0) & (event != 0))) & DR_folds == fold2_nr)
    e_pred = learner_e$predict_newdata(Z[idx_comp_f2, , drop=F])$prob[,"1"]

    mu1_list = list()
    mu0_list = list()

    p1 = predict(rfsrc.model.1, newdata = data_combined[idx_comp_f2,])
    p0 = predict(rfsrc.model.0, newdata = data_combined[idx_comp_f2,])

    index1 = max(which(as.numeric(p1$time.interest <= t0) == 1))
    index0 = max(which(as.numeric(p0$time.interest <= t0) == 1))
    for(current_cause in causes){
      mu1_list[[current_cause]] = p1$cif[, index1, current_cause]
      mu0_list[[current_cause]] = p0$cif[, index0, current_cause]
    }

    args.mlr.tuning = list(tnr=mlr3tuning::tnr("random_search"), rsmp=mlr3::rsmp("cv", folds=5),
                           msr=mlr3::msr("regr.mse"), trm=mlr3tuning::trm("evals", n_evals=100),
                           ps=mlr3verse::ps(
                             lambda = mlr3verse::p_dbl(-2, 2, trafo = function(x) 10^x),
                             alpha = mlr3verse::p_dbl(0, 1)
                           ))
    args.mlr.tuning[names(new.args.elnet.model)] = new.args.elnet.model

    # Prevent tuning console output
    requireNamespace("lgr")
    logger = lgr::get_logger("mlr3")
    logger$set_threshold("warn")
    lgr::get_logger("bbotk")$set_threshold("warn")

    elnet.models = list()

    for(current_cause in causes){
      if(!(current_cause %in% model.causes)){

        elnet.models[[current_cause]] = NULL

      } else{
        Y = ifelse(time[idx_comp_f2] <= t0 & event[idx_comp_f2] == current_cause, 1, 0)
        W_comp = W_num[idx_comp_f2]
        Y_W = W_comp * mu1_list[[current_cause]] + (1-W_comp) * mu0_list[[current_cause]]
        Phi = (W_comp-e_pred)/(e_pred*(1-e_pred)) * (Y-Y_W) + mu1_list[[current_cause]] - mu0_list[[current_cause]]

        # train elnet:
        DB_train = data_combined[idx_comp_f2, covariates, drop=FALSE]
        DB_train$CATE = Phi
        DB_train$K = K[idx_comp_f2]
        task_elnet <- TaskRegr$new(id = "task_R", backend = DB_train, target = "CATE")
        task_elnet$set_col_roles("K", roles = "weight")
        learner_elnet <- lrn("regr.glmnet")
        tuner_elnet = args.mlr.tuning$tnr

        trm_elnet = args.mlr.tuning$trm
        msr_elnet = args.mlr.tuning$msr
        param_set_elnet = args.mlr.tuning$ps
        rsmp_elnet = args.mlr.tuning$rsmp

        inst_elnet <- mlr3tuning::TuningInstanceBatchSingleCrit$new(task = task_elnet, learner = learner_elnet,
                                                                    resampling = rsmp_elnet, measure =  msr_elnet,
                                                                    terminator =  trm_elnet, search_space = param_set_elnet,
                                                                    store_models = TRUE)
        invisible(tuner_elnet$optimize(inst_elnet))
        result_elnet <- inst_elnet$result_x_domain

        learner_elnet$param_set$values$lambda <- result_elnet$lambda
        learner_elnet$param_set$values$alpha <- result_elnet$alpha

        learner_elnet$train(task_elnet)
        elnet.models[[current_cause]] = learner_elnet
      }
    }
    return(list("e_pred"=e_pred, "rfsrc.model.1"=rfsrc.model.1, "rfsrc.model.0"=rfsrc.model.0,
                "CATE.model"=elnet.models, "idx_comp_f2" = idx_comp_f2))
  }

  models1 = dr_aux_RSF_elnet(fold1_nr = 1, fold2_nr = 2)
  models2 = dr_aux_RSF_elnet(fold1_nr = 2, fold2_nr = 1)

  tau.hats = list()
  for(current_cause in causes){
    if(!(current_cause %in% model.causes)){
      tau.hats[[current_cause]] = numeric(0)
    } else{
      DR1_preds = models1$CATE.model[[current_cause]]$predict_newdata(newdata = data_combined[,covariates, drop=FALSE])$response
      DR2_preds = models2$CATE.model[[current_cause]]$predict_newdata(newdata = data_combined[,covariates, drop=FALSE])$response

      tau.hats[[current_cause]] = rowMeans(cbind(DR1_preds, DR2_preds))
    }
  }

  result = list(models1 = models1,
                models2 = models2,
                data = data_combined,
                covariates = covariates,
                t0 = t0,
                tau.hats = tau.hats,
                tau.hat = tau.hats[[cause]],
                cause = cause,
                all.causes = causes,
                model.causes = model.causes,
                new.args.elnet.model = new.args.elnet.model,
                N = N,
                n_folds_IPCW = n_folds_IPCW,
                DR_folds = DR_folds,
                ipcw.method = ipcw.method,
                args.ipcw.rfsrc = args.ipcw.rfsrc
  )
  class(result) = "cr_drl_rsf_elnet"
  return(result)
}

#' @title Predict CATEs from cr_drl_rsf_elnet Model
#'
#' @description This function predicts the CATE based on the DR-Learner with competing risks random survival forest
#' risk model and elastic net CATE model.
#'
#' @param object A fitted `cr_drl_rsf_elnet` model object returned by the `cr_drl_rsf_elnet` function.
#' @param newdata A data frame containing new observations for which predictions are to be made.
#' It must include the covariate columns used in the model.
#' @param t0 A numeric value specifying the time point of interest.
#' If NULL, it defaults to the value stored in the model object.
#' @param cause A numeric value indicating the cause of interest for prediction.
#' If NULL, it defaults to the cause stored in the model object.
#' @param predict.model.causes A boolean value specifying whether predictions
#' should be made w.r.t. all causes that were modeled for the `cr_drl_rsf_elnet` object.
#'
#' @return A list containing:
#' \item{tau.hat}{Estimated CATE at time t0 w.r.t. the cause of interest.}
#' \item{tau.hats}{List of estimated CATEs at time t0 w.r.t. all causes.}
#'
#' @examples
#' data <- generate_data()
#' data_tr <- data[1:4990,]
#' data_pred <- data[4991:5000,]
#' result <- cr_drl_rsf_elnet(Z=data_tr[,4:28], W=data_tr$W, time=data_tr$time, event=data_tr$event,
#'                         t0=12, cause=1, model.causes = list(1,2), cause.specific.splits=T)
#' p = predict(result, newdata=data_pred, t0 = 10, cause=2, predict.model.causes=F)
#' @export
predict.cr_drl_rsf_elnet <- function(object, newdata = NULL, t0 = NULL, cause = NULL,
                                     predict.model.causes = TRUE){
  if(is.null(t0)){
    t0 = object$t0
  }
  if(is.null(cause)){
    cause = object$cause
  }
  if(!(cause %in% object$model.causes)){
    stop("cause was not modeled in the learner object")
  }
  if(predict.model.causes){
    model.causes = object$model.causes
  } else{
    model.causes = as.list(cause)
  }
  covariates = object$covariates

  if(t0 == object$t0){
    if(is.null(newdata)){ # no new prediction
      tau.hats = object$tau.hats
      tau.hat = tau.hats[[cause]]
    } else{ # Predictions for already trained models
      tau.hats = list()
      if (!all(covariates %in% colnames(newdata))) {
        stop("newdata must contain columns: ", paste(covariates, collapse = ", "))
      }
      models1 = object$models1
      models2 = object$models2
      for(current_cause in object$all.causes){
        if(!(current_cause %in% model.causes)){
          tau.hats[[current_cause]] = numeric(0)
        } else{ # Use pretrained models:
          DR1_preds = models1$CATE.model[[current_cause]]$predict_newdata(newdata = newdata[,covariates, drop=FALSE])$response
          DR2_preds = models2$CATE.model[[current_cause]]$predict_newdata(newdata = newdata[,covariates, drop=FALSE])$response
          tau.hats[[current_cause]] = rowMeans(cbind(DR1_preds, DR2_preds))
        }
      }
      tau.hat = tau.hats[[cause]]
    }
  } else{ # t0 != object$t0 requires new models for all the causes
    if(is.null(newdata)){
      newdata = object$data
    } else{
      if (!all(covariates %in% colnames(newdata))) {
        stop("newdata must contain columns: ", paste(covariates, collapse = ", "))
      }
    }
    tau.hats = list()
    new.args.elnet.model = object$new.args.elnet.model
    time = object$data$time
    event = object$data$event
    DR_folds = object$DR_folds
    causes = object$all.causes
    K = do.call(learn_IPCW,
                c(list(time = time, event = event, t0 = t0, n_folds_IPCW = object$n_folds_IPCW,
                       method = object$ipcw.method, Z = object$data[, object$covariates, drop=FALSE]), object$args.ipcw.rfsrc)
    )
    W_num = as.numeric(as.character(object$data$W))

    models = list()
    models[[1]] = object$models1
    models[[2]] = object$models2

    dr_aux_RSF_elnet_short <- function(fold1_nr, fold2_nr){

      current_models = models[[fold1_nr]]

      # 1) extract propensity score
      e_pred = current_models$e_pred

      # 2) extract risk models
      rfsrc.model.1 = current_models$rfsrc.model.1
      rfsrc.model.0 = current_models$rfsrc.model.0

      # 3) train CATE model(s) on fold2:
      idx_comp_f2 = current_models$idx_comp_f2
      mu1_list = list()
      mu0_list = list()

      p1 = predict(rfsrc.model.1, newdata = object$data[idx_comp_f2,])
      p0 = predict(rfsrc.model.0, newdata = object$data[idx_comp_f2,])
      index1 = max(which(as.numeric(p1$time.interest <= t0) == 1))
      index0 = max(which(as.numeric(p0$time.interest <= t0) == 1))
      for(current_cause in causes){
        mu1_list[[current_cause]] = p1$cif[, index1, current_cause]
        mu0_list[[current_cause]] = p0$cif[, index0, current_cause]
      }
      args.mlr.tuning = list(tnr=mlr3tuning::tnr("random_search"), rsmp=mlr3::rsmp("cv", folds=5),
                             msr=mlr3::msr("regr.mse"), trm=mlr3tuning::trm("evals", n_evals=100),
                             ps=mlr3verse::ps(
                               lambda = mlr3verse::p_dbl(-2, 2, trafo = function(x) 10^x),
                               alpha = mlr3verse::p_dbl(0, 1)
                             ))
      args.mlr.tuning[names(new.args.elnet.model)] = new.args.elnet.model
      # Prevent tuning console output
      requireNamespace("lgr")
      logger = lgr::get_logger("mlr3")
      logger$set_threshold("warn")
      lgr::get_logger("bbotk")$set_threshold("warn")

      elnet.models = list()
      for(current_cause in causes){
        if(!(current_cause %in% model.causes)){

          elnet.models[[current_cause]] = NULL

        } else{
          Y = ifelse(time[idx_comp_f2] <= t0 & event[idx_comp_f2] == current_cause, 1, 0)
          W_comp = W_num[idx_comp_f2]
          Y_W = W_comp * mu1_list[[current_cause]] + (1-W_comp) * mu0_list[[current_cause]]
          Phi = (W_comp-e_pred)/(e_pred*(1-e_pred)) * (Y-Y_W) + mu1_list[[current_cause]] - mu0_list[[current_cause]]

          # train elnet:
          DB_train = object$data[idx_comp_f2, covariates, drop=FALSE]
          DB_train$CATE = Phi
          DB_train$K = K[idx_comp_f2]
          task_elnet <- TaskRegr$new(id = "task_R", backend = DB_train, target = "CATE")
          task_elnet$set_col_roles("K", roles = "weight")
          learner_elnet <- lrn("regr.glmnet")
          tuner_elnet = args.mlr.tuning$tnr

          trm_elnet = args.mlr.tuning$trm
          msr_elnet = args.mlr.tuning$msr
          param_set_elnet = args.mlr.tuning$ps
          rsmp_elnet = args.mlr.tuning$rsmp

          inst_elnet <- mlr3tuning::TuningInstanceBatchSingleCrit$new(task = task_elnet, learner = learner_elnet,
                                                                      resampling = rsmp_elnet, measure =  msr_elnet,
                                                                      terminator =  trm_elnet, search_space = param_set_elnet,
                                                                      store_models = TRUE)
          invisible(tuner_elnet$optimize(inst_elnet))
          result_elnet <- inst_elnet$result_x_domain

          learner_elnet$param_set$values$lambda <- result_elnet$lambda
          learner_elnet$param_set$values$alpha <- result_elnet$alpha

          learner_elnet$train(task_elnet)
          elnet.models[[current_cause]] = learner_elnet
        }
      }
      return(list("CATE.model"=elnet.models))
    }

    models1 = dr_aux_RSF_elnet_short(fold1_nr = 1, fold2_nr = 2)
    models2 = dr_aux_RSF_elnet_short(fold1_nr = 2, fold2_nr = 1)

    tau.hats = list()
    for(current_cause in causes){
      if(!(current_cause %in% model.causes)){
        tau.hats[[current_cause]] = numeric(0)
      } else{
        DR1_preds = models1$CATE.model[[current_cause]]$predict_newdata(newdata = newdata[,covariates, drop=FALSE])$response
        DR2_preds = models2$CATE.model[[current_cause]]$predict_newdata(newdata = newdata[,covariates, drop=FALSE])$response

        tau.hats[[current_cause]] = rowMeans(cbind(DR1_preds, DR2_preds))
      }
    }
    tau.hat = tau.hats[[cause]]
  }
  return(list(tau.hat=tau.hat, tau.hats=tau.hats))
}









