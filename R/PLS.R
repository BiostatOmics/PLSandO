### PLS model

#' Partial Least Squares (PLS) and Multi-block PLS regression models
#'
#'
#' @description Performs Partial Least Squares and multi-block PLS regression models using the NIPALS algorithm.
#' Includes automatic preprocessing, filtering of low-variance variables, automatic cross-validation for optimal
#' component selection and additional functionalities for model validation.
#'
#' @param x Matrix, data.frame, or list of blocks (for MBPLS algorithm).
#' @param y Matrix or data.frame containing the response variables.
#' @param ncomp Number of components. If \code{NULL}, it is estimated via cross-validation.
#' @param cvFolds Number of cross-validation folds. Default is 10.
#' @param rep Number of cross-validation repetitions. Default is 10.
#' @param perm Number of permutations for model validation. Default is 20.
#' @param scaling Scaling method for X: "none", "center", "standard" (default), "softBlock", or "hardBlock".
#' @param scalingY Scaling method for Y: "none", "center" (default), or "standard".
#' @param algo Algorithm to use: "nipals" (standard PLS, default) or "mbpls" (Multi-block PLS).
#' @param train Training set percentage (0 to 1). Default is 1 (all data).
#' @param alpha Significance level for Jack-knife confidence intervals. Default is 0.05.
#' @param parallel Logical. If \code{TRUE}, cross-validation runs in parallel.
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{scoresX} or \code{Sscores}: Matrix of scores for the X block (Super-scores in MB-PLS).
#'   \item \code{loadingsX} or \code{BloadingsX}: Matrix or list of loadings for the X block (Block-loadings in MB-PLS).
#'   \item \code{scoresY}: Matrix of scores for the Y block.
#'   \item \code{loadingsY}: Matrix of loadings for the Y block.
#'   \item \code{weights} or \code{Bweights}: Matrix or list of weights (Block-weights in MB-PLS).
#'   \item \code{Sweights}: Matrix of Super-weights (only for MB-PLS).
#'   \item \code{BscoresX}: List of block scores (only for MB-PLS).
#'   \item \code{coefficients}: Matrix or list (in multiresponse scenarios or multi-block) of regression coefficients for the model.
#'   \item \code{coefficients_summary}: Data frame or list with coefficients, Jack-knife p-values, and confidence intervals.
#'   \item \code{vip}: Vector of Variable Importance in Projection (VIP) values.
#'   \item \code{bip}: Vector of Block Importance in Projection (BIP) values (only for MB-PLS).
#'   \item \code{X}: The preprocessed and scaled data matrix (or list of matrices) used for model fitting.
#'   \item \code{Y}: The preprocessed and scaled Y data matrix.
#'   \item \code{scaling}: Data frame or list (only in MB-PLS) with centering and scaling parameters of each variable for both X and Y blocks.
#'   \item \code{summary}: Data frame with R2X, R2Y, Q2, and RMSE metrics per component, including test set results if applicable.
#'   \item \code{BexplVar}: List of explained variance per block (only for MB-PLS).
#'   \item \code{validation}: Data frame with R2, Q2, PRESS, RMSE and Similarity obtained in permutation testing.
#'   \item \code{cv_results}: Detailed results from the cross-validation procedure.
#'   \item \code{PreproSummary}: Summary of data dimensions, missing values, and excluded low-variance variables.
#'   \item \code{ncomp}: The final number of components used in the model (optimized via cross-validation).
#'   \item \code{test}: List containing the processed \code{xTest} and \code{yTest} data if a training percentage was specified.
#'   \item \code{input}: List of input parameters used (\code{scalingType}, \code{algo}, \code{alpha}, original X and Y, etc.).
#' }
#' @export


pls = function(x, y,
               ncomp = NULL, cvFolds = 10, rep = 10, perm = 20,
               scaling = c("none", "center", "standard", "softBlock", "hardBlock")[3],
               scalingY = c("none", "center", "standard")[2],
               algo = c("nipals","mbpls")[1],
               train = 1, alpha = 0.05, parallel = FALSE){

  if(algo=='mbpls'){

    if(any(is.na(x))) return(stop('mbpls can not be applied when missing values are present in the data. Consider using nipals algorithm instead, which supports missing values, together with a suitable block-scaling approach'))

    if (!inherits(x,'list')) return(stop('To perform multiblock PLS, please provide the block information as a list where each element corresponds to one block'))
    if (length(unique(sapply(x, nrow)))!=1) return(stop('All blocks must have the same observations'))

    b_names = names(x)

    P = lapply(x, function(y){
      if(!all(sapply(y, is.numeric))) {
        warning('Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.')
        Preparing(y, includeFactors = T, CVfilter = 0.01, excludeNA = 0.2)
      } else {
        Preparing(y, CVfilter = 0.00001, excludeNA = 1) #Evitar nearZeroVariance variables pero no aplicar ningun filtro extra
      }
    })

    x = setNames(lapply(b_names, function(y) P[[y]]$x), b_names)

    if(!all(sapply(y, is.numeric))) {
      if(ncol(y)==1) warning('We recommed using PLS-DA instead of PLS model')
      warning('Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.')
      Py = Preparing(y, includeFactors = T, CVfilter = 0.01, excludeNA = 0.2)
      y = Py$x
    } else {
      Py = Preparing(y, CVfilter = 0.00001, excludeNA = 1) #Evitar nearZeroVariance variables pero no aplicar ningun filtro extra
      y = Py$x
    }

    rownames_consistency = all(sapply(x, function(b) identical(rownames(b), rownames(x[[1]]))))
    if(!rownames_consistency){
      for (i in 2:length(x)) {
        if (!identical(rownames(x[[1]]), rownames(x[[i]]))) {
          message('Warning: Observations on x blocks contain different identifiers. We consider that they are ordered and we will consider the nomenclature of the first block to unify them\n')
          rownames(x[[i]]) = rownames(x[[1]])
        }
      }
    }

    if(any(rownames(x[[1]])!=rownames(y))){
      message('Warning: Observations on x and y contain different identifiers. We consider that they are ordered and we will consider the nomenclature of x to unify them\n')
      rownames(y) = rownames(x)
    }

    ## Divide data into train and test

    if (train < 1) {
      ntrain = round(nrow(x[[1]])*train, 0)
      rowtrain = sample(1:nrow(x[[1]]), ntrain)
      xTest = setNames(lapply(b_names, function(y) x[[y]][-rowtrain, ,drop=FALSE]), b_names)
      x = setNames(lapply(b_names, function(y) x[[y]][rowtrain, ,drop=FALSE]), b_names)
      yTest = y[-rowtrain,, drop=FALSE ]
      y = y[rowtrain,,drop=FALSE]
    } else {
      xTest = yTest = x2Test = y2Test = NULL
    }
    X2 = x
    Y2 = y

    #Calcular los parametros optimos
    rcross = list()

    if(is.null(ncomp)){

      Imp = TRUE

      ncomp = min(nrow(x[[1]])-1, min(unlist(lapply(x, ncol))))

      if(nrow(x[[1]])<=5){
        warning("Low number of replicates. Leave-one-out cv will be performed.")
        folds = nrow(x[[1]])
        rep = 1
      }

      iter = 1

      r2 = q2 = array(0, ncomp)
      rmse = array(Inf, ncomp)
      block_coef_cv = list()

      while(Imp && iter<ncomp+1){

        res_cross = pls_cross(X = x,Y = y,scaling = scaling, blocks = NULL, scalingY = scalingY, ncomp = iter, folds = cvFolds, rep = rep, algo = algo, parallel = parallel)

        rcross[[iter]] = res_cross
        coef_cv_comp_block = setNames(lapply(seq_along(b_names), function(b) array(unlist(lapply(res_cross, function(r) r$block_coef_cv[[b]])), dim = c(ncol(x[[b]]), ncol(y), cvFolds * rep))), b_names)
        block_coef_cv[[iter]] = coef_cv_comp_block

        r2_array = simplify2array(lapply(res_cross, function(res) res$R2))
        r2[iter] = mean(r2_array)

        q2_array = simplify2array(lapply(res_cross, function(res) res$Q2))
        q2[iter] = mean(q2_array)

        rmse_array = simplify2array(lapply(res_cross, function(res) res$RMSE))
        rmse[iter] = mean(rmse_array)

        if (iter!=1){
          Imp = { diff(r2[(iter - 1):iter]) >=0.01 & diff(q2[(iter - 1):iter]) >=0}
          if(!Imp) {
            ncomp = iter -1
            block_coef_cv[[iter]] = NULL
          }
        }
        iter = iter + 1
      }

      r2_diff = diff(r2)
      q2_diff = diff(q2)

    } else{
      iter = 1

      r2 = q2 = array(0, ncomp)
      rmse = array(Inf, ncomp)
      block_coef_cv = list()
      while(iter<ncomp+1){

        res_cross = pls_cross(X = x,Y = y,scaling = scaling, blocks = NULL, scalingY = scalingY, ncomp = iter, folds = cvFolds, rep = rep, algo = algo, parallel = parallel)
        rcross[[iter]] = res_cross
        coef_cv_comp_block = setNames(lapply(seq_along(b_names), function(b) array(unlist(lapply(res_cross, function(r) r$block_coef_cv[[b]])), dim = c(ncol(x[[b]]), ncol(y), cvFolds * rep))), b_names)
        block_coef_cv[[iter]] = coef_cv_comp_block

        r2_array = simplify2array(lapply(res_cross, function(res) res$R2))
        r2[iter] = mean(r2_array)

        q2_array = simplify2array(lapply(res_cross, function(res) res$Q2))
        q2[iter] = mean(q2_array)

        rmse_array = simplify2array(lapply(res_cross, function(res) res$RMSE))
        rmse[iter] = mean(rmse_array)

        iter = iter + 1
      }

    }

    block_coef_cv = setNames(lapply(seq_along(b_names), function(b) aperm(array(unlist(lapply(seq_len(ncomp), function(i) block_coef_cv[[i]][[b]])), dim = c(ncol(x[[b]]), ncol(y), rep * cvFolds, ncomp)), c(4,1,2,3))),b_names)

    res_cross = lapply(1:length(rcross[[1]]), function(r) {
      rep_metrics = lapply(names(rcross[[1]][[1]]), function(m) sapply(1:length(rcross), function(c) rcross[[c]][[r]][[m]]))
      names(rep_metrics) = names(rcross[[1]][[1]])
      return(rep_metrics)
    })
    res_cross = mapply(function(obj1, obj2) {
      obj1$block_coef_cv <- block_coef_cv
      return(obj1)
    }, res_cross, block_coef_cv, SIMPLIFY = FALSE)

    ## Scaling X

    if (scaling != 'none') {
      escalado = lapply(x, function(y) Scaling(y, scaling = scaling, blocks = NULL))
      x = lapply(escalado, `[[`, "x")
      centrado = lapply(escalado, `[[`, "centering")
      escalado = lapply(escalado, `[[`, "scaling")
    } else{
      escalado = lapply(b_names, function(b) rep(1, times = ncol(x[[b]])))
      centrado = lapply(b_names, function(b) rep(0, times = ncol(x[[b]])))
    }

    ## Scaling Y

    if (scalingY != 'none') {
      escaladoY = Scaling(y, scaling= scalingY, blocks = NULL)
      y = escaladoY$x
      centradoY = escaladoY$centering
      escaladoY = escaladoY$scaling
    } else{
      escaladoY = rep(1, times = ncol(y))
      centradoY = rep(0, times = ncol(y))
    }

    ## Modelo PLS

    mypls = nipals_mbpls(x,y,ncomp = ncomp)

    blockJack = setNames(lapply(seq_along(b_names), function(b) p.jack(mypls$block_coefficients[[b]], block_coef_cv[[b]], ncomp, alpha) ), b_names)

    if(ncol(y)==1){

      block_tables = lapply(b_names, function(b) {
        coef_mat = data.frame( "coefficient" = mypls$block_coefficients[[b]],
                               "pValJK" = blockJack[[b]]$pval,
                               "LCI_JK" = blockJack[[b]]$LCI_coef,
                               "UCI_JK" = blockJack[[b]]$UCI_coef,
                               "Block" = b)
      })
      resum_coef = do.call(rbind, block_tables)
      names(resum_coef) = c("coefficient", "pValJK", "LCI_JK", "UCI_JK","Block")

    } else{

      block_tables = lapply(b_names, function(b) {

        melted = reshape2::melt(mypls$block_coefficients[[b]], varnames = c("variable", "response"), value.name = "coefficient")
        data.frame(
          variable   = melted$variable,
          response   = melted$response,
          coefficient = melted$coefficient,
          pValJK = as.vector(blockJack[[b]]$pval),
          LCI_JK = as.vector(blockJack[[b]]$LCI_coef),
          UCI_JK = as.vector(blockJack[[b]]$UCI_coef),
          Block = b
        ) })

      resum_tab = do.call(rbind, block_tables) # rownames(resum_tab) <- NULL
      resum_tab = split(resum_tab, resum_tab$response)

      resum_coef = lapply(resum_tab, function(df) {
        out = df[, c("variable", "coefficient", "pValJK", "LCI_JK", "UCI_JK", "Block")]
        rownames(out) = out$variable
        out$variable = NULL
        return(out)
      })
    }

    ypred = Reduce('+',lapply(b_names, function(b) as.matrix(x[[b]])%*%mypls$block_coefficients[[b]]))
    SCEY = sum(colSums(ypred**2))

    p = sum(sapply(x, ncol))
    W = matrix(0,p,ncomp)
    for(j in 1:ncomp){
      temp = unlist(lapply(seq_along(b_names), function(b){
        temp = mypls$block_weight[[b]][,j]*mypls$weights[b,j]/ sqrt(ncol(x[[b]]))
        names(temp) = paste(b_names[b], names(temp), sep = "_")
        temp} ))

      W[,j] = temp
    }
    rownames(W) = names(temp)

    SCEYa =  sapply(1:ncomp, function(a) sum(tcrossprod(mypls$super_scores[, a], mypls$loadingsY[, a])^2))
    vip = sqrt(p * rowSums(sweep(W^2, 2,SCEYa, "*")) / SCEY)

    R2 = R2Y = numeric(ncomp)

    if (is.null(xTest)) {
      for (i in 1:ncomp) {
        #R2X
        xpred = setNames(lapply(b_names, function(b) tcrossprod(mypls$super_scores[,1:i,drop=FALSE], mypls$block_loadings[[b]][,1:i,drop=FALSE])),b_names)
        SCR = sum(unlist(lapply(b_names, function(b) colSums((xpred[[b]]-x[[b]])**2))))
        SCT = sum(unlist(lapply(b_names, function(b) colSums(x[[b]]**2))))
        R2[i] = 1- (SCR/SCT)
        #R2Y
        ypred = tcrossprod(mypls$super_scores[, 1:i, drop = FALSE], mypls$loadingsY[, 1:i, drop = FALSE])

        SCRY = sum(colSums((ypred-y)**2))
        SCTY = sum(colSums(y**2))
        R2Y[i] = 1- (SCRY/SCTY)
      }

      r2_diff = c(R2[1], diff(R2))
      r2y_diff = c(R2Y[1],diff(R2Y))

      q2_diff = diff(q2[1:ncomp])

      resum = data.frame("comp" = factor(1:ncomp),
                         "R2X" = r2_diff,
                         "cumR2X" = R2,
                         "R2Y" = r2y_diff,
                         "cumR2Y" = R2Y,
                         "Q2" = c(q2[1], q2_diff),
                         "cumQ2" = q2[1:ncomp],
                         "RMSE" = rmse[1:ncomp])

    } else{

      x2Test = xTest
      y2Test = yTest

      xTest = setNames(lapply(seq_along(x), function(b) {
        tmp = sweep(xTest[[b]], 2, centrado[[b]], "-")
        return(sweep(tmp, 2, escalado[[b]], "/"))
      }),b_names)

      yTest = sweep(yTest, 2, centradoY, FUN = "-")
      yTest = sweep(yTest, 2, escaladoY, FUN = "/")

      R2test = R2Ytest = numeric(ncomp)
      super_scoresTest = matrix(0, nrow = nrow(xTest[[1]]), ncol = ncomp)

      for (i in 1:ncomp) {

        #R2X
        xpred = setNames(lapply(b_names, function(b) tcrossprod(mypls$super_scores[,1:i,drop=FALSE], mypls$block_loadings[[b]][,1:i,drop=FALSE])),b_names)
        SCR = sum(unlist(lapply(b_names, function(b) colSums((xpred[[b]]-x[[b]])**2))))
        SCT = sum(unlist(lapply(b_names, function(b) colSums(x[[b]]**2))))
        R2[i] = 1- (SCR/SCT)
        #R2Y
        ypred = tcrossprod(mypls$super_scores[, 1:i, drop = FALSE], mypls$loadingsY[, 1:i, drop = FALSE])

        SCRY = sum(colSums((ypred-y)**2))
        SCTY = sum(colSums(y**2))
        R2Y[i] = 1- (SCRY/SCTY)

        #R2Xtest
        if(i == 1){
          t_b = setNames(lapply(b_names, function(b) (xTest[[b]]%*%mypls$block_weight[[b]][,1,drop=FALSE])/sqrt(ncol(xTest[[b]])) ), b_names)
          T_scores = do.call(cbind, t_b)
          super_scores = T_scores %*% mypls$weights[,1,drop=FALSE] / drop(crossprod(mypls$weights[,1,drop=FALSE]))
          xpredT = setNames(lapply(b_names, function(b) tcrossprod(super_scores, mypls$block_loadings[[b]][,1,drop=FALSE])),b_names)
          xpredTest = xpredT
          super_scoresTest[, 1] = super_scores
        } else{
          X_def = setNames(lapply(b_names, function(b) xTest[[b]] - xpredT[[b]]), b_names)
          t_b = setNames(lapply(b_names, function(b) (X_def[[b]]%*%mypls$block_weight[[b]][,i,drop=FALSE])/sqrt(ncol(xTest[[b]])) ), b_names)
          T_scores = do.call(cbind, t_b)
          super_scores = T_scores %*% mypls$weights[,i,drop=FALSE] / drop(crossprod(mypls$weights[,i,drop=FALSE]))
          xpredT = setNames(lapply(b_names, function(b) tcrossprod(super_scores, mypls$block_loadings[[b]][,i,drop=FALSE])),b_names)
          xpredTest = setNames(lapply(b_names, function(b) xpredTest[[b]] + xpredT[[b]] ),b_names)
          super_scoresTest[, i] = super_scores
        }

        SCR = sum(unlist(lapply(b_names, function(b) colSums((xpredTest[[b]]-xTest[[b]])**2))))
        SCT = sum(unlist(lapply(b_names, function(b) colSums(xTest[[b]]**2))))
        R2test[i] = 1- (SCR/SCT)
        #R2Ytest
        ypred = tcrossprod(super_scoresTest[, 1:i, drop = FALSE] , mypls$loadingsY[, 1:i, drop = FALSE])

        SCRY = sum(colSums((ypred-yTest)**2))
        SCTY = sum(colSums(yTest**2))
        R2Ytest[i] = 1- (SCRY/SCTY)
      }
      r2test_diff = diff(R2test)
      r2ytest_diff = diff(R2Ytest)

      r2_diff = c(R2[1], diff(R2))
      r2y_diff = c(R2Y[1],diff(R2Y))

      q2_diff = diff(q2[1:ncomp])

      resum = data.frame("comp" = factor(1:ncomp),
                         "R2X" = r2_diff,
                         "cumR2X" = R2,
                         "R2Y" = r2y_diff,
                         "cumR2Y" = R2Y,
                         "R2Xtest" = c(R2test[1], r2test_diff),
                         "cumR2Xtest" = R2test,
                         "R2Ytest" = c(R2Ytest[1], r2ytest_diff),
                         "cumR2Ytest" = R2Ytest,
                         "Q2" = c(q2[1], q2_diff),
                         "cumQ2" = q2[1:ncomp],
                         "RMSE" = rmse[1:ncomp])

    }

    bip = sqrt(length(b_names)*rowSums( (mypls$weights^2) * matrix(r2y_diff, nrow = length(b_names), ncol = ncomp, byrow = TRUE) )/R2Y[ncomp])
    names(bip) = b_names

    res_val = plsValidation(X2,Y2,scaling, scalingY,ncomp,cvFolds,perm,algo,parallel)

    explVarBlock = setNames(lapply(b_names, function(y){
      expl = data.frame("comp" = factor(1:ncomp),
                        "percVar" = round(c(mypls$explvarB[[y]][1] ,diff(as.numeric(mypls$explvarB[[y]]))),4),
                        "cumPercVar" = t(round(mypls$explvarB[[y]],4)))
    }),b_names)

    desSummary = setNames(lapply(b_names, function(y){
      des = data.frame(c("Samples","Variables","Excluded High NA Observations","Excluded High NA Variables","Excluded Near-Zero Variables","Missing Values"),
                       c(nrow(x[[y]]),ncol(x[[y]]),nrow(P[[y]]$removed$Observations),length(grep('NAs',P[[y]]$removed$Variables$Problem)),length(which(P[[y]]$removed$Variables$Problem == 'Low CV')),
                         paste0(length(which(is.na(x[[y]]))), " (",round((length(which(is.na(x[[y]]))) / (nrow(x[[y]]) * ncol(x[[y]]))) * 100, 2), "%)")), stringsAsFactors = FALSE)
      colnames(des) = NULL
      return(des)
    }),b_names)

    return(list("SscoresX" = mypls$super_scores, #super_scores
                "BscoresX" = mypls$block_scores,
                "BloadingsX" = mypls$block_loadings,
                "scoresY" = mypls$scoresY,
                "loadingsY" = mypls$loadingsY,
                "Sweights" = mypls$weights,
                "Bweights" = mypls$block_weight,
                "coefficients" = mypls$block_coefficients,
                "BexplVar" = explVarBlock,
                "vip" = vip,
                "bip" = bip,
                "X" = x, # escalada y sin variables con baja variabilidad
                "Y" = y, # escalada
                "scaling" = list("center" = centrado, "scale" = escalado, #para que cuadre con los scorePLot de cuando hicimos PCA
                                 "centerY" = centradoY, "scaleY" = escaladoY), # completar con block??
                "summary" = resum, ## completar si se desea dar + info de lo que se ha hecho
                "coefficients_summary" = resum_coef,
                "ncomp" = ncomp,
                "test" = list("yTest" = yTest, "xTest" = xTest, "input" = list("xTest" = x2Test, "yTest" = y2Test)),
                "validation" = as.data.frame(res_val),
                "cv_results" = res_cross,
                "PreproSummary" = desSummary,
                "input" = list("scalingType" = scaling,"scalingTypeY" = scalingY, "X" = X2, "Y" = Y2 ,'algo' = algo, "alpha" = alpha,
                               "cvFolds" = cvFolds, "rep" = rep, "perm" = perm, "blocks" = NULL, "parallel" = parallel, "model" = 'pls')))

    ## ACABA EL MBPLS

  } else{

    ## EMPIEZA EL PLS

    if(!inherits(x, "list")){
      if(!all(sapply(x, is.numeric))) {
        warning('Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.')
        P = Preparing(x, includeFactors = T, CVfilter = 0.01, excludeNA = 0.2)
        x = P$x
      } else {
        P = Preparing(x, CVfilter = 0.00001, excludeNA = 1) #Evitar nearZeroVariance variables pero no aplicar ningun filtro extra
        x = P$x
      }

      desSummary = data.frame(c("Samples","Variables","Excluded High NA Observations","Excluded High NA Variables","Excluded Near-Zero Variables","Missing Values"),
                              c(nrow(x),ncol(x),nrow(P$removed$Observations),length(grep('NAs',P$removed$Variables$Problem)),length(which(P$removed$Variables$Problem == 'Low CV')),
                                paste0(length(which(is.na(x))), " (",round((length(which(is.na(x))) / (nrow(x) * ncol(x))) * 100, 2), "%)")), stringsAsFactors = FALSE)
      colnames(desSummary) = NULL

    } else{
      b_names = names(x)
      P = lapply(x, function(y){
        if(!all(sapply(y, is.numeric))) {
          warning('Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.')
          Preparing(y, includeFactors = T, CVfilter = 0.01, excludeNA = 0.2)
        } else {
          Preparing(y, CVfilter = 0.00001, excludeNA = 1) #Evitar nearZeroVariance variables pero no aplicar ningun filtro extra
        }
      })
      x = setNames(lapply(b_names, function(y) P[[y]]$x), b_names)

      desSummary = setNames(lapply(b_names, function(y){
        des = data.frame(c("Samples","Variables","Excluded High NA Observations","Excluded High NA Variables","Excluded Near-Zero Variables","Missing Values"),
                         c(nrow(x[[y]]),ncol(x[[y]]),nrow(P[[y]]$removed$Observations),length(grep('NAs',P[[y]]$removed$Variables$Problem)),length(which(P[[y]]$removed$Variables$Problem == 'Low CV')),
                           paste0(length(which(is.na(x[[y]]))), " (",round((length(which(is.na(x[[y]]))) / (nrow(x[[y]]) * ncol(x[[y]]))) * 100, 2), "%)")), stringsAsFactors = FALSE)
        colnames(des) = NULL
        return(des)
      }),b_names)

    }

    if(!inherits(x, "list") && scaling %in% c('softBlock','hardBlock')) blocks = rep(1, times = ncol(x)) else blocks = NULL

    if (inherits(x,'list')) {
      if (!scaling %in% c("softBlock", "hardBlock")) warning('When blocks are considered we recommend using either softBlock or hardBlock scaling')
      if (length(unique(sapply(x, nrow)))!=1) return(stop('All blocks must have the same observations'))
      blocks = rep(seq_along(x), times = sapply(x, ncol) )
      x = do.call(cbind, x)
    }

    if(!all(sapply(y, is.numeric))) {
      if(ncol(y)==1) warning('We recommed using PLS-DA instead of PLS model')
      warning('Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.')
      Py = Preparing(y, includeFactors = T, CVfilter = 0.01, excludeNA = 0.2)
      y = Py$x
    } else {
      Py = Preparing(y, CVfilter = 0.00001, excludeNA = 1) #Evitar nearZeroVariance variables pero no aplicar ningun filtro extra
      y = Py$x
    }

    if(any(rownames(x)!=rownames(y))){
      message('Warning: Observations on x and y contain different identifiers. We consider that they are ordered and we will consider the nomenclature of x to unify them\n')
      rownames(y) = rownames(x)
    }

    ## Divide data into train and test

    if (train < 1) {
      ntrain = round(nrow(x)*train, 0)
      rowtrain = sample(1:nrow(x), ntrain)
      xTest = x[-rowtrain, ,drop=FALSE]
      x = x[rowtrain,, drop=FALSE]
      yTest = y[-rowtrain,, drop=FALSE ]
      y = y[rowtrain,,drop=FALSE]
      missNATest = any(is.na(xTest))
    } else {
      xTest = yTest = x2Test = y2Test = NULL
    }
    X2 = x
    Y2 = y

    missNA = any(is.na(x))

    #Calcular los parametros optimos
    rcross = list()

    if(is.null(ncomp)){

      Imp = TRUE

      ncomp = min(nrow(x)-1, ncol(x))

      if(nrow(x)<=5){
        warning("Low number of replicates. Leave-one-out cv will be performed.")
        folds = nrow(x)
        rep = 1
      }

      iter = 1

      r2 = q2 = array(0, ncomp)
      rmse = array(Inf, ncomp)
      coef_cv = list()

      while(Imp && iter<ncomp+1){

        res_cross = pls_cross(X = x,Y = y,scaling = scaling, blocks = blocks, scalingY = scalingY, ncomp = iter, folds = cvFolds, rep = rep, algo = algo, parallel = parallel)

        rcross[[iter]] = res_cross
        coef_cv_comp = array(unlist(lapply(res_cross, `[[`, "coef_cv")),  dim = c(ncol(x), ncol(y), rep * cvFolds))
        coef_cv[[iter]] = coef_cv_comp

        r2_array = simplify2array(lapply(res_cross, function(res) res$R2))
        r2[iter] = mean(r2_array)

        q2_array = simplify2array(lapply(res_cross, function(res) res$Q2))
        q2[iter] = mean(q2_array)

        rmse_array = simplify2array(lapply(res_cross, function(res) res$RMSE))
        rmse[iter] = mean(rmse_array)

        if (iter!=1){
          Imp = { diff(r2[(iter - 1):iter]) >=0.01 & diff(q2[(iter - 1):iter]) >=0}
          if(!Imp) {
            ncomp = iter -1
            coef_cv[[iter]] = NULL
          }
        }
        iter = iter + 1
      }

      r2_diff = diff(r2)
      q2_diff = diff(q2)

    } else{
      iter = 1

      r2 = q2 = array(0, ncomp)
      rmse = array(Inf, ncomp)
      coef_cv = list()
      while(iter<ncomp+1){

        res_cross = pls_cross(X = x,Y = y,scaling = scaling, blocks = blocks, scalingY = scalingY, ncomp = iter, folds = cvFolds, rep = rep, algo = algo, parallel = parallel)
        rcross[[iter]] = res_cross
        coef_cv_comp = array(unlist(lapply(res_cross, `[[`, "coef_cv")),  dim = c(ncol(x), ncol(y), rep * cvFolds))
        coef_cv[[iter]] = coef_cv_comp

        r2_array = simplify2array(lapply(res_cross, function(res) res$R2))
        r2[iter] = mean(r2_array)

        q2_array = simplify2array(lapply(res_cross, function(res) res$Q2))
        q2[iter] = mean(q2_array)

        rmse_array = simplify2array(lapply(res_cross, function(res) res$RMSE))
        rmse[iter] = mean(rmse_array)

        iter = iter + 1
      }
    }
    res_coef = lapply(1:rep, function(i) aperm(array(unlist(coef_cv), c(ncol(x), ncol(y), cvFolds, rep, ncomp)), c(1, 5, 2, 3, 4))[,,,,i])
    coef_cv = aperm(array(unlist(coef_cv), dim = c(ncol(x), ncol(y), rep * cvFolds, ncomp)), c(4,1,2,3))

    res_cross = lapply(1:length(rcross[[1]]), function(r) {
      rep_metrics = lapply(names(rcross[[1]][[1]]), function(m) sapply(1:length(rcross), function(c) rcross[[c]][[r]][[m]]))
      names(rep_metrics) = names(rcross[[1]][[1]])
      return(rep_metrics)
    })
    res_cross = mapply(function(obj1, obj2) {
      obj1$coef_cv <- obj2
      return(obj1)
    }, res_cross, res_coef, SIMPLIFY = FALSE)

    ## Scaling X

    if (scaling != 'none') {
      escalado = Scaling(x, scaling= scaling, blocks = blocks)
      x = escalado$x
      centrado = escalado$centering
      escalado = escalado$scaling
    } else{
      escalado = rep(1, times = ncol(x))
      centrado = rep(0, times = ncol(x))
    }

    ## Scaling Y

    if (scalingY != 'none') {
      escaladoY = Scaling(y, scaling= scalingY, blocks = NULL)
      y = escaladoY$x
      centradoY = escaladoY$centering
      escaladoY = escaladoY$scaling
    } else{
      escaladoY = rep(1, times = ncol(y))
      centradoY = rep(0, times = ncol(y))
    }

    ## Modelo PLS

    mypls = nipals_pls(x,y,ncomp = ncomp)

    Jack = p.jack(mypls$coefficients, coef_cv, ncomp, alpha)

    if(ncol(y)==1){
      resum_coef = data.frame("coefficient" = mypls$coefficients,
                       "pValJK" = Jack$pval,
                       "LCI_JK" = Jack$LCI_coef,
                       "UCI_JK" = Jack$UCI_coef)
      names(resum_coef) = c("coefficient","pValJK","LCI_JK","UCI_JK")
    } else{
      resum_tab = data.frame(
        variable   = rownames(mypls$coefficients),
        reshape2::melt(mypls$coefficients, varnames = c("variable", "response"), value.name = "coefficient")[, -1],
        pValJK = as.vector(Jack$pval),
        LCI_JK = as.vector(Jack$LCI_coef),
        UCI_JK = as.vector(Jack$UCI_coef)
      )
      resum_tab = split(resum_tab, resum_tab$response)

      resum_coef = lapply(resum_tab, function(df) {
        out = df[, c("variable", "coefficient", "pValJK", "LCI_JK", "UCI_JK")]
        rownames(out) = out$variable
        out$variable = NULL
        return(out)
      })
    }

    if(missNA) x = impute_nipals(X = x, mypls = mypls)
    ypred = as.matrix(x) %*% mypls$coefficients
    SCEY = sum(colSums(ypred**2))

    SCEYa =  sapply(1:ncomp, function(j) sum(tcrossprod(mypls$scores[, j], mypls$loadingsY[, j])^2))
    vip = sqrt(ncol(x) * rowSums(sweep(mypls$weights^2, 2,SCEYa, "*")) / SCEY)

    R2 = R2Y = numeric(ncomp)

    if (is.null(xTest)) {
      for (i in 1:ncomp) {
        xpred = tcrossprod(mypls$scores[,1:i,drop=FALSE], mypls$loadings[,1:i,drop=FALSE])
        ypred = tcrossprod(mypls$scores[,1:i,drop=FALSE],mypls$loadingsY[,1:i,drop=FALSE])
        #R2X
        SCR = sum(colSums((xpred-x)**2))
        SCT = sum(colSums(x**2))
        R2[i] = 1- (SCR/SCT)
        #TO DO: Mirar que hacer para valores faltantes en la variable respuesta
        #R2Y
        SCRY = sum(colSums((ypred-y)**2))
        SCTY = sum(colSums(y**2))
        R2Y[i] = 1- (SCRY/SCTY)
      }

      r2_diff = diff(R2)
      r2y_diff = diff(R2Y)

      q2_diff = diff(q2[1:ncomp])

      resum = data.frame("comp" = factor(1:ncomp),
                         "R2X" = c(R2[1], r2_diff),
                         "cumR2X" = R2,
                         "R2Y" = c(R2Y[1], r2y_diff),
                         "cumR2Y" = R2Y,
                         "Q2" = c(q2[1], q2_diff),
                         "cumQ2" = q2[1:ncomp],
                         "RMSE" = rmse[1:ncomp])

    } else{

      x2Test = xTest
      y2Test = yTest

      xTest = sweep(xTest, 2, centrado, FUN = "-")
      xTest = sweep(xTest, 2, escalado, FUN = "/")

      yTest = sweep(yTest, 2, centradoY, FUN = "-")
      yTest = sweep(yTest, 2, escaladoY, FUN = "/")

      R2test = R2Ytest = numeric(ncomp)

      for (i in 1:ncomp) {

        weightsStar =  try(suppressWarnings(mypls$weights[,1:i,drop=FALSE]%*%solve(crossprod(mypls$loadings[,1:i,drop=FALSE], mypls$weights[,1:i,drop=FALSE]))),silent = TRUE)
        if(inherits(weightsStar,'try-error')) weightsStar = mypls$weights[,1:i,drop=FALSE]%*%corpcor::pseudoinverse(crossprod(mypls$loadings[,1:i,drop=FALSE], mypls$weights[,1:i,drop=FALSE]))
        coefficients = tcrossprod(weightsStar, mypls$loadingsY[,1:i,drop=FALSE])

        if(missNATest) xTest = impute_nipals(xTest, yTest, inObs = FALSE, ncomp = i)
        Ttest = as.matrix(xTest) %*% weightsStar

        xpred = tcrossprod(mypls$scores[,1:i,drop=FALSE], mypls$loadings[,1:i,drop=FALSE])
        ypred = tcrossprod(mypls$scores[,1:i,drop=FALSE],mypls$loadingsY[,1:i,drop=FALSE])
        #R2X
        SCR = sum(colSums((xpred-x)**2))
        SCT = sum(colSums(x**2))
        R2[i] = 1- (SCR/SCT)
        #R2Y
        SCRY = sum(colSums((ypred-y)**2,na.rm = T))
        SCTY = sum(colSums(y**2,na.rm = T))
        R2Y[i] = 1- (SCRY/SCTY)

        xpred = tcrossprod(Ttest[,1:i,drop=FALSE], mypls$loadings[,1:i,drop=FALSE])
        ypred = as.matrix(xTest) %*% coefficients
        #R2Xtest
        SCR = sum(colSums((xpred-xTest)**2))
        SCT = sum(colSums(xTest**2))
        R2test[i] = 1- (SCR/SCT)
        #R2Ytest
        SCRY = sum(colSums((ypred-yTest)**2,na.rm = T))
        SCTY = sum(colSums(yTest**2,na.rm = T))
        R2Ytest[i] = 1- (SCRY/SCTY)
      }
      r2test_diff = diff(R2test)
      r2ytest_diff = diff(R2Ytest)

      r2_diff = diff(R2)
      r2y_diff = diff(R2Y)

      q2_diff = diff(q2[1:ncomp])

      resum = data.frame("comp" = factor(1:ncomp),
                         "R2X" = c(R2[1], r2_diff),
                         "cumR2X" = R2,
                         "R2Y" = c(R2Y[1], r2y_diff),
                         "cumR2Y" = R2Y,
                         "R2Xtest" = c(R2test[1], r2test_diff),
                         "cumR2Xtest" = R2test,
                         "R2Ytest" = c(R2Ytest[1], r2ytest_diff),
                         "cumR2Ytest" = R2Ytest,
                         "Q2" = c(q2[1], q2_diff),
                         "cumQ2" = q2[1:ncomp],
                         "RMSE" = rmse[1:ncomp])

    }

    res_val = plsValidation(X2,Y2,scaling, scalingY,ncomp,cvFolds,perm,algo,parallel)

    return(list("scoresX" = mypls$scores,
                "loadingsX" = mypls$loadings,
                "scoresY" = mypls$scoresY,
                "loadingsY" = mypls$loadingsY,
                "weights" = mypls$weights,
                "weightStar" = mypls$weightsStar,
                "coefficients" = mypls$coefficients,
                "vip" = vip,
                "X" = x, # escalada y sin variables con baja variabilidad
                "Y" = y, # escalada
                "scaling" = list("center" = centrado, "scale" = escalado, #para que cuadre con los scorePLot de cuando hicimos PCA
                                 "centerY" = centradoY, "scaleY" = escaladoY), # completar con block??
                "summary" = resum, ## completar si se desea dar + info de lo que se ha hecho
                "coefficients_summary" = resum_coef,
                "ncomp" = ncomp,
                "test" = list("yTest" = yTest, "xTest" = xTest, "input" = list("xTest" = x2Test, "yTest" = y2Test)),
                "validation" = as.data.frame(res_val),
                "cv_results" = res_cross,
                "PreproSummary" = desSummary,
                "input" = list("scalingType" = scaling,"scalingTypeY" = scalingY, "X" = X2, "Y" = Y2, 'algo' = algo, "alpha" = alpha,
                               "cvFolds" = cvFolds, "rep" = rep, "perm" = perm, "blocks" = blocks, "parallel" = parallel, "model" = 'pls')))
  }

}

### PLS predictions

#' Prediction for PLS Models
#'
#' @description Uses previously fitted PLS (MB-PLS), PLS-DA (MB-PLSDA) or multilevel model to obtain the predictions of trained observations or new observations if provided.
#'
#' @param x A pls, plsda or multilevel object returned by the \code{pls(), plsda() or multilevel} functions.
#' @param new A matrix, data.frame, or list of blocks (for MB-PLS or for PLS with block-scaling) containing
#'   the new observations to be predicted.
#' @param design In case of predicting new observations in multilevel scenarios, named vector identifying the groups/subjects for the new observations.
#' @param plot Logical. If \code{TRUE}, the function generates a score plot
#'   showing the projection of the new observations.
#'
#' @return A matrix containing the predicted values for the response variable(s) Y. For PLS-DA models, a list is provided containing the predicted values for each class (yPred), the estimated probabilities of class membership (yProb), and the final classification for each observation (CLass.
#' @export

predict = function(x, new = NULL, design = NULL, plot = TRUE){

  if(x$input$model == 'pls'){
    prediction = plsPredict(x, new = new, plot = plot)
  }
  if(x$input$model == 'plsda'){
    prediction = plsdaPredict(x, new = new, plot = plot)
  }
  if(x$input$model == 'multi'){
    prediction = multilevelPredict(x, new = new, design = design, plot = plot)
  }

  return(prediction)

}



### PLS plots

#' Visualize PLS Results
#'
#' @description Generates diagnostic and results plots for objects created with the \code{pls()} function.
#'
#' @param x A pls object returned by the \code{pls()} function.
#' @param type Character. The type of visualization to generate:
#' \itemize{
#'   \item \code{"R2vsQ2"}: Line plot of R2 and Q2 metrics per component.
#'   \item \code{"scoresX"}: Scatter plot of observation projections for X blocks.
#'   \item \code{"loadingsX"}: Scatter plot of variable contributions for X blocks.
#'   \item \code{"scoresY"}: Scatter plot of observation projections for Y block.
#'   \item \code{"loadingsY"}: Scatter plot of variable contributions for Y block.
#'   \item \code{"weights"}: Scatter plot of PLS weights.
#'   \item \code{"linearity"}: Scatter plot of X vs Y scores to check the inner relation.
#'   \item \code{"overfitting"}: Permutation test results to check for model overfitting.
#'   \item \code{"R2X"}: Variance explained of X per variable/component.
#'   \item \code{"R2Y"}: Variance explained of Y per variable/component.
#'   \item \code{"corrX"}: Correlation circle plot (variables vs components) in X space.
#'   \item \code{"corrY"}: Correlation circle plot (variables vs components) in Y space.
#'   \item \code{"biplot"}: Simultaneous visualization of scores and loadings.
#'   \item \code{"coef"}: Bar plot of regression coefficients with Jack-knife confidence intervals.
#' }
#' @param comp Numeric vector. Components to plot (e.g., \code{c(1,2)}). By default, components 1 and 2 are used.
#' @param col Character. A predefined color palette name (e.g., "main", "oficial", ...) or a vector of custom colors.
#' @param colBy Variable used to color the points.
#' \itemize{
#'   \item For \strong{Scores}: A column name from the dataset or an external vector.
#'   \item For \strong{Loadings/Correlation}: Can be one of: \code{"contrib"} (to color by variable contribution)
#'   or \code{"cos2"} (to color by the quality of representation).
#'   \item For \strong{biPlot}: A column name from the dataset or an external vector to color the observations.
#' }
#' By default, no variable is used.
#' @param shape Numeric or character. The shape of the points (numeric) in the Score plots or 'arrow', 'point' for loading plots.
#' @param shapeBy Variable used to change point shapes. Can be a column name from the original dataset or an external vector/factor. Must be categorical.
#' @param ellipses Logical. If \code{TRUE}, draws 95\% confidence ellipses for groups defined in \code{colBy}.
#' @param selVars Numeric (0 to 1). Percentage of variables to display in loading, correlation, weights or biplots, selected by their importance ("contrib" or "cos2"). Also aplicable to R2X and R2Y. Useful for decluttering plots with many variables.
#' @param labels Logical or Character vector. If \code{TRUE}, uses row names as labels. If Character, uses the provided vector as labels.
#' @param labelTop Numeric (0 to 1). Percentage of variables to label based on their importance.
#' @param repel Logical. If \code{TRUE}, uses \code{ggrepel} to prevent label overlap.
#' @param newObs Optional. A data frame (or list for MB-PLS) containing new observations to project onto the existing model.
#'
#' @return Depending on the model type:
#' \itemize{
#'   \item For \strong{Standard PLS}: Returns a \code{ggplot} object.
#'   \item For \strong{Multi-block PLS}:
#'     \itemize{
#'       \item Prints individual plots for each data block.
#'       \item Returns (or prints) the global "Super-score/Super-weights" plot.
#'     }
#' }
#' @export

plsPlot = function(x,
                   type = c("R2vsQ2", "scoresX",  "loadingsX", "scoresY", "loadingsY",
                            "weights", "linearity", "overfitting", "R2X", "R2Y", "corrX", "corrY", "biplot", "coef"),
                   comp = NULL,
                   col = c('main', 'complete', 'cblindfriendly','sunshine','hot','warm','grass','oficial')[1],
                   colBy = NULL,
                   shape = NULL,
                   shapeBy = NULL,
                   ellipses = NULL,  # only for scores
                   selVars = NULL,
                   labels = NULL,
                   labelTop = NULL, #percentage expressed in 0-1 range
                   repel = TRUE, #not implemented for scores
                   newObs = NULL #data.frame
                   ) {

  if(!(type %in% c("R2vsQ2", "scoresX",  "loadingsX", "scoresY", "loadingsY", "weights", "linearity", "overfitting", "R2X", "R2Y", "corrX", "corrY", "biplot", "coef"))) return(stop('Please use one of: R2vsQ2, scoresX, loadingsX, scoresY, loadingsY, weights, linearity, overfitting, R2X, R2Y, corrX, corrY, biplot.'))

  ## R2vsQ2

  if (type == "R2vsQ2") {

    r2_array  =  do.call(rbind, lapply(x$cv_results, function(res) res$R2))
    mean_r2_per_component = colMeans(r2_array)
    q2_array = do.call(rbind, lapply(x$cv_results, function(res) res$Q2))
    mean_q2_per_component = colMeans(q2_array)

    if(is.null(comp)){
      if(x$input$algo=='nipals') comp = max(min(10, ncol(x$input$X)), length(mean_r2_per_component))
      if(x$input$algo == 'mbpls') comp = max(min(10,  min(unlist(lapply(x$X, ncol)))), length(mean_r2_per_component))
    }

    if(comp>length(mean_r2_per_component)){
      iter = length(mean_r2_per_component) + 1
      rcross = list()
      while(iter< comp + 1){
        res_cross = pls_cross(X = x$input$X,Y = x$input$Y,scaling = x$input$scalingType, blocks = x$input$blocks, scalingY = x$input$scalingTypeY, ncomp = iter, folds = x$input$cvFolds, rep = x$input$rep, algo = x$input$algo, parallel = x$input$parallel)
        rcross[[iter]] = res_cross
        iter = iter + 1
      }
      rcross = rcross[!sapply(rcross, is.null)]
      rcross = lapply(1:length(rcross[[1]]), function(r) {
        rep_metrics = lapply(names(rcross[[1]][[1]]), function(m) sapply(1:length(rcross), function(c) rcross[[c]][[r]][[m]]))
        names(rep_metrics) = names(rcross[[1]][[1]])
        return(rep_metrics)
      })
      r2array = do.call(rbind, lapply(rcross, function(res) res$R2))
      meanr2_per_component = colMeans(r2array)
      mean_r2_per_component = c(mean_r2_per_component, meanr2_per_component)
      q2array = do.call(rbind, lapply(rcross, function(res) res$Q2))
      meanq2_per_component = colMeans(q2array)
      mean_q2_per_component = c(mean_q2_per_component, meanq2_per_component)
    }

    mean_r2_per_component = mean_r2_per_component[1:comp]; mean_q2_per_component = mean_q2_per_component[1:comp]

    df = data.frame(Component = rep(1:comp, 2),Metric = rep(c("R2", "Q2"), each = comp),Value = c(mean_r2_per_component, mean_q2_per_component))

    #if(col=='main') col = "skyblue3"

    if ((length(col) == 1 && !(col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial'))) || length(col)>1){
      if (length(col)!= 2) return(stop('Either provide 2 colors or use one of the default color palettes'))
      custom_colors = setNames(col, unique(df$Metric))
    } else{
      color_palette = colorbiostat(3, palette = col)
      custom_colors = setNames(color_palette[-2], unique(df$Metric))
    }

    ggp = ggplot(df, aes(x = Component, y = Value, color = Metric)) +
      geom_line(linewidth = 1) +
      geom_point(size = 3) +
      scale_color_manual(values = custom_colors) +
      labs(
        title = "R² and Q² per PLS Component",
        x = "Component",
        y = "Value"
      ) +
      theme_minimal(base_size = 10 ) +
      scale_x_continuous(breaks = df$Component)
  }

  ### Validation

  if (type == 'overfitting'){

    ggp = validationPlot(x,
                         col = col)

  }

  ### Coef

  if (type == "coef"){

    if(is.null(selVars)) selVars = 1

    if(inherits(x$coefficients_summary, "list")){

      plots = list()

      for (i in 1:length(x$coefficients_summary)) {

        coefficients_summary = x$coefficients_summary[[i]]

        vars = coefficients_summary[,2,drop=FALSE]
        rownames(vars) = rownames(coefficients_summary)
        vars = vars[order(vars$pValJK), ,drop=FALSE]
        coefficients_summary = coefficients_summary[rownames(vars),,drop=FALSE]
        coefficients_summary = coefficients_summary[1:ceiling(nrow(coefficients_summary) * selVars),,drop=FALSE]

        coefficients_summary$Variable = rownames(coefficients_summary)
        coefficients_summary$Coefficient = coefficients_summary[,1]
        coefficients_summary$Significant = coefficients_summary$pValJK < 0.05
        coefficients_summary$Variable = factor(coefficients_summary$Variable, levels = coefficients_summary$Variable)

        blocks = "Block" %in% colnames(x$coefficients_summary)

        # Create plot
        ggp = ggplot(coefficients_summary, aes(x = Variable, y = Coefficient)) +
          {if(blocks) geom_col(aes(fill = Block), width = 0.6)
            else geom_col(fill = "skyblue", width = 0.6)} +
          geom_errorbar(aes(ymin = LCI_JK, ymax = UCI_JK), width = 0.2, color = "gray40") +  # Error bars
          geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
          geom_text(
            data = coefficients_summary[coefficients_summary$Significant == TRUE, ],
            aes(x = Variable, y = UCI_JK + 0.05, label = "*"),  # Asterisk above bar
            size = 6, color = "black"
          ) +
          labs(x = NULL,
            y = "Coefficients",
            subtitle = paste("Response variable: ", names(x$coefficients_summary)[i])
          ) +
          theme_minimal(base_size = 12)+
          theme(
            axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1) # Luego la personalización
          )

        if(blocks){
          if (length(col)>1){
            if (length(col)!= length(x$X)) return(stop('Either provide colors for the number of blocks or use the default color palette'))
            custom_colors = setNames(col, names(x$X))
          } else{
            num_unique = length(x$X)
            if(num_unique== 2){
              color_palette = colorbiostat(num_unique+1, palette = col)
              custom_colors = setNames(color_palette[-2], names(x$X))
            } else{
              color_palette = colorbiostat(num_unique, palette = col)
              custom_colors = setNames(color_palette, names(x$X))
            }
          }
          ggp = ggp + scale_fill_manual(values = custom_colors)
        }

        plots[[i]] = ggp

      }

      ggp = patchwork::wrap_plots(plots, ncol = 2) +
        patchwork::plot_annotation(
          title = "Coefficients with Jack-Knifed Confidence Intervals",
          theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5)))


    } else {

      coefficients_summary = x$coefficients_summary
      vars = coefficients_summary[,2,drop=FALSE]
      rownames(vars) = rownames(coefficients_summary)
      vars = vars[order(vars$pValJK), ,drop=FALSE]
      coefficients_summary = coefficients_summary[rownames(vars),,drop=FALSE]
      coefficients_summary = coefficients_summary[1:ceiling(nrow(coefficients_summary) * selVars),,drop=FALSE]

      coefficients_summary$Variable = rownames(coefficients_summary)
      coefficients_summary$Coefficient = coefficients_summary[,1]
      coefficients_summary$Significant = coefficients_summary$pValJK < 0.05
      coefficients_summary$Variable = factor(coefficients_summary$Variable, levels = coefficients_summary$Variable)

      blocks = "Block" %in% colnames(x$coefficients_summary)

      # Create plot
      ggp = ggplot(coefficients_summary, aes(x = Variable, y = Coefficient)) +
        {if(blocks) geom_col(aes(fill = Block), width = 0.6)
          else geom_col(fill = "skyblue", width = 0.6)} +
        geom_errorbar(aes(ymin = LCI_JK, ymax = UCI_JK), width = 0.2, color = "gray40") +  # Error bars
        geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
        geom_text(
          data = coefficients_summary[coefficients_summary$Significant == TRUE, ],
          aes(x = Variable, y = UCI_JK + 0.05, label = "*"),  # Asterisk above bar
          size = 6, color = "black"
        ) +
        labs(x = NULL,
          y = "Coefficients",
          title = "Coefficients with Jack-Knifed Confidence Intervals"
        ) +
        theme_minimal(base_size = 12)+
        theme(
          axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1) # Luego la personalización
        )

      if(blocks){
        if (length(col)>1){
          if (length(col)!= length(x$X)) return(stop('Either provide colors for the number of blocks or use the default color palette'))
          custom_colors = setNames(col, names(x$X))
        } else{
          num_unique = length(x$X)
          if(num_unique== 2){
            color_palette = colorbiostat(num_unique+1, palette = col)
            custom_colors = setNames(color_palette[-2], names(x$X))
          } else{
            color_palette = colorbiostat(num_unique, palette = col)
            custom_colors = setNames(color_palette, names(x$X))
          }
        }
        ggp = ggp + scale_fill_manual(values = custom_colors)
      }

    }

  }


  if(x$input$algo == 'nipals'){

    eigenvalues = apply(x$scoresX, 2, function(t) crossprod(t)/(nrow(x$X)-1) )

    x$explVar = data.frame("comp" = factor(1:x$ncomp),
                           "percVar" = round(100*x$summary$R2X,4),
                           "cumPercVar" = round(100*x$summary$cumR2X,4),
                           "eigenVal" = eigenvalues)

    ### Scores

    if (type == "scoresX") {

      if(is.null(shape)) shape = 18
      if(is.null(labels)) labels = FALSE
      if(is.null(ellipses)) ellipses = TRUE
      if(!is.null(colBy) & length(colBy)>1) colBy = as.data.frame(colBy)
      if(!is.null(shapeBy) & length(shapeBy)>1) shapeBy = as.data.frame(shapeBy)

      x$scores = x$scoresX

      ggp = scorePlot(x,
                      comp = comp,
                      col = col,
                      colBy = colBy,
                      shape = shape,
                      shapeBy = shapeBy,
                      ellipses = ellipses,
                      labels = labels,
                      labelTop = labelTop,
                      repel = repel,
                      newObs = newObs)

      ggp = ggp + labs(title = "Score Plot X space")

    }

    if (type == "scoresY") {

      if(is.null(shape)) shape = 18
      if(is.null(labels)) labels = FALSE
      if(is.null(ellipses)) ellipses = TRUE
      if(!is.null(colBy) & length(colBy)>1) colBy = as.data.frame(colBy)
      if(!is.null(shapeBy) & length(shapeBy)>1) shapeBy = as.data.frame(shapeBy)

      x$scores = x$scoresY

      x$explVar = data.frame("comp" = factor(1:x$ncomp),
                             "percVar" = round(100*x$summary$R2Y,4),
                             "cumPercVar" = round(100*x$summary$cumR2Y,4))

      ggp = scorePlot(x,
                      comp = comp,
                      col = col,
                      colBy = colBy,
                      shape = shape,
                      shapeBy = shapeBy,
                      ellipses = ellipses,
                      labels = labels,
                      labelTop = labelTop,
                      repel = repel,
                      newObs = newObs)

      ggp = ggp + labs(title = "Score Plot Y space")

    }

    ### Loadings

    if (type == "loadingsX") {

      if(is.null(shape)) shape = 'arrow'
      if(is.null(labels)) labels = TRUE

      x$loadings = x$loadingsX

      ggp = loadingPlot(x,
                        comp = comp,
                        col = col,
                        colBy = colBy,
                        shape = shape,
                        selVars = selVars,
                        labels = labels,
                        labelTop = labelTop,
                        repel = repel)

      ggp = ggp + labs(title = "Loading Plot X space")

    }

    if (type == "loadingsY") {

      if(is.null(shape)) shape = 'arrow'
      if(is.null(labels)) labels = TRUE

      x$loadings = x$loadingsY

      x$explVar = data.frame("comp" = factor(1:x$ncomp),
                             "percVar" = round(100*x$summary$R2Y,4),
                             "cumPercVar" = round(100*x$summary$cumR2Y,4))

      ggp = loadingPlot(x,
                        comp = comp,
                        col = col,
                        colBy = colBy,
                        shape = shape,
                        selVars = selVars,
                        labels = labels,
                        labelTop = labelTop,
                        repel = repel)

      ggp = ggp + labs(title = "Loading Plot Y space")

    }

    ### Weights

    if (type == 'weights'){

      if(is.null(shape)) shape = 'arrow'
      if(is.null(labels)) labels = TRUE

      ggp = weightsPlot(x,
                        comp = comp,
                        col = col,
                        colBy = colBy,
                        shape = shape,
                        selVars = selVars,
                        labels = labels,
                        labelTop = labelTop,
                        repel = repel)
    }

    ### Correlation

    if (type == "corrX") {

      if(is.null(shape)) shape = 'arrow'
      if(is.null(labels)) labels = TRUE

      x$loadings = x$loadingsX

      ggp = corrPlot(x,
                     comp = comp,
                     col = col,
                     colBy = colBy,
                     shape = shape,
                     selVars = selVars,
                     labels = labels,
                     labelTop = labelTop,
                     repel = repel,
                     newObs = newObs)

      ggp = ggp + labs(title = "Correlation Plot X space")

    }

    if (type == "corrY") {

      if(is.null(shape)) shape = 'arrow'
      if(is.null(labels)) labels = TRUE

      x$loadings = x$loadingsY
      x$X = x$Y
      x$scores = x$scoresX
      x$input$scalingType = x$input$scalingTypeY

      eigenvalues = apply(x$scores, 2, function(t) crossprod(t)/(nrow(x$Y)-1) )

      x$explVar = data.frame("comp" = factor(1:x$ncomp),
                             "percVar" = round(100*x$summary$R2Y,4),
                             "cumPercVar" = round(100*x$summary$cumR2Y,4),
                             "eigenVal" = eigenvalues)

      ggp = corrPlot(x,
                     comp = comp,
                     col = col,
                     colBy = colBy,
                     shape = shape,
                     selVars = selVars,
                     labels = labels,
                     labelTop = labelTop,
                     repel = repel,
                     newObs = newObs)

      ggp = ggp + labs(title = "Correlation Plot Y space")

    }

    ### Biplot

    if (type == "biplot"){

      if(is.null(shape)) shape = c(18,'arrow')
      if(is.null(labels)) labels = c(FALSE, TRUE)
      if(is.null(ellipses)) ellipses = FALSE

      if(!is.null(colBy) & length(colBy)>1) colBy = as.data.frame(colBy)
      if(!is.null(shapeBy) & length(shapeBy)>1) shapeBy = as.data.frame(shapeBy)

      ggp = biPlotPLS(x,
                      comp = comp,
                      col = col,
                      colBy = colBy,
                      shape = shape,
                      shapeBy = shapeBy,
                      selVars = selVars,
                      labels = labels,
                      labelTop = labelTop,
                      ellipses = ellipses,
                      repel = repel,
                      newObs = newObs)

    }

    ### R2

    if (type == 'R2X'){

      x$loadings = x$loadingsX
      x$scores = x$scoresX
      ggp = R2varcomp(x, col, selVars)

    }

    if (type == 'R2Y'){
      x$scores = x$scoresX
      ggp = R2varcompY(x, col, selVars)
    }

    ### Linearity

    if (type =='linearity'){

      if(is.null(comp)) comp = 1
      scores_df = data.frame(t = x$scoresX[,comp,drop=FALSE], u = x$scoresY[,comp,drop=FALSE])
      colnames(scores_df) = c("t", "u")

      cor_coef = cor(scores_df$t, scores_df$u)

      ggp = ggplot(scores_df, aes(x = t, y = u)) +
        geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
        geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
        coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
        theme_minimal() +
        theme(legend.position = "bottom") +
        labs(title = "Scores u/t",
             x = paste0('t', comp, ' (', round(x$explVar[comp,'percVar'],2), '%)'),
             y = paste0('u', comp, ' (', round(100*x$summary[comp,'R2Y'],2), '%)'))

      ggp = ggp + geom_point(shape = 16, size = 2, color = 'skyblue3') +
        annotate("text",
                 x = -Inf, y = Inf,
                 label = paste0("r = ", round(cor_coef, 2)),
                 hjust = -0.1, vjust = 1.1,
                 size = 4, color = "black")

    }

  } else{

    x$explVar = data.frame("comp" = factor(1:x$ncomp),
                           "percVar" = round(100*x$summary$R2X,4),
                           "cumPercVar" = round(100*x$summary$cumR2X,4))

    ## Scores

    if (type == "scoresX") {


    if(is.null(shape)) shape = 18
    if(is.null(labels)) labels = FALSE
    if(is.null(ellipses)) ellipses = TRUE

    if(!is.null(colBy) & length(colBy)>1) colBy = as.data.frame(colBy)
    if(!is.null(shapeBy) & length(shapeBy)>1) shapeBy = as.data.frame(shapeBy)

    x$scores = x$SscoresX
    x$Bscores = x$BscoresX
    x$Bloadings = x$BloadingsX

    ggp = scorePlotmb(x,
                    comp = comp,
                    col = col,
                    colBy = colBy,
                    shape = shape,
                    shapeBy = shapeBy,
                    ellipses = ellipses,
                    labels = labels,
                    labelTop = labelTop,
                    repel = repel,
                    newObs = newObs)

    ggp = ggp + labs(title = "Score Plot X space")

    }

    if (type == "scoresY") {

      if(is.null(shape)) shape = 18
      if(is.null(labels)) labels = FALSE
      if(is.null(ellipses)) ellipses = TRUE

      if(!is.null(colBy) & length(colBy)>1) colBy = as.data.frame(colBy)
      if(!is.null(shapeBy) & length(shapeBy)>1) shapeBy = as.data.frame(shapeBy)

      x$explVar = data.frame("comp" = factor(1:x$ncomp),
                             "percVar" = round(100*x$summary$R2Y,4),
                             "cumPercVar" = round(100*x$summary$cumR2Y,4))

      x$scores = x$scoresY

      ggp = scorePlot(x,
                      comp = comp,
                      col = col,
                      colBy = colBy,
                      shape = shape,
                      shapeBy = shapeBy,
                      ellipses = ellipses,
                      labels = labels,
                      labelTop = labelTop,
                      repel = repel,
                      newObs = newObs)

      ggp = ggp + labs(title = "Score Plot Y space")

    }

    ## Loadings

    if (type == "loadingsX") {

      if(is.null(shape)) shape = 'arrow'
      if(is.null(labels)) labels = TRUE

      ggp = loadingPlotmb(x,
                        comp = comp,
                        col = col,
                        colBy = colBy,
                        shape = shape,
                        selVars = selVars,
                        labels = labels,
                        labelTop = labelTop,
                        repel = repel)

      ggp = ggp + labs(title = "Loading Plot X space")

    }

    if (type == "loadingsY") {

      if(is.null(shape)) shape = 'arrow'
      if(is.null(labels)) labels = TRUE

      x$loadings = x$loadingsY

      x$explVar = data.frame("comp" = factor(1:x$ncomp),
                             "percVar" = round(100*x$summary$R2Y,4),
                             "cumPercVar" = round(100*x$summary$cumR2Y,4))

      ggp = loadingPlot(x,
                        comp = comp,
                        col = col,
                        colBy = colBy,
                        shape = shape,
                        selVars = selVars,
                        labels = labels,
                        labelTop = labelTop,
                        repel = repel)

      ggp = ggp + labs(title = "Loading Plot Y space")

    }

    ### Weights

    if (type == 'weights'){

      if(is.null(shape)) shape = 'arrow'
      if(is.null(labels)) labels = TRUE

      ggp = weightsPlotmb(x,
                        comp = comp,
                        col = col,
                        colBy = colBy,
                        shape = shape,
                        selVars = selVars,
                        labels = labels,
                        labelTop = labelTop,
                        repel = repel)
    }

    ### Correlation

    if (type == 'corrX' | type == 'corrY'){
      return(stop('In MBPLS corrPlot is not provided'))
    }

    ### biPlot

    if (type == 'biplot'){

      if(is.null(shape)) shape = c(18,'arrow')
      if(is.null(labels)) labels = c(FALSE, TRUE)
      if(is.null(ellipses)) ellipses = FALSE

      if(!is.null(colBy) & length(colBy)>1) colBy = as.data.frame(colBy)
      if(!is.null(shapeBy) & length(shapeBy)>1) shapeBy = as.data.frame(shapeBy)

      ggp = biPlotPLSmb(x,
                     comp = comp,
                     col = col,
                     colBy = colBy,
                     shape = shape,
                     shapeBy = shapeBy,
                     selVars = selVars,
                     labels = labels,
                     labelTop = labelTop,
                     ellipses = ellipses,
                     repel = repel,
                     newObs = newObs)
    }

    ### R2

    if (type == 'R2X'){

      ggp = R2varcompmb(x, col, selVars)

    }

    if (type == 'R2Y'){
      x$scores = x$SscoresX
      ggp = R2varcompY(x, col, selVars)

    }

    ### Linearity

    if (type =='linearity'){

      if(is.null(comp)) comp = 1
      scores_df = data.frame(t = x$SscoresX[,comp,drop=FALSE], u = x$scoresY[,comp,drop=FALSE])
      colnames(scores_df) = c("t", "u")

      cor_coef = cor(scores_df$t, scores_df$u)

      ggp = ggplot(scores_df, aes(x = t, y = u)) +
        geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
        geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
        coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
        theme_minimal() +
        theme(legend.position = "bottom") +
        labs(title = "Scores u/t",
             x = paste0('t', comp, ' (', round(x$explVar[comp,'percVar'],2), '%)'),
             y = paste0('u', comp, ' (', round(100*x$summary[comp,'R2Y'],2), '%)'))

      ggp = ggp + geom_point(shape = 16, size = 2, color = 'skyblue3') +
        annotate("text",
                 x = -Inf, y = Inf,
                 label = paste0("r = ", round(cor_coef, 2)),
                 hjust = -0.1, vjust = 1.1,
                 size = 4, color = "black")

    }

  }

  return(ggp)
}



### PLS outliers


#' PLS Outlier Detection
#'
#' @description Identifies atypical observations using Hotelling's T2 distance
#' and Residual Sum of Squares (RSS).
#'
#' @param x An object returned by the \code{pls()} function.
#' @param ncomp Integer. Number of components to use for outlier calculation. If NULL, all components in the pls object will be used. By default, NULL.
#' @param method Character. Detection method: "T2" (Hotellings-T2), "RSS" (Residuals Sum of Squares), or "both".
#' @param conf Numeric. Confidence level for the critical limit (e.g., 0.95, 0.99).
#'
#' @return A list of identified moderate and severe outliers.
#' @export

plsOutliers = function(x, ncomp = NULL,
                       method = c("T2", "RSS", "both")[3],
                       conf = 0.99) {

  if (is.null(ncomp)) ncomp = x$ncomp

  eigenvalues = apply(x$scoresX, 2, function(t) crossprod(t)/(nrow(x$X)-1) )
  x$explVar = data.frame("comp" = factor(1:x$ncomp),
                         "percVar" = round(100*x$summary$R2X,4),
                         "cumPercVar" = round(100*x$summary$cumR2X,4),
                         "eigenVal" = eigenvalues)
  x$scores = x$scoresX
  x$loadings = x$loadingsX

  if (method == "T2") {
    if(conf<1) conf = conf*100

    out = T2plot(x = x, K = ncomp, conf = conf)
    return(out)

  }

  if (method == "RSS") {
    if(conf<1) conf = conf*100

    out = RSSplot(x = x, K = ncomp, conf = conf)
    return(out)

  }

  if (method == "both") {
    if(conf<1) conf = conf*100

    par(mfrow = c(1,2))
    outS = T2plot(x = x, K = ncomp, conf = conf)
    outM = RSSplot(x = x, K = ncomp, conf = conf)
    par(mfrow = c(1,1))

    return(c(outS, outM))

  }



}

#' Outlier Contribution Analysis
#'
#' @description Analyzes which variables contribute most to an observation being
#' identified as an outlier.
#'
#' @param x An object returned by the \code{pls()} function.
#' @param outliers Output from the \code{plsOutliers()} function.
#' @param labelSize Numeric. Font size for axis labels in the contribution plots.
#' @param specificObs Character or vector of characters. Names of the specific observations to plot.
#'
#' @return Bar plots of contributions and a list of numerical contribution values.
#' @export

plsOutlierContrib = function(x, outliers, labelSize = 1, specificObs = NULL) {

  # Severe outliers (T2)
  if (!is.null(specificObs)) {
    severos = specificObs
    num = length(intersect(severos, outliers$SevereOutliers))
  } else {
    severos = outliers$SevereOutliers
    num = length(severos)
  }

  eigenvalues = apply(x$scoresX, 2, function(t) crossprod(t)/(nrow(x$X)-1) )
  x$explVar = data.frame("comp" = factor(1:x$ncomp),
                         "percVar" = round(100*x$summary$R2X,4),
                         "cumPercVar" = round(100*x$summary$cumR2X,4),
                         "eigenVal" = eigenvalues)

  if (num == 0) {
    message("There are no severe outliers in the data or they were not computed.\n")
    miscontrT2 = NULL
  } else {
    message(paste0("There are ", num, " severe outliers in the data.\n"))
    miscontrT2 = contribT2(X = x$X, scores = x$scoresX, loadings = x$loadingsX,
                           eigenval = x$explVar$eigenVal, observ = severos,
                           cutoff = 2)
    colnames(miscontrT2) = severos
    if (num > 10) {
      message(paste0("Only the 10 most severe outliers will be plotted.\n"))
      num = 10
      severos = rownames(sort(outliers$T2, decreasing = TRUE)[1:10])
    }

    for (i in severos) {
      barplot(sort(miscontrT2[,i], decreasing = TRUE),
              las=2, cex.names = labelSize, border = NA, col = "lightcoral",
              main = paste0("Severe outlier: ", i))
    }

  }


  # Moderate outliers (RSS)
  if (!is.null(specificObs)) {
    modera = specificObs
    num = length(intersect(modera, outliers$ModerateOutliers))
  } else {
    modera = outliers$ModerateOutliers
    num = length(modera)
  }

  if (num == 0) {
    message("There are no moderate outliers in the data or they were not computed.\n")
    miscontrRSS = NULL
  } else {
    message(paste0("There are ", num, " moderate outliers in the data.\n"))
    miscontrRSS = ContriSCR(E = outliers$E, SCR = outliers$RSS)
    miscontrRSS = miscontrRSS[modera,,drop = FALSE]
    if (num > 10) {
      message(paste0("Only the 10 most moderate outliers will be plotted.\n"))
      num = 10
      modera = rownames(sort(outliers$RSS, decreasing = TRUE)[1:10])
    }
    for (i in modera) {
      barplot(sort(miscontrRSS[i,], decreasing = TRUE),
              las=2, cex.names = labelSize, border = NA, col = "skyblue",
              main = paste0("Moderate outlier: ", i))
    }
  }

  return(list(contribT2 = if(!is.null(miscontrT2)) t(miscontrT2) else NULL, contribRSS = miscontrRSS))

}


#### Variable selection

#' Variable Selection for PLS models
#'
#' @description Performs variable selection using different metrics such as Jack-knife resampling,
#' Permutation tests, Variable Importance in Projection (VIP), or Significance Multivariate Correlation (sMC).
#' @details
#' The \code{plsVarSel} function provides four distinct strategies for variable selection:
#'
#' \itemize{
#'   \item \strong{Jack (Jack-knife):} A leave-one.out cross-validation-based approach. It estimates the
#'   standard error of the regression coefficients by systematically leaving out observations.
#'   Variables are selected if their coefficient is significantly different from zero based on a t-test.
#'
#'   \item \strong{Perm (Permutation Test):} A non-parametric method that builds a
#'   "null distribution" of coefficients by repeatedly shuffling the Y-variable. A
#'   variable is considered significant if its original coefficient lies in the
#'   extreme tails of this distribution.
#'
#'   \item \strong{VIP (Variable Importance in Projection):} A classic PLS metric
#'   that summarizes the contribution of a variable to the model. It accounts for
#'   both the variance explained in X and the correlation with Y. The generally
#'   accepted "rule of thumb" threshold is \code{VIP > 1}.
#'
#'   \item \strong{sMC (Significance Multivariate Correlation):} By calculating the ratio of explained
#'   to residual variance for each variable, it provides a high-precision filter.
#'   Supposed to filter out noise in X that is unrelated to Y. Significance is determined via an F-test.
#' }
#' @param x A pls object returned by the \code{pls()} function.
#' @param type Selection method: "Jack" (default), "Perm", "VIP", or "sMC".
#' @param rep Number of permutations in permutation testing. Default is 10.
#' @param threshold Numerical value for selection (e.g., p-value < 0.05 or VIP > 1).
#'   If \code{NULL}, default statistical thresholds are applied (p-value = 0.05 and VIP = 1).
#' @param selVars Percentage of top variables to visualize. By default, 1 (visualize all).
#' @param col Character. A predefined color palette name (e.g., "main", "oficial", ...) or a vector of custom colors.
#'
#' @return Data frame or list containing the selected variables and their respective scores/p-values. Results are also plotted.
#'
#' @export

plsVarSel = function(x,
                     type = c('Jack','Perm','VIP','sMC')[1],
                     rep = 100, threshold = NULL, selVars = 1, col='main'){

  if (!(type%in%c('Jack','Perm','VIP','sMC'))) return(stop('Please use one of: Jack, Perm, VIP, sMC.'))

  if(type == 'Jack'){
    #Mirar para los casos multibloque
    if (is.null(threshold)) threshold = 0.05

    rJK = JK(x, alpha = threshold)

    if(ncol(x$Y)==1){

      if(x$input$algo=='nipals'){
        coefficients_summary = data.frame("Coefficient" = x$coefficients,
                                          "pValJK" = rJK$pval,
                                          "LCI_JK" = rJK$LCI_coef,
                                          "UCI_JK" = rJK$UCI_coef)
        names(coefficients_summary) = c("Coefficient", "pValJK","LCI_JK","UCI_JK")
        vars = rJK$pval
        rownames(vars) = rownames(x$coefficients)
        vars = vars[order(vars), ,drop=FALSE]
        coefficients_summary = coefficients_summary[rownames(vars),,drop=FALSE]
        vars = vars[vars<threshold,,drop=FALSE]
        coefficients_summary = coefficients_summary[1:ceiling(nrow(coefficients_summary) * selVars),,drop=FALSE]

      } else{

        block_tables = lapply(b_names, function(b) {
          coef_mat = data.frame( "Coefficient" = x$coefficients[[b]],
                                 "pValJK" = rJK[[b]]$pval,
                                 "LCI_JK" = rJK[[b]]$LCI_coef,
                                 "UCI_JK" = rJK[[b]]$UCI_coef,
                                 "Block" = b)
        })
        coefficients_summary = do.call(rbind, block_tables)
        names(coefficients_summary) = c("Coefficient", "pValJK","LCI_JK","UCI_JK","Block")

        vars = coefficients_summary[,'pValJK',drop=FALSE]
        vars = vars[order(vars$pValJK), ,drop=FALSE]
        coefficients_summary = coefficients_summary[rownames(vars),,drop=FALSE]
        vars = vars[vars$pValJK<threshold,,drop=FALSE]
        coefficients_summary = coefficients_summary[1:ceiling(nrow(coefficients_summary) * selVars),,drop=FALSE]
      }

      coefficients_summary$Variable = rownames(coefficients_summary)
      coefficients_summary$Significant = coefficients_summary$pValJK < threshold
      coefficients_summary$Variable = factor(coefficients_summary$Variable, levels = coefficients_summary$Variable)

      blocks = "Block" %in% colnames(x$coefficients_summary)

      # Create plot
      ggp = ggplot(coefficients_summary, aes(x = Variable, y = Coefficient)) +
        {if(blocks) geom_col(aes(fill = Block), width = 0.6)
          else geom_col(fill = "skyblue", width = 0.6)} +
        geom_errorbar(aes(ymin = LCI_JK, ymax = UCI_JK), width = 0.2, color = "gray40") +  # Error bars
        geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
        {off = 0.05 * max(abs(coefficients_summary$Coefficient), na.rm = TRUE);
        geom_text(data = subset(coefficients_summary, Significant),
                  aes(x = Variable,
                      y = ifelse(Coefficient < 0, LCI_JK - off, UCI_JK + off),
                      vjust = ifelse(Coefficient < 0, 1.2, -0.2),
                      label = "*"), size = 6, color = "black")} +
        {yr = range(c(0, coefficients_summary$Coefficient, coefficients_summary$LCI_JK, coefficients_summary$UCI_JK), na.rm = TRUE);
        coord_cartesian(ylim = yr + c(-1, 1) * 0.1 * diff(yr))}+
        labs( x=NULL,
          y = "Coefficients",
          title = "Coefficients with Jack-Knifed Confidence Intervals"
        ) +
        theme_minimal(base_size = 12)+
        theme(
          axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1) # Luego la personalización
        )
      if(blocks){
        if (length(col)>1){
          if (length(col)!= length(x$X)) return(stop('Either provide colors for the number of blocks or use the default color palette'))
          custom_colors = setNames(col, names(x$X))
        } else{
          num_unique = length(x$X)
          if(num_unique== 2){
            color_palette = colorbiostat(num_unique+1, palette = col)
            custom_colors = setNames(color_palette[-2], names(x$X))
          } else{
            color_palette = colorbiostat(num_unique, palette = col)
            custom_colors = setNames(color_palette, names(x$X))
          }
        }
        ggp = ggp + scale_fill_manual(values = custom_colors)
      }
      print(ggp)

    } else{

      if(x$input$model == 'plsda') x$coefficients = lapply(x$coefficients, function(b) apply(b[,,1:x$ncomp, drop = FALSE], c(1,2), sum))

      if(x$input$algo == 'nipals'){
        resum_tab = data.frame(
          variable   = rownames(x$coefficients),
          reshape2::melt(x$coefficients, varnames = c("variable", "response"), value.name = "coefficient")[, -1],
          pValJK = as.vector(rJK$pval),
          LCI_JK = as.vector(rJK$LCI_coef),
          UCI_JK = as.vector(rJK$UCI_coef))

        resum_tab = split(resum_tab, resum_tab$response)
      } else{
        resum_tab = lapply(rJK, function(df) cbind(variable = rownames(df), df))
      }

      vars = lapply(resum_tab, function(df) {
        out = df[, c("variable", "pValJK")]
        rownames(out) = out$variable
        out = out[order(out$pValJK), ,drop=FALSE]
        out$variable = NULL
        return(out) })

      resum_coef = setNames(lapply(seq_along(resum_tab), function(df) {
        out = resum_tab[[df]][, c("variable", "coefficient", "pValJK", "LCI_JK", "UCI_JK")]
        rownames(out) = out$variable
        out = out[rownames(vars[[df]]),,drop=FALSE]
        out$variable = NULL
        return(out) }),names(resum_tab))

      vars =  lapply(vars, function(df)  df[df$pValJK<threshold,,drop=FALSE] )

      resum_coef = lapply(resum_coef, function(df)  df[1:ceiling(nrow(df) * selVars),,drop=FALSE] )

      plots = list()

      for (i in 1:length(resum_coef)) {

        coefficients_summary = resum_coef[[i]]
        coefficients_summary$Variable = rownames(coefficients_summary)
        coefficients_summary$Significant = coefficients_summary$pValJK < threshold
        coefficients_summary$Variable = factor(coefficients_summary$Variable, levels = coefficients_summary$Variable)

        blocks = "Block" %in% colnames(x$coefficients_summary)

        # Create plot
        ggp = ggplot(coefficients_summary, aes(x = Variable, y = coefficient)) +
          {if(blocks) geom_col(aes(fill = Block), width = 0.6)
            else geom_col(fill = "skyblue", width = 0.6)} +
          geom_errorbar(aes(ymin = LCI_JK, ymax = UCI_JK), width = 0.2, color = "gray40") +  # Error bars
          geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
          {off = 0.05 * max(abs(coefficients_summary$Coefficient), na.rm = TRUE);
          geom_text(data = subset(coefficients_summary, Significant),
                    aes(x = Variable,
                        y = ifelse(Coefficient < 0, LCI_JK - off, UCI_JK + off),
                        vjust = ifelse(Coefficient < 0, 1.2, -0.2),
                        label = "*"), size = 6, color = "black")} +
          {yr = range(c(0, coefficients_summary$Coefficient, coefficients_summary$LCI_JK, coefficients_summary$UCI_JK), na.rm = TRUE);
          coord_cartesian(ylim = yr + c(-1, 1) * 0.1 * diff(yr))}+
          labs(x=NULL,
            y = "Coefficients",
            subtitle = paste("Response variable: ", names(x$coefficients_summary)[i])
          ) +
          theme_minimal(base_size = 12)+
          theme(
            axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1) # Luego la personalización
          )

        if(blocks){
          if (length(col)>1){
            if (length(col)!= length(x$X)) return(stop('Either provide colors for the number of blocks or use the default color palette'))
            custom_colors = setNames(col, names(x$X))
          } else{
            num_unique = length(x$X)
            if(num_unique== 2){
              color_palette = colorbiostat(num_unique+1, palette = col)
              custom_colors = setNames(color_palette[-2], names(x$X))
            } else{
              color_palette = colorbiostat(num_unique, palette = col)
              custom_colors = setNames(color_palette, names(x$X))
            }
          }
          ggp = ggp + scale_fill_manual(values = custom_colors)
        }

        plots[[i]] = ggp

      }

      print(patchwork::wrap_plots(plots, ncol = 2) +
        patchwork::plot_annotation(
          title = "Coefficients with Jack-Knifed Confidence Intervals",
          theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0))))

    }

    #Anadir los plots de los coeficientes de regresion
  }

  if(type == 'Perm'){

    #Mirar para los casos multibloque
    if (is.null(threshold)) threshold = 0.05
    rPerm = perm(x, R = rep, threshold = threshold)

    if(ncol(x$Y)==1){

      if(x$input$algo=='nipals'){
        coefficients_summary = data.frame("Coefficient" = x$coefficients,
                                          "pValPerm" = as.vector(rPerm$pval),
                                          "LCI_Perm" = rPerm$LCI_coef,
                                          "UCI_Perm" = rPerm$UCI_coef)

        names(coefficients_summary) = c("Coefficient", "pValPerm","LCI_Perm","UCI_Perm")
        vars = rPerm$pval
        rownames(vars) = rownames(x$coefficients)
        vars = vars[order(vars), ,drop=FALSE]
        coefficients_summary = coefficients_summary[rownames(vars),,drop=FALSE]
        vars = vars[vars<threshold,,drop=FALSE]
        coefficients_summary = coefficients_summary[1:ceiling(nrow(coefficients_summary) * selVars),,drop=FALSE]
      } else{
        coefficients_summary = data.frame("Coefficient" = x$coefficients_summary[,'coefficient',drop=FALSE],
                                          "pValPerm" = as.vector(rPerm$pval),
                                          "LCI_Perm" = rPerm$LCI_coef,
                                          "UCI_Perm" = rPerm$UCI_coef,
                                          "Block" = x$coefficients_summary[,'Block',drop=FALSE])
        coefficients_summary = do.call(rbind, block_tables)
        names(coefficients_summary) = c("Coefficient", "pValPerm","LCI_Perm","UCI_Perm","Block")

        vars = coefficients_summary[,'pValJK',drop=FALSE]
        vars = vars[order(vars$pValJK), ,drop=FALSE]
        coefficients_summary = coefficients_summary[rownames(vars),,drop=FALSE]
        vars = vars[vars$pValJK<threshold,,drop=FALSE]
        coefficients_summary = coefficients_summary[1:ceiling(nrow(coefficients_summary) * selVars),,drop=FALSE]
      }

      coefficients_summary$Variable = rownames(coefficients_summary)
      coefficients_summary$Significant = coefficients_summary$pValPerm < threshold
      coefficients_summary$Variable = factor(coefficients_summary$Variable, levels = coefficients_summary$Variable)

      blocks = "Block" %in% colnames(x$coefficients_summary)

      # Create plot
      ggp = ggplot(coefficients_summary, aes(x = Variable, y = Coefficient)) +
        {if(blocks) geom_col(aes(fill = Block), width = 0.6)
          else geom_col(fill = "skyblue", width = 0.6)} +
        geom_errorbar(aes(ymin = LCI_Perm, ymax = UCI_Perm), width = 0.2, color = "gray40") +  # Error bars
        geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
        {off = 0.05 * max(abs(coefficients_summary$Coefficient), na.rm = TRUE);
        geom_text(data = subset(coefficients_summary, Significant),
                  aes(x = Variable,
                      y = ifelse(Coefficient < 0, LCI_Perm - off, UCI_Perm + off),
                      vjust = ifelse(Coefficient < 0, 1.2, -0.2),
                      label = "*"), size = 6, color = "black")} +
        {yr = range(c(0, coefficients_summary$Coefficient, coefficients_summary$LCI_Perm, coefficients_summary$UCI_Perm), na.rm = TRUE);
        coord_cartesian(ylim = yr + c(-1, 1) * 0.1 * diff(yr))}+
        labs(
          x = NULL,
          y = "Coefficients",
          title = "Coefficients with Confidence Intervals obtained from permutation testing"
        ) +
        theme_minimal(base_size = 12)+
        theme(
          axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1) # Luego la personalización
        )
      if(blocks){
        if (length(col)>1){
          if (length(col)!= length(x$X)) return(stop('Either provide colors for the number of blocks or use the default color palette'))
          custom_colors = setNames(col, names(x$X))
        } else{
          num_unique = length(x$X)
          if(num_unique== 2){
            color_palette = colorbiostat(num_unique+1, palette = col)
            custom_colors = setNames(color_palette[-2], names(x$X))
          } else{
            color_palette = colorbiostat(num_unique, palette = col)
            custom_colors = setNames(color_palette, names(x$X))
          }
        }
        ggp = ggp + scale_fill_manual(values = custom_colors)
      }

      print(ggp)

    } else{

      if(x$input$model == 'plsda') x$coefficients = lapply(x$coefficients, function(b) apply(b[,,1:x$ncomp, drop = FALSE], c(1,2), sum))

      if(x$input$algo == 'nipals'){
        resum_tab = data.frame(
          variable   = rownames(x$coefficients),
          reshape2::melt(x$coefficients, varnames = c("variable", "response"), value.name = "coefficient")[, -1],
          pValPerm = as.vector(rPerm$pval),
          LCI_Perm = as.vector(rPerm$LCI_coef),
          UCI_Perm = as.vector(rPerm$UCI_coef))

        resum_tab = split(resum_tab, resum_tab$response)
      } else{
        resum_tab = lapply(rPerm, function(df) cbind(variable = rownames(df), df))
      }

      vars = lapply(resum_tab, function(df) {
        out = df[, c("variable", "pValPerm")]
        rownames(out) = out$variable
        out = out[order(out$pValPerm), ,drop=FALSE]
        out$variable = NULL
        return(out) })

      resum_coef = setNames(lapply(seq_along(resum_tab), function(df) {
        out = resum_tab[[df]][, c("variable", "coefficient", "pValPerm", "LCI_Perm", "UCI_Perm")]
        rownames(out) = out$variable
        out = out[rownames(vars[[df]]),,drop=FALSE]
        out$variable = NULL
        return(out) }),names(resum_tab))

      vars =  lapply(vars, function(df)  df[df$pValPerm<threshold,,drop=FALSE] )

      resum_coef = lapply(resum_coef, function(df)  df[1:ceiling(nrow(df) * selVars),,drop=FALSE] )

      plots = list()

      for (i in 1:length(resum_coef)) {

        coefficients_summary = resum_coef[[i]]
        coefficients_summary$Variable = rownames(coefficients_summary)
        coefficients_summary$Significant = coefficients_summary$pValPerm < threshold
        coefficients_summary$Variable = factor(coefficients_summary$Variable, levels = coefficients_summary$Variable)

        blocks = "Block" %in% colnames(x$coefficients_summary)
        # Create plot
        ggp = ggplot(coefficients_summary, aes(x = Variable, y = coefficient)) +
          {if(blocks) geom_col(aes(fill = Block), width = 0.6)
            else geom_col(fill = "skyblue", width = 0.6)} +
          geom_errorbar(aes(ymin = LCI_Perm, ymax = UCI_Perm), width = 0.2, color = "gray40") +  # Error bars
          geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
          {off = 0.05 * max(abs(coefficients_summary$Coefficient), na.rm = TRUE);
          geom_text(data = subset(coefficients_summary, Significant),
                    aes(x = Variable,
                        y = ifelse(Coefficient < 0, LCI_Perm - off, UCI_Perm + off),
                        vjust = ifelse(Coefficient < 0, 1.2, -0.2),
                        label = "*"), size = 6, color = "black")} +
          {yr = range(c(0, coefficients_summary$Coefficient, coefficients_summary$LCI_Perm, coefficients_summary$UCI_Perm), na.rm = TRUE);
          coord_cartesian(ylim = yr + c(-1, 1) * 0.1 * diff(yr))}+
          labs(
            x = NULL,
            y = "Coefficients",
            subtitle = paste("Response variable: ", names(x$coefficients_summary)[i])
          ) +
          theme_minimal(base_size = 12)+
          theme(
            axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1) # Luego la personalización
          )

        if(blocks){
          if (length(col)>1){
            if (length(col)!= length(x$X)) return(stop('Either provide colors for the number of blocks or use the default color palette'))
            custom_colors = setNames(col, names(x$X))
          } else{
            num_unique = length(x$X)
            if(num_unique== 2){
              color_palette = colorbiostat(num_unique+1, palette = col)
              custom_colors = setNames(color_palette[-2], names(x$X))
            } else{
              color_palette = colorbiostat(num_unique, palette = col)
              custom_colors = setNames(color_palette, names(x$X))
            }
          }
          ggp = ggp + scale_fill_manual(values = custom_colors)
        }

        plots[[i]] = ggp

      }

      print(patchwork::wrap_plots(plots, ncol = 2) +
        patchwork::plot_annotation(
          title = "Coefficients with Confidence Intervals obtained from permutation testing",
          subtitle = 'IC defines the range of non-significance',
          theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0))))


    }
  }

  if(type == 'VIP'){
    if (is.null(threshold)) threshold = 1

    coefficients_summary = data.frame("VIP" = x$vip)
    names(coefficients_summary) = c("VIP")

    vars = as.data.frame(x$vip)
    colnames(vars) = 'VIP'

    if (x$input$algo=='nipals'){
      rownames(vars) = rownames(x$coefficients)
      vars = vars[order(vars$VIP, decreasing = TRUE), ,drop=FALSE]
    } else{
      rownames(vars) = sub("^[^_]*_", "", rownames(coefficients_summary))
      vars = vars[order(vars$VIP, decreasing = TRUE), ,drop=FALSE]
      coefficients_summary$Block = sub("_.*", "", rownames(coefficients_summary))
      rownames(coefficients_summary) = sub("^[^_]*_", "", rownames(coefficients_summary))
    }

    coefficients_summary = coefficients_summary[rownames(vars),,drop=FALSE]
    vars = vars[vars$VIP>threshold,,drop=FALSE]
    coefficients_summary = coefficients_summary[1:ceiling(nrow(coefficients_summary) * selVars),,drop=FALSE]
    coefficients_summary$Variable = rownames(coefficients_summary)
    coefficients_summary$Variable = factor(coefficients_summary$Variable, levels = coefficients_summary$Variable)

    blocks = "Block" %in% colnames(x$coefficients_summary)

    # Create plot
    ggp = ggplot(coefficients_summary, aes(x = Variable, y = VIP)) +
      {if(blocks) geom_col(aes(fill = Block), width = 0.6)
        else geom_col(fill = "skyblue", width = 0.6)} +
      geom_hline(yintercept = 0, linetype = "solid", color = "gray40") +
      geom_hline(yintercept = threshold, linetype = "dashed", color = "red") +
      labs(
        x = NULL,
        y = "VIP",
        title = "VIP values"
      ) +
      theme_minimal(base_size = 12)+
      theme(
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1) # Luego la personalización
      )
    if(blocks){
      if (length(col)>1){
        if (length(col)!= length(x$X)) return(stop('Either provide colors for the number of blocks or use the default color palette'))
        custom_colors = setNames(col, names(x$X))
      } else{
        num_unique = length(x$X)
        if(num_unique== 2){
          color_palette = colorbiostat(num_unique+1, palette = col)
          custom_colors = setNames(color_palette[-2], names(x$X))
        } else{
          color_palette = colorbiostat(num_unique, palette = col)
          custom_colors = setNames(color_palette, names(x$X))
        }
      }
      ggp = ggp + scale_fill_manual(values = custom_colors)
    }

    print(ggp)


  }

  if(type == 'sMC'){

    if(x$input$algo == 'mbpls' | x$input$algo == 'mbplsda') return(stop('Not available for multiblock models'))
    if (is.null(threshold)) threshold = 0.05

    rsMC = SMC(x$X, x$coefficients[,1,drop=FALSE])
    fcrit = qf(1-threshold,1,nrow(x$X)-2)

    coefficients_summary = data.frame("sMC" = rsMC)
    names(coefficients_summary) = c("sMC")

    vars = as.data.frame(rsMC)
    colnames(vars) = 'sMC'

    rownames(vars) = rownames(x$coefficients)
    vars = vars[order(vars$sMC, decreasing = TRUE), ,drop=FALSE]
    coefficients_summary = coefficients_summary[rownames(vars),,drop=FALSE]
    vars = vars[vars$sMC>fcrit,,drop=FALSE]
    coefficients_summary = coefficients_summary[1:ceiling(nrow(coefficients_summary) * selVars),,drop=FALSE]
    coefficients_summary$Variable = rownames(coefficients_summary)
    coefficients_summary$Variable = factor(coefficients_summary$Variable, levels = coefficients_summary$Variable)

    blocks = "Block" %in% colnames(x$coefficients_summary)

    # Create plot
    ggp = ggplot(coefficients_summary, aes(x = Variable, y = sMC)) +
         geom_col(fill = "skyblue", width = 0.6) +
      geom_hline(yintercept = 0, linetype = "solid", color = "gray40") +
      geom_hline(yintercept = fcrit, linetype = "dashed", color = "red") +
      labs(
        x = NULL,
        y = "sMC",
        title = "Significance Multivariate Correlation"
      ) +
      theme_minimal(base_size = 12)+
      theme(
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1) # Luego la personalización
      )

    print(ggp)

  }

  return(vars)
}





