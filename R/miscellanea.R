
## Packages

#library(factoextra) # Estamos usando factoextra?
#library(ggplot2)
#library(biostatcolors)

# Data preparation for PCA and PLS ----------------------------------------

### Preparing data

#' Data Preprocessing for Multivariate Analysis
#'
#' @description Prepares a dataset for multivariate modeling (PCA, PLS, PLS-DA) by handling row identifiers, filtering missing values (NAs) iteratively,
#' converting categorical variables to dummy variables, and removing low-variance variables.
#'
#' @param x A data frame or matrix to be processed.
#' @param includeFactors Logical. If \code{TRUE}, categorical variables are converted into dummy (binary) variables. If \code{FALSE}, they are excluded from the model.
#' @param CVfilter Numeric. Coefficient of Variation (CV) threshold. Variables with a CV below this value are considered near-zero variance and are removed.
#' @param excludeNA Numeric (0 to 1). Maximum proportion of missing values allowed for both observations and variables.
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{x}: The cleaned and transformed data frame ready for modeling.
#'   \item \code{removed}: A list with two elements:
#'     \itemize{
#'       \item \code{Variables}: A data frame log showing which variables were
#'       Excluded or Modified and the specific reason (e.g., "Low CV", "NA%").
#'       \item \code{Observations}: A data frame listing excluded samples and
#'       their missing value percentage.
#'     }
#' }
#'
#' @export

Preparing = function(x, includeFactors = TRUE, CVfilter = 0.01, excludeNA = 0.2) {

  x = as.data.frame(x)

  # Comprobar que los rownames no sean numericos y sustituirlos en tal caso para que no den problemas

  if(all(!is.na(suppressWarnings(as.numeric(rownames(x)))))) {
    rownames(x) = paste0('r', rownames(x))
    message('Warning: To avoid problems with numeric identifiers, we added r prefix to the identifiers\n')
  }

  # Guardar todo el proceso en una especie de summary para que lo puedan consultar en cualquier momento

  removed_vars = data.frame('Variable' = colnames(x), 'Model' = rep('', ncol(x)), 'Problem' = rep('', ncol(x)))

  # Calcular el % faltantes for observacion y variable --> Eliminar los que exceden cutoff --> mensaje informativo

  X = remove_NA(x, excludeNA = excludeNA, removed_vars= removed_vars)
  removed_obs = X$removed_obs

  # Detectar factores y variables tipo texto y si TRUE, convertir, si FALSE excluir --> mensaje informativo
  # Convertir a numeric las variables que lo sean y tratar como factors el resto
  X = prepare_x(X$x, includeFactors = includeFactors, removed_vars = X$removed_vars)

  # Filtrar variables con baja variabilidad --> mensaje informativo
  X = remove_CV(X$x, CVfilter = CVfilter, removed_vars= X$removed_vars)

  # Las que no hayan sido excluidas las identifico como incluidas?

  return(list(x = X$x, removed = list('Variables'=X$removed_vars, 'Observations' = removed_obs)))
}

dummytovariable = function(mat,name){

  var = matrix(0,nrow = nrow(mat),ncol = 1)
  colnames(var) = name

  for (i in 1:ncol(mat)){
    var[which(mat[,i]==max(mat[,i]))] = gsub(paste0(name,'_'), '',colnames(mat)[i])
  }

  var = as.factor(var)
  return(var)
}

remove_NA = function(x, excludeNA= 0.2, removed_vars= removed_vars){

  removed_obs = data.frame('Observation' = character(), 'Problem' = numeric())

  p_miss = naniar::prop_miss_row(x) # Por observacion
  p_miss_vars = naniar::miss_var_summary(x) # Por variable
  obs = which(p_miss>=excludeNA)
  vars =which(p_miss_vars$pct_miss>=excludeNA*100)
  while (length(obs>0) | length(vars>0)) {

    p_obs = as.numeric(max(names(table(p_miss))))
    p_vars = as.numeric(p_miss_vars$pct_miss[1])/100

    if(p_obs> p_vars){

      thres = max(excludeNA ,p_obs - ((p_obs - excludeNA)/10))
      obs = rownames(x)[which(p_miss<thres)]
      rem = setdiff(rownames(x), obs)
      removed_obs <- rbind(removed_obs, data.frame('Observation' = rem, 'Problem' = paste(as.character(round(p_miss[which(p_miss>=thres)], digits = 2)*100), "% of NAs", sep='')))
      x =  x[obs,, drop=FALSE]
    } else {
      thres = max(excludeNA ,p_vars - ((p_vars - excludeNA)/10))
      vars = p_miss_vars$variable[which((p_miss_vars$pct_miss)/100<thres)]
      rem = setdiff(colnames(x), vars)
      p_miss_vars = p_miss_vars[p_miss_vars$variable %in% rem, c("variable", "pct_miss")]

      removed_vars$Problem = ifelse(removed_vars$Variable %in% rem,
                                    paste(as.character(round(as.numeric(p_miss_vars$pct_miss[match(removed_vars$Variable, p_miss_vars$variable)]),digits = 2)), "% of NAs", sep = '') ,"")

      removed_vars$Model = ifelse(removed_vars$Variable %in% rem,
                                  "Excluded" ,"")
      x = x[,vars, drop=FALSE]
    }

    p_miss = naniar::prop_miss_row(x) # Por observacion
    p_miss_vars = naniar::miss_var_summary(x) # Por variable
    obs = which(p_miss>=excludeNA)
    vars = which(p_miss_vars$pct_miss>=excludeNA*100)

  }


  return(list(x = x, removed_obs = removed_obs, removed_vars = removed_vars))
}

prepare_x = function(df, includeFactors = TRUE, removed_vars){

  rownam = rownames(df)

  df = lapply(names(df), function(col){

    x = df[[col]]

    if ((is.factor(x) || is.logical(x) || is.character(x))){
      if(includeFactors){
        x = factor(x, exclude = NULL)
        if(length(unique(x))==1){
          x1 = matrix(1,nrow = length(x),ncol = 1)
          colnames(x1) = paste(col, unique(x)[1],sep = '_')
        }else{
          x1 = model.matrix(~0+., data = data.frame(x))
          if(any(is.na(as.character(x)=='NA'))){
            x1[is.na(as.character(x)=='NA')] = NA
            x1 = x1[,-ncol(x1), drop=FALSE] #Remove column associated to NAs
          }
          tab = table(x, useNA = "ifany")  # Remove NA as level
          colnames(x1) = paste(col,names(tab)[!is.na(names(tab))], sep ='_')
        }
        removed_vars[which(removed_vars$Variable==col),c(2,3)] <<- c("Modified","Factor type variable converted to dummy")
        return(as.list(as.data.frame(x1)))
      } else{
        removed_vars[which(removed_vars$Variable==col),c(2,3)] <<- c("Excluded","Factor type variable not converted to dummy")
        return(NULL)
      }
    }
    return(setNames(list(x), col))
  })

  df = as.data.frame(do.call(c, df), check.names = FALSE)
  rownames(df) = rownam
  return(list(x = df, removed_vars = removed_vars))
}

remove_CV = function(x, CVfilter = 0.01, removed_vars){

  cv = lapply(x, function(x){
    meanx = mean(x, na.rm = T)
    if(meanx == 0) return(0)
    sdx = sd(x, na.rm = T)
    return(abs(sdx/meanx))
  }) #Dejarlo en valor absoluto

  keep = names(cv)[cv>CVfilter]
  rem = setdiff(colnames(x), keep)
  removed_vars[which(removed_vars$Variable%in%rem),2] = "Excluded"
  removed_vars[which(removed_vars$Variable%in%rem),3] = "Low CV"

  return(list(x = x[,keep,drop=FALSE], removed_vars = removed_vars))
}

# Scaling options for PCA and PLS -----------------------------------------

Scaling = function(x, scaling, blocks = NULL) {

  if(scaling=='center'){
    x = scale(x, center = TRUE, scale = FALSE)
    escalo = rep(1, times = ncol(x))
  } else{
    x = scale(x, center = TRUE, scale = TRUE)
    escalo = attr(x, 'scaled:scale')
  }
  centro = attr(x, 'scaled:center')

  if(scaling %in% c('softBlock','hardBlock')){
    block_list = split(colnames(x), blocks)
    block_list = lapply(block_list, function(cols)  x[, cols, drop = FALSE])

    for (bl in names(block_list)) {
      X = block_list[[bl]]
      if (scaling == "softBlock") {
        X = X / (ncol(X)^0.25)
        escalo[colnames(X)] = escalo[colnames(X)]* (ncol(X)^0.25)
      } else {
        X = X / (ncol(X)^0.5)
        escalo[colnames(X)] = escalo[colnames(X)]* (ncol(X)^0.5)
      }
      x[,colnames(X)] = X
    }
  }
  return(list(x = x, centering = centro, scaling = escalo))
}

# Algorithms for PCA and PLS -------------------------------------------

svd_pca = function(X, ncomp = NULL){
  X = as.matrix(X)

  if(is.null(ncomp)){
    ncomp = min(nrow(X)-1, ncol(X))
  }

  temp = svd(X, nu = ncomp, nv = ncomp)
  eigen = (temp$d^2 / (nrow(X)-1)) [1:ncomp]
  scores = temp$u %*% diag(temp$d[1:ncomp])
  loadings = temp$v

  rownames(loadings) = colnames(X)
  rownames(scores) = rownames(X)
  colnames(loadings) = colnames(scores) = paste0('p',1:ncomp)

  return(list(scores=scores, loadings = loadings, eigen = eigen))
}

nipals_pca = function(X, ncomp = NULL ){

  X = as.matrix(X)

  if(any(is.na(X))){
    missNA = T
    X_sinNA = X
    X_sinNA[is.na(X)]= 0
    C = matrix(1, ncol = ncol(X), nrow = nrow(X) )
    C[is.na(X)] = 0
  }  else missNA = F

  if(is.null(ncomp)){
    ncomp = min(nrow(X)-1, ncol(X))
  }

  scores = matrix(0,nrow = nrow(X),ncol =ncomp )
  loadings = matrix(0, nrow = ncol(X), ncol = ncomp )
  eigen = rep(0, ncomp)

  for (i in 1:ncomp) {
    iter = 1
    p_old = rep(0, ncol(X))
    #Initiate the scores with the variable with the highest variance when there are no NAs with the one with least NAs instead
    if(missNA){
      t_old = X[,1,drop=FALSE]
      t_old[is.na(t_old)] = 0
    } else t_old = X[,which.max(apply(X,2,var))[[1]],drop=FALSE]

    p_new = if(missNA) crossprod(X_sinNA, t_old) / (t(C) %*% t_old^2)  else crossprod(X, t_old)/drop(crossprod(t_old))

    #Normalize p_new to unit length
    p_new = p_new / sqrt(drop(crossprod(p_new)))

    t_new = if(missNA) (X_sinNA %*% p_new) / C %*% p_new^2   else X %*% p_new

    while (sqrt(drop(crossprod(p_new-p_old)))>1e-6 && iter<100) {
      #Update
      t_old = t_new
      p_old = p_new
      iter = iter + 1

      #Recalculate T and P
      p_new = if(missNA) crossprod(X_sinNA, t_old) / (t(C) %*% t_old^2) else crossprod(X, t_old)/drop(crossprod(t_old))
      #Normalize p_new to unit length
      p_new = p_new / sqrt(drop(crossprod(p_new)))
      t_new = if(missNA) (X_sinNA %*% p_new) / C %*% p_new^2   else X %*% p_new
    }
    loadings[,i] = p_new
    scores[,i] = t_new
    eigen[i] = crossprod(t_new) / (nrow(X)-1)

    X = X - tcrossprod(t_new, p_new)

    if(missNA){
      X_sinNA = X
      X_sinNA[is.na(X)]= 0
    }

  }
  rownames(loadings) = colnames(X)
  rownames(scores) = rownames(X)
  colnames(loadings) = colnames(scores) = paste0('p',1:ncomp)

  return(list(scores=scores, loadings = loadings, eigen = eigen))
}

nipals_mbpca = function(X, ncomp = NULL ){

  b_names = names(X)

  block_weight = matrix(0,nrow = length(X),ncol =ncomp )
  super_scores = matrix(0, nrow = nrow(X[[1]]), ncol = ncomp )
  super_loadings = matrix(0, nrow = length(X), ncol = ncomp )
  eigen = rep(0, ncomp)

  tr = setNames(lapply(b_names, function(x) sum(diag(t(X[[x]])%*%X[[x]]))),b_names)

  for (i in 1:ncomp){

    iter = 1
    w_old = rep(0, length(X))

    #Choose an arbitrary starting global score
    rand = X[[sample(length(X), 1)]]
    super_t_old = rand[, sample(ncol(rand), 1), drop=FALSE]

    block_p = setNames(lapply(b_names, function(x) crossprod(X[[x]], super_t_old) / drop(crossprod(super_t_old))), b_names)
    block_p = setNames(lapply(b_names, function(x) block_p[[x]] / sqrt(drop(crossprod(block_p[[x]])))), b_names)
    block_t = setNames(lapply(b_names, function(x) (X[[x]] %*% block_p[[x]])/sqrt(ncol(X[[x]]))), b_names)

    T_scores = do.call(cbind, block_t)
    w_new = crossprod(T_scores, super_t_old) / drop(crossprod(super_t_old))
    w_new = w_new / sqrt(drop(crossprod(w_new)))

    super_t_new = T_scores %*% w_new

    while(sqrt(drop(crossprod(w_new-w_old)))>1e-6 && iter<100){

      #Update
      super_t_old = super_t_new
      w_old = w_new
      iter = iter + 1

      #Recalculate block_scores, loadings, super_scores and loadings
      block_p = setNames(lapply(b_names, function(x) crossprod(X[[x]], super_t_old) / drop(crossprod(super_t_old))), b_names)
      block_p = setNames(lapply(b_names, function(x) block_p[[x]] / sqrt(drop(crossprod(block_p[[x]])))), b_names)
      block_t = setNames(lapply(b_names, function(x) (X[[x]] %*% block_p[[x]])/sqrt(ncol(X[[x]]))), b_names)

      T_scores = do.call(cbind, block_t)
      w_new = crossprod(T_scores, super_t_old) / drop(crossprod(super_t_old))
      w_new = w_new / sqrt(drop(crossprod(w_new)))

      super_t_new = T_scores %*% w_new
    }

    if (i==1){
      block_scores = block_t
      block_loadings = block_p
    } else{
      block_scores = setNames(lapply(b_names, function(x) cbind(block_scores[[x]], block_t[[x]])),b_names)
      block_loadings = setNames(lapply(b_names, function(x) cbind(block_loadings[[x]], block_p[[x]])),b_names)
    }

    super_scores[,i] = super_t_new
    super_loadings[,i] = w_new
    eigen[i] = crossprod(super_t_new) / (nrow(X[[1]])-1)

    X = setNames(lapply(b_names, function(x) X[[x]]- tcrossprod(super_t_new, block_p[[x]])),b_names)

    Eb = setNames(lapply(b_names, function(x) sum(diag(t(X[[x]])%*%X[[x]]))),b_names)
    explvarB = if(i==1)  setNames(lapply(b_names, function(x) (1-Eb[[x]]/tr[[x]])*100) ,b_names) else setNames(lapply(b_names, function(x) cbind(explvarB[[x]],(1-Eb[[x]]/tr[[x]])*100)) ,b_names)

  }

  #Change the colnames and save the rownames
  block_scores = lapply(block_scores, function(x) {
    colnames(x) = paste0("p", 1:ncomp)
    rownames(x) = rownames(X[[1]])
    return(x)
  })

  block_loadings = lapply(names(block_loadings), function(x) {
    colnames(block_loadings[[x]]) = paste0("p", 1:ncomp)
    rownames(block_loadings[[x]]) = colnames(X[[x]])
    return(block_loadings[[x]])
  })
  names(block_loadings) = b_names

  colnames(super_loadings) = colnames(super_scores) = paste0("p", 1:ncomp)
  rownames(super_loadings) = b_names
  rownames(super_scores) = rownames(X[[1]])

  return(list(block_scores=block_scores, block_loadings = block_loadings, super_scores = super_scores,super_loadings= super_loadings, eigen = eigen, explvarB = explvarB))
}

nipals_pls = function(X, Y, ncomp = NULL ){

  X = as.matrix(X)
  Y = as.matrix(Y)

  if(any(is.na(X))||any(is.na(Y))){
    missNA =  T
    X_sinNA = X
    X_sinNA[is.na(X)]= 0
    C = matrix(1, ncol = ncol(X), nrow = nrow(X) )
    C[is.na(X)] = 0
    if(any(is.na(Y))) missNAY = T else missNAY = F
    Y_sinNA = Y
    Y_sinNA[is.na(Y)]= 0
    CY = matrix(1, ncol = ncol(Y), nrow = nrow(Y) )
    CY[is.na(Y)] = 0
  }  else missNA = F; missNAY = F

  if(is.null(ncomp)){
    ncomp = min(nrow(X)-1, ncol(X))
  }

  scores = matrix(0,nrow = nrow(X),ncol =ncomp )
  loadings = matrix(0, nrow = ncol(X), ncol = ncomp )
  scoresY = matrix(0,nrow = nrow(X),ncol =ncomp )
  loadingsY = matrix(0, nrow = ncol(Y), ncol = ncomp )
  weights = matrix(0, nrow = ncol(X), ncol = ncomp )

  for (i in 1:ncomp) {
    iter = 1
    #Initiate the scores with the variable with the highest variance when there are no NAs with the one with least NAs instead
    if(missNAY){
      u_old = Y[,1,drop=FALSE]
      u_old[is.na(u_old)] = 0
    } else u_old = Y[,which.max(apply(Y,2,var))[[1]],drop=FALSE]

    w_new = if(missNA) crossprod(X_sinNA, u_old)/drop(crossprod(u_old)) else crossprod(X, u_old)/drop(crossprod(u_old))
    w_new = w_new / sqrt(drop(crossprod(w_new)))

    t_new = if(missNA) (X_sinNA %*% w_new) / (C %*% w_new^2)  else X %*% w_new

    c_new = if(missNAY)  crossprod(Y_sinNA, t_new) / drop(crossprod(CY, t_new^2))  else crossprod(Y, t_new)/drop(crossprod(t_new))

    u_new = if(missNAY) if(ncol(CY)==1) (Y_sinNA %*% c_new) / drop(crossprod(c_new)) else (Y_sinNA %*% c_new) / (CY %*% c_new^2)  else (Y %*% c_new) / drop(crossprod(c_new))

    p_new = if(missNA)  crossprod(X_sinNA, t_new)/(t(C) %*% t_new^2)  else crossprod(X, t_new)/drop(crossprod(t_new))

    while (sqrt(drop(crossprod(u_new-u_old)))>1e-6 && iter<100) {
      #Update
      t_old = t_new
      p_old = p_new
      c_old = c_new
      u_old = u_new
      iter = iter + 1

      #Recalculate T, P, W, U and C
      w_new = if(missNA) crossprod(X_sinNA, u_old)/drop(crossprod(u_old)) else crossprod(X, u_old)/drop(crossprod(u_old))
      w_new = w_new / sqrt(drop(crossprod(w_new)))

      t_new = if(missNA) (X_sinNA %*% w_new) / (C %*% w_new^2)  else X %*% w_new

      c_new = if(missNAY) crossprod(Y_sinNA, t_new) / (t(CY) %*% t_new^2)  else crossprod(Y, t_new)/drop(crossprod(t_new))

      u_new = if(missNAY) if(ncol(CY)==1) (Y_sinNA %*% c_new) / drop(crossprod(c_new)) else (Y_sinNA %*% c_new) / (CY %*% c_new^2)  else (Y %*% c_new) / drop(crossprod(c_new))

      p_new = if(missNA) crossprod(X_sinNA, t_new) / (t(C) %*% t_new^2)  else  crossprod(X, t_new)/drop(crossprod(t_new))

    }
    loadings[,i] = p_new
    scores[,i] = t_new
    loadingsY[,i] = c_new
    scoresY[,i] = u_new
    weights[,i] = w_new

    X = X - tcrossprod(t_new,p_new)
    Y = Y - tcrossprod(t_new,c_new)

    if(missNA){
      X_sinNA = X
      X_sinNA[is.na(X)]= 0
      Y_sinNA = Y
      Y_sinNA[is.na(Y)]= 0
    }

  }

  weightsStar =  try(suppressWarnings(weights%*%solve(crossprod(loadings, weights))),silent = TRUE)
  if(inherits(weightsStar,'try-error')) weightsStar = weights%*%(corpcor::pseudoinverse(crossprod(loadings, weights)))

  coefficients = tcrossprod(weightsStar, loadingsY)

  rownames(loadings) = rownames(weights) = rownames(weightsStar) = rownames(coefficients) = colnames(X)
  rownames(loadingsY) = colnames(coefficients) = colnames(Y)
  rownames(scores) = rownames(scoresY) = rownames(X)
  colnames(loadings) = colnames(scores)= colnames(scoresY)= colnames(loadingsY)= colnames(weights) = colnames(weightsStar) = paste0('p',1:ncomp)

  return(list(scores=scores, loadings = loadings, scoresY=scoresY, loadingsY = loadingsY, weights = weights, weightsStar = weightsStar, coefficients = coefficients ))
}

nipals_mbpls = function(X, Y, ncomp = NULL ){

  b_names = names(X)

  X = lapply(X, as.matrix)
  Y = as.matrix(Y)

  block_weight = matrix(0, nrow = length(X),ncol = ncomp )
  super_scores = matrix(0, nrow = nrow(X[[1]]), ncol = ncomp )

  scoresY = matrix(0,nrow = nrow(X[[1]]), ncol = ncomp )
  loadingsY = matrix(0, nrow = ncol(Y), ncol = ncomp )
  weights = matrix(0, nrow = length(b_names), ncol = ncomp )

  tr = setNames(lapply(b_names, function(x) sum(diag(t(X[[x]])%*%X[[x]]))),b_names)

  for (i in 1:ncomp) {
    iter = 1
    #Initiate the scores with the variable with the highest variance. U pertenece siempre al super level
    u_old = Y[,which.max(apply(Y,2,var))[[1]],drop=FALSE]

    block_w = setNames(lapply(b_names, function(x) crossprod(X[[x]],u_old) / drop(crossprod(u_old))), b_names)
    block_w = setNames(lapply(b_names, function(x) block_w[[x]] / sqrt(drop(crossprod(block_w[[x]])))), b_names)
    block_t = setNames(lapply(b_names, function(x) (X[[x]] %*% block_w[[x]])/sqrt(ncol(X[[x]]))), b_names)

    T_scores = do.call(cbind, block_t)
    w_new = crossprod(T_scores, u_old) / drop(crossprod(u_old))
    w_new = w_new / sqrt(drop(crossprod(w_new)))

    t_new = T_scores %*% w_new / drop(crossprod(w_new))
    c_new = crossprod(Y, t_new) / drop(crossprod(t_new))
    u_new = (Y %*% c_new) / drop(crossprod(c_new))

    while (sqrt(drop(crossprod(u_new-u_old)))>1e-6 && iter<100) {
      #Update
      t_old = t_new
      c_old = c_new
      u_old = u_new
      iter = iter + 1

      #Recalculate T, P, W, U and C
      block_w = setNames(lapply(b_names, function(x) crossprod(X[[x]],u_old) / drop(crossprod(u_old))), b_names)
      block_w = setNames(lapply(b_names, function(x) block_w[[x]] / sqrt(drop(crossprod(block_w[[x]])))), b_names)
      block_t = setNames(lapply(b_names, function(x) (X[[x]] %*% block_w[[x]])/sqrt(ncol(X[[x]]))), b_names)

      T_scores = do.call(cbind, block_t)
      w_new = crossprod(T_scores, u_old) / drop(crossprod(u_old))
      w_new = w_new / sqrt(drop(crossprod(w_new)))

      t_new = T_scores %*% w_new / drop(crossprod(w_new))
      c_new = crossprod(Y, t_new) / drop(crossprod(t_new))
      u_new = (Y %*% c_new) / drop(crossprod(c_new))

    }

    block_p = setNames(lapply(b_names, function(x) crossprod(X[[x]], t_new) / drop(crossprod(t_new))), b_names)

    if (i==1){
      block_scores = block_t
      block_weight = block_w
      block_loading = block_p
    } else{
      block_scores = setNames(lapply(b_names, function(x) cbind(block_scores[[x]], block_t[[x]])),b_names)
      block_weight = setNames(lapply(b_names, function(x) cbind(block_weight[[x]], block_w[[x]])),b_names)
      block_loading = setNames(lapply(b_names, function(x) cbind(block_loading[[x]], block_p[[x]])),b_names)
    }

    super_scores[,i] = t_new

    X = setNames(lapply(b_names, function(x) X[[x]]- tcrossprod(t_new, block_p[[x]])),b_names)
    Y = Y - tcrossprod(t_new,c_new)

    Eb = setNames(lapply(b_names, function(x) sum(diag(t(X[[x]])%*%X[[x]]))),b_names)
    explvarB = if(i==1)  setNames(lapply(b_names, function(x) (1-Eb[[x]]/tr[[x]])*100) ,b_names) else setNames(lapply(b_names, function(x) cbind(explvarB[[x]],(1-Eb[[x]]/tr[[x]])*100)) ,b_names)

    loadingsY[,i] = c_new
    scoresY[,i] = u_new
    weights[,i] = w_new

  }

  #Change the colnames and save the rownames
  block_scores = lapply(block_scores, function(x) {
    colnames(x) = paste0("p", 1:ncomp)
    rownames(x) = rownames(X[[1]])
    return(x)
  })

  block_loadings = setNames(lapply(names(block_loading), function(x) {
    colnames(block_loading[[x]]) = paste0("p", 1:ncomp)
    rownames(block_loading[[x]]) = colnames(X[[x]])
    return(block_loading[[x]])
  }), b_names)

  block_weight = setNames(lapply(names(block_weight), function(x) {
    colnames(block_weight[[x]]) = paste0("p", 1:ncomp)
    rownames(block_weight[[x]]) = colnames(X[[x]])
    return(block_weight[[x]])
  }), b_names)

  colnames(weights) = colnames(super_scores) = paste0("p", 1:ncomp)
  rownames(weights) = b_names
  rownames(super_scores) = rownames(X[[1]])

  rownames(loadingsY) = colnames(Y)
  rownames(scoresY) = rownames(X[[1]])
  colnames(scoresY)= colnames(loadingsY) = paste0('p',1:ncomp)

  W_weights = do.call(rbind, lapply(b_names, function(b) {
    sweep(block_weight[[b]], 2, weights[b, ] / sqrt(ncol(X[[b]])), "*")
  }))
  P_loadings = do.call(rbind, block_loadings)
  Coef = W_weights %*% solve(crossprod(P_loadings, W_weights)) %*% t(loadingsY)

  ncols = sapply(X, ncol)
  end_idx = cumsum(ncols)
  start_idx = end_idx - ncols + 1

  block_coef = setNames(lapply(seq_along(b_names), function(i) {
    res = Coef[start_idx[i]:end_idx[i], , drop = FALSE]
    rownames(res) = colnames(X[[i]])
    return(res)
  }), b_names)

  return(list(block_scores=block_scores, block_loadings = block_loadings, block_weight = block_weight, block_coefficients = block_coef, super_scores = super_scores, weights = weights, scoresY = scoresY, loadingsY = loadingsY, explvarB = explvarB))

}

nipals_mbplsda = function(X, Y, ncomp = NULL ){

  b_names = names(X)

  X = lapply(X, as.matrix)
  Y = as.matrix(Y)

  block_weight = matrix(0, nrow = length(X),ncol = ncomp )
  super_scores = matrix(0, nrow = nrow(X[[1]]), ncol = ncomp )

  scoresY = matrix(0,nrow = nrow(X[[1]]), ncol = ncomp )
  loadingsY = matrix(0, nrow = ncol(Y), ncol = ncomp )
  weights = matrix(0, nrow = length(b_names), ncol = ncomp )

  block_coef = setNames(lapply(seq_along(X), function(b) array(0, dim = c(ncol(X[[b]]), ncol(Y), ncomp))),b_names)

  tr = setNames(lapply(b_names, function(x) sum(diag(t(X[[x]])%*%X[[x]]))),b_names)

  for (i in 1:ncomp) {
    iter = 1
    #Initiate the scores with the variable with the highest variance. U pertenece siempre al super level
    u_old = Y[,which.max(apply(Y,2,var))[[1]],drop=FALSE]

    block_w = setNames(lapply(b_names, function(x) crossprod(X[[x]],u_old) / drop(crossprod(u_old))), b_names)
    block_w = setNames(lapply(b_names, function(x) block_w[[x]] / sqrt(drop(crossprod(block_w[[x]])))), b_names)
    block_t = setNames(lapply(b_names, function(x) (X[[x]] %*% block_w[[x]])/sqrt(ncol(X[[x]]))), b_names)

    T_scores = do.call(cbind, block_t)
    w_new = crossprod(T_scores, u_old) / drop(crossprod(u_old))
    w_new = w_new / sqrt(drop(crossprod(w_new)))

    t_new = T_scores %*% w_new / drop(crossprod(w_new))
    c_new = crossprod(Y, t_new) / drop(crossprod(t_new))
    u_new = (Y %*% c_new) / drop(crossprod(c_new))

    while (sqrt(drop(crossprod(u_new-u_old)))>1e-6 && iter<100) {
      #Update
      t_old = t_new
      c_old = c_new
      u_old = u_new
      iter = iter + 1

      #Recalculate T, P, W, U and C
      block_w = setNames(lapply(b_names, function(x) crossprod(X[[x]],u_old) / drop(crossprod(u_old))), b_names)
      block_w = setNames(lapply(b_names, function(x) block_w[[x]] / sqrt(drop(crossprod(block_w[[x]])))), b_names)
      block_t = setNames(lapply(b_names, function(x) (X[[x]] %*% block_w[[x]])/sqrt(ncol(X[[x]]))), b_names)

      T_scores = do.call(cbind, block_t)
      w_new = crossprod(T_scores, u_old) / drop(crossprod(u_old))
      w_new = w_new / sqrt(drop(crossprod(w_new)))

      t_new = T_scores %*% w_new / drop(crossprod(w_new))
      c_new = crossprod(Y, t_new) / drop(crossprod(t_new))
      u_new = (Y %*% c_new) / drop(crossprod(c_new))

    }

    block_p = setNames(lapply(b_names, function(x) crossprod(X[[x]], t_new) / drop(crossprod(t_new))), b_names)

    if (i==1){
      block_scores = block_t
      block_weight = block_w
      block_loading = block_p
    } else{
      block_scores = setNames(lapply(b_names, function(x) cbind(block_scores[[x]], block_t[[x]])),b_names)
      block_weight = setNames(lapply(b_names, function(x) cbind(block_weight[[x]], block_w[[x]])),b_names)
      block_loading = setNames(lapply(b_names, function(x) cbind(block_loading[[x]], block_p[[x]])),b_names)
    }

    super_scores[,i] = t_new

    X = setNames(lapply(b_names, function(x) X[[x]]- tcrossprod(t_new, block_p[[x]])),b_names)
    Y = Y - tcrossprod(t_new,c_new)

    Eb = setNames(lapply(b_names, function(x) sum(diag(t(X[[x]])%*%X[[x]]))),b_names)
    explvarB = if(i==1)  setNames(lapply(b_names, function(x) (1-Eb[[x]]/tr[[x]])*100) ,b_names) else setNames(lapply(b_names, function(x) cbind(explvarB[[x]],(1-Eb[[x]]/tr[[x]])*100)) ,b_names)

    loadingsY[,i] = c_new
    scoresY[,i] = u_new
    weights[,i] = w_new

    T_composite = do.call('+',lapply(seq_along(b_names), function(x) w_new[x]*block_t[[x]]))
    coef = crossprod(T_composite, u_new)/drop(crossprod(T_composite))
    for (b in 1:length(b_names)) {
      for (r in 1:ncol(Y)){
        block_coef[[b]][,r,i] = tcrossprod(block_w[[b]], (w_new[b] %*% coef %*% c_new[r,]))
      }
    }
  }

  #Change the colnames and save the rownames
  block_scores = lapply(block_scores, function(x) {
    colnames(x) = paste0("p", 1:ncomp)
    rownames(x) = rownames(X[[1]])
    return(x)
  })

  block_loadings = setNames(lapply(names(block_loading), function(x) {
    colnames(block_loading[[x]]) = paste0("p", 1:ncomp)
    rownames(block_loading[[x]]) = colnames(X[[x]])
    return(block_loading[[x]])
  }), b_names)

  block_weight = setNames(lapply(names(block_weight), function(x) {
    colnames(block_weight[[x]]) = paste0("p", 1:ncomp)
    rownames(block_weight[[x]]) = colnames(X[[x]])
    return(block_weight[[x]])
  }), b_names)

  block_coef = setNames(lapply(names(block_coef), function(x) {
    rownames(block_coef[[x]]) = colnames(X[[x]])
    colnames(block_coef[[x]]) = colnames(Y)
    return(block_coef[[x]])
  }), b_names)

  colnames(weights) = colnames(super_scores) = paste0("p", 1:ncomp)
  rownames(weights) = b_names
  rownames(super_scores) = rownames(X[[1]])

  rownames(weights) = names(X)
  rownames(loadingsY) = colnames(Y)
  rownames(scoresY) = rownames(X[[1]])
  colnames(scoresY)= colnames(loadingsY) = paste0('p',1:ncomp)

  return(list(block_scores=block_scores, block_loadings = block_loadings, block_weight = block_weight, block_coefficients = block_coef, super_scores = super_scores, weights = weights, scoresY = scoresY, loadingsY = loadingsY, explvarB = explvarB))

}

# Missing values ----------------------

impute_nipals = function(X, Y = NULL, mypls = NULL , inObs =TRUE, ncomp = NULL){

  if(!inObs){
    mypls = nipals_pls(X, Y , ncomp = ncomp)
  }

  Xest = tcrossprod(mypls$scores, mypls$loadings)
  X[is.na(X)] = Xest[is.na(X)]

  return(X)
}

# CV PLS ------------------

createFold = function(X, k, seed = NULL){

  if(!is.null(seed)) set.seed(seed)

  n = nrow(X)

  index = sample(n)

  folds = vector('list', k)
  for (i in 1:n) {
    fold_index = ((i-1)%%k) +1
    folds[[fold_index]] = c(folds[[fold_index]], index[i])
  }

  return(folds)
}

crossVal = function(iter, X, Y, ncomp, k = 5, scaling, blocks, scalingY, seed){

  folds = createFold(X, k, seed)

  preds = array(0, dim=c(nrow(X), ncol(Y)))

  coef_cv = array(0, dim=c(ncol(X),ncol(Y),length(folds)))

  for (i in 1:length(folds)){

    ## Scaling X

    Xfold = X[-folds[[i]],,drop=FALSE]
    Yfold = Y[-folds[[i]],,drop=FALSE]

    if (scaling != 'none') {
      escalado = Scaling(Xfold, scaling= scaling, blocks = blocks)
      Xfold = escalado$x
      centrado = escalado$centering
      escalado = escalado$scaling
      Xval = sweep(X[folds[[i]],,drop=FALSE], 2, centrado, FUN = "-")
      Xval = sweep(Xval, 2, escalado, FUN = "/")
    } else{
      Xval = X[folds[[i]],,drop=FALSE]
    }

    ## Scaling Y

    if (scalingY != 'none') {
      escaladoY = Scaling(Yfold, scaling= scalingY, blocks = NULL)
      Yfold = escaladoY$x
      centrado = escaladoY$centering
      escalado = escaladoY$scaling
      Yval = sweep(Y[folds[[i]],,drop=FALSE], 2, centrado, FUN = "-")
      Yval = sweep(Yval, 2, escalado, FUN = "/")
    }else{
      Yval = Y[folds[[i]],,drop=FALSE]
    }

    mypls = nipals_pls(X = Xfold, Y = Yfold, ncomp = ncomp)
    if(any(is.na(Xval))) Xval = impute_nipals(Xval, Yval, inObs = FALSE, ncomp = ncomp)
    preds[folds[[i]], ] = as.matrix(Xval) %*% mypls$coefficients
    coef_cv[,,i] = mypls$coefficients
  }

  #Calculate metrics
  if (scalingY != 'none') {
    escaladoY = Scaling(Y, scaling= scalingY, blocks = NULL)
    Y = escaladoY$x
  }

  if (scaling != 'none') {
    escalado = Scaling(X, scaling= scaling, blocks = blocks)
    X = escalado$x
  }

  plsr2 = nipals_pls(X = X, Y = Y, ncomp = ncomp)

  #RMSE
  RMSE = sqrt((1/(nrow(X)*ncol(Y)))*sum((Y-preds)^2))

  #R2
  yhat = tcrossprod(plsr2$scores,plsr2$loadingsY)
  SCR = sum((Y-yhat)^2)
  SCT = sum(Y^2)
  R2 = 1- (SCR/SCT)

  #PRESS
  PRESS = sum((Y - preds)^2)

  #Q2
  Q2 = 1- (PRESS/SCT)


  return(list(R2=R2, Q2=Q2, PRESS=PRESS,RMSE = RMSE, coef_cv = coef_cv))

}

crossVal_mb = function(iter, X, Y, ncomp, k = 5, scaling, blocks, scalingY, seed){

  b_names = names(X)

  folds = createFold(X[[1]], k, seed)

  preds = array(0, dim=c(nrow(Y), ncol(Y)))

  block_coef_cv = lapply(seq_along(X), function(b) array(0, dim = c( ncol(X[[b]]), ncol(Y), length(folds))))

  for (i in 1:length(folds)){

    ## Scaling X

    Xfold = lapply(X, function(x) x[-folds[[i]],,drop=FALSE])
    Yfold = Y[-folds[[i]],,drop=FALSE]

    if (scaling != 'none') {

      escalado = lapply(Xfold, function(y) Scaling(y, scaling = scaling, blocks = blocks))
      Xfold = lapply(escalado, `[[`, "x")
      centrado = lapply(escalado, `[[`, "centering")
      escalado = lapply(escalado, `[[`, "scaling")

      Xval = setNames(lapply(seq_along(Xfold), function(j) {
        tmp = sweep(X[[j]][folds[[i]], , drop = FALSE], 2, centrado[[j]], "-")
        return(sweep(tmp, 2, escalado[[j]], "/"))
      }),names(X))

    } else{
      Xval = lapply(X, function(x) x[folds[[i]],,drop=FALSE])
    }

    ## Scaling Y

    if (scalingY != 'none') {
      escaladoY = Scaling(Yfold, scaling= scalingY, blocks = NULL)
      Yfold = escaladoY$x
    }

    mypls = nipals_mbpls(X = Xfold, Y = Yfold, ncomp = ncomp)

    preds[folds[[i]], ] = do.call('+',lapply(b_names, function(x) as.matrix(Xval[[x]])%*%mypls$block_coefficients[[x]]))
    for (b in seq_along(block_coef_cv)) block_coef_cv[[b]][,,i] = mypls$block_coefficients[[b]]

  }

  #Calculate metrics

  if (scalingY != 'none') {
    escaladoY = Scaling(Y, scaling= scalingY, blocks = NULL)
    Y = escaladoY$x
  }

  if (scaling != 'none') {
    escalado = lapply(X, function(x) Scaling(x, scaling = scaling, blocks = blocks))
    X = lapply(escalado, `[[`, "x")
  }

  plsr2 = nipals_mbpls(X = X, Y = Y, ncomp = ncomp)

  #RMSE
  RMSE = sqrt((1/(nrow(X[[1]])*ncol(Y)))*sum((Y-preds)^2))

  #R2
  yhat = do.call('+',lapply(b_names, function(x) as.matrix(X[[x]])%*%plsr2$block_coefficients[[x]]))

  SCR = sum((Y-yhat)^2)
  SCT = sum(Y^2)
  R2 = 1- (SCR/SCT)

  #PRESS
  PRESS = sum((Y - preds)^2)

  #Q2
  Q2 = 1- (PRESS/SCT)

  return(list(R2=R2, Q2=Q2, PRESS=PRESS,RMSE = RMSE, block_coef_cv = block_coef_cv))

}

f1s = function(TP,FP,FN, epsilon){

  precision = TP / (TP+FP+epsilon)
  recall = TP / (TP+FN+epsilon)
  return(mean(2*precision*recall/(precision+recall+epsilon)))

}

MCCs = function(TP,FP,FN,TN, epsilon) {
  numerator = (TP * TN) - (FP * FN)
  denominator = sqrt((TP + FP) * (TN + FP) * (TP + FN) * (TN + FN))
  return(mean(numerator / (denominator + epsilon)))
}

BER = function(TP,FP,FN,TN, epsilon){
  return(mean(0.5*(FP/(TN+FP+epsilon) + FN/(FN+TP+epsilon))))
}

createFold_plsda = function(X, Y, k, seed = NULL){
  if(!is.null(seed)) set.seed(seed)

  group_indices = split(1:nrow(X), Y, drop = TRUE)
  indices = lapply(group_indices, sample)

  indices = do.call(rbind,lapply(indices, function(x) data.frame(idx = x, order = seq_along(x))))
  indices = indices[order(indices$order), ]$idx
  names(indices) = as.character(Y[[1]])[indices]

  folds = vector('list', k)
  assignment = rep(1:k, length.out = length(indices))

  for (i in seq_along(indices)) {
    folds[[assignment[i]]] = c(folds[[assignment[i]]], indices[i])
  }

  return(folds)
}

crossVal_plsda = function(iter, X, Y, Y2, ncomp, k = 5, scaling, blocks, scalingY, seed){

  folds = createFold_plsda(X, Y2, k, seed)

  Y1 = Y

  preds = array(0, dim=c(nrow(X), ncol(Y), ncomp))

  R2 = PRESS = RMSE = Q2 = f1score = MCC = Etot = ber = Spec = Sens = numeric(ncomp)

  coef_cv = array(0, dim=c(ncomp, ncol(X), ncol(Y), length(folds)))

  for (i in 1:length(folds)){

    ## Scaling X
    Xfold = X[-folds[[i]],,drop=FALSE]
    Yfold = Y[-folds[[i]],,drop=FALSE]

    if (scaling != 'none') {
      escalado = Scaling(Xfold, scaling= scaling, blocks = blocks)
      Xfold = escalado$x
      centrado = escalado$centering
      escalado = escalado$scaling
      Xval = sweep(X[folds[[i]],,drop=FALSE], 2, centrado, FUN = "-")
      Xval = sweep(Xval, 2, escalado, FUN = "/")
    } else{
      Xval = X[folds[[i]],,drop=FALSE]
    }

    ## Scaling Y

    if (scalingY != 'none') {
      escaladoY = Scaling(Yfold, scaling= scalingY, blocks = NULL)
      Yfold = escaladoY$x
      centrado = escaladoY$centering
      escalado = escaladoY$scaling
      Yval = sweep(Y[folds[[i]],,drop=FALSE], 2, centrado, FUN = "-")
      Yval = sweep(Yval, 2, escalado, FUN = "/")
    }else{
      Yval = Y[folds[[i]],,drop=FALSE]
    }

    mypls = nipals_pls(X = Xfold, Y = Yfold, ncomp = ncomp)

    for (j in 1:ncomp){
      weightsStar =  try(suppressWarnings(mypls$weights[,1:j,drop=FALSE]%*%solve(crossprod(mypls$loadings[,1:j,drop=FALSE], mypls$weights[,1:j,drop=FALSE]))),silent = TRUE)
      if(inherits(weightsStar,'try-error')) weightsStar = mypls$weights[,1:j,drop=FALSE]%*%corpcor::pseudoinverse(crossprod(mypls$loadings[,1:j,drop=FALSE], mypls$weights[,1:j,drop=FALSE]))
      coefficients = tcrossprod(weightsStar, mypls$loadingsY[,1:j,drop=FALSE])
      if(any(is.na(Xval))) Xval = impute_nipals(Xval, Yval, inObs = FALSE, ncomp = j)
      preds[folds[[i]], , j] = as.matrix(Xval) %*% coefficients
      coef_cv[j,,,i] = coefficients
    }
  }

  #Calculate metrics

  if (scalingY != 'none') {
    escaladoY = Scaling(Y, scaling= scalingY, blocks = NULL)
    Y = escaladoY$x
  }

  if (scaling != 'none') {
    escalado = Scaling(X, scaling= scaling, blocks = blocks)
    X = escalado$x
  }

  plsr2 = nipals_pls(X = X, Y = Y, ncomp = ncomp)

  for (j in 1:ncomp) {

    Ypred = as.matrix(preds[,,j])

    #RMSE
    RMSE[j] = sqrt((1/(nrow(X)*ncol(Y)))*sum((Y-Ypred)^2))

    #R2
    yhat = tcrossprod(plsr2$scores[,1:j,drop=FALSE],plsr2$loadingsY[,1:j,drop=FALSE])
    SCR = sum((Y-yhat)^2)
    SCT = sum(Y^2)
    R2[j] = 1- (SCR/SCT)

    #PRESS
    PRESS[j] = sum((Y - Ypred)^2)

    #Q2
    Q2[j] = 1- (PRESS[j]/SCT)

    real_class = apply(Y1, 1, which.max)
    pred_class = apply(Ypred, 1, which.max)

    conf = table(factor(real_class, levels=1:length(table(real_class))), factor(pred_class, levels=1:length(table(real_class))))
    #Define  TP, FN,FP,TN per class
    TP = diag(conf)
    FN = rowSums(conf) - TP
    FP = colSums(conf) - TP
    TN = sum(conf) - TP - FN - FP

    #F1
    f1score[j] = f1s(TP,FP,FN, 0.000001)
    MCC[j] = MCCs(TP,FP,FN,TN, 0.000001)

    #Error
    Etot[j] = mean(real_class != pred_class)
    ber[j] = BER(TP, FP, FN, TN, epsilon = 0.00001)

    #Specificity
    Spec[j] = mean(TN / (TN + FP + 0.000001))

    #Sensitivity
    Sens[j] = mean(TP / (TP + FN + 0.000001))

  }

  return(list(R2=R2, Q2=Q2, PRESS=PRESS,RMSE = RMSE, F1score = f1score, MCC=MCC, Etot = Etot, coef_cv = coef_cv, BER = ber, Specificity = Spec, Sensitivity = Sens))

}

crossVal_plsda_mb = function(iter, X, Y, Y2, ncomp, k = 5, scaling, blocks, scalingY, seed){

  b_names = names(X)

  folds = createFold_plsda(X[[1]], Y2, k, seed)
  Y1 = Y

  preds = array(0, dim=c(nrow(Y), ncol(Y), ncomp))

  R2 = PRESS = RMSE = Q2 = f1score = MCC = Etot = ber = Sens = Spec = numeric(ncomp)

  block_coef_cv = lapply(seq_along(X), function(b) array(0, dim = c(ncomp, ncol(X[[b]]), ncol(Y), length(folds))))

  for (i in 1:length(folds)){

    ## Scaling X
    Xfold = lapply(X, function(x) x[-folds[[i]],,drop=FALSE])
    Yfold = Y[-folds[[i]],,drop=FALSE]

    if (scaling != 'none') {

      escalado = lapply(Xfold, function(y) Scaling(y, scaling = scaling, blocks = blocks))
      Xfold = lapply(escalado, `[[`, "x")
      centrado = lapply(escalado, `[[`, "centering")
      escalado = lapply(escalado, `[[`, "scaling")

      Xval = setNames(lapply(seq_along(Xfold), function(j) {
        tmp = sweep(X[[j]][folds[[i]], , drop = FALSE], 2, centrado[[j]], "-")
        return(sweep(tmp, 2, escalado[[j]], "/"))
      }),names(X))

    } else{
      Xval = lapply(X, function(x) x[folds[[i]],,drop=FALSE])
    }

    ## Scaling Y
     if (scalingY != 'none') {
       escaladoY = Scaling(Yfold, scaling= scalingY, blocks = NULL)
       Yfold = escaladoY$x
     }

    mypls = nipals_mbplsda(X = Xfold, Y = Yfold, ncomp = ncomp)

    for (j in 1:ncomp){
      block_coef = lapply(mypls$block_coefficients, function(b) apply(b[,,1:j, drop = FALSE], c(1,2), sum))
      pred = do.call('+',lapply(b_names, function(x) as.matrix(Xval[[x]])%*%block_coef[[x]]))
      preds[folds[[i]], , j] = ifelse(scalingY != 'none', sweep(sweep(pred, 2, escaladoY$scaling, "*"), 2, escaladoY$centering, "+"), pred)
      for (b in seq_along(block_coef_cv)) block_coef_cv[[b]][j,,,i] = block_coef[[b]]
    }
  }

  #Calculate metrics

  if (scalingY != 'none') {
    escaladoY = Scaling(Y, scaling= scalingY, blocks = NULL)
    Y = escaladoY$x
  }

  if (scaling != 'none') {
    escalado = lapply(X, function(x) Scaling(x, scaling = scaling, blocks = blocks))
    X = lapply(escalado, `[[`, "x")
  }

  plsr2 = nipals_mbplsda(X = X, Y = Y, ncomp = ncomp)

  for (j in 1:ncomp) {

    Ypred = as.matrix(preds[,,j])

    #RMSE
    RMSE[j] = sqrt((1/(nrow(X[[1]])*ncol(Y)))*sum((Y1-Ypred)^2))

    #R2
    block_coef = lapply(plsr2$block_coefficients, function(b) apply(b[,,1:j, drop = FALSE], c(1,2), sum))
    yhat = do.call('+',lapply(b_names, function(x) as.matrix(X[[x]])%*%block_coef[[x]]))

    SCR = sum((Y-yhat)^2)
    SCT = sum(Y1^2)
    R2[j] = 1- (SCR/SCT)

    #PRESS
    PRESS[j] = sum((Y1 - Ypred)^2)

    #Q2
    Q2[j] = 1- (PRESS[j]/SCT)

    real_class = apply(Y1, 1, which.max)
    pred_class = apply(Ypred, 1, which.max)

    conf = table(factor(real_class, levels=seq_len(ncol(Y1))), factor(pred_class, levels=seq_len(ncol(Y1))))
    #Define  TP, FN,FP,TN per class
    TP = diag(conf)
    FN = rowSums(conf) - TP
    FP = colSums(conf) - TP
    TN = sum(conf) - TP - FN - FP

    #F1
    f1score[j] = f1s(TP,FP,FN, 0.000001)
    MCC[j] = MCCs(TP,FP,FN,TN, 0.000001)

    #Error
    Etot[j] = mean(real_class != pred_class)
    ber[j] = BER(TP, FP, FN, TN, epsilon = 0.00001)

    #Specificity
    Spec[j] = mean(TN / (TN + FP + 0.00001))

    #Sensitivity
    Sens[j] = mean(TP / (TP + FN + 0.00001))

  }

  return(list(R2=R2, Q2=Q2, PRESS=PRESS,RMSE = RMSE, block_coef_cv = block_coef_cv, F1score = f1score, MCC=MCC, Etot = Etot, BER = ber, Sensitivity = Sens, Specificity = Spec))

}

pls_cross = function(X, Y, scaling, blocks, scalingY, ncomp = NULL, folds = 5, rep = 10, algo = 'nipals', parallel = T){

  message("\n Running optimization:")

  options(future.globals.maxSize = 4000*1024^2)
  seed = 1:rep
  if(!isFALSE(parallel)){
    if(is.numeric(parallel)){
      if(.Platform$OS.type == "unix") {
        future::plan("multicore", workers = parallel)
      }else{
        future::plan("multisession", workers = parallel)
      }
    } else{
      nc = future::availableCores() - 1
      if(.Platform$OS.type == "unix") {
        future::plan("multicore", workers = nc)
      }else{
        future::plan("multisession", workers = nc)
      }
      parallel =nc
    }

    if(algo=='nipals'){

      crossVal_res = furrr::future_map(1:rep,
                                       ~crossVal(.x, X, Y, ncomp, folds, scaling, blocks, scalingY, seed[.x]),
                                       .progress = TRUE,.options = furrr::furrr_options(seed = TRUE ) )
    } else{
      crossVal_res = furrr::future_map(1:rep,
                                       ~crossVal_mb(.x, X, Y, ncomp, folds, scaling, blocks, scalingY, seed[.x]),
                                       .progress = TRUE,.options = furrr::furrr_options(seed = TRUE ) )
    }

  } else{
    if (algo == 'nipals'){

      crossVal_res = purrr::map(1:rep,
                                ~crossVal(.x, X, Y, ncomp, folds, scaling, blocks, scalingY, seed[.x]),
                                .progress = TRUE,.options = furrr::furrr_options(seed = TRUE) )

    }else{
      crossVal_res = purrr::map(1:rep,
                                ~crossVal_mb(.x, X, Y, ncomp, folds, scaling, blocks, scalingY, seed[.x]),
                                .progress = TRUE,.options = furrr::furrr_options(seed = TRUE) )
    }

  }

  future::plan("sequential")

  return(crossVal_res)

}

plsda_cross = function(X, Y, Y2, scaling, blocks, scalingY, ncomp = NULL, folds = 5, rep = 10, algo = 'nipals', parallel = T){

  if (algo == 'nipals'){
    if(is.null(ncomp)){
      ncomp = min(min(nrow(X)-1, ncol(X)),10)
    }
    if(nrow(X)<=5){
      warning("Low number of replicates. Leave-one-out cv will be performed.")
      folds = nrow(X)
      rep = 1
    }
  } else{
    if(is.null(ncomp)){
      ncomp = min(min(nrow(X[[1]])-1, min(unlist(lapply(X, ncol)))),10)
    }
    if(nrow(X[[1]])<=5){
      warning("Low number of replicates. Leave-one-out cv will be performed.")
      folds = nrow(X[[1]])
      rep = 1
    }
  }

  message("\n Running optimization:")

  options(future.globals.maxSize = 4000*1024^2)
  seed = 1:rep
  if(!isFALSE(parallel)){
    if(is.numeric(parallel)){
      if(.Platform$OS.type == "unix") {
        future::plan("multicore", workers = parallel)
      }else{
        future::plan("multisession", workers = parallel)
      }
    } else{
      nc = future::availableCores() - 1
      if(.Platform$OS.type == "unix") {
        future::plan("multicore", workers = nc)
      }else{
        future::plan("multisession", workers = nc)
      }
      parallel =nc
    }

    if(algo=='nipals'){

      crossVal_res = furrr::future_map(1:rep,
                                       ~crossVal_plsda(.x, X, Y, Y2, ncomp, folds, scaling, blocks, scalingY, seed[.x]),
                                       .progress = TRUE,.options = furrr::furrr_options(seed = TRUE ) )
    } else{
      crossVal_res = furrr::future_map(1:rep,
                                       ~crossVal_plsda_mb(.x, X, Y, Y2, ncomp, folds, scaling, blocks, scalingY, seed[.x]),
                                       .progress = TRUE,.options = furrr::furrr_options(seed = TRUE ) )
    }

  } else{

    if (algo == 'nipals'){

      crossVal_res = purrr::map(1:rep,
                                ~crossVal_plsda(.x, X, Y, Y2, ncomp, folds, scaling, blocks, scalingY, seed[.x]),
                                .progress = TRUE,.options = furrr::furrr_options(seed = TRUE) )

    }else{
      crossVal_res = purrr::map(1:rep,
                                ~crossVal_plsda_mb(.x, X, Y, Y2, ncomp, folds, scaling, blocks, scalingY, seed[.x]),
                                .progress = TRUE,.options = furrr::furrr_options(seed = TRUE) )
    }

  }

  future::plan("sequential")

  return(crossVal_res)

}

# plsValidation -----------------

RV = function(X1, X2, X) {

  X1 = as.matrix(X1)
  X2 = as.matrix(X2)

  S1 = tcrossprod(X1)
  S2 = tcrossprod(X2)

  if(ncol(X)>nrow(X)) diag(S1) = diag(S2) = 0 #Modified RV coefficient based on Smilde et al. 2009 (better for high dimensional data)

  VcX1 = as.vector(S1)
  VcX2 = as.vector(S2)

  RV_value = crossprod(VcX1, VcX2) / sqrt(crossprod(VcX1)*crossprod(VcX2))

  return(RV_value)
}

crossForVal = function(iter, X, Y, ncomp, k = 5, scaling, scalingY, seed, method){

  if(method=='loo') k = nrow(X)

  folds = createFold(X, k, seed)

  set.seed(seed)
  Y2 = Y
  Y = Y[sample(nrow(Y)), ,drop=FALSE]

  preds = matrix(0, nrow(X), ncol(Y))

  for (i in 1:length(folds)){

    ## Scaling X

    if(!inherits(X, "list") && scaling %in% c('softBlock','hardBlock')) blocks = rep(1, times = ncol(X)) else blocks = NULL

    if (inherits(X, "list")) {
      if (!scaling %in% c("softBlock", "hardBlock")) warning('When blocks are considered we recommend using either softBlock or hardBlock scaling')
      if (length(unique(sapply(X, nrow)))!=1) return(stop('All blocks must have the same observations'))
      blocks = rep(seq_along(X), times = sapply(x, nrow) )
      X = do.call(cbind, X)
    }

    Xfold = X[-folds[[i]],,drop=FALSE]
    Yfold = Y[-folds[[i]],,drop=FALSE]

    if (scaling != 'none') {
      escalado = Scaling(Xfold, scaling= scaling, blocks = blocks)
      Xfold = escalado$x
      centrado = escalado$centering
      escalado = escalado$scaling
      Xval = sweep(X[folds[[i]],,drop=FALSE], 2, centrado, FUN = "-")
      Xval = sweep(Xval, 2, escalado, FUN = "/")
    } else{
      escalado = rep(1, times = ncol(Xfold))
      centrado = rep(0, times = ncol(Xfold))
      Xval = X[folds[[i]],,drop=FALSE]
    }

    ## Scaling Y

    if (scalingY != 'none') {
      escaladoY = Scaling(Yfold, scaling= scalingY, blocks = NULL)
      Yfold = escaladoY$x
      centrado = escaladoY$centering
      escalado = escaladoY$scaling
      Yval = sweep(Y[folds[[i]],,drop=FALSE], 2, centrado, FUN = "-")
      Yval = sweep(Yval, 2, escalado, FUN = "/")
    }else{
      Yval = Y[folds[[i]],,drop=FALSE]
    }

    mypls = nipals_pls(X = Xfold, Y = Yfold, ncomp = ncomp)

    if(any(is.na(Xval))) Xval = impute_nipals(Xval, Yval, inObs = FALSE, ncomp = ncomp)
    preds[folds[[i]],] = as.matrix(Xval) %*% mypls$coefficients
  }

  #Calculate metrics

  if (scalingY != 'none') {
    escaladoY = Scaling(Y, scaling= scalingY, blocks = NULL)
    Y = escaladoY$x
  }

  if (scaling != 'none') {
    escalado = Scaling(X, scaling= scaling, blocks = blocks)
    X = escalado$x
  }

  plsr2 = nipals_pls(X = X, Y = Y, ncomp = ncomp)

  Ypred = preds

  #RMSE
  RMSE = sqrt((1/(nrow(X)*ncol(Y)))*sum((Y-Ypred)^2))

  #R2
  if(any(is.na(X))) X = impute_nipals(X = X, mypls = plsr2)
  yhat = as.matrix(X) %*% plsr2$coefficients

  SCR = sum((Y-yhat)^2)
  SCT = sum(Y^2)
  R2 = 1- (SCR/SCT)

  #PRESS
  PRESS = sum((Y - Ypred)^2)

  #Q2
  Q2 = 1- (PRESS/SCT)

  # Similarity

  Sim = if(ncol(Y)>1) RV(Y, Y2, X) else cor(Y, Y2)

  return(list(R2=R2, Q2=Q2, PRESS=PRESS,RMSE = RMSE, Similarity = Sim))

}

crossForVal_mb = function(iter, X, Y, ncomp, k = 5, scaling, scalingY, seed, method){

  b_names = names(X)

  if(method=='loo') k = nrow(X[[1]])

  folds = createFold(X[[1]], k, seed)

  set.seed(seed)
  Y2 = Y
  Y = Y[sample(nrow(Y)), ,drop=FALSE]

  preds = matrix(0, nrow(X[[1]]), ncol(Y))

  for (i in 1:length(folds)){

    ## Scaling X

    Xfold = lapply(X, function(x) x[-folds[[i]],,drop=FALSE])
    Yfold = Y[-folds[[i]],,drop=FALSE]

    if (scaling != 'none') {
      escalado = lapply(Xfold, function(y) Scaling(y, scaling = scaling, blocks = blocks))
      Xfold = lapply(escalado, `[[`, "x")
      centrado = lapply(escalado, `[[`, "centering")
      escalado = lapply(escalado, `[[`, "scaling")

      Xval = setNames(lapply(seq_along(Xfold), function(j) {
        tmp = sweep(X[[j]][folds[[i]], , drop = FALSE], 2, centrado[[j]], "-")
        return(sweep(tmp, 2, escalado[[j]], "/"))
      }),names(X))
    } else{
      Xval = lapply(X, function(x) x[folds[[i]],,drop=FALSE])
    }

    ## Scaling Y

    if (scalingY != 'none') {
      escaladoY = Scaling(Yfold, scaling= scalingY, blocks = NULL)
      Yfold = escaladoY$x
    }

    mypls = nipals_mbpls(X = Xfold, Y = Yfold, ncomp = ncomp)

    preds[folds[[i]], ] = do.call('+',lapply(b_names, function(x) as.matrix(Xval[[x]])%*%mypls$block_coefficients[[x]]))
  }

  #Calculate metrics

  if (scalingY != 'none') {
    escaladoY = Scaling(Y, scaling= scalingY, blocks = NULL)
    Y = escaladoY$x
  }

  if (scaling != 'none') {
    escalado = lapply(X, function(x) Scaling(x, scaling = scaling, blocks = blocks))
    X = lapply(escalado, `[[`, "x")
  }

  plsr2 = nipals_mbpls(X = X, Y = Y, ncomp = ncomp)

  Ypred = preds

  #RMSE
  RMSE = sqrt((1/(nrow(X[[1]])*ncol(Y)))*sum((Y-Ypred)^2))

  #R2
  yhat = do.call('+',lapply(b_names, function(x) as.matrix(X[[x]])%*%plsr2$block_coefficients[[x]]))

  SCR = sum((Y-yhat)^2)
  SCT = sum(Y^2)
  R2 = 1- (SCR/SCT)

  #PRESS
  PRESS = sum((Y - Ypred)^2)

  #Q2
  Q2 = 1- (PRESS/SCT)

  # Similarity

  Sim = if(ncol(Y)>1) RV(Y, Y2, X[[1]]) else cor(Y, Y2)

  return(list(R2=R2, Q2=Q2, PRESS=PRESS,RMSE = RMSE, Similarity = Sim))

}

plsValidation = function(X, Y, scaling, scalingY, ncomp = NULL, folds = 5 , perm = 20, algo = 'nipals', parallel = F){

  if(algo == 'nipals'){
    if(nrow(X)<=5){
      warning("Low number of replicates. Leave-one-out cv will be performed.")
      method = 'loo'
    } else method = 'kfold'
  } else {
    if(nrow(X[[1]])<=5){
      warning("Low number of replicates. Leave-one-out cv will be performed.")
      method = 'loo'
    } else method = 'kfold'
  }

  message("\n Running optimization:")


  options(future.globals.maxSize = 4000*1024^2)
  seed = 1:perm
  if(!isFALSE(parallel)){
    if(is.numeric(parallel)){
      if(.Platform$OS.type == "unix") {
        future::plan("multicore", workers = parallel)
      }else{
        future::plan("multisession", workers = parallel)
      }
    } else{
      nc = future::availableCores() - 1
      if(.Platform$OS.type == "unix") {
        future::plan("multicore", workers = nc)
      }else{
        future::plan("multisession", workers = nc)
      }
      parallel =nc
    }

    if(algo == 'nipals'){
      Val_res = furrr::future_map(1:perm,
                                  ~crossForVal(.x, X, Y, ncomp, folds, scaling, scalingY, seed[.x], method),
                                  .progress = TRUE,.options = furrr::furrr_options(seed = TRUE) )
    } else {
      Val_res = furrr::future_map(1:perm,
                                  ~crossForVal_mb(.x, X, Y, ncomp, folds, scaling, scalingY, seed[.x], method),
                                  .progress = TRUE,.options = furrr::furrr_options(seed = TRUE) )
    }


  } else{
    if(algo == 'nipals'){
      Val_res = purrr::map(1:perm,
                           ~crossForVal(.x, X, Y, ncomp, folds, scaling, scalingY, seed[.x], method),
                           .progress = TRUE,.options = furrr::furrr_options(seed = TRUE) )
    } else {
      Val_res = purrr::map(1:perm,
                           ~crossForVal_mb(.x, X, Y, ncomp, folds, scaling, scalingY, seed[.x], method),
                           .progress = TRUE,.options = furrr::furrr_options(seed = TRUE) )
    }
  }

  Val_res = do.call(rbind, lapply(Val_res, function(prm) {
    sapply(prm, function(metric) metric[1])}))

  return(Val_res)

}

# Outlier plots for PCA and PLS -------------------------------------------

# x: Object returned by pca, pls or plsda functions

T2plot = function(x, K, conf) {

  misScores = x$scores[,1:K,drop=FALSE]
  eigval = x$explVar$eigenVal[1:K]
  miT2 = colSums(t(misScores**2)/eigval)
  I = nrow(misScores)

  Flim = K*(I**2 - 1)/(I*(I - K)) * qf(conf/100, K, I-K)

  if (Flim >= max(miT2)) {

    plot(1:length(miT2), miT2, type = "l", xlab = "Observations",
         ylab = "Hotelling's T2",
         main = "Severe outliers", ylim = c(0, Flim*1.02))

  } else {

    plot(1:length(miT2), miT2, type = "l", xlab = "Observations",
         ylab = "Hotelling's T2",
         main = "Severe outliers")

  }

  abline(h = Flim, col = "red3", lty = 2, lwd = 2)

  outliers = names(which(miT2 > Flim))
  if (length(outliers) == 0) outliers = NULL

  return(list(SevereOutliers = outliers, T2 = miT2))

}

RSSplot = function(x, K, conf) {

  misScores = x$scores[,1:K,drop=FALSE]
  misLoadings = x$loadings[,1:K,drop=FALSE]
  X = x$X
  myE = X - misScores %*% t(misLoadings)
  myE[is.na(myE)] = 0
  mySCR = rowSums(myE^2)

  g = var(mySCR)/(2*mean(mySCR))
  h = (2*mean(mySCR)^2)/var(mySCR)
  chi2lim = g*qchisq(conf/100, df = h)

  if (chi2lim >= max(mySCR)) {

    plot(1:length(mySCR), mySCR, type = "l", main = "Moderate outliers",
         ylab = "Residual Sum of Squares (RSS)", xlab = "Observations",
         ylim = c(0, chi2lim*1.02))

  } else {

    plot(1:length(mySCR), mySCR, type = "l", main = "Moderate outliers",
         ylab = "Residual Sum of Squares (RSS)", xlab = "Observations")

  }

  abline(h = chi2lim, col = "red3", lty = 2, lwd = 2)

  outliers = names(which(mySCR > chi2lim))
  if (length(outliers) == 0) outliers = NULL

  return(list(ModerateOutliers = outliers, RSS = mySCR, E = myE))

}

### Contributions

contribT2 = function (X, scores, loadings, eigenval, observ, cutoff = 2) {
  # X is data matrix and must be centered (or centered and scaled if data were scaled)
  X = as.matrix(X); scores = as.matrix(scores); loadings = as.matrix(loadings)

  misScoresNorm = t(t(scores**2) / eigenval)
  misContrib = NULL
  for (oo in observ) {
    misPCs = which(as.numeric(misScoresNorm[oo,]) > cutoff)
    lacontri = sapply(misPCs, function (cc) (scores[oo,cc]/eigenval[cc])*loadings[,cc]*X[oo,])
    lacontri = rowSums((1*(sign(lacontri) == 1))*lacontri)
    misContrib = cbind(misContrib, lacontri)
  }
  colnames(misContrib) = rownames(misScoresNorm[observ,])
  return(misContrib)
}

ContriSCR = function(E, SCR) {
  # E es la matriz de residuos del modelo
  # SCR es la suma de cuadrados residual
  contribucion = NULL
  for (j in 1:length(SCR)){
    eind<-E[j,]
    signo<-sign(eind)
    contri<-(signo*(eind^2)/SCR[j])*100
    contribucion<-rbind(contribucion,contri)
  }
  rownames(contribucion) = rownames(E)
  return(contribucion)
}

# Auxiliar functions for pcaPlot ------------------------------------------

# To project new observations with missing values

project.obs.nipals = function(x, newObs, comp){

  #See which are the observations with NAs to use NIPALS instead of XP
  NArows = which(rowSums(is.na(newObs))>0)

  #Scores
  scores_new = (as.matrix(newObs) %*% x$loadings)[,comp]

  newObs_NA = newObs[NArows,,drop=FALSE]
  C = matrix(1, ncol = ncol(newObs_NA), nrow = nrow(newObs_NA) )
  C[is.na(newObs_NA)] = 0
  newObs_NA[is.na(newObs_NA)] = 0

  scores_NA = (((C * as.matrix(newObs_NA)) %*% x$loadings) / (C %*% x$loadings^2))[,comp]
  scores_new[NArows,] = scores_NA

  return(scores_new)

}

project.obs.nipalsmb = function(x, newObs, comp){

  b_names = names(x$X)

  #Scores
  scores_new = setNames(lapply(b_names, function(b) (as.matrix(newObs[[b]]) %*% x$Bloadings[[b]][,comp])/sqrt(ncol(x$X[[b]]))), b_names)
  T_composite = do.call('+',lapply(seq_along(b_names), function(b) x$Sweights[b,comp]*scores_new[[b]]))

  return(T_composite)

}

# Auxiliar functions for plsPlot ------------------------------------------

# To project new observations with missing values

project.obs.nipals.pls = function(x, newObs, comp){

  #See which are the observations with NAs to use NIPALS instead of XP
  NArows = which(rowSums(is.na(newObs))>0)

  #Scores
  scores_new = (as.matrix(newObs) %*% x$weightStar)[,comp]

  newObs_NA = newObs[NArows,,drop=FALSE]
  C = matrix(1, ncol = ncol(newObs_NA), nrow = nrow(newObs_NA) )
  C[is.na(newObs_NA)] = 0
  newObs_NA[is.na(newObs_NA)] = 0

  scores_NA = (((C * as.matrix(newObs_NA)) %*% x$weightStar) / (C %*% x$weightStar^2))[,comp]
  scores_new[NArows,] = scores_NA

  return(scores_new)

}

project.obs.nipalsmb.pls = function(x, newObs, comp){

  b_names = names(x$X)
  scores_new = matrix(0, nrow = nrow(newObs[[1]]),ncol = length(comp))

  for (a in seq_along(comp)){

    tb = setNames(lapply(b_names, function(b) as.matrix(newObs[[b]]) %*% x$Bweights[[b]][,comp[a]]),b_names)
    T_composite = do.call('+',lapply(seq_along(b_names), function(b) tb[[b]]))
    scores_new[,a] = T_composite
    newObs = setNames(lapply(b_names, function(b) newObs[[b]] - tcrossprod(T_composite, x$BloadingsX[[b]][,comp[a]])),b_names) #Deflactar
  }

  return(scores_new)

}

# Unique component

plotPLS1comp = function(x,
                        col = 'main',
                        colBy = NULL,
                        labels = TRUE,
                        labelTop = NULL,
                        title = NULL){

  value_df = data.frame(var = rownames(x$value),
                        val = as.numeric(x$value))
  value_df = value_df[order(abs(value_df$val),decreasing = T),, drop=FALSE]

  if (!is.null(colBy)) {
    if (is.character(colBy) && all(colBy %in% colnames(x$X))) {
      value_df$colBy = x$X[value_df$var, colBy]
      colByname = colBy
    } else if (length(colBy) == nrow(value_df)) {
      value_df$colBy = colBy
      colByname = deparse(substitute(colBy))
    } else {
      stop("Incorrect number of dimensions")
    }
    num = is.numeric(value_df$colBy)
  }

  if(labels) labels = value_df$var else labels = ''
  if (!is.null(labelTop)) {
    top_vars = order(abs(value_df$val), decreasing = T)[1:ceiling(nrow(value_df) * labelTop)]
    labels[-top_vars] = ''
  }
  value_df$var = factor(value_df$var, levels = value_df$var)

  ggp = ggplot(value_df, aes(x = val, y = var)) +
    geom_col(fill = 'skyblue', width = 0.7) +
    scale_y_discrete(labels = labels) +
    geom_vline(xintercept = 0, linetype = "solid", linewidth = 0.6) +
    labs(
      title = title,
      x = NULL,
      y = NULL ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.text.y = element_text(size = 6),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank())

  if(!is.null(colBy)){
    if(num){
      color_palette = if (length(col) > 1) if (length(col) == 2) c(col[2], "white", col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)

      ggp = ggp +
        geom_col(aes(fill = colBy), width = 0.7) +
        scale_fill_gradient2(
          low = color_palette[3],
          mid = color_palette[2],
          high = color_palette[1],
          midpoint = mean(range(value_df$colBy, na.rm = TRUE)),
          name = colByname )
    } else{
      value_df$colBy = factor(value_df$colBy)

      if (length(col) > 1) {
        if (length(col) != nlevels(value_df$colBy))
          stop("Provide colors for each category in colBy")
        custom_colors = setNames(col, levels(value_df$colBy))
      } else {
        n = nlevels(value_df$colBy)
        pal = colorbiostat(ifelse(n == 2, 3, n), palette = col)
        custom_colors = if (n == 2) setNames(pal[-2], levels(value_df$colBy)) else setNames(pal, levels(value_df$colBy))
      }

      ggp = ggp +
        geom_col(aes(fill = colBy), width = 0.7) +
        scale_fill_manual(values = custom_colors, name = colByname)
    }
  }
  return(ggp)
}

# Score plot --------------------------------------------------------------

# x: Object returned by pca, pls or plsda functions

scorePlot = function(x,
                     comp = NULL,
                     col = 'main',
                     colBy = NULL,
                     shape = 18,
                     shapeBy = NULL,
                     ellipses = TRUE,
                     labels = FALSE,
                     labelTop = NULL,
                     repel = TRUE,
                     newObs = NULL) {

  shapeBynew = colBynew = NULL

  if(is.null(comp) & x$ncomp!=1) comp = 1:2

  if(is.null(comp) | length(comp) == 1) {

    if (!is.null(shapeBy) | shape!=18 | ellipses | !is.null(newObs)) message('Warning: shape, shapeBy, ellipses, labelTop and newObs parameters not considered, for more complex visualizations please force the model to extract at least 2 components and consider only the results of the first component \n')
    if(is.null(comp)) comp = 1
    labels = TRUE
    labelTop = 1
    x$value = x$scores[,comp,drop=FALSE]
    title = paste0('Score Plot Comp',comp)
    ggp = plotPLS1comp(x = x, col = col, colBy = colBy[,1], labels = labels, labelTop = 1, title = title) #To Do: Revisar para que esto se pueda hacer
  } else {
    scores_df = as.data.frame(x$scores[,comp, drop=FALSE])
    colnames(scores_df) = c("x", "y")

    if(!is.null(newObs)){

      if (!inherits(newObs, "list")){
        if(!all(sapply(newObs, is.numeric))) {
          message('Warning: Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.\n')
          P = Preparing(newObs, includeFactors = T, CVfilter = -0.1, excludeNA = 0.2)
        } else {
          P = Preparing(newObs, CVfilter = -0.1, excludeNA = 1) #Evitar eliminar nearZeroVariance variables
        }
        newObs = P$x

      } else{
        b_names = names(newObs)
        P = lapply(newObs, function(y){
          if(!all(sapply(y, is.numeric))) {
            message('Warning: Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.\n')
            Preparing(y, includeFactors = T, CVfilter = -0.1, excludeNA = 0.2)
          } else {
            Preparing(y, CVfilter = -0.1, excludeNA = 1) #Evitar eliminar nearZeroVariance variables
          }
        })
        newObs = setNames(lapply(b_names, function(y) P[[y]]$x), b_names)
        blocks = rep(seq_along(newObs), times = sapply(newObs, ncol) )
        newObs = do.call(cbind, newObs)
      }

      if(length(setdiff(colnames(x$X),colnames(newObs)))!=0){
        x1 = matrix(0,nrow = nrow(newObs),ncol = length(setdiff(colnames(x$X),colnames(newObs))))
        colnames(x1) = setdiff(colnames(x$X),colnames(newObs))
        newObs = cbind(newObs,x1)
      }

      newObs = newObs[,colnames(x$X)]

      if(is.null(x$multi)){
        # Scale validation data acording to scaling parameters of training data
        newObs = sweep(newObs, 2, x$scaling$center, FUN = "-")
        newObs = sweep(newObs, 2, x$scaling$scale, FUN = "/")

        if(x$input$model == 'pca'){
          scores_new = project.obs.nipals(x, newObs, comp)
        } else{
          scores_new = project.obs.nipals.pls(x, newObs, comp)
        }
      } else{
        newObsW = sweep(newObs, 2, as.numeric(x$Xm[1,colnames(x$X)]), FUN = "-")

        design = as.data.frame(x$newdesign)
        if(all(order(rownames(design))!= order(rownames(newObs)))) rownames(design) = rownames(newObs)
        design = design[rownames(newObs),,drop=FALSE]
        colnames(design) = c('group')

        for (g in unique(design$group)){
          idx <- g == design$group
          newObsW[idx,] = sweep(newObsW[idx,,drop=FALSE],2, colMeans(newObsW[idx,,drop=FALSE]))
        }

        newObsW = sweep(newObsW, 2, x$scaling$center, FUN = "-")
        newObsW = sweep(newObsW, 2, x$scaling$scale, FUN = "/")

        if(x$input$model == 'pca'){
          scores_new = project.obs.nipals(x, newObsW, comp)
        } else{
          scores_new = project.obs.nipals.pls(x, newObsW, comp)
        }
      }

      shapeBynew = colBynew = data.frame(c(rep('modelObs',nrow(scores_df)),rep('newObs', nrow(scores_new))), fix.empty.names = F)
      colnames(scores_new) = c("x", "y")
      scores_df = rbind(scores_df, scores_new)
    }

    if(is.logical(labels)) {
      if (labels) {
        labels = rownames(scores_df)
      } else {
        labels = NULL
      }
    } else{
      # Dejar que el usuario pueda meter sus labels
      if(length(labels)!=nrow(scores_df)) return(stop('labels vector must have the same length as observations in the dataset'))
      rownames(scores_df) = labels
    }

    if(!is.null(labelTop) & !is.null(labels)){
      hip = rowSums(scores_df^2)
      top_vars =  order(hip, decreasing = T)[1:ceiling(length(hip) * labelTop)]
      labels[-top_vars] = ''
    }

    if(!is.null(colBy) || !is.null(colBynew)) {  # col by given variable or by a variable in the original dataset

      if(is.null(colBy)) colBy = colBynew
      if(!is.null(colBy)) x$X = rbind(x$X,newObs)

      if(is.character(colBy)){
        colByname = colBy
        if (colBy %in% colnames(x$X)) {
          scores_df$colBy = x$X[,colBy]
          colBy =  x$X[,colBy]
          num = TRUE
        }
        else if (length(grep(colBy, colnames(x$X)))!=0){
          mat = x$X[,grep(colBy, colnames(x$X))]
          colBy = scores_df$colBy = dummytovariable(mat, colBy)
          num = FALSE
        }
        else return(stop('Provide the name of a variable in your dataset or the values of an external variable'))

      } else{
        if(nrow(colBy)!=nrow(scores_df)) return(stop('The length of colBy variable does not match the number of samples in the dataset'))
        colByname = colnames(colBy)
        if(is.numeric(colBy[,1])){
          num = TRUE
          scores_df$colBy = colBy[,1]
        } else {
          num = FALSE
          scores_df$colBy = factor(colBy[,1])
        }
      }
    }

    if(!is.null(shapeBy) || !is.null(shapeBynew)){  # shape by given variable
      if(is.null(shapeBy)) shapeBy = shapeBynew
      if(is.character(shapeBy)){
        shapeByname = shapeBy
        if(shapeBy %in% colnames(x$X)) return(stop('The variable must be categorical'))
        if(length(grep(shapeBy, colnames(x$X)))==0) return(stop('Provide the name of a variable in your dataset or the values of an external variable'))
        mat = x$X[,grep(shapeBy, colnames(x$X))]
        shapeBy = scores_df$shapeBy = dummytovariable(mat, shapeBy)
      } else{
        if(is.numeric(shapeBy[,1]))  return(stop('The variable must be categorical'))
        if(nrow(shapeBy)!=nrow(scores_df)) return(stop('The length of shapeBy variable does not match the number of samples in the dataset'))
        shapeByname = colnames(shapeBy)
        scores_df$shapeBy = factor(shapeBy[,1])
      }
    }

    # Create the plot
    ggp = ggplot(scores_df, aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
      geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
      coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
      expand_limits(x=c(-1,1), y=c(-1,1)) +
      theme_minimal() +
      theme(legend.position = "bottom") +
      labs(title = "Score Plot",
           x = paste0('Comp', comp[1], ' (', round(x$explVar[comp[1],'percVar'],2), '%)'),
           y = paste0('Comp', comp[2], ' (', round(x$explVar[comp[2],'percVar'],2), '%)'))


    # Conditional layers based on arguments

    if (!is.null(colBy)) {
      if(num){
        color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)

        ggp = ggp +
          aes(color = colBy) +
          scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                midpoint = mean(range(colBy,na.rm = TRUE)),
                                name = colByname,
                                limits = c(min(colBy, na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
          theme(legend.position = "right") +
          geom_point(shape = shape, size = 3)

      } else{

        if (length(col)>1){
          if (length(col)!= length(unique(scores_df$colBy))) return(stop('Either provide colors for the number of categories in colBy or use the default color palette'))
          custom_colors = if (is.null(col)) setNames(col, unique(scores_df$colBy)) else col
        } else{
          num_unique = length(unique(scores_df$colBy))
          if(num_unique== 2){
            color_palette = colorbiostat(num_unique+1, palette = col)
            custom_colors = setNames(color_palette[-2], unique(scores_df$colBy))
          } else{
            color_palette = colorbiostat(num_unique, palette = col)
            custom_colors = setNames(color_palette, unique(scores_df$colBy))
          }
        }

        ggp = ggp +
          aes(color = colBy, fill = colBy) +
          scale_fill_manual(values = custom_colors, name=colByname) + scale_color_manual(values = custom_colors, name=colByname)+
          geom_point(shape = shape, size = 3)
        if(ellipses){
          ggp = ggp +
            stat_ellipse(aes(group = colBy, fill = colBy), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2)
        }
      }
    } else{
      if (col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial')) col = 'skyblue4'
      ggp = ggp + geom_point(shape = shape, size = 3, color = col)
    }

    if(!is.null(shapeBy)){
      ggp = ggp + geom_point(aes(shape = shapeBy), size = 3) +  # Default color if colBy is NULL
        scale_shape_manual(values = rev(0:18)[1:length(unique(scores_df$shapeBy))], name = shapeByname)
    }

    if (repel & !is.null(labels)) {
      ggp = ggp + ggrepel::geom_text_repel(aes(label = labels),
                                           max.overlaps = 100,
                                           box.padding = 0.25,
                                           point.padding = 0.25,
                                           segment.color = "black", show.legend = F)
    }

    if(!repel & !is.null(labels)) {
      ggp = ggp +
        geom_text(aes(label = labels), size = 3, angle = 60, hjust = 1, vjust = 1, show.legend = F)  # Add labels
    }

  }

  return(ggp)

}

scorePlotmb = function(x,
                       comp = NULL,
                       col = 'main',
                       colBy = NULL,
                       shape = 18,
                       shapeBy = NULL,
                       ellipses = TRUE,
                       labels = FALSE,
                       labelTop = NULL,
                       repel = TRUE,
                       newObs = NULL) {

  shapeBynew = colBynew = colByd = shapeByd = newObsb = NULL
  b_names = names(x$X)

  if(is.null(comp) & x$ncomp!=1) comp = 1:2

  if(is.null(comp) | length(comp) == 1) {
    if (!is.null(shapeBy) | shape!=18 | ellipses | !is.null(newObs)) message('Warning: shape, shapeBy, ellipses, labelTop and newObs parameters not considered, for more complex visualizations please force the model to extract at least 2 components and consider only the results of the first component \n')
    if(is.null(comp)) comp = 1
    for (i in 1:length(x$X)){
      x$value = x$Bscores[[i]][,comp,drop=FALSE]
      title = paste0("Score Plot for ", b_names[i], " block Comp", comp)
      ggp = plotPLS1comp(x = x, col = col, colBy = colBy[,1], labels = labels, labelTop = 1, title = title)
      print(ggp)
    }
    x$value = x$Sscores[,comp,drop=FALSE]
    title = paste0('Score Plot of super scores Comp', comp)
    ggp = plotPLS1comp(x = x, col = col, colBy = colBy[,1], labels = labels, labelTop = 1, title = title)
  } else {
    if (!is.null(newObs)){

      newObs = setNames(lapply(seq_along(newObs), function(i){
        y = newObs[[i]]
        if(!all(sapply(y, is.numeric))) {
          message('Warning: Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.\n')
          P = Preparing(y, includeFactors = T, CVfilter = -0.01, excludeNA = 0.2)
        } else {
          P = Preparing(y, CVfilter = -0.00001, excludeNA = 1) #Evitar nearZeroVariance variables pero no aplicar ningun filtro extra
        }
        y = P$x

        if(length(setdiff(colnames(x$X[[i]]),colnames(y)))!=0){
          x1 = matrix(0,nrow = nrow(y),ncol = length(setdiff(colnames(x$X[[i]]),colnames(y))))
          colnames(x1) = setdiff(colnames(x$X[[i]]),colnames(y))
          y = cbind(y,x1)
        }

        y = y[,colnames(x$X[[i]])]
        if(x$input$model=='pca'){ #TO DO: Mirar si combiamos para que la estructura de los parametros de escalado se guardan igual en PCA y PLS
          y = sweep(y, 2, x$scaling[[i]]$center, FUN = "-")
          y = sweep(y, 2, x$scaling[[i]]$scale, FUN = "/")
        }else{
          y = sweep(y, 2, x$scaling$center[[i]], FUN = "-")
          y = sweep(y, 2, x$scaling$scale[[i]], FUN = "/")
        }

        return(y)
      }), b_names)
    }

    for (i in 1:length(x$X)){

      scores_df = as.data.frame(x$Bscores[[i]][,comp])
      colnames(scores_df) = c("x", "y")

      if(!is.null(newObs)){

        newObsb = newObs[[i]]

        if(x$input$model == 'pca'){
          x$loadings = x$Bloadings[[i]]
          scores_new = project.obs.nipals(x, newObsb, comp)
        } else{
          x$weightStar = x$Bweights[[i]] # TO DO: Mirar si esto es necesario
          scores_new = project.obs.nipals.pls(x, newObsb, comp)
        }
        shapeBynew = colBynew = data.frame(c(rep('modelObs',nrow(scores_df)),rep('newObs', nrow(scores_new))), fix.empty.names = F)
        colnames(scores_new) = c("x", "y")
        scores_df = rbind(scores_df, scores_new)
      }

      if(is.logical(labels)) {
        if (labels) {
          labels = rownames(scores_df)
        } else {
          labels = NULL
        }
      } else{
        # Dejar que el usuario pueda meter sus labels
        if(length(labels)!=nrow(scores_df)) return(stop('labels vector must have the same length as observations in the dataset'))
        rownames(scores_df) = labels
      }
      if(!is.null(labelTop) & !is.null(labels)){
        hip = rowSums(scores_df^2)
        top_vars =  order(hip, decreasing = T)[1:ceiling(length(hip) * labelTop)]
        labels[-top_vars] = ''
      }

      if(!is.null(colBy) || !is.null(colBynew)) {  # col by given variable or by a variable in the original dataset

        if(is.null(colBy)) colBy = colBynew
        if(!is.null(colBy)) x$X[[i]] = rbind(x$X[[i]],newObsb)

        if(is.character(colBy)){
          if(!is.null(colBy) && !is.null(newObs)) return(stop('In MBPCA it is not possible to use colBy with newObsersations'))
          conc = do.call(cbind, x$X)
          colByname = colBy
          if (colBy %in% colnames(conc)) {
            scores_df$colBy = conc[,colBy]
            colBy =  conc[,colBy]
            num = TRUE
          }
          else if (length(grep(colBy, colnames(conc)))!=0){
            mat = conc[,grep(colBy, colnames(conc))]
            colBy = scores_df$colBy = dummytovariable(mat, colBy)
            num = FALSE
          }
          else return(stop('Provide the name of a variable in your dataset or the values of an external variable'))

        } else{
          colByd = T
          if(nrow(colBy)!=nrow(scores_df)) return(stop('The length of colBy variable does not match the number of samples in the dataset'))
          colByname = colnames(colBy)
          if(is.numeric(colBy[,1])){
            num = TRUE
            scores_df$colBy = colBy[,1]
          } else {
            num = FALSE
            scores_df$colBy = factor(colBy[,1])
          }
        }
      }

      if(!is.null(shapeBy) || !is.null(shapeBynew)){  # shape by given variable
        if(is.null(shapeBy)) shapeBy = shapeBynew
        if(is.character(shapeBy)){
          conc = do.call(cbind, x$X)
          shapeByname = shapeBy
          if(shapeBy %in% colnames(conc)) return(stop('The variable must be categorical'))
          if(length(grep(shapeBy, colnames(conc)))==0) return(stop('Provide the name of a variable in your dataset or the values of an external variable'))
          mat = conc[,grep(shapeBy, colnames(conc))]
          shapeBy = scores_df$shapeBy = dummytovariable(mat, shapeBy)
        } else{
          shapeByd = T
          if(is.numeric(shapeBy[,1]))  return(stop('The variable must be categorical'))
          if(nrow(shapeBy)!=nrow(scores_df)) return(stop('The length of shapeBy variable does not match the number of samples in the dataset'))
          shapeByname = colnames(shapeBy)
          scores_df$shapeBy = factor(shapeBy[,1])
        }
      }

      # Create the plot
      ggp = ggplot(scores_df, aes(x = x, y = y)) +
        geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
        geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
        coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
        expand_limits(x=c(-1,1), y=c(-1,1)) +
        theme_minimal() +
        theme(legend.position = "bottom") +
        labs(title = paste0("Score Plot for ", b_names[i], " block"),
             x = paste0('Comp', comp[1], ' (', round(x$BexplVar[[i]][comp[1],'percVar'],2), '%)'),
             y = paste0('Comp', comp[2], ' (', round(x$BexplVar[[i]][comp[2],'percVar'],2), '%)'))


      # Conditional layers based on arguments

      if (!is.null(colBy)) {
        if(num){
          color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)

          ggp = ggp +
            aes(color = colBy) +
            scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                  midpoint = mean(range(colBy,na.rm = TRUE)),
                                  name = colByname,
                                  limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                  breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
            theme(legend.position = "right") +
            geom_point(shape = shape, size = 3)

        } else{

          if (length(col)>1){
            if (length(col)!= length(unique(scores_df$colBy))) return(stop('Either provide colors for the number of categories in colBy or use the default color palette'))
            custom_colors = if (is.null(col)) setNames(col, unique(scores_df$colBy)) else col
          } else{
            num_unique = length(unique(scores_df$colBy))
            if(num_unique== 2){
              color_palette = colorbiostat(num_unique+1, palette = col)
              custom_colors = setNames(color_palette[-2], unique(scores_df$colBy))
            } else{
              color_palette = colorbiostat(num_unique, palette = col)
              custom_colors = setNames(color_palette, unique(scores_df$colBy))
            }
          }

          ggp = ggp +
            aes(color = colBy, fill = colBy) +
            scale_fill_manual(values = custom_colors, name=colByname) + scale_color_manual(values = custom_colors, name=colByname)+
            geom_point(shape = shape, size = 3)
          if(ellipses){
            ggp = ggp +
              stat_ellipse(aes(group = colBy, fill = colBy), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2)
          }
        }
        if(is.null(colByd)){
          colBy = colByname
          if(colBy=='') colBy = NULL
        }
      } else{
        if (col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial')) col = 'skyblue4'
        ggp = ggp + geom_point(shape = shape, size = 3, color = col)
      }

      if(!is.null(shapeBy)){
        ggp = ggp + geom_point(aes(shape = shapeBy), size = 3) +  # Default color if colBy is NULL
          scale_shape_manual(values = rev(0:18)[1:length(unique(scores_df$shapeBy))], name = shapeByname)
        if(is.null(shapeByd)){
          shapeBy = shapeByname
          if(shapeBy=='') shapeBy = NULL
        }
      }

      if (repel & !is.null(labels)) {
        ggp = ggp + ggrepel::geom_text_repel(aes(label = labels),
                                             max.overlaps = 100,
                                             box.padding = 0.25,
                                             point.padding = 0.25,
                                             segment.color = "black", show.legend = F)
      }

      if(!repel & !is.null(labels)) {
        ggp = ggp +
          geom_text(aes(label = labels), size = 3, angle = 60, hjust = 1, vjust = 1, show.legend = F)  # Add labels
      }

      print(ggp)
      if(is.null(labels)) labels = FALSE
    }

    # Una vez que se han presentado los resultados a nivel de bloque hay que presentar los resultados globales.

    scores_df = as.data.frame(x$Sscores[,comp])
    colnames(scores_df) = c("x", "y")

    if(!is.null(newObs)){
      if(any(unlist(lapply(x$X, is.na)))){
        return(stop('NAs are not allowed in new observations to plot super scores. Consider using PCA with block-scaling rather than MBPCA.'))
      } else{
        if(x$input$model=='pca'){
          scores_new = project.obs.nipalsmb(x, newObs, comp)
        }else{
          scores_new = project.obs.nipalsmb.pls(x, newObs, comp)
        }

      }
      shapeBynew = colBynew = data.frame(c(rep('modelObs',nrow(scores_df)),rep('newObs', nrow(scores_new))), fix.empty.names = F)
      colnames(scores_new) = c("x", "y")
      scores_df = rbind(scores_df, scores_new)
    }

    if(is.logical(labels)) {
      if (labels) {
        labels = rownames(scores_df)
      } else {
        labels = NULL
      }
    } else{
      # Dejar que el usuario pueda meter sus labels
      if(length(labels)!=nrow(scores_df)) return(stop('labels vector must have the same length as observations in the dataset'))
      rownames(scores_df) = labels
    }
    if(!is.null(labelTop) & !is.null(labels)){
      hip = rowSums(scores_df^2)
      top_vars =  order(hip, decreasing = T)[1:ceiling(length(hip) * labelTop)]
      labels[-top_vars] = ''
    }

    if(!is.null(colBy) || !is.null(colBynew)) {  # col by given variable or by a variable in the original dataset

      if(is.null(colBy)) colBy = colBynew

      if(is.character(colBy)){
        colByname = colBy
        conc = do.call(cbind, x$X)
        if (colBy %in% colnames(conc)) {
          scores_df$colBy = conc[,colBy]
          colBy =  conc[,colBy]
          num = TRUE
        }
        else if (length(grep(colBy, colnames(conc)))!=0){
          mat = conc[,grep(colBy, colnames(conc))]
          colBy = scores_df$colBy = dummytovariable(mat, colBy)
          num = FALSE
        }
        else return(stop('Provide the name of a variable in your dataset or the values of an external variable'))

      } else{
        if(nrow(colBy)!=nrow(scores_df)) return(stop('The length of colBy variable does not match the number of samples in the dataset'))
        colByname = colnames(colBy)
        if(is.numeric(colBy[,1])){
          num = TRUE
          scores_df$colBy = colBy[,1]
        } else {
          num = FALSE
          scores_df$colBy = factor(colBy[,1])
        }
      }
    }

    if(!is.null(shapeBy) || !is.null(shapeBynew)){  # shape by given variable
      if(is.null(shapeBy)) shapeBy = shapeBynew
      if(is.character(shapeBy)){
        shapeByname = shapeBy
        conc = do.call(cbind, x$X)
        if(shapeBy %in% colnames(conc)) return(stop('The variable must be categorical'))
        if(length(grep(shapeBy, colnames(conc)))==0) return(stop('Provide the name of a variable in your dataset or the values of an external variable'))
        mat = conc[,grep(shapeBy, colnames(conc))]
        shapeBy = scores_df$shapeBy = dummytovariable(mat, shapeBy)
      } else{
        if(is.numeric(shapeBy[,1]))  return(stop('The variable must be categorical'))
        if(nrow(shapeBy)!=nrow(scores_df)) return(stop('The length of shapeBy variable does not match the number of samples in the dataset'))
        shapeByname = colnames(shapeBy)
        scores_df$shapeBy = factor(shapeBy[,1])
      }
    }

    # Create the plot
    ggp = ggplot(scores_df, aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
      geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
      coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
      expand_limits(x=c(-1,1), y=c(-1,1)) +
      theme_minimal() +
      theme(legend.position = "bottom") +
      labs(title = "Score Plot of super scores",
           x = paste0('Comp', comp[1], ' (', round(x$explVar[comp[1],'percVar'],2), '%)'),
           y = paste0('Comp', comp[2], ' (', round(x$explVar[comp[2],'percVar'],2), '%)'))


    # Conditional layers based on arguments

    if (!is.null(colBy)) {
      if(num){
        color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)

        ggp = ggp +
          aes(color = colBy) +
          scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                midpoint = mean(range(colBy,na.rm = TRUE)),
                                name = colByname,
                                limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
          theme(legend.position = "right") +
          geom_point(shape = shape, size = 3)

      } else{

        if (length(col)>1){
          if (length(col)!= length(unique(scores_df$colBy))) return(stop('Either provide colors for the number of categories in colBy or use the default color palette'))
          custom_colors = if (is.null(col)) setNames(col, unique(scores_df$colBy)) else col
        } else{
          num_unique = length(unique(scores_df$colBy))
          if(num_unique== 2){
            color_palette = colorbiostat(num_unique+1, palette = col)
            custom_colors = setNames(color_palette[-2], unique(scores_df$colBy))
          } else{
            color_palette = colorbiostat(num_unique, palette = col)
            custom_colors = setNames(color_palette, unique(scores_df$colBy))
          }
        }

        ggp = ggp +
          aes(color = colBy, fill = colBy) +
          scale_fill_manual(values = custom_colors, name=colByname) + scale_color_manual(values = custom_colors, name=colByname)+
          geom_point(shape = shape, size = 3)
        if(ellipses){
          ggp = ggp +
            stat_ellipse(aes(group = colBy, fill = colBy), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2)
        }
      }
    } else{
      if (col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial')) col = 'skyblue4'
      ggp = ggp + geom_point(shape = shape, size = 3, color = col)
    }

    if(!is.null(shapeBy)){
      ggp = ggp + geom_point(aes(shape = shapeBy), size = 3) +  # Default color if colBy is NULL
        scale_shape_manual(values = rev(0:18)[1:length(unique(scores_df$shapeBy))], name = shapeByname)
    }

    if (repel & !is.null(labels)) {
      ggp = ggp + ggrepel::geom_text_repel(aes(label = labels),
                                           max.overlaps = 100,
                                           box.padding = 0.25,
                                           point.padding = 0.25,
                                           segment.color = "black", show.legend = F)
    }

    if(!repel & !is.null(labels)) {
      ggp = ggp +
        geom_text(aes(label = labels), size = 3, angle = 60, hjust = 1, vjust = 1, show.legend = F)  # Add labels
    }

    print(ggp)
  }
  return(NULL)
}

# Loading plot ------------------------------------------------------------

# x: Object returned by pca, pls or plsda functions

loadingPlot = function(x,
                       comp = NULL,
                       col = 'main',
                       colBy = NULL,
                       shape = c('arrow', 'point')[1],
                       selVars = NULL,
                       labels = TRUE,
                       labelTop = NULL,
                       repel = TRUE,
                       newObs = NULL) {

  if(is.null(comp) & x$ncomp!=1) comp = 1:2

  if(is.null(comp) | length(comp) == 1) {

    if (!is.null(selVars) | shape!=18 | !is.null(newObs)) message('Warning: shape, selVars and newObs parameters not considered, for more complex visualizations please force the model to extract at least 2 components and consider only the results of the first component \n')
    if(is.null(comp)) comp = 1
    x$value = x$loadings[,comp,drop=FALSE]
    title = paste0('Loading Plot Comp', comp)
    ggp = plotPLS1comp(x = x, col = col, colBy = colBy[,1], labels = labels, labelTop = labelTop, title = title)
  } else {
    load_df = as.data.frame(x$loadings[,comp,drop=FALSE])
    colnames(load_df) = c("x", "y")

    if(!is.null(newObs)){
      if(!all(sapply(newObs, is.numeric))) return(stop('Categorical variables detected on newObs consider using Preparing function before including them'))

      xMean = apply(newObs, 2, function(col) mean(col, na.rm = TRUE))

      if (x$input$scalingType == 'center'){
        xSd = rep(1, times = ncol(newObs))
      } else if (x$input$scalingType == 'none'){
        xMean = rep(0, ncol(newObs))
        xSd = rep(1, times = ncol(newObs))
      } else if (x$input$scalingType=='pareto'){
        xSd = apply(newObs, 2, function(col) sqrt(sd(col, na.rm = TRUE)))
      } else{
        xSd = apply(newObs, 2, function(col) sd(col, na.rm = TRUE))
      }

      newObs = scale(newObs, center = xMean, scale = xSd)

      if(x$input$scalingType == 'softBlock') newObs = newObs/ (ncol(newObs)^0.25)
      if(x$input$scalingType == 'hardBlock') newObs = newObs/ sqrt(ncol(newObs))

      load_new = t(apply(newObs,2, function(y) cor(y, x$scores)))[,comp,drop=F]
      eig = x$explVar[,'eigenVal'][comp]
      colnames(load_new) = c("x", "y")
      load_new = sweep(load_new[, c("x", "y"),drop=F], 2, sqrt(eig), FUN = "/")
      colBy = factor(c(rep('modelVars',nrow(load_df)),rep('newVars', nrow(load_new))))
      load_df = rbind(load_df, load_new)
      load_df$colBy = colBy
      num = F
      colByname = ''
    }

    if(labels) labels = rownames(load_df) else labels = ''

    if(!is.null(selVars) & is.null(colBy)) colBy = 'contrib'
    if(!is.null(labelTop) & is.null(colBy)) colBy = 'contrib'

    if(!is.null(colBy)){
      if(is.character(colBy)){
        num = T
        if(colBy == 'contrib'){
          load_df$colBy = rowSums(load_df^2)
          colBy = load_df$colBy
          colByname = 'contrib'
        } else if(colBy == 'cos2'){
          eig = x$explVar[,'eigenVal'][comp]
          load_df$colBy = rowSums(sweep(load_df[, c("x", "y")], 2, sqrt(eig), FUN = "*")^2)
          colBy = load_df$colBy
          colByname = 'cos2'
        }
        if(!is.null(selVars)){
          top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * selVars)]
          load_df = load_df[top_vars,,drop=FALSE]
          labels = labels[top_vars]
        }
        if (!is.null(labelTop)) {
          top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * labelTop)]
          labels[-top_vars] = ''
        }
      }
    }

    # Create the plot
    ggp = ggplot(load_df, aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
      geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
      coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
      expand_limits(x=c(-1,1), y=c(-1,1)) +
      theme_minimal() +
      theme(legend.position = "bottom") +
      labs(title = "Loading Plot",
           x = paste0('Comp', comp[1], ' (', round(x$explVar[comp[1],'percVar'],2), '%)'),
           y = paste0('Comp', comp[2], ' (', round(x$explVar[comp[2],'percVar'],2), '%)'))

    if(shape == 'arrow'){
      ggp = ggp + geom_segment(aes(x = 0, y = 0, xend = x, yend = y),
                               arrow = arrow(length = unit(0.2, "cm")))
    } else{
      ggp = ggp + geom_point(shape = 18, size = 3)
    }

    if (repel) {
      ggp = ggp + ggrepel::geom_text_repel(aes(label = labels),
                                           max.overlaps = 100,
                                           box.padding = 0.25,
                                           point.padding = 0.25,
                                           segment.color = "black", show.legend = F)
    } else {
      ggp = ggp + geom_text(aes(label = labels),
                            vjust = -0.5, hjust = 0.5, show.legend = F)
    }

    if(!is.null(colBy)){
      if(num){
        color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
        ggp = ggp +
          aes(color = colBy) +
          scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                midpoint = mean(range(colBy,na.rm = TRUE)),
                                name = colByname,
                                limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
          theme(legend.position = "right")
      } else{
        if (length(col)>1){
          if (length(col)!= 2) return(stop('Either provide two colors or use the default color palette'))
          custom_colors = setNames(col, unique(load_df$colBy))
        } else{
          color_palette = colorbiostat(3, palette = col)
          custom_colors = setNames(color_palette[-2], unique(load_df$colBy))
        }
        ggp = ggp +
          aes(color = colBy, fill = colBy) +
          scale_fill_manual(values = custom_colors, name=colByname) + scale_color_manual(values = custom_colors, name=colByname)
      }
    }
  }

  return(ggp)
}


loadingPlotmb = function(x,
                         comp = NULL,
                         col = 'main',
                         colBy = NULL,
                         shape = c('arrow', 'point')[1],
                         selVars = NULL,
                         labels = TRUE,
                         labelTop = NULL,
                         repel = TRUE) {
  b_names = names(x$X)

  if(is.null(comp) & x$ncomp!=1) comp = 1:2

  if(is.null(comp) | length(comp) == 1) {

    if (shape!=18 | !is.null(selVars)) message('Warning: shape and selVars parameters not considered, for more complex visualizations please force the model to extract at least 2 components and consider only the results of the first component \n')
    if(is.null(comp)) comp = 1

    for (i in 1:length(x$X)){
      x$value = x$Bloadings[[i]][,comp,drop=FALSE]
      title = paste0("Loading Plot for ", b_names[i], " block Comp", comp)
      ggp = plotPLS1comp(x = x, col = col, colBy = colBy[,1], labels = labels, labelTop = labelTop, title = title)
      print(ggp)
    }

  } else {
    for (i in 1:length(x$X)) {

      load_df = as.data.frame(x$Bloadings[[i]][,comp])
      colnames(load_df) = c("x", "y")

      if(labels) labels = rownames(load_df) else labels = ''

      if(!is.null(selVars) & is.null(colBy)) colBy = 'contrib'
      if(!is.null(labelTop) & is.null(colBy)) colBy = 'contrib'

      if(!is.null(colBy)){
        if(is.character(colBy)){
          num = T
          if(colBy == 'contrib'){
            load_df$colBy = rowSums(load_df^2)
            colBy = load_df$colBy
            colByname = 'contrib'
          } else if(colBy == 'cos2'){
            return(stop('cos2 is not available for MBPCA. Please consider using contrib instead to color variables by importance.'))
          }
          if(!is.null(selVars)){
            top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * selVars)]
            load_df = load_df[top_vars,,drop=FALSE]
            labels = labels[top_vars]
          }
          if (!is.null(labelTop)) {
            top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * labelTop)]
            labels[-top_vars] = ''
          }
        }
      }

      # Create the plot
      ggp = ggplot(load_df, aes(x = x, y = y)) +
        geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
        geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
        coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
        expand_limits(x=c(-1,1), y=c(-1,1)) +
        theme_minimal() +
        theme(legend.position = "bottom") +
        labs(title = paste0("Loading Plot for ", b_names[i], " block"),
             x = paste0('Comp', comp[1], ' (', round(x$BexplVar[[i]][comp[1],'percVar'],2), '%)'),
             y = paste0('Comp', comp[2], ' (', round(x$BexplVar[[i]][comp[2],'percVar'],2), '%)'))

      if(shape == 'arrow'){
        ggp = ggp + geom_segment(aes(x = 0, y = 0, xend = x, yend = y),
                                 arrow = arrow(length = unit(0.2, "cm")))
      } else{
        ggp = ggp + geom_point(shape = 18, size = 3)
      }

      if (repel) {
        ggp = ggp + ggrepel::geom_text_repel(aes(label = labels),
                                             max.overlaps = 100,
                                             box.padding = 0.25,
                                             point.padding = 0.25,
                                             segment.color = "black", show.legend = F)
      } else {
        ggp = ggp + geom_text(aes(label = labels),
                              vjust = -0.5, hjust = 0.5, show.legend = F)
      }

      if(!is.null(colBy)){
        if(num){
          color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
          ggp = ggp +
            aes(color = colBy) +
            scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                  midpoint = mean(range(colBy,na.rm = TRUE)),
                                  name = colByname,
                                  limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                  breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
            theme(legend.position = "right")
        } else{
          if (length(col)>1){
            if (length(col)!= 2) return(stop('Either provide two colors or use the default color palette'))
            custom_colors = setNames(col, unique(load_df$colBy))
          } else{
            color_palette = colorbiostat(3, palette = col)
            custom_colors = setNames(color_palette[-2], unique(load_df$colBy))
          }
          ggp = ggp +
            aes(color = colBy, fill = colBy) +
            scale_fill_manual(values = custom_colors, name=colByname) + scale_color_manual(values = custom_colors, name=colByname)
        }
        colBy = colByname
      }
      print(ggp)
      labels= if(all(labels==''))  F else T

    }

    if (x$input$algo == 'mbpca'){
      load_df = as.data.frame(x$Sweights[,comp])
      colnames(load_df) = c("x", "y")

      if(labels) labels = rownames(load_df) else labels = ''
      if(!is.null(selVars) & is.null(colBy)) colBy = 'contrib'
      if(!is.null(labelTop) & is.null(colBy)) colBy = 'contrib'

      if(!is.null(colBy)){
        if(is.character(colBy)){
          num = T
          if(colBy == 'contrib'){
            load_df$colBy = rowSums(load_df^2)
            colBy = load_df$colBy
            colByname = 'contrib'
          } else if(colBy == 'cos2'){
            return(stop('cos2 is not available for MBPCA. Please consider using contrib instead to color variables by importance.'))
          }
          if(!is.null(selVars)){
            top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * selVars)]
            load_df = load_df[top_vars,,drop=FALSE]
            labels = labels[top_vars]
          }
          if (!is.null(labelTop)) {
            top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * labelTop)]
            labels[-top_vars] = ''
          }
        }
      }

      # Create the plot
      ggp = ggplot(load_df, aes(x = x, y = y)) +
        geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
        geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
        coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
        expand_limits(x=c(-1,1), y=c(-1,1)) +
        theme_minimal() +
        theme(legend.position = "bottom") +
        labs(title = "Loading Plot of super loadings",
             x = paste0('Comp', comp[1], ' (', round(x$explVar[comp[1],'percVar'],2), '%)'),
             y = paste0('Comp', comp[2], ' (', round(x$explVar[comp[2],'percVar'],2), '%)'))

      if(shape == 'arrow'){
        ggp = ggp + geom_segment(aes(x = 0, y = 0, xend = x, yend = y),
                                 arrow = arrow(length = unit(0.2, "cm")))
      } else{
        ggp = ggp + geom_point(shape = 18, size = 3)
      }

      if (repel) {
        ggp = ggp + ggrepel::geom_text_repel(aes(label = labels),
                                             max.overlaps = 100,
                                             box.padding = 0.25,
                                             point.padding = 0.25,
                                             segment.color = "black", show.legend = F)
      } else {
        ggp = ggp + geom_text(aes(label = labels),
                              vjust = -0.5, hjust = 0.5, show.legend = F)
      }

      if(!is.null(colBy)){
        if(num){
          color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
          ggp = ggp +
            aes(color = colBy) +
            scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                  midpoint = mean(range(colBy,na.rm = TRUE)),
                                  name = colByname,
                                  limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                  breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
            theme(legend.position = "right")
        } else{
          if (length(col)>1){
            if (length(col)!= 2) return(stop('Either provide two colors or use the default color palette'))
            custom_colors = setNames(col, unique(load_df$colBy))
          } else{
            color_palette = colorbiostat(3, palette = col)
            custom_colors = setNames(color_palette[-2], unique(load_df$colBy))
          }
          ggp = ggp +
            aes(color = colBy, fill = colBy) +
            scale_fill_manual(values = custom_colors, name=colByname) + scale_color_manual(values = custom_colors, name=colByname)
        }
      }
      print(ggp)
      return(NULL)
    }
  }
}

# Weights plot ------------------------------------------------------------

# x: Object returned by pls or plsda functions


weightsPlot = function(x,
                       comp = NULL,
                       col = 'main',
                       colBy = NULL,
                       shape = c('arrow', 'point')[1],
                       selVars = NULL,
                       labels = TRUE,
                       labelTop = NULL,
                       repel = TRUE,
                       newObs = NULL) {

  if(is.null(comp) & x$ncomp!=1) comp = 1:2

  if(is.null(comp) | length(comp) == 1) {

    if (!is.null(selVars) | shape!=18  | !is.null(newObs)) message('Warning: shape, selVars and newObs parameters not considered, for more complex visualizations please force the model to extract at least 2 components and consider only the results of the first component \n')
    if(is.null(comp)) comp = 1
    loadingsX = x$weightStar[,comp,drop=FALSE]
    loadingsY = x$loadingsY[,comp,drop=FALSE]
    x$value = rbind(loadingsX, loadingsY)
    title = paste0('Weights Plot w*c Comp', comp)
    colBy = c(rep('X',nrow(loadingsX)), rep('Y',nrow(loadingsY)))
    ggp = plotPLS1comp(x = x, col = col, colBy = colBy, labels = labels, labelTop = labelTop, title = title)
  } else {
    load_df = as.data.frame(x$weightStar[,comp,drop=FALSE])
    colnames(load_df) = c("x", "y")

    if(is.null(colBy)){
      load_df$type = 'X'
      load_dfY = as.data.frame(x$loadingsY[,comp,drop=FALSE])
      colnames(load_dfY) = c("x", "y")
      load_dfY$type = 'Y'
      #Normalizar
      load_dfY[, c("x", "y")] = sweep(load_dfY[, c("x", "y")], 1, apply(load_dfY[, c("x", "y")], 1, function(row) sqrt(sum(row^2))), FUN = "/")

      load_df = rbind(load_df, load_dfY)
    }

    if(!is.null(newObs)){
      if(!all(sapply(newObs, is.numeric))) return(stop('Categorical variables detected on newObs consider using Preparing function before including them'))

      xMean = apply(newObs, 2, function(col) mean(col, na.rm = TRUE))

      if (x$input$scalingType == 'center'){
        xSd = rep(1, times = ncol(newObs))
      } else if (x$input$scalingType == 'none'){
        xMean = rep(0, ncol(newObs))
        xSd = rep(1, times = ncol(newObs))
      } else if (x$input$scalingType=='pareto'){
        xSd = apply(newObs, 2, function(col) sqrt(sd(col, na.rm = TRUE)))
      } else{
        xSd = apply(newObs, 2, function(col) sd(col, na.rm = TRUE))
      }

      newObs = scale(newObs, center = xMean, scale = xSd)

      if(x$input$scalingType == 'softBlock') newObs = newObs/ (ncol(newObs)^0.25)
      if(x$input$scalingType == 'hardBlock') newObs = newObs/ sqrt(ncol(newObs))

      load_new = t(apply(newObs,2, function(y) cor(y, x$scoresX)))[,comp,drop=F]
      eig = x$explVar[,'eigenVal'][comp]
      colnames(load_new) = c("x", "y")
      load_new = sweep(load_new[, c("x", "y"),drop=F], 2, sqrt(eig), FUN = "/")
      colBy = factor(c(rep('modelVars',nrow(load_df)),rep('newVars', nrow(load_new))))
      load_df = rbind(load_df, load_new)
      load_df$colBy = colBy
      num = F
      colByname = ''
    }

    if(labels) labels = rownames(load_df) else labels = ''
    if(!is.null(selVars) & is.null(colBy)) colBy = 'contrib'
    if(!is.null(labelTop) & is.null(colBy)) colBy = 'contrib'

    if(!is.null(colBy)){
      if(is.character(colBy)){
        num = T
        if(colBy == 'contrib'){
          load_df$colBy = rowSums(load_df[, c("x", "y")]^2)
          colBy = load_df$colBy
          colByname = 'contrib'
        } else if(colBy == 'cos2'){
          eig = x$explVar[,'eigenVal'][comp]
          load_df$colBy = rowSums(sweep(load_df[, c("x", "y")], 2, sqrt(eig), FUN = "*")^2)
          colBy = load_df$colBy
          colByname = 'cos2'
        }
        if(!is.null(selVars)){
          top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * selVars)]
          load_df = load_df[top_vars,,drop=FALSE]
          labels = labels[top_vars]
        }
        if (!is.null(labelTop)) {
          top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * labelTop)]
          labels[-top_vars] = ''
        }
      }
    } else{
      colBy = load_df$type
      load_df$colBy = colBy
      num = F
      colByname = ''
    }

    # Create the plot
    ggp = ggplot(load_df, aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
      geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
      coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
      expand_limits(x=c(-1,1), y=c(-1,1)) +
      theme_minimal() +
      theme(legend.position = "bottom") +
      labs(title = "Weights Plot w*c",
           x = paste0('Comp', comp[1], ' (', round(x$explVar[comp[1],'percVar'],2), '%)'),
           y = paste0('Comp', comp[2], ' (', round(x$explVar[comp[2],'percVar'],2), '%)'))

    if(!is.null(load_df$type)){
      colBy = load_df$type
      load_df$colBy = colBy
      num = F
      colByname = ''
    }

    if(shape == 'arrow'){
      ggp = ggp + geom_segment(aes(x = 0, y = 0, xend = x, yend = y, color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]),
                               arrow = arrow(length = unit(0.2, "cm")))
    } else{
      ggp = ggp + geom_point(aes(color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]),shape = 18, size = 3)
    }

    if (repel) {
      ggp = ggp + ggrepel::geom_text_repel(aes(label = labels, color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]),
                                           max.overlaps = 100,
                                           box.padding = 0.25,
                                           point.padding = 0.25,
                                           segment.color = "black", show.legend = F)
    } else {
      ggp = ggp + geom_text(aes(label = labels, color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]),
                            vjust = -0.5, hjust = 0.5, show.legend = F)
    }

    if(!is.null(colBy)){

      if(num){
        color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
        ggp = ggp +
          aes(color = colBy) +
          scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                midpoint = mean(range(colBy,na.rm = TRUE)),
                                name = colByname,
                                limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
          theme(legend.position = "right")
      } else{
        if (length(col)>1){
          if (length(col)!= 2) return(stop('Either provide two colors or use the default color palette'))
          custom_colors = setNames(col, unique(load_df$colBy))
        } else{
          color_palette = colorbiostat(3, palette = col)
          custom_colors = setNames(color_palette[-2], unique(load_df$colBy))
        }
        ggp = ggp +
          aes(color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]], fill = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]) +
          scale_fill_manual(values = custom_colors, name=colByname) + scale_color_manual(values = custom_colors, name=colByname)
      }
    }
  }

  return(ggp)
}

weightsPlotmb = function(x,
                         comp = NULL,
                         col = 'main',
                         colBy = NULL,
                         shape = c('arrow', 'point')[1],
                         selVars = NULL,
                         labels = TRUE,
                         labelTop = NULL,
                         repel = TRUE) {

  b_names = names(x$X)
  if(is.null(comp) & x$ncomp!=1) comp = 1:2

  if(is.null(comp) | length(comp) == 1) {

    if (shape!=18 | !is.null(selVars) | !is.null(newObs)) message('Warning: shape, selVars and newObs parameters not considered, for more complex visualizations please force the model to extract at least 2 components and consider only the results of the first component \n')
    if(is.null(comp)) comp = 1

    for (i in 1:length(x$X)){
      loadingsX = x$Bweights[[i]][,comp,drop=FALSE]
      loadingsY = x$loadingsY[,comp,drop=FALSE]
      x$value = rbind(loadingsX, loadingsY)
      title = paste0("Weights Plot w*c for ", b_names[i], " block Comp", comp)
      colBy = c(rep('X',nrow(loadingsX)), rep('Y',nrow(loadingsY)))
      ggp = plotPLS1comp(x = x, col = col, colBy = colBy, labels = labels, labelTop = labelTop, title = title)
      print(ggp)
    }

    loadingsX = x$Sweights[,comp,drop=FALSE]
    loadingsY = x$loadingsY[,comp,drop=FALSE]
    x$value = rbind(loadingsX, loadingsY)
    title = paste0('Weights Plot w*c of block weights Comp',comp)
    ggp = plotPLS1comp(x = x, col = col, colBy = colBy, labels = labels, labelTop = labelTop, title = title)
    print(ggp)

  } else {
    colByc = colBy

    for (i in 1:length(x$X)) {

      load_df = as.data.frame(x$Bweights[[i]][,comp])
      colnames(load_df) = c("x", "y")

      if(is.null(colBy)){
        load_df$type = 'X'
        load_dfY = as.data.frame(x$loadingsY[,comp,drop=FALSE])
        colnames(load_dfY) = c("x", "y")
        load_dfY$type = 'Y'
        #Normalizar
        load_dfY[, c("x", "y")] = sweep(load_dfY[, c("x", "y")], 1, apply(load_dfY[, c("x", "y")], 1, function(row) sqrt(sum(row^2))), FUN = "/")

        load_df = rbind(load_df, load_dfY)
      }

      if(!is.null(newObs)){
        if(!all(sapply(newObs, is.numeric))) return(stop('Categorical variables detected on newObs consider using Preparing function before including them'))

        xMean = apply(newObs, 2, function(col) mean(col, na.rm = TRUE))

        if (x$input$scalingType == 'center'){
          xSd = rep(1, times = ncol(newObs))
        } else if (x$input$scalingType == 'none'){
          xMean = rep(0, ncol(newObs))
          xSd = rep(1, times = ncol(newObs))
        } else if (x$input$scalingType=='pareto'){
          xSd = apply(newObs, 2, function(col) sqrt(sd(col, na.rm = TRUE)))
        } else{
          xSd = apply(newObs, 2, function(col) sd(col, na.rm = TRUE))
        }

        newObs = scale(newObs, center = xMean, scale = xSd)

        if(x$input$scalingType == 'softBlock') newObs = newObs/ (ncol(newObs)^0.25)
        if(x$input$scalingType == 'hardBlock') newObs = newObs/ sqrt(ncol(newObs))

        load_new = t(apply(newObs,2, function(y) cor(y, x$scoresX)))[,comp,drop=F]
        eig = x$explVar[,'eigenVal'][comp]
        colnames(load_new) = c("x", "y")
        load_new = sweep(load_new[, c("x", "y"),drop=F], 2, sqrt(eig), FUN = "/")
        colBy = factor(c(rep('modelVars',nrow(load_df)),rep('newVars', nrow(load_new))))
        load_df = rbind(load_df, load_new)
        load_df$colBy = colBy
        num = F
        colByname = ''
      }

      if(labels) labels = rownames(load_df) else labels = ''
      if(!is.null(selVars) & is.null(colBy)) colBy = 'contrib'
      if(!is.null(labelTop) & is.null(colBy)) colBy = 'contrib'

      if(!is.null(colBy)){
        if(is.character(colBy)){
          num = T
          if(colBy == 'contrib'){
            load_df$colBy = rowSums(load_df^2)
            colBy = load_df$colBy
            colByname = 'contrib'
          } else if(colBy == 'cos2'){
            eig = x$explVar[,'eigenVal'][comp]
            load_df$colBy = rowSums(sweep(load_df[, c("x", "y")], 2, sqrt(eig), FUN = "*")^2)
            colBy = load_df$colBy
            colByname = 'cos2'
          }
          if(!is.null(selVars)){
            top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * selVars)]
            load_df = load_df[top_vars,,drop=FALSE]
            labels = labels[top_vars]
          }
          if (!is.null(labelTop)) {
            top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * labelTop)]
            labels[-top_vars] = ''
          }
        }
      } else{
        colBy = load_df$type
        load_df$colBy = colBy
        num = F
        colByname = ''
      }

      # Create the plot
      ggp = ggplot(load_df, aes(x = x, y = y)) +
        geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
        geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
        coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
        expand_limits(x=c(-1,1), y=c(-1,1)) +
        theme_minimal() +
        theme(legend.position = "bottom") +
        labs(title = paste0("Weights Plot w*c for ", b_names[i], " block"),
             x = paste0('Comp', comp[1], ' (', round(x$BexplVar[[i]][comp[1],'percVar'],2), '%)'),
             y = paste0('Comp', comp[2], ' (', round(x$BexplVar[[i]][comp[2],'percVar'],2), '%)'))

      if(!is.null(load_df$type)){
        colBy = load_df$type
        load_df$colBy = colBy
        num = F
        colByname = ''
      }

      if(shape == 'arrow'){
        ggp = ggp + geom_segment(aes(x = 0, y = 0, xend = x, yend = y, color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]),
                                 arrow = arrow(length = unit(0.2, "cm")))
      } else{
        ggp = ggp + geom_point(aes(color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]),shape = 18, size = 3)
      }

      if (repel) {
        ggp = ggp + ggrepel::geom_text_repel(aes(label = labels, color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]),
                                             max.overlaps = 100,
                                             box.padding = 0.25,
                                             point.padding = 0.25,
                                             segment.color = "black", show.legend = F)
      } else {
        ggp = ggp + geom_text(aes(label = labels, color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]),
                              vjust = -0.5, hjust = 0.5, show.legend = F)
      }

      if(!is.null(colBy)){
        if(num){
          color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
          ggp = ggp +
            aes(color = colBy) +
            scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                  midpoint = mean(range(colBy,na.rm = TRUE)),
                                  name = colByname,
                                  limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                  breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
            theme(legend.position = "right")
        } else{
          if (length(col)>1){
            if (length(col)!= 2) return(stop('Either provide two colors or use the default color palette'))
            custom_colors = setNames(col, unique(load_df$colBy))
          } else{
            color_palette = colorbiostat(3, palette = col)
            custom_colors = setNames(color_palette[-2], unique(load_df$colBy))
          }
          ggp = ggp +
            aes(color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]], fill = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]) +
            scale_fill_manual(values = custom_colors, name=colByname) + scale_color_manual(values = custom_colors, name=colByname)
        }
      }

      print(ggp)
      labels= if(all(labels==''))  F else T
      colBy = colByc

    }

    load_df = as.data.frame(x$Sweights[,comp,drop=FALSE])
    colnames(load_df) = c("x", "y")

    if(is.null(colBy)){
      load_df$type = 'X'
      load_dfY = as.data.frame(x$loadingsY[,comp,drop=FALSE])
      colnames(load_dfY) = c("x", "y")
      load_dfY$type = 'Y'
      #Normalizar
      load_dfY[, c("x", "y")] = sweep(load_dfY[, c("x", "y")], 1, apply(load_dfY[, c("x", "y")], 1, function(row) sqrt(sum(row^2))), FUN = "/")

      load_df = rbind(load_df, load_dfY)
    }

    if(!is.null(newObs)){
      if(!all(sapply(newObs, is.numeric))) return(stop('Categorical variables detected on newObs consider using Preparing function before including them'))

      xMean = apply(newObs, 2, function(col) mean(col, na.rm = TRUE))

      if (x$input$scalingType == 'center'){
        xSd = rep(1, times = ncol(newObs))
      } else if (x$input$scalingType == 'none'){
        xMean = rep(0, ncol(newObs))
        xSd = rep(1, times = ncol(newObs))
      } else if (x$input$scalingType=='pareto'){
        xSd = apply(newObs, 2, function(col) sqrt(sd(col, na.rm = TRUE)))
      } else{
        xSd = apply(newObs, 2, function(col) sd(col, na.rm = TRUE))
      }

      newObs = scale(newObs, center = xMean, scale = xSd)

      if(x$input$scalingType == 'softBlock') newObs = newObs/ (ncol(newObs)^0.25)
      if(x$input$scalingType == 'hardBlock') newObs = newObs/ sqrt(ncol(newObs))

      load_new = t(apply(newObs,2, function(y) cor(y, x$scoresX)))[,comp,drop=F]
      eig = x$explVar[,'eigenVal'][comp]
      colnames(load_new) = c("x", "y")
      load_new = sweep(load_new[, c("x", "y"),drop=F], 2, sqrt(eig), FUN = "/")
      colBy = factor(c(rep('modelVars',nrow(load_df)),rep('newVars', nrow(load_new))))
      load_df = rbind(load_df, load_new)
      load_df$colBy = colBy
      num = F
      colByname = ''
    }

    if(labels) labels = rownames(load_df) else labels = ''
    if(!is.null(selVars) & is.null(colBy)) colBy = 'contrib'
    if(!is.null(labelTop) & is.null(colBy)) colBy = 'contrib'

    if(!is.null(colBy)){
      if(is.character(colBy)){
        num = T
        if(colBy == 'contrib'){
          load_df$colBy = rowSums(load_df^2)
          colBy = load_df$colBy
          colByname = 'contrib'
        } else if(colBy == 'cos2'){
          eig = x$explVar[,'eigenVal'][comp]
          load_df$colBy = rowSums(sweep(load_df[, c("x", "y")], 2, sqrt(eig), FUN = "*")^2)
          colBy = load_df$colBy
          colByname = 'cos2'
        }
        if(!is.null(selVars)){
          top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * selVars)]
          load_df = load_df[top_vars,,drop=FALSE]
          labels = labels[top_vars]
        }
        if (!is.null(labelTop)) {
          top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * labelTop)]
          labels[-top_vars] = ''
        }
      }
    } else{
      colBy = load_df$type
      load_df$colBy = colBy
      num = F
      colByname = ''
    }



    # Create the plot
    ggp = ggplot(load_df, aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
      geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
      coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
      expand_limits(x=c(-1,1), y=c(-1,1)) +
      theme_minimal() +
      theme(legend.position = "bottom") +
      labs(title = paste0("Weights Plot of block weights"),
           x = paste0('Comp', comp[1], ' (', round(x$explVar[comp[1],'percVar'],2), '%)'),
           y = paste0('Comp', comp[2], ' (', round(x$explVar[comp[2],'percVar'],2), '%)'))

    if(!is.null(load_df$type)){
      colBy = load_df$type
      load_df$colBy = colBy
      num = F
      colByname = ''
    }

    if(shape == 'arrow'){
      ggp = ggp + geom_segment(aes(x = 0, y = 0, xend = x, yend = y, color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]),
                               arrow = arrow(length = unit(0.2, "cm")))
    } else{
      ggp = ggp + geom_point(aes(color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]),shape = 18, size = 3)
    }

    if (repel) {
      ggp = ggp + ggrepel::geom_text_repel(aes(label = labels, color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]),
                                           max.overlaps = 100,
                                           box.padding = 0.25,
                                           point.padding = 0.25,
                                           segment.color = "black", show.legend = F)
    } else {
      ggp = ggp + geom_text(aes(label = labels, color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]),
                            vjust = -0.5, hjust = 0.5, show.legend = F)
    }

    if(!is.null(colBy)){
      if(num){
        color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
        ggp = ggp +
          aes(color = colBy) +
          scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                midpoint = mean(range(colBy,na.rm = TRUE)),
                                name = colByname,
                                limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
          theme(legend.position = "right")
      } else{
        if (length(col)>1){
          if (length(col)!= 2) return(stop('Either provide two colors or use the default color palette'))
          custom_colors = setNames(col, unique(load_df$colBy))
        } else{
          color_palette = colorbiostat(3, palette = col)
          custom_colors = setNames(color_palette[-2], unique(load_df$colBy))
        }
        ggp = ggp +
          aes(color = .data[[if (!is.null(load_df$type)) "type" else "colBy"]], fill = .data[[if (!is.null(load_df$type)) "type" else "colBy"]]) +
          scale_fill_manual(values = custom_colors, name=colByname) + scale_color_manual(values = custom_colors, name=colByname)
      }
    }

    print(ggp)
    labels= if(all(labels==''))  F else T
    colBy = colByc

  }

  return(NULL)

}


# Correlation plot ------------------------------------------------------------

# x: Object returned by pca, pls or plsda functions

corrPlot = function(x,
                    comp = NULL,
                    col = 'main',
                    colBy = NULL,
                    shape = c('arrow', 'point')[1],
                    selVars = NULL,
                    labels = TRUE,
                    labelTop = NULL,
                    repel = FALSE,
                    newObs = NULL) {

  if(is.null(comp) & x$ncomp!=1) comp = 1:2

  if(is.null(comp) | length(comp) == 1) {
    return(stop('Warning: correlation plot not available for models with one component, for more complex visualizations please force the model to extract at least 2 components and consider only the results of the first component \n'))
  }else{
    corr_df = as.data.frame(x$loadings[,comp,drop=FALSE])
    colnames(corr_df) = c("x", "y")
    eig = x$explVar[,'eigenVal'][comp]
    corr_df[,c('x','y')] = sweep(corr_df[, c("x", "y")], 2, sqrt(eig), FUN = "*")

    if(x$input$scalingType!='standard') corr_df[,c('x','y')] = t(apply(x$X,2, function(y) cor(y, x$scores)))[,comp,drop=F]

    if(!is.null(newObs)){
      if(!all(sapply(newObs, is.numeric))) return(stop('Categorical variables detected on newObs consider using Preparing function before including them'))

      xMean = apply(newObs, 2, function(col) mean(col, na.rm = TRUE))

      if (x$input$scalingType == 'center'){
        xSd = rep(1, times = ncol(newObs))
      } else if (x$input$scalingType == 'none'){
        xMean = rep(0, ncol(newObs))
        xSd = rep(1, times = ncol(newObs))
      } else if (x$input$scalingType=='pareto'){
        xSd = apply(newObs, 2, function(col) sqrt(sd(col, na.rm = TRUE)))
      } else{
        xSd = apply(newObs, 2, function(col) sd(col, na.rm = TRUE))
      }

      newObs = scale(newObs, center = xMean, scale = xSd)

      if(x$input$scalingType == 'softBlock') newObs = newObs/ (ncol(newObs)^0.25)
      if(x$input$scalingType == 'hardBlock') newObs = newObs/ sqrt(ncol(newObs))

      corr_new = t(apply(newObs,2, function(y) cor(y, x$scores)))[,comp,drop=F]
      colnames(corr_new) = c("x", "y")
      colBy = factor(c(rep('modelVars',nrow(corr_df)),rep('newVars', nrow(corr_new))))
      corr_df = rbind(corr_df, corr_new)
      corr_df$colBy = colBy
      num = F
      colByname = ''
    }

    if(labels) labels = rownames(corr_df) else labels = ''
    if(!is.null(selVars) & is.null(colBy)) colBy = 'contrib'
    if(!is.null(labelTop) & is.null(colBy)) colBy = 'contrib'

    if(!is.null(colBy) && length(colBy)==1){ #Mirar esto tambien

      if(colBy == 'contrib'){
        num = T
        load_df = as.data.frame(x$loadings[,comp,drop=FALSE])
        colnames(load_df) = c("x", "y")
        corr_df$colBy = rowSums(load_df^2)
        colBy = corr_df$colBy
        colByname = 'contrib'
      } else if(colBy == 'cos2'){
        num = T
        corr_df$colBy = rowSums(corr_df[, c("x", "y")]^2)
        colBy = corr_df$colBy
        colByname = 'cos2'
      }
      if(!is.null(selVars)){
        top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * selVars)]
        corr_df = corr_df[top_vars,,drop=FALSE]
        labels = labels[top_vars]
      }
      if (!is.null(labelTop)) {
        top_vars = order(colBy, decreasing = T)[1:ceiling(length(colBy) * labelTop)]
        labels[-top_vars] = ''
      }
    }

    # Create the plot
    ggp = ggplot(corr_df, aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
      geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
      coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
      expand_limits(x=c(-1,1), y=c(-1,1)) +
      theme_minimal() +
      theme(legend.position = "bottom") +
      labs(title = "Correlation Plot",
           x = paste0('Comp', comp[1], ' (', round(x$explVar[comp[1],'percVar'],2), '%)'),
           y = paste0('Comp', comp[2], ' (', round(x$explVar[comp[2],'percVar'],2), '%)'))

    if(shape == 'arrow'){
      ggp = ggp + geom_segment(aes(x = 0, y = 0, xend = x, yend = y),
                               arrow = arrow(length = unit(0.2, "cm")))
    } else{
      ggp = ggp + geom_point(shape = 18, size = 3)
    }

    if (repel) {
      ggp = ggp + ggrepel::geom_text_repel(aes(label = labels),
                                           max.overlaps = 100,
                                           box.padding = 0.25,
                                           point.padding = 0.25,
                                           segment.color = "black", show.legend = F)
    } else {
      ggp = ggp + geom_text(aes(label = labels),
                            vjust = -0.5, hjust = 0.5, show.legend = F)
    }

    if(!is.null(colBy)){
      if(num){
        color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
        ggp = ggp +
          aes(color = colBy) +
          scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                midpoint = mean(range(colBy,na.rm = TRUE)),
                                name = colByname,
                                limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
          theme(legend.position = "right")
      } else{
        if (length(col)>1){
          if (length(col)!= 2) return(stop('Either provide two colors or use the default color palette'))
          custom_colors = setNames(col, unique(corr_df$colBy))
        } else{
          color_palette = colorbiostat(3, palette = col)
          custom_colors = setNames(color_palette[-2], unique(corr_df$colBy))
        }
        ggp = ggp +
          aes(color = colBy, fill = colBy) +
          scale_fill_manual(values = custom_colors, name=colByname) + scale_color_manual(values = custom_colors, name=colByname)
      }
    }

    # Create a circle of radius 1
    theta = seq(0, 2*pi, length.out = 200)
    circle = data.frame(x = cos(theta), y = sin(theta))
    ggp = ggp + geom_path(data = circle, aes(x = x, y = y), color = "gray40", linetype = "longdash", inherit.aes = F)
  }

  return(ggp)
}

# biPlot ------------------------------------------------------------

# x: Object returned by pca, pls or plsda functions

#selVars tan solo la opcion de hacerlo por el cos2

biPlot = function(x,
                  comp = NULL,
                  col = 'main',
                  colBy = NULL,
                  shape = c(18, 'arrow'),
                  shapeBy = NULL,
                  selVars = NULL,
                  labels = c(FALSE,TRUE),
                  labelTop = NULL, #percentage
                  ellipses = FALSE,
                  repel = TRUE,
                  newObs = NULL) {

  # Primero se plotean los scores y luego se anaden los variables escaladas al plot

  shapeBynew = colBynew = NULL

  if(is.null(comp) & x$ncomp!=1) comp = 1:2

  if(is.null(comp) | length(comp) == 1) {
    return(stop('Warning: biplot not available for models with one component, for more complex visualizations please force the model to extract at least 2 components and consider only the results of the first component \n'))
  } else{
    scores_df = as.data.frame(x$scores[,comp])
    colnames(scores_df) = c("x", "y")

    if(!is.null(newObs)){
      if (!inherits(newObs, "list")){
        if(!all(sapply(newObs, is.numeric))) {
          message('Warning: Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.\n')
          P = Preparing(newObs, includeFactors = T, CVfilter = -0.1, excludeNA = 0.2)
        } else {
          P = Preparing(newObs, CVfilter = -0.1, excludeNA = 1) #Evitar eliminar nearZeroVariance variables
        }
        newObs = P$x

      } else{
        b_names = names(newObs)
        P = lapply(newObs, function(y){
          if(!all(sapply(y, is.numeric))) {
            message('Warning: Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.\n')
            Preparing(y, includeFactors = T, CVfilter = -0.1, excludeNA = 0.2)
          } else {
            Preparing(y, CVfilter = -0.1, excludeNA = 1) #Evitar eliminar nearZeroVariance variables
          }
        })
        newObs = setNames(lapply(b_names, function(y) P[[y]]$x), b_names)
        blocks = rep(seq_along(newObs), times = sapply(newObs, ncol) )
        newObs = do.call(cbind, newObs)
      }

      if(length(setdiff(colnames(x$X),colnames(newObs)))!=0){
        x1 = matrix(0,nrow = nrow(newObs),ncol = length(setdiff(colnames(x$X),colnames(newObs))))
        colnames(x1) = setdiff(colnames(x$X),colnames(newObs))
        newObs = cbind(newObs,x1)
      }

      newObs = newObs[,colnames(x$X)]

      if(is.null(x$multi)){
        # Scale validation data acording to scaling parameters of training data
        newObs = sweep(newObs, 2, x$scaling$center, FUN = "-")
        newObs = sweep(newObs, 2, x$scaling$scale, FUN = "/")

        #Habra que tener en cuenta el caso de que la nueva matriz de datos pueda contener valores faltantes.
        if(any(is.na(newObs))){
          scores_new = project.obs.nipals(x, newObs, comp)
        } else{
          scores_new = (as.matrix(newObs) %*% x$loadings)[,comp]
        }

      } else{
        newObsW = sweep(newObs, 2, as.numeric(x$Xm[1,colnames(x$X)]), FUN = "-")

        design = as.data.frame(x$newdesign)
        if(all(order(rownames(design))!= order(rownames(newObs)))) rownames(design) = rownames(newObs)
        design = design[rownames(newObs),,drop=FALSE]
        colnames(design) = c('group')

        for (g in unique(design$group)){
          idx <- g == design$group
          newObsW[idx,] = sweep(newObsW[idx,,drop=FALSE],2, colMeans(newObsW[idx,,drop=FALSE]))
        }

        newObsW = sweep(newObsW, 2, x$scaling$center, FUN = "-")
        newObsW = sweep(newObsW, 2, x$scaling$scale, FUN = "/")

        if(any(is.na(newObs))){
          scores_new = project.obs.nipals(x, newObsW, comp)
        } else{
          scores_new = (as.matrix(newObsW) %*% x$loadings)[,comp]
        }
      }

      shapeBynew = colBynew = data.frame(c(rep('modelObs',nrow(scores_df)),rep('newObs', nrow(scores_new))), fix.empty.names = F)
      colnames(scores_new) = c("x", "y")
      scores_df = rbind(scores_df, scores_new)
    }

    if (labels[1]) labelsSco = rownames(scores_df) else labelsSco = NULL

    if(!is.null(colBy) || !is.null(colBynew)) {  # col by given variable or by a variable in the original dataset

      if(is.null(colBy)) colBy = colBynew
      if(!is.null(colBy)) x$X = rbind(x$X, newObs)

      if(is.character(colBy)){
        colByname = colBy
        if (colBy %in% colnames(x$X)) {
          scores_df$colBy = x$X[,colBy]
          colBy =  x$X[,colBy]
          num = TRUE
        }
        else if (length(grep(colBy, colnames(x$X)))!=0){
          mat = x$X[,grep(colBy, colnames(x$X))]
          colBy = scores_df$colBy = dummytovariable(mat, colBy)
          num = FALSE
        }
        else return(stop('Provide the name of a variable in your dataset or the values of an external variable'))

      } else{
        if(nrow(colBy)!=nrow(scores_df)) return(stop('The length of colBy variable does not match the number of samples in the dataset'))
        colByname = colnames(colBy)
        if(is.numeric(colBy[,1])){
          num = TRUE
          scores_df$colBy = colBy[,1]
        } else {
          num = FALSE
          scores_df$colBy = factor(colBy[,1])
        }
      }
    }

    if(!is.null(shapeBy) || !is.null(shapeBynew)){  # shape by given variable
      if(is.null(shapeBy)) shapeBy = shapeBynew
      if(is.character(shapeBy)){
        shapeByname = shapeBy
        if(shapeBy %in% colnames(x$X)) return(stop('The variable must be categorical'))
        if(length(grep(shapeBy, colnames(x$X)))==0) return(stop('Provide the name of a variable in your dataset or the values of an external variable'))
        mat = x$X[,grep(shapeBy, colnames(x$X))]
        shapeBy = scores_df$shapeBy = dummytovariable(mat, shapeBy)
      } else{
        if(is.numeric(shapeBy[,1]))  return(stop('The variable must be categorical'))
        if(nrow(shapeBy)!=nrow(scores_df)) return(stop('The length of shapeBy variable does not match the number of samples in the dataset'))
        shapeByname = colnames(shapeBy)
        scores_df$shapeBy = factor(shapeBy[,1])
      }
    }

    # Create the plot
    ggp = ggplot(scores_df, aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
      geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
      coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
      expand_limits(x=c(-1,1), y=c(-1,1)) +
      theme_minimal() +
      theme(legend.position = "bottom") +
      labs(title = "biPlot",
           x = paste0('Comp', comp[1], ' (', round(x$explVar[comp[1],'percVar'],2), '%)'),
           y = paste0('Comp', comp[2], ' (', round(x$explVar[comp[2],'percVar'],2), '%)'))


    # Conditional layers based on arguments
    if (!is.null(colBy)) {
      if(num){
        color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
        ggp = ggp +
          aes(color = colBy) +
          scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                midpoint = mean(range(colBy,na.rm = TRUE)),
                                name = colByname,
                                limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
          theme(legend.position = "right") +
          geom_point(shape = as.numeric(shape[1]), size = 3)

      } else{

        if (length(col)>1){
          if (length(col)!= length(unique(scores_df$colBy))) return(stop('Either provide colors for the number of categories in colBy or use the default color palette'))
          custom_colors = if (is.null(col)) setNames(col, unique(scores_df$colBy)) else col
        } else{
          num_unique = length(unique(scores_df$colBy))
          if(num_unique== 2){
            color_palette = colorbiostat(num_unique+1, palette = col)
            custom_colors = setNames(color_palette[-2], unique(scores_df$colBy))
          } else{
            color_palette = colorbiostat(num_unique, palette = col)
            custom_colors = setNames(color_palette, unique(scores_df$colBy))
          }
        }

        ggp = ggp +
          aes(color = colBy, fill = colBy) +
          scale_fill_manual(values = custom_colors, name= colByname) + scale_color_manual(values = custom_colors, name=colByname)+
          geom_point(shape = as.numeric(shape[1]), size = 3)
        if(ellipses){
          ggp = ggp +
            stat_ellipse(aes(group = colBy, fill = colBy), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2)
        }
      }
    } else{
      if (col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial')) col = 'skyblue4'
      ggp = ggp + geom_point(shape = as.numeric(shape[1]), size = 3, color = col)
    }

    if(!is.null(shapeBy)){
      ggp = ggp + geom_point(aes(shape = shapeBy), size = 3) +  # Default color if colBy is NULL
        scale_shape_manual(values = rev(0:18)[1:length(unique(scores_df$shapeBy))], name = shapeByname )
    }

    if(!is.null(labelsSco)) {
      ggp = ggp +
        geom_text(aes(label = labelsSco), size = 3, angle = 60, hjust = 1, vjust = 1)  # Add labels
    }

    #Meter el layer de las variables

    load_df = as.data.frame(x$loadings[,comp])
    colnames(load_df) = c("x", "y")

    #Re-escalar los loadings para que se vean bien en el plot junto con los scores

    scal_fac = min(
      (max(scores_df[,"x"])-min(scores_df[,"x"])/(max(load_df[,"x"])-min(load_df[,"x"]))),
      (max(scores_df[,"y"])-min(scores_df[,"y"])/(max(load_df[,"y"])-min(load_df[,"y"])))
    )

    if(labels[2]) labels = rownames(load_df) else labels = ''

    if (!is.null(labelTop)) {
      eig = x$explVar[,'eigenVal'][comp]
      cos2 = rowSums(sweep(load_df[, c("x", "y")], 2, sqrt(eig), FUN = "/")^2)
      top_vars = order(cos2, decreasing = T)[1:ceiling(length(cos2) * labelTop)]
      labels[-top_vars] = ''
    }

    if(!is.null(selVars)){
      eig = x$explVar[,'eigenVal'][comp]
      cos2 = rowSums(sweep(load_df[, c("x", "y")], 2, sqrt(eig), FUN = "/")^2)

      top_vars = order(cos2, decreasing = T)[1:ceiling(length(cos2) * selVars)]
      load_df = load_df[top_vars,,drop=FALSE]
      labels = labels[top_vars]
    }

    load_df = load_df*scal_fac*0.5

    #The plot is already created so we only need to show the results by arrows to see the differences with the scores

    if(shape[2] == 'arrow'){
      ggp = ggp + geom_segment(data = load_df, aes(x = 0, y = 0, xend = x, yend = y), inherit.aes = FALSE,
                               arrow = arrow(length = unit(0.2, "cm")), color = 'black')
    } else{
      ggp = ggp + geom_point(shape = as.numeric(shape[1]), size = 3, color = 'black')
    }

    if (repel) {
      ggp = ggp + ggrepel::geom_text_repel(data = load_df,aes(x = x, y=y, label = labels),
                                           inherit.aes = FALSE,
                                           max.overlaps = 100,
                                           box.padding = 0.25,
                                           point.padding = 0.25,
                                           segment.color = "black", show.legend = F)
    } else {
      ggp = ggp + geom_text(data = load_df, aes(x = x, y = y, label = labels),
                            vjust = -0.5, hjust = 0.5, inherit.aes = FALSE, show.legend = F)
    }
  }

  return(ggp)
}

biPlotmb = function(x,
                    comp = NULL,
                    col = 'main',
                    colBy = NULL,
                    shape = c(18, 'arrow'),
                    shapeBy = NULL,
                    selVars = NULL,
                    labels = c(FALSE,TRUE),
                    labelTop = NULL, #percentage
                    ellipses = FALSE,
                    repel = TRUE,
                    newObs = NULL) {

  # Primero se plotean los scores y luego se anaden los variables escaladas al plot

  shapeBynew = colBynew = colByd = shapeByd = newObsb = NULL

  if(is.null(comp) & x$ncomp!=1) comp = 1:2

  if(is.null(comp) | length(comp) == 1) {
    return(stop('Warning: biplot not available for models with one component, for more complex visualizations please force the model to extract at least 2 components and consider only the results of the first component \n'))
  } else{
    b_names = names(x$X)

    if (!is.null(newObs)){

      newObs = setNames(lapply(seq_along(newObs), function(i){
        y = newObs[[i]]
        if(!all(sapply(y, is.numeric))) {
          message('Warning: Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.\n')
          P = Preparing(y, includeFactors = T, CVfilter = -0.01, excludeNA = 0.2)
        } else {
          P = Preparing(y, CVfilter = -0.00001, excludeNA = 1) #Evitar nearZeroVariance variables pero no aplicar ningun filtro extra
        }
        y = P$x

        if(length(setdiff(colnames(x$X[[i]]),colnames(y)))!=0){
          x1 = matrix(0,nrow = nrow(y),ncol = length(setdiff(colnames(x$X[[i]]),colnames(y))))
          colnames(x1) = setdiff(colnames(x$X[[i]]),colnames(y))
          y = cbind(y,x1)
        }

        y = y[,colnames(x$X[[i]])]
        y = sweep(y, 2, x$scaling$center[[i]], FUN = "-")
        y = sweep(y, 2, x$scaling$scale[[i]], FUN = "/")
        return(y)
      }), b_names)
    }

    for (i in 1:length(x$X)) {
      scores_df = as.data.frame(x$Bscores[[i]][,comp])
      colnames(scores_df) = c("x", "y")

      if(!is.null(newObs)){

        newObsb = newObs[[i]]

        #Habra que tener en cuenta el caso de que la nueva matriz de datos pueda contener valores faltantes.
        if(any(is.na(newObs))){
          x$loadings = x$Bloadings[[i]]
          scores_new = project.obs.nipals(x, newObsb, comp)
        } else{
          scores_new = (as.matrix(newObsb) %*% x$Bloadings[[i]])[,comp]
        }
        shapeBynew = colBynew = data.frame(c(rep('modelObs',nrow(scores_df)),rep('newObs', nrow(scores_new))), fix.empty.names = F)
        colnames(scores_new) = c("x", "y")
        scores_df = rbind(scores_df, scores_new)
      }

      if (labels[1]) labelsSco = rownames(scores_df) else labelsSco = NULL

      if(!is.null(colBy) || !is.null(colBynew)) {  # col by given variable or by a variable in the original dataset

        if(is.null(colBy)) colBy = colBynew
        if(!is.null(colBy)) x$X[[i]] = rbind(x$X[[i]],newObsb)

        if(is.character(colBy)){
          if(!is.null(colBy) && !is.null(newObs)) return(stop('In MBPCA it is not possible to use colBy with newObsersations'))
          conc = do.call(cbind, x$X)
          colByname = colBy
          if (colBy %in% colnames(conc)) {
            scores_df$colBy = conc[,colBy]
            colBy =  conc[,colBy]
            num = TRUE
          }
          else if (length(grep(colBy, colnames(conc)))!=0){
            mat = conc[,grep(colBy, colnames(conc))]
            colBy = scores_df$colBy = dummytovariable(mat, colBy)
            num = FALSE
          }
          else return(stop('Provide the name of a variable in your dataset or the values of an external variable'))

        } else{
          colByd = T
          if(nrow(colBy)!=nrow(scores_df)) return(stop('The length of colBy variable does not match the number of samples in the dataset'))
          colByname = colnames(colBy)
          if(is.numeric(colBy[,1])){
            num = TRUE
            scores_df$colBy = colBy[,1]
          } else {
            num = FALSE
            scores_df$colBy = factor(colBy[,1])
          }
        }
      }

      if(!is.null(shapeBy) || !is.null(shapeBynew)){  # shape by given variable
        if(is.null(shapeBy)) shapeBy = shapeBynew
        if(is.character(shapeBy)){
          conc = do.call(cbind, x$X)
          shapeByname = shapeBy
          if(shapeBy %in% colnames(conc)) return(stop('The variable must be categorical'))
          if(length(grep(shapeBy, colnames(conc)))==0) return(stop('Provide the name of a variable in your dataset or the values of an external variable'))
          mat = conc[,grep(shapeBy, colnames(conc))]
          shapeBy = scores_df$shapeBy = dummytovariable(mat, shapeBy)
        } else{
          shapeByd = T
          if(is.numeric(shapeBy[,1]))  return(stop('The variable must be categorical'))
          if(nrow(shapeBy)!=nrow(scores_df)) return(stop('The length of shapeBy variable does not match the number of samples in the dataset'))
          shapeByname = colnames(shapeBy)
          scores_df$shapeBy = factor(shapeBy[,1])
        }
      }

      # Create the plot
      ggp = ggplot(scores_df, aes(x = x, y = y)) +
        geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
        geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
        coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
        expand_limits(x=c(-1,1), y=c(-1,1)) +
        theme_minimal() +
        theme(legend.position = "bottom") +
        labs(title = paste0("biPlot for ", b_names[i], " block"),
             x = paste0('Comp', comp[1], ' (', round(x$BexplVar[[i]][comp[1],'percVar'],2), '%)'),
             y = paste0('Comp', comp[2], ' (', round(x$BexplVar[[i]][comp[2],'percVar'],2), '%)'))


      # Conditional layers based on arguments
      if (!is.null(colBy)) {
        if(num){
          color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
          ggp = ggp +
            aes(color = colBy) +
            scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                  midpoint = mean(range(colBy,na.rm = TRUE)),
                                  name = colByname,
                                  limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                  breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
            theme(legend.position = "right") +
            geom_point(shape = as.numeric(shape[1]), size = 3)

        } else{

          if (length(col)>1){
            if (length(col)!= length(unique(scores_df$colBy))) return(stop('Either provide colors for the number of categories in colBy or use the default color palette'))
            custom_colors = if (is.null(col)) setNames(col, unique(scores_df$colBy)) else col
          } else{
            num_unique = length(unique(scores_df$colBy))
            if(num_unique== 2){
              color_palette = colorbiostat(num_unique+1, palette = col)
              custom_colors = setNames(color_palette[-2], unique(scores_df$colBy))
            } else{
              color_palette = colorbiostat(num_unique, palette = col)
              custom_colors = setNames(color_palette, unique(scores_df$colBy))
            }
          }

          ggp = ggp +
            aes(color = colBy, fill = colBy) +
            scale_fill_manual(values = custom_colors, name= colByname) + scale_color_manual(values = custom_colors, name=colByname)+
            geom_point(shape = as.numeric(shape[1]), size = 3)
          if(ellipses){
            ggp = ggp +
              stat_ellipse(aes(group = colBy, fill = colBy), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2)
          }
        }
        if(is.null(colByd)){
          colBy = colByname
          if(colBy=='') colBy = NULL
        }
      } else{
        if (col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial')) col = 'skyblue4'
        ggp = ggp + geom_point(shape = as.numeric(shape[1]), size = 3, color = col)
      }

      if(!is.null(shapeBy)){
        ggp = ggp + geom_point(aes(shape = shapeBy), size = 3) +  # Default color if colBy is NULL
          scale_shape_manual(values = rev(0:18)[1:length(unique(scores_df$shapeBy))], name = shapeByname )
        if(is.null(shapeByd)){
          shapeBy = shapeByname
          if(shapeBy=='') shapeBy = NULL
        }
      }

      if(!is.null(labelsSco)) {
        ggp = ggp +
          geom_text(aes(label = labelsSco), size = 3, angle = 60, hjust = 1, vjust = 1)  # Add labels
      } else{
        labels[1] = FALSE
      }

      #Meter el layer de las variables

      load_df = as.data.frame(x$Bloadings[[i]][,comp])
      colnames(load_df) = c("x", "y")

      #Re-escalar los loadings para que se vean bien en el plot junto con los scores

      scal_fac = min(
        (max(scores_df[,"x"])-min(scores_df[,"x"])/(max(load_df[,"x"])-min(load_df[,"x"]))),
        (max(scores_df[,"y"])-min(scores_df[,"y"])/(max(load_df[,"y"])-min(load_df[,"y"])))
      )

      if(labels[2]) labelsLoad = rownames(load_df) else labelsLoad = ''

      if (!is.null(labelTop)) {
        contrib = rowSums(load_df^2)
        top_vars = order(contrib, decreasing = T)[1:ceiling(length(contrib) * labelTop)]
        labelsLoad[-top_vars] = ''
      }

      if(!is.null(selVars)){
        contrib = rowSums(load_df^2)
        top_vars = order(contrib, decreasing = T)[1:ceiling(length(contrib) * selVars)]
        load_df = load_df[top_vars,,drop=FALSE]
        labelsLoad = labelsLoad[top_vars]
      }

      load_df = load_df*scal_fac*0.5

      #The plot is already created so we only need to show the results by arrows to see the differences with the scores

      if(shape[2] == 'arrow'){
        ggp = ggp + geom_segment(data = load_df, aes(x = 0, y = 0, xend = x, yend = y), inherit.aes = FALSE,
                                 arrow = arrow(length = unit(0.2, "cm")), color = 'black')
      } else{
        ggp = ggp + geom_point(shape = as.numeric(shape[1]), size = 3, color = 'black')
      }

      if (repel) {
        ggp = ggp + ggrepel::geom_text_repel(data = load_df,aes(x = x, y=y, label = labelsLoad),
                                             inherit.aes = FALSE,
                                             max.overlaps = 100,
                                             box.padding = 0.25,
                                             point.padding = 0.25,
                                             segment.color = "black", show.legend = F)
      } else {
        ggp = ggp + geom_text(data = load_df, aes(x = x, y = y, label = labelsLoad),
                              vjust = -0.5, hjust = 0.5, inherit.aes = FALSE, show.legend = F)
      }
      print(ggp)
      labels[2] = if(all(labelsLoad==''))  F else T
    }

    scores_df = as.data.frame(x$Sscores[,comp])
    colnames(scores_df) = c("x", "y")

    if(!is.null(newObs)){

      if(any(unlist(lapply(x$X, is.na)))){
        return(stop('NAs are not allowed in new observations to plot super scores'))
      } else{
        scores_new = project.obs.nipalsmb(x, newObs, comp)
      }
      shapeBynew = colBynew = data.frame(c(rep('modelObs',nrow(scores_df)),rep('newObs', nrow(scores_new))), fix.empty.names = F)
      colnames(scores_new) = c("x", "y")
      scores_df = rbind(scores_df, scores_new)
    }

    if (labels[1]) labelsSco = rownames(scores_df) else labelsSco = NULL

    if(!is.null(colBy) || !is.null(colBynew)) {  # col by given variable or by a variable in the original dataset

      if(is.null(colBy)) colBy = colBynew

      if(is.character(colBy)){
        colByname = colBy
        conc = do.call(cbind, x$X)
        if (colBy %in% colnames(conc)) {
          scores_df$colBy = conc[,colBy]
          colBy =  conc[,colBy]
          num = TRUE
        }
        else if (length(grep(colBy, colnames(conc)))!=0){
          mat = conc[,grep(colBy, colnames(conc))]
          colBy = scores_df$colBy = dummytovariable(mat, colBy)
          num = FALSE
        }
        else return(stop('Provide the name of a variable in your dataset or the values of an external variable'))

      } else{
        if(nrow(colBy)!=nrow(scores_df)) return(stop('The length of colBy variable does not match the number of samples in the dataset'))
        colByname = colnames(colBy)
        if(is.numeric(colBy[,1])){
          num = TRUE
          scores_df$colBy = colBy[,1]
        } else {
          num = FALSE
          scores_df$colBy = factor(colBy[,1])
        }
      }
    }

    if(!is.null(shapeBy) || !is.null(shapeBynew)){  # shape by given variable
      if(is.null(shapeBy)) shapeBy = shapeBynew
      if(is.character(shapeBy)){
        shapeByname = shapeBy
        conc = do.call(cbind, x$X)
        if(shapeBy %in% colnames(conc)) return(stop('The variable must be categorical'))
        if(length(grep(shapeBy, colnames(conc)))==0) return(stop('Provide the name of a variable in your dataset or the values of an external variable'))
        mat = conc[,grep(shapeBy, colnames(conc))]
        shapeBy = scores_df$shapeBy = dummytovariable(mat, shapeBy)
      } else{
        if(is.numeric(shapeBy[,1]))  return(stop('The variable must be categorical'))
        if(nrow(shapeBy)!=nrow(scores_df)) return(stop('The length of shapeBy variable does not match the number of samples in the dataset'))
        shapeByname = colnames(shapeBy)
        scores_df$shapeBy = factor(shapeBy[,1])
      }
    }

    # Create the plot
    ggp = ggplot(scores_df, aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
      geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
      coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
      expand_limits(x=c(-1,1), y=c(-1,1)) +
      theme_minimal() +
      theme(legend.position = "bottom") +
      labs(title = "super biPlot ",
           x = paste0('Comp', comp[1], ' (', round(x$explVar[comp[1],'percVar'],2), '%)'),
           y = paste0('Comp', comp[2], ' (', round(x$explVar[comp[2],'percVar'],2), '%)'))


    # Conditional layers based on arguments
    if (!is.null(colBy)) {
      if(num){
        color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
        ggp = ggp +
          aes(color = colBy) +
          scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                midpoint = mean(range(colBy,na.rm = TRUE)),
                                name = colByname,
                                limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
          theme(legend.position = "right") +
          geom_point(shape = as.numeric(shape[1]), size = 3)

      } else{

        if (length(col)>1){
          if (length(col)!= length(unique(scores_df$colBy))) return(stop('Either provide colors for the number of categories in colBy or use the default color palette'))
          custom_colors = if (is.null(col)) setNames(col, unique(scores_df$colBy)) else col
        } else{
          num_unique = length(unique(scores_df$colBy))
          if(num_unique== 2){
            color_palette = colorbiostat(num_unique+1, palette = col)
            custom_colors = setNames(color_palette[-2], unique(scores_df$colBy))
          } else{
            color_palette = colorbiostat(num_unique, palette = col)
            custom_colors = setNames(color_palette, unique(scores_df$colBy))
          }
        }

        ggp = ggp +
          aes(color = colBy, fill = colBy) +
          scale_fill_manual(values = custom_colors, name= colByname) + scale_color_manual(values = custom_colors, name=colByname)+
          geom_point(shape = as.numeric(shape[1]), size = 3)
        if(ellipses){
          ggp = ggp +
            stat_ellipse(aes(group = colBy, fill = colBy), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2)
        }
      }
    } else{
      if (col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial')) col = 'skyblue4'
      ggp = ggp + geom_point(shape = as.numeric(shape[1]), size = 3, color = col)
    }

    if(!is.null(shapeBy)){
      ggp = ggp + geom_point(aes(shape = shapeBy), size = 3) +  # Default color if colBy is NULL
        scale_shape_manual(values = rev(0:18)[1:length(unique(scores_df$shapeBy))], name = shapeByname )
    }

    if(!is.null(labelsSco)) {
      ggp = ggp +
        geom_text(aes(label = labelsSco), size = 3, angle = 60, hjust = 1, vjust = 1)  # Add labels
    }

    #Meter el layer de las variables

    load_df = as.data.frame(x$Sweights[,comp])
    colnames(load_df) = c("x", "y")

    #Re-escalar los loadings para que se vean bien en el plot junto con los scores

    scal_fac = min(
      (max(scores_df[,"x"])-min(scores_df[,"x"])/(max(load_df[,"x"])-min(load_df[,"x"]))),
      (max(scores_df[,"y"])-min(scores_df[,"y"])/(max(load_df[,"y"])-min(load_df[,"y"])))
    )

    if(labels[2]) labelsLoad = rownames(load_df) else labelsLoad = ''

    if (!is.null(labelTop)) {
      contrib = rowSums(load_df^2)
      top_vars = order(contrib, decreasing = T)[1:ceiling(length(contrib) * labelTop)]
      labelsLoad[-top_vars] = ''
    }

    if(!is.null(selVars)){
      contrib = rowSums(load_df^2)
      top_vars = order(contrib, decreasing = T)[1:ceiling(length(contrib) * selVars)]
      load_df = load_df[top_vars,,drop=FALSE]
      labelsLoad = labelsLoad[top_vars]
    }

    load_df = load_df*scal_fac*0.5

    #The plot is already created so we only need to show the results by arrows to see the differences with the scores

    if(shape[2] == 'arrow'){
      ggp = ggp + geom_segment(data = load_df, aes(x = 0, y = 0, xend = x, yend = y), inherit.aes = FALSE,
                               arrow = arrow(length = unit(0.2, "cm")), color = 'black')
    } else{
      ggp = ggp + geom_point(shape = as.numeric(shape[1]), size = 3, color = 'black')
    }

    if (repel) {
      ggp = ggp + ggrepel::geom_text_repel(data = load_df,aes(x = x, y=y, label = labelsLoad),
                                           inherit.aes = FALSE,
                                           max.overlaps = 100,
                                           box.padding = 0.25,
                                           point.padding = 0.25,
                                           segment.color = "black", show.legend = F)
    } else {
      ggp = ggp + geom_text(data = load_df, aes(x = x, y = y, label = labelsLoad),
                            vjust = -0.5, hjust = 0.5, inherit.aes = FALSE, show.legend = F)
    }

    print(ggp)
  }

  return(NULL)
}

biPlotPLS = function(x,
                     comp = NULL,
                     col = 'main',
                     colBy = NULL,
                     shape = c(18, 'arrow'),
                     shapeBy = NULL,
                     selVars = NULL,
                     labels = c(FALSE,TRUE),
                     labelTop = NULL, #percentage
                     ellipses = FALSE,
                     repel = TRUE,
                     newObs = NULL) {

  # Primero se plotean los scores y luego se anaden los variables escaladas al plot

  shapeBynew = colBynew = NULL

  if(is.null(comp) & x$ncomp!=1) comp = 1:2

  if(is.null(comp) | length(comp) == 1) {
    return(stop('Warning: biplot not available for models with one component, for more complex visualizations please force the model to extract at least 2 components and consider only the results of the first component \n'))
  } else{
    scores_df = as.data.frame(x$scoresX[,comp])
    colnames(scores_df) = c("x", "y")

    if(!is.null(newObs)){

      if (!inherits(newObs, "list")){
        if(!all(sapply(newObs, is.numeric))) {
          message('Warning: Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.\n')
          P = Preparing(newObs, includeFactors = T, CVfilter = -0.1, excludeNA = 0.2)
        } else {
          P = Preparing(newObs, CVfilter = -0.1, excludeNA = 1) #Evitar eliminar nearZeroVariance variables
        }
        newObs = P$x

      } else{
        b_names = names(newObs)
        P = lapply(newObs, function(y){
          if(!all(sapply(y, is.numeric))) {
            message('Warning: Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.\n')
            Preparing(y, includeFactors = T, CVfilter = -0.1, excludeNA = 0.2)
          } else {
            Preparing(y, CVfilter = -0.1, excludeNA = 1) #Evitar eliminar nearZeroVariance variables
          }
        })
        newObs = setNames(lapply(b_names, function(y) P[[y]]$x), b_names)
        blocks = rep(seq_along(newObs), times = sapply(newObs, ncol) )
        newObs = do.call(cbind, newObs)
      }

      if(length(setdiff(colnames(x$X),colnames(newObs)))!=0){
        x1 = matrix(0,nrow = nrow(newObs),ncol = length(setdiff(colnames(x$X),colnames(newObs))))
        colnames(x1) = setdiff(colnames(x$X),colnames(newObs))
        newObs = cbind(newObs,x1)
      }

      newObs = newObs[,colnames(x$X)]

      if(is.null(x$multi)){
        # Scale validation data acording to scaling parameters of training data
        newObs = sweep(newObs, 2, x$scaling$center, FUN = "-")
        newObs = sweep(newObs, 2, x$scaling$scale, FUN = "/")

        #Habra que tener en cuenta el caso de que la nueva matriz de datos pueda contener valores faltantes.
        scores_new = project.obs.nipals.pls(x, newObs, comp)

      } else{
        newObsW = sweep(newObs, 2, as.numeric(x$Xm[1,colnames(x$X)]), FUN = "-")

        design = as.data.frame(x$newdesign)
        if(all(order(rownames(design))!= order(rownames(newObs)))) rownames(design) = rownames(newObs)
        design = design[rownames(newObs),,drop=FALSE]
        colnames(design) = c('group')

        for (g in unique(design$group)){
          idx <- g == design$group
          newObsW[idx,] = sweep(newObsW[idx,,drop=FALSE],2, colMeans(newObsW[idx,,drop=FALSE]))
        }

        newObsW = sweep(newObsW, 2, x$scaling$center, FUN = "-")
        newObsW = sweep(newObsW, 2, x$scaling$scale, FUN = "/")

        scores_new = project.obs.nipals.pls(x, newObsW, comp)
      }

      shapeBynew = colBynew = data.frame(c(rep('modelObs',nrow(scores_df)),rep('newObs', nrow(scores_new))), fix.empty.names = F)
      colnames(scores_new) = c("x", "y")
      scores_df = rbind(scores_df, scores_new)
    }

    if (labels[1]) labelsSco = rownames(scores_df) else labelsSco = NULL

    if(!is.null(colBy) || !is.null(colBynew)) {  # col by given variable or by a variable in the original dataset

      if(is.null(colBy)) colBy = colBynew
      if(!is.null(colBy)) x$X = rbind(x$X, newObs)

      if(is.character(colBy)){
        colByname = colBy
        if (colBy %in% colnames(x$X)) {
          scores_df$colBy = x$X[,colBy]
          colBy =  x$X[,colBy]
          num = TRUE
        }
        else if (length(grep(colBy, colnames(x$X)))!=0){
          mat = x$X[,grep(colBy, colnames(x$X))]
          colBy = scores_df$colBy = dummytovariable(mat, colBy)
          num = FALSE
        }
        else return(stop('Provide the name of a variable in your dataset or the values of an external variable'))

      } else{
        if(nrow(colBy)!=nrow(scores_df)) return(stop('The length of colBy variable does not match the number of samples in the dataset'))
        colByname = colnames(colBy)
        if(is.numeric(colBy[,1])){
          num = TRUE
          scores_df$colBy = colBy[,1]
        } else {
          num = FALSE
          scores_df$colBy = factor(colBy[,1])
        }
      }
    }

    if(!is.null(shapeBy) || !is.null(shapeBynew)){  # shape by given variable
      if(is.null(shapeBy)) shapeBy = shapeBynew
      if(is.character(shapeBy)){
        shapeByname = shapeBy
        if(shapeBy %in% colnames(x$X)) return(stop('The variable must be categorical'))
        if(length(grep(shapeBy, colnames(x$X)))==0) return(stop('Provide the name of a variable in your dataset or the values of an external variable'))
        mat = x$X[,grep(shapeBy, colnames(x$X))]
        shapeBy = scores_df$shapeBy = dummytovariable(mat, shapeBy)
      } else{
        if(is.numeric(shapeBy[,1]))  return(stop('The variable must be categorical'))
        if(nrow(shapeBy)!=nrow(scores_df)) return(stop('The length of shapeBy variable does not match the number of samples in the dataset'))
        shapeByname = colnames(shapeBy)
        scores_df$shapeBy = factor(shapeBy[,1])
      }
    }

    # Create the plot
    ggp = ggplot(scores_df, aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
      geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
      coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
      expand_limits(x=c(-1,1), y=c(-1,1)) +
      theme_minimal() +
      theme(legend.position = "bottom") +
      labs(title = "biPlot",
           x = paste0('Comp', comp[1], ' (', round(x$explVar[comp[1],'percVar'],2), '%)'),
           y = paste0('Comp', comp[2], ' (', round(x$explVar[comp[2],'percVar'],2), '%)'))


    # Conditional layers based on arguments
    if (!is.null(colBy)) {
      if(num){
        color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
        ggp = ggp +
          aes(color = colBy) +
          scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                midpoint = mean(range(colBy,na.rm = TRUE)),
                                name = colByname,
                                limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
          theme(legend.position = "right") +
          geom_point(shape = as.numeric(shape[1]), size = 3)

      } else{

        if (length(col)>1){
          if (length(col)!= length(unique(scores_df$colBy))) return(stop('Either provide colors for the number of categories in colBy or use the default color palette'))
          custom_colors = if (is.null(col)) setNames(col, unique(scores_df$colBy)) else col
        } else{
          num_unique = length(unique(scores_df$colBy))
          if(num_unique== 2){
            color_palette = colorbiostat(num_unique+1, palette = col)
            custom_colors = setNames(color_palette[-2], unique(scores_df$colBy))
          } else{
            color_palette = colorbiostat(num_unique, palette = col)
            custom_colors = setNames(color_palette, unique(scores_df$colBy))
          }
        }

        ggp = ggp +
          aes(color = colBy, fill = colBy) +
          scale_fill_manual(values = custom_colors, name= colByname) + scale_color_manual(values = custom_colors, name=colByname)+
          geom_point(shape = as.numeric(shape[1]), size = 3)
        if(ellipses){
          ggp = ggp +
            stat_ellipse(aes(group = colBy, fill = colBy), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2)
        }
      }
    } else{
      if (col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial')) col = 'skyblue4'
      ggp = ggp + geom_point(shape = as.numeric(shape[1]), size = 3, color = col)
    }

    if(!is.null(shapeBy)){
      ggp = ggp + geom_point(aes(shape = shapeBy), size = 3) +  # Default color if colBy is NULL
        scale_shape_manual(values = rev(0:18)[1:length(unique(scores_df$shapeBy))], name = shapeByname )
    }

    if(!is.null(labelsSco)) {
      ggp = ggp +
        geom_text(aes(label = labelsSco), size = 3, angle = 60, hjust = 1, vjust = 1)  # Add labels
    }

    #Meter el layer de las variables

    load_dfX = as.data.frame(x$loadingsX[,comp])
    colnames(load_dfX) = c("x", "y")
    load_dfX$type = 'X'

    load_dfY = as.data.frame(x$loadingsY[,comp,drop=FALSE])
    colnames(load_dfY) = c("x", "y")
    load_dfY$type = 'Y'

    load_df = rbind(load_dfX, load_dfY)


    #Re-escalar los loadings para que se vean bien en el plot junto con los scores

    scal_fac = min(
      (max(scores_df[,"x"])-min(scores_df[,"x"])/(max(load_df[,"x"])-min(load_df[,"x"]))),
      (max(scores_df[,"y"])-min(scores_df[,"y"])/(max(load_df[,"y"])-min(load_df[,"y"])))
    )

    if(labels[2]) labels = rownames(load_df) else labels = ''

    if (!is.null(labelTop)) {
      eig = x$explVar[,'eigenVal'][comp]
      cos2 = rowSums(sweep(load_df[, c("x", "y")], 2, sqrt(eig), FUN = "/")^2)
      top_vars = order(cos2, decreasing = T)[1:ceiling(length(cos2) * labelTop)]
      labels[-top_vars] = ''
    }

    if(!is.null(selVars)){
      eig = x$explVar[,'eigenVal'][comp]
      cos2 = rowSums(sweep(load_df[, c("x", "y")], 2, sqrt(eig), FUN = "/")^2)

      top_vars = order(cos2, decreasing = T)[1:ceiling(length(cos2) * selVars)]
      load_df = load_df[top_vars,,drop=FALSE]
      labels = labels[top_vars]
    }

    load_df[,1:2] = load_df[,1:2]*scal_fac*0.5

    #The plot is already created so we only need to show the results by arrows to see the differences with the scores

    loadcol = c('black','red')
    names(loadcol) = c('X','Y')

    if(shape[2] == 'arrow'){
      ggp = ggp + ggnewscale::new_scale_color() + geom_segment(data = load_df, aes(x = 0, y = 0, xend = x, yend = y, color = type), inherit.aes = FALSE,
                                                               arrow = arrow(length = unit(0.2, "cm")))
    } else{
      ggp = ggp + ggnewscale::new_scale_color()  + geom_point(aes(color=type),shape = as.numeric(shape[1]), size = 3)
    }

    if (repel) {
      ggp = ggp + ggrepel::geom_text_repel(data = load_df,aes(x = x, y=y, label = labels, color = type),
                                           inherit.aes = FALSE,
                                           max.overlaps = 100,
                                           box.padding = 0.25,
                                           point.padding = 0.25,
                                           segment.color = "black", show.legend = F) + scale_color_manual(values = loadcol, name = "")
    } else {
      ggp = ggp + geom_text(data = load_df, aes(x = x, y = y, label = labels, color = type),
                            vjust = -0.5, hjust = 0.5, inherit.aes = FALSE, show.legend = F) + scale_color_manual(values = loadcol, name = "")
    }
  }

  return(ggp)
}

biPlotPLSmb = function(x,
                    comp = NULL,
                    col = 'main',
                    colBy = NULL,
                    shape = c(18, 'arrow'),
                    shapeBy = NULL,
                    selVars = NULL,
                    labels = c(FALSE,TRUE),
                    labelTop = NULL, #percentage
                    ellipses = FALSE,
                    repel = TRUE,
                    newObs = NULL) {

  # Primero se plotean los scores y luego se anaden los variables escaladas al plot

  shapeBynew = colBynew = colByd = shapeByd = newObsb = NULL

  if(is.null(comp) & x$ncomp!=1) comp = 1:2

  if(is.null(comp) | length(comp) == 1) {
    return(stop('Warning: biplot not available for models with one component, for more complex visualizations please force the model to extract at least 2 components and consider only the results of the first component \n'))
  } else{
    b_names = names(x$X)

    if (!is.null(newObs)){

      newObs = setNames(lapply(seq_along(newObs), function(i){
        y = newObs[[i]]
        if(!all(sapply(y, is.numeric))) {
          message('Warning: Categorical variables automatically converted to dummy variables and default filters for NAs and CV applied.\n If the user does not want to use any default filtering, consider using Preparing function before executing pca to convert categorical variables into dummies.\n')
          P = Preparing(y, includeFactors = T, CVfilter = -0.01, excludeNA = 0.2)
        } else {
          P = Preparing(y, CVfilter = -0.00001, excludeNA = 1) #Evitar nearZeroVariance variables pero no aplicar ningun filtro extra
        }
        y = P$x

        if(length(setdiff(colnames(x$X[[i]]),colnames(y)))!=0){
          x1 = matrix(0,nrow = nrow(y),ncol = length(setdiff(colnames(x$X[[i]]),colnames(y))))
          colnames(x1) = setdiff(colnames(x$X[[i]]),colnames(y))
          y = cbind(y,x1)
        }

        y = y[,colnames(x$X[[i]])]
        y = sweep(y, 2, x$scaling$center[[i]], FUN = "-")
        y = sweep(y, 2, x$scaling$scale[[i]], FUN = "/")
        return(y)
      }), b_names)
    }

    for (i in 1:length(x$X)) {
      scores_df = as.data.frame(x$BscoresX[[i]][,comp])
      colnames(scores_df) = c("x", "y")

      if(!is.null(newObs)){

        newObsb = newObs[[i]]

        #Habra que tener en cuenta el caso de que la nueva matriz de datos pueda contener valores faltantes.
        if(any(is.na(newObs))){
          x$loadings = x$BloadingsX[[i]]
          scores_new = project.obs.nipals(x, newObsb, comp)
        } else{
          scores_new = (as.matrix(newObsb) %*% x$BloadingsX[[i]])[,comp]
        }
        shapeBynew = colBynew = data.frame(c(rep('modelObs',nrow(scores_df)),rep('newObs', nrow(scores_new))), fix.empty.names = F)
        colnames(scores_new) = c("x", "y")
        scores_df = rbind(scores_df, scores_new)
      }

      if (labels[1]) labelsSco = rownames(scores_df) else labelsSco = NULL

      if(!is.null(colBy) || !is.null(colBynew)) {  # col by given variable or by a variable in the original dataset

        if(is.null(colBy)) colBy = colBynew
        if(!is.null(colBy)) x$X[[i]] = rbind(x$X[[i]],newObsb)

        if(is.character(colBy)){
          if(!is.null(colBy) && !is.null(newObs)) return(stop('In MBPCA it is not possible to use colBy with newObsersations'))
          conc = do.call(cbind, x$X)
          colByname = colBy
          if (colBy %in% colnames(conc)) {
            scores_df$colBy = conc[,colBy]
            colBy =  conc[,colBy]
            num = TRUE
          }
          else if (length(grep(colBy, colnames(conc)))!=0){
            mat = conc[,grep(colBy, colnames(conc))]
            colBy = scores_df$colBy = dummytovariable(mat, colBy)
            num = FALSE
          }
          else return(stop('Provide the name of a variable in your dataset or the values of an external variable'))

        } else{
          colByd = T
          if(nrow(colBy)!=nrow(scores_df)) return(stop('The length of colBy variable does not match the number of samples in the dataset'))
          colByname = colnames(colBy)
          if(is.numeric(colBy[,1])){
            num = TRUE
            scores_df$colBy = colBy[,1]
          } else {
            num = FALSE
            scores_df$colBy = factor(colBy[,1])
          }
        }
      }

      if(!is.null(shapeBy) || !is.null(shapeBynew)){  # shape by given variable
        if(is.null(shapeBy)) shapeBy = shapeBynew
        if(is.character(shapeBy)){
          conc = do.call(cbind, x$X)
          shapeByname = shapeBy
          if(shapeBy %in% colnames(conc)) return(stop('The variable must be categorical'))
          if(length(grep(shapeBy, colnames(conc)))==0) return(stop('Provide the name of a variable in your dataset or the values of an external variable'))
          mat = conc[,grep(shapeBy, colnames(conc))]
          shapeBy = scores_df$shapeBy = dummytovariable(mat, shapeBy)
        } else{
          shapeByd = T
          if(is.numeric(shapeBy[,1]))  return(stop('The variable must be categorical'))
          if(nrow(shapeBy)!=nrow(scores_df)) return(stop('The length of shapeBy variable does not match the number of samples in the dataset'))
          shapeByname = colnames(shapeBy)
          scores_df$shapeBy = factor(shapeBy[,1])
        }
      }

      # Create the plot
      ggp = ggplot(scores_df, aes(x = x, y = y)) +
        geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
        geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
        coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
        expand_limits(x=c(-1,1), y=c(-1,1)) +
        theme_minimal() +
        theme(legend.position = "bottom") +
        labs(title = paste0("biPlot for ", b_names[i], " block"),
             x = paste0('Comp', comp[1], ' (', round(x$BexplVar[[i]][comp[1],'percVar'],2), '%)'),
             y = paste0('Comp', comp[2], ' (', round(x$BexplVar[[i]][comp[2],'percVar'],2), '%)'))


      # Conditional layers based on arguments
      if (!is.null(colBy)) {
        if(num){
          color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
          ggp = ggp +
            aes(color = colBy) +
            scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                  midpoint = mean(range(colBy,na.rm = TRUE)),
                                  name = colByname,
                                  limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                  breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
            theme(legend.position = "right") +
            geom_point(shape = as.numeric(shape[1]), size = 3)

        } else{

          if (length(col)>1){
            if (length(col)!= length(unique(scores_df$colBy))) return(stop('Either provide colors for the number of categories in colBy or use the default color palette'))
            custom_colors = if (is.null(col)) setNames(col, unique(scores_df$colBy)) else col
          } else{
            num_unique = length(unique(scores_df$colBy))
            if(num_unique== 2){
              color_palette = colorbiostat(num_unique+1, palette = col)
              custom_colors = setNames(color_palette[-2], unique(scores_df$colBy))
            } else{
              color_palette = colorbiostat(num_unique, palette = col)
              custom_colors = setNames(color_palette, unique(scores_df$colBy))
            }
          }

          ggp = ggp +
            aes(color = colBy, fill = colBy) +
            scale_fill_manual(values = custom_colors, name= colByname) + scale_color_manual(values = custom_colors, name=colByname)+
            geom_point(shape = as.numeric(shape[1]), size = 3)
          if(ellipses){
            ggp = ggp +
              stat_ellipse(aes(group = colBy, fill = colBy), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2)
          }
        }
        if(is.null(colByd)){
          colBy = colByname
          if(colBy=='') colBy = NULL
        }
      } else{
        if (col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial')) col = 'skyblue4'
        ggp = ggp + geom_point(shape = as.numeric(shape[1]), size = 3, color = col)
      }

      if(!is.null(shapeBy)){
        ggp = ggp + geom_point(aes(shape = shapeBy), size = 3) +  # Default color if colBy is NULL
          scale_shape_manual(values = rev(0:18)[1:length(unique(scores_df$shapeBy))], name = shapeByname )
        if(is.null(shapeByd)){
          shapeBy = shapeByname
          if(shapeBy=='') shapeBy = NULL
        }
      }

      if(!is.null(labelsSco)) {
        ggp = ggp +
          geom_text(aes(label = labelsSco), size = 3, angle = 60, hjust = 1, vjust = 1)  # Add labels
      } else{
        labels[1] = FALSE
      }

      #Meter el layer de las variables

      load_df = as.data.frame(x$BloadingsX[[i]][,comp])
      colnames(load_df) = c("x", "y")

      #Re-escalar los loadings para que se vean bien en el plot junto con los scores

      scal_fac = min(
        (max(scores_df[,"x"])-min(scores_df[,"x"])/(max(load_df[,"x"])-min(load_df[,"x"]))),
        (max(scores_df[,"y"])-min(scores_df[,"y"])/(max(load_df[,"y"])-min(load_df[,"y"])))
      )

      if(labels[2]) labelsLoad = rownames(load_df) else labelsLoad = ''

      if (!is.null(labelTop)) {
        contrib = rowSums(load_df^2)
        top_vars = order(contrib, decreasing = T)[1:ceiling(length(contrib) * labelTop)]
        labelsLoad[-top_vars] = ''
      }

      if(!is.null(selVars)){
        contrib = rowSums(load_df^2)
        top_vars = order(contrib, decreasing = T)[1:ceiling(length(contrib) * selVars)]
        load_df = load_df[top_vars,,drop=FALSE]
        labelsLoad = labelsLoad[top_vars]
      }

      load_df = load_df*scal_fac*0.5

      #The plot is already created so we only need to show the results by arrows to see the differences with the scores

      if(shape[2] == 'arrow'){
        ggp = ggp + geom_segment(data = load_df, aes(x = 0, y = 0, xend = x, yend = y), inherit.aes = FALSE,
                                 arrow = arrow(length = unit(0.2, "cm")), color = 'black')
      } else{
        ggp = ggp + geom_point(shape = as.numeric(shape[1]), size = 3, color = 'black')
      }

      if (repel) {
        ggp = ggp + ggrepel::geom_text_repel(data = load_df,aes(x = x, y=y, label = labelsLoad),
                                             inherit.aes = FALSE,
                                             max.overlaps = 100,
                                             box.padding = 0.25,
                                             point.padding = 0.25,
                                             segment.color = "black", show.legend = F)
      } else {
        ggp = ggp + geom_text(data = load_df, aes(x = x, y = y, label = labelsLoad),
                              vjust = -0.5, hjust = 0.5, inherit.aes = FALSE, show.legend = F)
      }
      print(ggp)
      labels[2] = if(all(labelsLoad==''))  F else T
    }

    scores_df = as.data.frame(x$SscoresX[,comp])
    colnames(scores_df) = c("x", "y")

    if(!is.null(newObs)){

      if(any(unlist(lapply(x$X, is.na)))){
        return(stop('NAs are not allowed in new observations to plot super scores'))
      } else{
        x$Bloadings = x$BloadingsX
        scores_new = project.obs.nipalsmb(x, newObs, comp)
      }
      shapeBynew = colBynew = data.frame(c(rep('modelObs',nrow(scores_df)),rep('newObs', nrow(scores_new))), fix.empty.names = F)
      colnames(scores_new) = c("x", "y")
      scores_df = rbind(scores_df, scores_new)
    }

    if (labels[1]) labelsSco = rownames(scores_df) else labelsSco = NULL

    if(!is.null(colBy) || !is.null(colBynew)) {  # col by given variable or by a variable in the original dataset

      if(is.null(colBy)) colBy = colBynew

      if(is.character(colBy)){
        colByname = colBy
        conc = do.call(cbind, x$X)
        if (colBy %in% colnames(conc)) {
          scores_df$colBy = conc[,colBy]
          colBy =  conc[,colBy]
          num = TRUE
        }
        else if (length(grep(colBy, colnames(conc)))!=0){
          mat = conc[,grep(colBy, colnames(conc))]
          colBy = scores_df$colBy = dummytovariable(mat, colBy)
          num = FALSE
        }
        else return(stop('Provide the name of a variable in your dataset or the values of an external variable'))

      } else{
        if(nrow(colBy)!=nrow(scores_df)) return(stop('The length of colBy variable does not match the number of samples in the dataset'))
        colByname = colnames(colBy)
        if(is.numeric(colBy[,1])){
          num = TRUE
          scores_df$colBy = colBy[,1]
        } else {
          num = FALSE
          scores_df$colBy = factor(colBy[,1])
        }
      }
    }

    if(!is.null(shapeBy) || !is.null(shapeBynew)){  # shape by given variable
      if(is.null(shapeBy)) shapeBy = shapeBynew
      if(is.character(shapeBy)){
        shapeByname = shapeBy
        conc = do.call(cbind, x$X)
        if(shapeBy %in% colnames(conc)) return(stop('The variable must be categorical'))
        if(length(grep(shapeBy, colnames(conc)))==0) return(stop('Provide the name of a variable in your dataset or the values of an external variable'))
        mat = conc[,grep(shapeBy, colnames(conc))]
        shapeBy = scores_df$shapeBy = dummytovariable(mat, shapeBy)
      } else{
        if(is.numeric(shapeBy[,1]))  return(stop('The variable must be categorical'))
        if(nrow(shapeBy)!=nrow(scores_df)) return(stop('The length of shapeBy variable does not match the number of samples in the dataset'))
        shapeByname = colnames(shapeBy)
        scores_df$shapeBy = factor(shapeBy[,1])
      }
    }

    # Create the plot
    ggp = ggplot(scores_df, aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +  # Horizontal dashed line
      geom_vline(xintercept = 0, linetype = "dashed") +  # Vertical dashed line
      coord_fixed(ratio = 1) +  # Maintain 1:1 aspect ratio and x-limits
      expand_limits(x=c(-1,1), y=c(-1,1)) +
      theme_minimal() +
      theme(legend.position = "bottom") +
      labs(title = "super biPlot ",
           x = paste0('Comp', comp[1], ' (', round(x$explVar[comp[1],'percVar'],2), '%)'),
           y = paste0('Comp', comp[2], ' (', round(x$explVar[comp[2],'percVar'],2), '%)'))


    # Conditional layers based on arguments
    if (!is.null(colBy)) {
      if(num){
        color_palette = if(length(col)>1) if(length(col)==2) c(col[2], 'white', col[1]) else c(col[3], col[2], col[1]) else colorbiostat(3, palette = col)
        ggp = ggp +
          aes(color = colBy) +
          scale_color_gradient2(low = color_palette[3] ,mid = color_palette[2], high = color_palette[1],
                                midpoint = mean(range(colBy,na.rm = TRUE)),
                                name = colByname,
                                limits = c(min(colBy,na.rm = TRUE), max(colBy,na.rm = TRUE)),
                                breaks = pretty(range(colBy,na.rm = TRUE), n = 5))+
          theme(legend.position = "right") +
          geom_point(shape = as.numeric(shape[1]), size = 3)

      } else{

        if (length(col)>1){
          if (length(col)!= length(unique(scores_df$colBy))) return(stop('Either provide colors for the number of categories in colBy or use the default color palette'))
          custom_colors = if (is.null(col)) setNames(col, unique(scores_df$colBy)) else col
        } else{
          num_unique = length(unique(scores_df$colBy))
          if(num_unique== 2){
            color_palette = colorbiostat(num_unique+1, palette = col)
            custom_colors = setNames(color_palette[-2], unique(scores_df$colBy))
          } else{
            color_palette = colorbiostat(num_unique, palette = col)
            custom_colors = setNames(color_palette, unique(scores_df$colBy))
          }
        }

        ggp = ggp +
          aes(color = colBy, fill = colBy) +
          scale_fill_manual(values = custom_colors, name= colByname) + scale_color_manual(values = custom_colors, name=colByname)+
          geom_point(shape = as.numeric(shape[1]), size = 3)
        if(ellipses){
          ggp = ggp +
            stat_ellipse(aes(group = colBy, fill = colBy), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2)
        }
      }
    } else{
      if (col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial')) col = 'skyblue4'
      ggp = ggp + geom_point(shape = as.numeric(shape[1]), size = 3, color = col)
    }

    if(!is.null(shapeBy)){
      ggp = ggp + geom_point(aes(shape = shapeBy), size = 3) +  # Default color if colBy is NULL
        scale_shape_manual(values = rev(0:18)[1:length(unique(scores_df$shapeBy))], name = shapeByname )
    }

    if(!is.null(labelsSco)) {
      ggp = ggp +
        geom_text(aes(label = labelsSco), size = 3, angle = 60, hjust = 1, vjust = 1)  # Add labels
    }

    #Meter el layer de las variables

    load_df = as.data.frame(x$Sweights[,comp,drop=FALSE])
    colnames(load_df) = c("x", "y")

    #Re-escalar los loadings para que se vean bien en el plot junto con los scores

    scal_fac = min(
      (max(scores_df[,"x"])-min(scores_df[,"x"])/(max(load_df[,"x"])-min(load_df[,"x"]))),
      (max(scores_df[,"y"])-min(scores_df[,"y"])/(max(load_df[,"y"])-min(load_df[,"y"])))
    )

    if(labels[2]) labelsLoad = rownames(load_df) else labelsLoad = ''

    if (!is.null(labelTop)) {
      contrib = rowSums(load_df^2)
      top_vars = order(contrib, decreasing = T)[1:ceiling(length(contrib) * labelTop)]
      labelsLoad[-top_vars] = ''
    }

    if(!is.null(selVars)){
      contrib = rowSums(load_df^2)
      top_vars = order(contrib, decreasing = T)[1:ceiling(length(contrib) * selVars)]
      load_df = load_df[top_vars,,drop=FALSE]
      labelsLoad = labelsLoad[top_vars]
    }

    load_df = load_df*scal_fac*0.5

    #The plot is already created so we only need to show the results by arrows to see the differences with the scores

    if(shape[2] == 'arrow'){
      ggp = ggp + geom_segment(data = load_df, aes(x = 0, y = 0, xend = x, yend = y), inherit.aes = FALSE,
                               arrow = arrow(length = unit(0.2, "cm")), color = 'black')
    } else{
      ggp = ggp + geom_point(shape = as.numeric(shape[1]), size = 3, color = 'black')
    }

    if (repel) {
      ggp = ggp + ggrepel::geom_text_repel(data = load_df,aes(x = x, y=y, label = labelsLoad),
                                           inherit.aes = FALSE,
                                           max.overlaps = 100,
                                           box.padding = 0.25,
                                           point.padding = 0.25,
                                           segment.color = "black", show.legend = F)
    } else {
      ggp = ggp + geom_text(data = load_df, aes(x = x, y = y, label = labelsLoad),
                            vjust = -0.5, hjust = 0.5, inherit.aes = FALSE, show.legend = F)
    }

    print(ggp)
  }
  return(NULL)
}


# R2 ------------------------------------------------------------

# x: Object returned by pca, pls or plsda functions

R2varcomp = function(x, col, selVars = NULL) {

  X = x$X
  if(any(is.na(x$X))) X = imputeNipals(x, scaled = T)
  SCT = colSums(X**2, na.rm = T)
  mat = NULL

  # Loop through components and calculate cumulative R2 for each
  for (i in 1:x$ncomp) {
    Loadings = x$loadings[,1:i, drop=FALSE]
    Scores = x$scores[,1:i, drop=FALSE]
    Xest = tcrossprod(Scores, Loadings)
    SCE = colSums(Xest**2)
    R2 = SCE / SCT
    mat = rbind(mat, R2)

  }

  if(!is.null(selVars)) mat = mat[,order(mat[x$ncomp,],decreasing = T)[1:ceiling(ncol(mat) * selVars)],drop=FALSE]

  mat1 = mat

  # Calculate incremental R2 for each component
  if (nrow(mat1) > 1) {
    for (i in 2:nrow(mat1)) {
      mat1[i, ] = mat[i, ] - mat[i - 1, ]
    }
  }

  components = rownames(mat1) =  as.character(1:x$ncomp)
  variables = colnames(mat1)

  component_vec = rep(components, each = length(variables))
  variable_vec = rep(variables, times = length(components))
  R2_vec = as.vector(t(mat1))

  plot_df = data.frame(
    Component = component_vec,
    Variable = variable_vec,
    R2 = R2_vec)

  if ((length(col) == 1 && !(col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial'))) || length(col)>1){
    if (length(col)!= length(components)) return(stop('Either provide colors for the number of components or use one of the default color palettes'))
    custom_colors = setNames(col, unique(plot_df$Component))
  } else{
    num_unique = length(unique(plot_df$Component))
    if(num_unique== 2){
      color_palette = colorbiostat(num_unique+1, palette = col)
      custom_colors = setNames(color_palette[-2], unique(plot_df$Component))
    } else{
      color_palette = colorbiostat(num_unique, palette = col)
      custom_colors = setNames(color_palette, unique(plot_df$Component))
    }
  }

  ggp = ggplot(plot_df, aes(x = Variable, y = R2, fill = Component)) +
    geom_col() +
    scale_fill_manual(values = custom_colors) +
    theme_minimal() +
    labs(title = "Explained R² per Variable in Comp",
         x = "Variable",
         y = "Explained R²X",
         fill = "Comp") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right")

  return(ggp)
}

R2varcompY = function(x, col, selVars = NULL) {

  Y = x$Y
  SCTY = colSums(Y**2, na.rm = T)
  matY = NULL

  # Loop through components and calculate cumulative R2 for each
  for (i in 1:x$ncomp) {
    LoadingsY = x$loadingsY[,1:i, drop=FALSE]
    Scores = x$scores[,1:i, drop=FALSE]
    Yest = tcrossprod(Scores, LoadingsY)
    SCEY = colSums(Yest**2)
    R2Y = SCEY / SCTY
    matY = rbind(matY, R2Y)
  }

  if(!is.null(selVars)) matY = matY[,order(matY[x$ncomp,],decreasing = T)[1:ceiling(ncol(matY) * selVars)],drop=FALSE]

  mat1Y = matY
  if (nrow(mat1Y) > 1) {
    for (i in 2:nrow(mat1Y)) {
      mat1Y[i, ] = matY[i, ] - matY[i - 1, ]
    }
  }

  components = rownames(mat1Y) =as.character(1:x$ncomp)
  variablesY = colnames(mat1Y)

  component_vecY = rep(components, each = length(variablesY))
  variable_vecY = rep(variablesY, times = length(components))
  R2_vecY = as.vector(t(mat1Y))

  plot_df = data.frame(
    Component = component_vecY,
    Variable = variable_vecY,
    R2 = R2_vecY)

  if ((length(col) == 1 && !(col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial'))) || length(col)>1){
    if (length(col)!= length(components)) return(stop('Either provide colors for the number of components or use one of the default color palettes'))
    custom_colors = setNames(col, unique(plot_df$Component))
  } else{
    num_unique = length(unique(plot_df$Component))
    if(num_unique== 2){
      color_palette = colorbiostat(num_unique+1, palette = col)
      custom_colors = setNames(color_palette[-2], unique(plot_df$Component))
    } else{
      color_palette = colorbiostat(num_unique, palette = col)
      custom_colors = setNames(color_palette, unique(plot_df$Component))
    }
  }

  ggp = ggplot(plot_df, aes(x = Variable, y = R2, fill = Component)) +
    geom_col() +
    scale_fill_manual(values = custom_colors) +
    theme_minimal() +
    labs(title = "Explained R² per Variable in Comp",
         x = "Variable",
         y = "Explained R²Y",
         fill = "Comp") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right")

  return(ggp)
}

R2varcompmb = function(x, col, selVars = NULL) {

  b_names = names(x$X)

  for( i in 1:length(x$X)){
    X = x$X[[i]]
    SCT = colSums(X**2, na.rm = T)
    mat = NULL

    # Loop through components and calculate cumulative R2 for each
    for (j in 1:x$ncomp) {
      Loadings = x$Bloadings[[i]][,1:j, drop=FALSE]
      Scores = x$Bscores[[i]][,1:j, drop=FALSE]
      Xest = Scores %*% t(Loadings)
      SCE = colSums(Xest**2)
      R2 = SCE / SCT
      mat = rbind(mat, R2)
    }

    if(!is.null(selVars)) mat = mat[,order(mat[x$ncomp,],decreasing = T)[1:ceiling(ncol(mat) * selVars)],drop=FALSE]

    mat1 = mat

    # Calculate incremental R2 for each component
    if (nrow(mat1) > 1) {
      for (j in 2:nrow(mat1)) {
        mat1[j, ] = mat[j, ] - mat[j - 1, ]
      }
    }

    components = rownames(mat1) = as.character(1:x$ncomp)
    variables = colnames(mat1)

    component_vec = rep(components, each = length(variables))
    variable_vec = rep(variables, times = length(components))
    R2_vec = as.vector(t(mat1))

    plot_df = data.frame(
      Component = component_vec,
      Variable = variable_vec,
      R2 = R2_vec)

    if ((length(col) == 1 && !(col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial'))) || length(col)>1){
      if (length(col)!= length(components)) return(stop('Either provide colors for the number of components or use one of the default color palettes'))
      custom_colors = setNames(col, unique(plot_df$Component))
    } else{
      num_unique = length(unique(plot_df$Component))
      if(num_unique== 2){
        color_palette = colorbiostat(num_unique+1, palette = col)
        custom_colors = setNames(color_palette[-2], unique(plot_df$Component))
      } else{
        color_palette = colorbiostat(num_unique, palette = col)
        custom_colors = setNames(color_palette, unique(plot_df$Component))
      }
    }

    ggp = ggplot(plot_df, aes(x = Variable, y = R2, fill = Component)) +
      geom_col() +
      scale_fill_manual(values = custom_colors) +
      theme_minimal() +
      labs(title = paste0("Explained R²X per Variable in Comp for ",b_names[i], " block" ),
           x = "Variable",
           y = "Explained R²",
           fill = "Comp") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "right")

    print(ggp)
  }

  return(NULL)

}

# PLS validation plot -----

validationPlot = function(x, col = col){

  R = x$input$perm

  pR2Y = sum(x$validation$R2 > x$summary$cumR2Y[x$ncomp])/ R
  pQ2 = sum(x$validation$Q2 > x$summary$cumQ2[x$ncomp])/ R

  validation_long = data.frame(
    Similarity = rep(x$validation$Similarity, 2),
    Metric     = rep(c("R2", "Q2"), each = nrow(x$validation)),
    Value      = c(x$validation$R2, x$validation$Q2)
  )

  R2 = x$summary$cumR2Y[x$ncomp]
  Q2 = x$summary$cumQ2[x$ncomp]

  if ((length(col) == 1 && !(col %in% c('main', 'complete', 'cblindfriendly', 'sunshine','hot','warm','grass','oficial'))) || length(col)>1){
    if (length(col)!= 2) return(stop('Either provide 2 colors or use one of the default color palettes'))
    custom_colors = setNames(col, unique(validation_long$Metric))
  } else{
    color_palette = colorbiostat(3, palette = col)
    custom_colors = setNames(color_palette[-2], unique(validation_long$Metric))
  }

  ggp = ggplot(validation_long, aes(x = Similarity, y = Value, color = Metric)) +
    geom_point(size = 3) +
    scale_color_manual(values = custom_colors) +
    geom_hline(yintercept = R2, color = custom_colors[1], linetype = "dashed") +
    geom_hline(yintercept = Q2, color = custom_colors[2], linetype = "dashed") +
    theme_minimal() +
    labs(x = "Similarity(Y, Yperm)", y = "Performance (R2Y or Q2)",title = 'Model validation', subtitle = paste('pR2Y =',pR2Y,', pQ2 =',pQ2))

  return(ggp)

}

# Prediction -------------

plsPredict = function(x, new = NULL, plot = TRUE) {
  ## proyectar nuevas observaciones antes de predecir

  if(x$input$algo=='nipals'){

    x$explVar = data.frame("comp" = factor(1:x$ncomp),
                           "percVar" = round(100*x$summary$R2X,4),
                           "cumPercVar" = round(100*x$summary$cumR2X,4))
    x$scores = x$scoresX

    if(plot){
      ggp = scorePlot(x, newObs = new)
      print(ggp + labs(title = "Score Plot X space"))
    }

    if (!is.null(new)){
      new = as.data.frame(new)
      new = new[,colnames(x$X)]

      new = sweep(new, 2, x$scaling$center, FUN = "-")
      new = sweep(new, 2, x$scaling$scale, FUN = "/")
    } else new= x$X

    if(any(rowSums(is.na(new))>0)){
      scores = project.obs.nipals.pls(x, new, 1:x$ncomp)
      prediction = tcrossprod(scores, x$loadingsY)
    } else{
      prediction = as.matrix(new) %*% x$coefficients
    }
    prediction = sweep(prediction, 2, x$scaling$scaleY, FUN = "*")
    yPred = sweep(prediction, 2, x$scaling$centerY, FUN = "+")

  } else{

    if(!inherits(new, "list")) return(stop('Please provide the new data structured in blocks'))

    x$explVar = data.frame("comp" = factor(1:x$ncomp),
                           "percVar" = round(100*x$summary$R2X,4),
                           "cumPercVar" = round(100*x$summary$cumR2X,4))
    x$Bscores = x$BscoresX; x$Sscores = x$SscoresX

    if(plot) scorePlotmb(x, newObs = new)

    if(!is.null(new)){
      new = lapply(new, as.matrix)
      b_names = names(x$X)
      new = setNames(lapply(b_names, function(b) new[[b]][,colnames(x$X[[b]])]),b_names)

      centrado = x$scaling$center
      escalado = x$scaling$scale

      new = setNames(lapply(seq_along(new), function(b) {
        tmp = sweep(new[[b]], 2, centrado[[b]], "-")
        return(sweep(tmp, 2, escalado[[b]], "/"))
      }),b_names)
    } else new= x$X

    if(any(unlist(lapply(new, function(x) any(rowSums(is.na(x))>0))))){
      return(stop('NAs are not allowed in new observations. Consider using PLS with block-scaling rather than MBPLS'))
    } else{
      prediction = do.call('+',lapply(b_names, function(b) as.matrix(new[[b]])%*%x$block_coefficients[[b]]))
    }

    prediction = sweep(prediction, 2, x$scaling$scaleY, FUN = "*")
    yPred = sweep(prediction, 2, x$scaling$centerY, FUN = "+")

  }

  return(yPred)

}

plsdaPredict = function(x, new = NULL, plot = TRUE) {
  ## proyectar nuevas observaciones antes de predecir
  softmax = function (y) exp(y)/sum(exp(y))

  if(x$input$algo=='nipals'){

    x$explVar = data.frame("comp" = factor(1:x$ncomp),
                           "percVar" = round(100*x$summary$R2X,4),
                           "cumPercVar" = round(100*x$summary$cumR2X,4))
    x$scores = x$scoresX

    if(plot){
      ggp = scorePlot(x, newObs = new)
      print(ggp + labs(title = "Score Plot X space"))
    }

    if(!is.null(new)){
      new = as.data.frame(new)
      new = new[,colnames(x$X)]

      new = sweep(new, 2, x$scaling$center, FUN = "-")
      new = sweep(new, 2, x$scaling$scale, FUN = "/")
    } else new = x$X

    if(any(rowSums(is.na(new))>0)){
      scores = project.obs.nipals.pls(x, new, 1:x$ncomp)
      prediction = tcrossprod(scores, x$loadingsY)
    } else{
      prediction = as.matrix(new) %*% x$coefficients
    }
    prediction = sweep(prediction, 2, x$scaling$scaleY, FUN = "*")
    ypred = sweep(prediction, 2, x$scaling$centerY, FUN = "+")
    yprob = t(apply(ypred, 1, softmax))
    Class = as.data.frame(sub(".*_","", colnames(ypred)[apply(ypred, 1, which.max)]))
    colnames(Class) = unique(sub("_.*","", colnames(ypred)[apply(ypred, 1, which.max)]))

  } else{

    if(!inherits(new, "list")) return(stop('Please provide the new data structured in blocks'))

    x$explVar = data.frame("comp" = factor(1:x$ncomp),
                           "percVar" = round(100*x$summary$R2X,4),
                           "cumPercVar" = round(100*x$summary$cumR2X,4))
    x$Bscores = x$BscoresX; x$Sscores = x$SscoresX

    if(plot) scorePlotmb(x, newObs = new)

    if(!is.null(new)){
      new = lapply(new, as.matrix)
      b_names = names(x$X)
      new = setNames(lapply(b_names, function(b) new[[b]][,colnames(x$X[[b]])]),b_names)

      centrado = x$scaling$center
      escalado = x$scaling$scale

      new = setNames(lapply(seq_along(new), function(b) {
        tmp = sweep(new[[b]], 2, centrado[[b]], "-")
        return(sweep(tmp, 2, escalado[[b]], "/"))
      }),b_names)
    } else new = x$X

    if(any(unlist(lapply(new, function(x) any(rowSums(is.na(x))>0))))){
      return(stop('NAs are not allowed in new observations. Consider using PLS with block-scaling rather than MBPLS'))
    } else{
      b_names = names(x$X)
      block_coef = lapply(x$coefficients, function(b) apply(b[,,1:x$ncomp, drop = FALSE], c(1,2), sum))
      prediction = do.call('+',lapply(b_names, function(b) as.matrix(new[[b]])%*%block_coef[[b]]))
    }

    prediction = sweep(prediction, 2, x$scaling$scaleY, FUN = "*")
    ypred = sweep(prediction, 2, x$scaling$centerY, FUN = "+")
    yprob = t(apply(ypred, 1, softmax))
    Class = as.data.frame(sub(".*_","", colnames(ypred)[apply(ypred, 1, which.max)]))
    colnames(Class) = unique(sub("_.*","", colnames(ypred)[apply(ypred, 1, which.max)]))

  }

  return(list('yPred' = ypred, 'yProb' = yprob, 'Class' = Class))

}

multilevelPredict = function(x, design = NULL, new = NULL, plot = TRUE) {

  softmax = function (y) exp(y)/sum(exp(y))

  x$model$Xm = x$Xm
  x$model$newdesign = design

  x$model$explVar = data.frame("comp" = factor(1:x$model$ncomp),
                               "percVar" = round(100*x$model$summary$R2X,4),
                               "cumPercVar" = round(100*x$model$summary$cumR2X,4))
  x$model$scores = x$model$scoresX

  if(plot){
    ggp = scorePlot(x$model, newObs = new)
    print(ggp + labs(title = "Score Plot X space"))
  }

  if(!is.null(new)){
    new = as.data.frame(new)
    new = new[,colnames(x$model$X)]

    new = sweep(new, 2, as.numeric(x$Xm[1,colnames(x$model$X)]), FUN = "-")

    newW = new
    #Calculate the within subject variation (differences within groups of subjects) (el de interes) (total variation due to the treatment)
    design = as.data.frame(design)
    if(all(order(rownames(design))!= order(rownames(new)))) rownames(design) = rownames(new)
    design = design[rownames(new),,drop=FALSE]
    colnames(design) = c('group')

    for (g in unique(design$group)){
      idx <- g == design$group
      newW[idx,] = sweep(newW[idx,,drop=FALSE],2, colMeans(newW[idx,,drop=FALSE]))
    }

    newW = sweep(newW, 2, x$model$scaling$center, FUN = "-")
    newW = sweep(newW, 2, x$model$scaling$scale, FUN = "/")
  } else newW = x$model$X

  if(any(rowSums(is.na(newW))>0)){
    scores = project.obs.nipals.pls(x$model, newW, 1:x$model$ncomp)
    prediction = tcrossprod(scores, x$model$loadingsY)
  }else{
    prediction = as.matrix(newW) %*% x$model$coefficients
  }

  if(x$input$method == 'plsda'){
    prediction = sweep(prediction, 2, x$model$scaling$scaleY, FUN = "*")
    ypred = sweep(prediction, 2, x$model$scaling$centerY, FUN = "+")
    yprob = t(apply(ypred, 1, softmax))
    Class = as.data.frame(sub(".*_","", colnames(ypred)[apply(ypred, 1, which.max)]))
    colnames(Class) = unique(sub("_.*","", colnames(ypred)[apply(ypred, 1, which.max)]))
    return(list('yPred' = ypred, 'yProb' = yprob, 'Class' = Class))
  }

  if(x$input$method == 'pls'){
    prediction = sweep(prediction, 2, x$model$scaling$scaleY, FUN = "*")
    yPred = sweep(prediction, 2, x$model$scaling$centerY, FUN = "+")

    return(yPred)
  }
}

# Variable selection ---------

### Jack-knifed pvalues

p.jack = function(coef, coef_cv, A, alpha) {

  dims = dim(coef_cv)
  kX = dims[2]; kY = dims[3]; nCV = dims[4]
  coef_cv_a = array(0, dim = c(kX, kY, nCV))
  var_coef = CI_coef = UCI_coef = LCI_coef = pval = matrix(0, nrow = kX, ncol = kY, dimnames = dimnames(coef))

  # Jack-Knife correction factor dependent on the folds
  g = (nCV - 1) / nCV

  # Critical value t-student distribution
  Tc = qt(1 - alpha/2, df = nCV)

  for (kCV in 1:nCV) {
    coef_cv_a[,,kCV] = coef_cv[A,,,kCV]
  }

  # Compute Jack-Knife confidence intervals
  for (j in 1:kY) {
    for (i in 1:kX) {

      coef_ija = coef_cv_a[i, j, ]
      var_coef[i, j] = g * sum((coef[i, j] - coef_ija)^2)
      estJK = sqrt(var_coef[i, j])
      # Compute CI
      CI_coef[i, j] = Tc * estJK
      UCI_coef[i, j] = coef[i, j] + CI_coef[i, j]
      LCI_coef[i, j] = coef[i, j] - CI_coef[i, j]

      pval[i,j] = 2*pt(abs(coef[i, j]/estJK), df = nCV, lower.tail = FALSE)

    }
  }

  return(list(
    UCI_coef = UCI_coef,
    LCI_coef = LCI_coef,
    pval = pval
  ))
}

JK = function(m, alpha = 0.05) {

  ## Jack-Knife by LOO procedure using p.jack()
  if (m$input$algo == 'nipals') {

    coef = as.matrix(m$coefficients)
    X = as.matrix(m$input$X); Y = as.matrix(m$input$Y)
    kX = nrow(coef); kY = ncol(coef)

    if (m$input$model == 'plsda') Y = as.matrix(Preparing(Y)$x)

    coef_cv = array(0, dim = c(1, kX, kY, nrow(X)))

    for (i in 1:nrow(X)) {

      ## Scaling X
      x = X[-i,, drop = FALSE]
      y = Y[-i,, drop = FALSE]

      if (m$input$scalingType != 'none') {
        escalado = Scaling(x, scaling = m$input$scalingType, blocks = m$input$blocks)
        x = escalado$x
      }

      ## Scaling Y
      if (m$input$scalingTypeY != 'none') {
        escaladoY = Scaling(y, scaling = m$input$scalingTypeY, blocks = m$input$blocks)
        y = escaladoY$x
      }

      ## Modelo PLS
      mypls = nipals_pls(x, y, ncomp = m$ncomp)

      if (nrow(mypls$coefficients) < kX) {
        exclvar=setdiff(rownames(coef),rownames(mypls$coefficients))
        b = matrix(0, nrow = length(exclvar), ncol = kY)
        rownames(b) = exclvar
        colnames(b) = colnames(mypls$coefficients)
        mypls$coefficients=rbind(mypls$coefficients,b)
      }

      order = match(rownames(coef), rownames(mypls$coefficients))
      coef_cv[1, , , i] = mypls$coefficients[order, , drop = FALSE]
    }

    Jack = p.jack(coef = coef, coef_cv = coef_cv, A = 1, alpha = alpha)

  }

  if (m$input$algo == 'mbpls' | m$input$algo == 'mbplsda') {

    coef = m$coefficients
    X = m$input$X; Y = as.matrix(m$input$Y); kY = ncol(Y)

    if (m$input$model == 'plsda') Y = as.matrix(Preparing(Y)$x)

    coef_cv = lapply(seq_along(X), function(b) array(0, dim = c(1, ncol(X[[b]]), kY, nrow(X[[1]]))))

    for (i in 1:nrow(X[[1]])) {

      ## Scaling X
      x = lapply(X, function(blk) blk[-i, , drop = FALSE])
      y = Y[-i, , drop = FALSE]

      if (m$input$scalingType != 'none') {
        escalado = lapply(x, function(blk) Scaling(blk, scaling = m$input$scalingType, blocks = NULL))
        x = lapply(escalado, `[[`, "x")
      }

      ## Scaling Y
      if (m$input$scalingTypeY != 'none') {
        escaladoY = Scaling(y, scaling = m$input$scalingTypeY, blocks = m$input$blocks)
        y = escaladoY$x
      }

      ## Modelo MB-PLS
      if (m$input$model == 'pls'){
        mypls = nipals_mbpls(x, y, ncomp = m$ncomp)

        for (b in seq_along(x)) {
          coef_cv[[b]][1, , , i] = matrix(
            mypls$block_coefficients[[b]],
            nrow = ncol(x[[b]]),
            ncol = kY
          )
        }
      } else{
        mypls = nipals_mbplsda(x,y,ncomp = m$ncomp)
        block_coef = lapply(mypls$block_coefficients, function(b) apply(b[,,1:m$ncomp, drop = FALSE], c(1,2), sum))

        for (b in seq_along(x)) {
          coef_cv[[b]][1, , , i] = matrix(
            block_coef[[b]],
            nrow = ncol(x[[b]]),
            ncol = kY
          )
        }
      }


    }

    if (m$input$model=='plsda') coef =lapply(coef, function(b) apply(b[,,1:m$ncomp, drop = FALSE], c(1,2), sum))

    b_names = names(X)
    Jack = lapply(seq_along(X), function(b) {
      coef_b = as.matrix(coef[[b]], nrow = ncol(X[[b]]), ncol = kY)
      p.jack(coef = coef_b, coef_cv = coef_cv[[b]], A = 1, alpha = alpha)
    })
    if (!is.null(b_names)) names(Jack) = b_names

    tabs = do.call(rbind, lapply(b_names, function(b) {
      m_coef = reshape2::melt(coef[[b]], varnames = c("variable", "response"), value.name = "coefficient")
      data.frame(m_coef, pValJK = c(Jack[[b]]$pval), LCI_JK = c(Jack[[b]]$LCI_coef), UCI_JK = c(Jack[[b]]$UCI_coef), Block = b)
    }))
    Jack = lapply(split(tabs, tabs$response), function(df) {
      out = df[, c("coefficient", "pValJK", "LCI_JK", "UCI_JK", "Block")]
      rownames(out) = make.unique(as.character(df$variable))
      out
    })
  }

  return(Jack)
}

perm = function(x, R, threshold){
  #x: modelo PLS
  #R: numero de veces a repetir la prueba

  k = x$ncomp
  Y = as.data.frame(x$Y)

  if(x$input$algo == 'nipals'){
    X = as.data.frame(x$X)
    coefmod = x$coefficients
    a = array(NA, dim=c(ncol(X),R,ncol(Y)))
    p.coefs = UCI_coef = LCI_coef = matrix(NA, nrow=ncol(X), ncol=ncol(Y), dimnames = dimnames(coefmod))
    for (i in 1:R){
      Yperm = Y[sample(nrow(Y),replace = FALSE),,drop=FALSE]
      mypls = nipals_pls(X, Yperm, ncomp = k)
      a[,i,] = mypls$coefficients
    }
    for(i in 1:nrow(a)){
      for (j in 1:dim(a)[3]) {
        coefs = a[i,,j]
        p.coefs[i,j] = ifelse(coefmod[i,j] > 0, (sum(coefs > coefmod[i,j]) + sum(coefs < -coefmod[i,j]) )/ R, (sum(coefs < coefmod[i,j]) + sum(coefs > -coefmod[i,j])) / R)
        LCI_coef[i,j] = coefmod[i,j] + quantile(coefs-mean(coefs), prob=threshold/2)
        UCI_coef[i,j] = coefmod[i,j] + quantile(coefs-mean(coefs), prob=1-(threshold/2))
      }
    }
    rownames(p.coefs) = rownames(coefmod)
    colnames(p.coefs) = colnames(coefmod)

    return(list(
      UCI_coef = UCI_coef,
      LCI_coef = LCI_coef,
      pval = p.coefs ))

  }

  if(x$input$algo == 'mbpls' | x$input$algo == 'mbplsda'){
    X = x$X
    b_names = names(X)
    coef_blocks = lapply(b_names, function(b) {
      obj = x$coefficients[[b]]
      if (length(dim(obj)) == 3L) apply(obj[, , seq_len(k), drop = FALSE], c(1, 2), sum) else as.matrix(obj)
    })

    a = array(NA, dim = c(sum(vapply(coef_blocks, nrow, integer(1))), R, ncol(Y)))

    for (i in 1:R){
      Yperm = Y[sample(nrow(Y),replace = FALSE),,drop=FALSE]
      mymbpls = if (x$input$model == 'pls') nipals_mbpls(X, Yperm, ncomp = k) else nipals_mbplsda(X, Yperm, ncomp = k)
      a[, i, ] = do.call(rbind, lapply(mymbpls$block_coefficients, function(obj) {
        if (length(dim(obj)) == 3L) apply(obj[, , seq_len(k), drop = FALSE], c(1, 2), sum) else as.matrix(obj)
      }))
    }
    coefmod = do.call(rbind, coef_blocks)
    p.coefs = UCI_coef = LCI_coef = matrix(NA, nrow=nrow(coefmod), ncol=ncol(Y), dimnames = dimnames(coefmod))

    for(i in 1:nrow(a)){
      for (j in 1:ncol(Y)) {
        coefs = a[i,,j]
        p.coefs[i,j] = ifelse(coefmod[i,j] > 0, (sum(coefs > coefmod[i,j]) + sum(coefs < -coefmod[i,j]) )/ R, (sum(coefs < coefmod[i,j]) + sum(coefs > -coefmod[i,j])) / R)
        LCI_coef[i,j] = coefmod[i,j] + quantile(coefs-mean(coefs), prob=threshold/2)
        UCI_coef[i,j] = coefmod[i,j] + quantile(coefs - mean(coefs), prob=1-(threshold/2))
      }
    }

    row_offset = 0L
    tabs = do.call(rbind, lapply(seq_along(b_names), function(idx) {
      b = b_names[idx]
      rows = row_offset + seq_len(nrow(coef_blocks[[idx]]))
      row_offset <<- row_offset + nrow(coef_blocks[[idx]])
      m_coef = reshape2::melt(coef_blocks[[idx]], varnames = c("variable", "response"), value.name = "coefficient")
      data.frame(m_coef, pValPerm = c(p.coefs[rows, , drop = FALSE]), LCI_Perm = c(LCI_coef[rows, , drop = FALSE]), UCI_Perm = c(UCI_coef[rows, , drop = FALSE]), Block = b)
    }))

    return(lapply(split(tabs, tabs$response), function(df) {
      out = df[, c("coefficient", "pValPerm", "LCI_Perm", "UCI_Perm", "Block")]
      rownames(out) = make.unique(as.character(df$variable))
      out
    }))
  }

}

SMC = function(X, coefficients){

  yhat = as.matrix(X) %*% coefficients
  Xhat = tcrossprod(yhat,coefficients)/drop(crossprod(coefficients))
  Xres = X - Xhat

  SST = colSums(Xhat^2)
  SSR = colSums(Xres^2)

  #smc = SST/(SSR/(nrow(X)-2))
  smc = SST/SSR
  return(smc)
}
