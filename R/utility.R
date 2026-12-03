#' Impute zero proportions in compositional outcomes with an estimated lower limit of detection
#'
#' @param df Data frame containing compositional outcomes, one for each column.
#' @param eps Numeric value defining a small threshold below which the outcome proportion will be rounded to zero (`default=1e-4`).
#'
#' @return Data frame containing compositional outcomes where all zeros are imputed with an estimated lower limit of detection.
#'
#' @import robCompositions
#' @export
impute_zeros <- function(df, eps=0.0001){
  dl = rep(0, ncol(df))
  for(i in 1:ncol(df)){
    idx = which(df[,i] < eps)
    df[idx,i] = 0
    if(length(idx) > 0){
      dl[i] = min(df[which(df[,i] >= eps),i])
    }
  }
  df_imp <- robCompositions::imputeBDLs(as.matrix(df),
                    dl= matrix(dl,ncol=ncol(df),nrow=1),
                    maxit=50,eps=0.1,R=50,method="lmrob", variation=F)
  return(df_imp$x)
}

#' Quantize one or multiple continuous variables using ecdf.
#'
#' Each variable is replaced by its empirical distribution function multiplied by `q`, a
#' continuous rank on `(0, q]`. Tied values share the largest rank in the tie, as in
#' [stats::ecdf()].
#'
#' @param data Data frame with at least one continuous variable.
#' @param mix_name Character vector containing names of variable to quantize. If null, all variables in `data` are quantized.
#' The columns of the result are in the order of `mix_name`.
#' @param q Integer defining the quantile split (default = 4). Must be in `(0, 100]`.
#'
#' @return Matrix with one column per quantized variable, in the order of `mix_name`.
#' @export
quantile_split <- function(data, mix_name = NULL, q=4){
  if(!((q > 0) && (q <= 100))){
    stop("`q` must be in (0, 100].", call. = FALSE)
  }
  data <- data.frame(data, check.names = FALSE)
  if(is.null(mix_name)){
    idx <- seq_len(ncol(data))
  } else{
    idx <- match(mix_name, colnames(data))
    if(anyNA(idx)){
      stop("Variables not found in `data`: ", paste(mix_name[is.na(idx)], collapse = ", "), call. = FALSE)
    }
  }
  out <- vapply(idx, function(j){stats::ecdf(data[[j]])(data[[j]])*q}, numeric(nrow(data)))
  out <- matrix(out, nrow = nrow(data))
  colnames(out) <- colnames(data)[idx]
  return(out)
}

#' Sampler diagnostics after warmup: divergent transitions and iterations that reached the
#' maximum tree depth, summed over chains.
#'
#' @noRd
sampler_diagnostics <- function(fit, max_treedepth){
  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  list(divergent = sum(vapply(sp, function(x) sum(x[, "divergent__"]), numeric(1))),
       max_treedepth_hits = sum(vapply(sp, function(x) sum(x[, "treedepth__"] >= max_treedepth), numeric(1))),
       iterations = sum(vapply(sp, nrow, integer(1))))
}

#' TRUE if sampling failed (rstan sets the mode slot to a non-zero value).
#'
#' @noRd
fit_failed <- function(fit){
  !methods::is(fit, "stanfit") || fit@mode != 0L
}

#' Covariate design matrix for the Stan models: factors become indicator variables with the most
#' frequent level as reference, other covariates enter as they are. A matrix with zero columns
#' when there are no covariates.
#'
#' @noRd
covariate_matrix <- function(data, cov){
  if(length(cov) == 0){
    return(matrix(0, nrow = nrow(data), ncol = 0))
  }
  fact_idx <- which(sapply(data[, cov, drop = FALSE], is.factor))
  if(length(fact_idx) > 0){
    cov_df <- fastDummies::dummy_cols(data[, cov, drop = FALSE], cov[fact_idx],
                                      remove_most_frequent_dummy = TRUE,
                                      remove_selected_columns = TRUE)
  } else{
    cov_df <- data[, cov, drop = FALSE]
  }
  as.matrix(cov_df)
}

#' Outcome family code (1: gaussian, 2: binomial, 3: poisson) and outcome vectors for the Stan
#' models, which take a continuous outcome in y_real and a binary or count outcome in y_int.
#'
#' @noRd
outcome_data <- function(y, family){
  code <- match(family, c("gaussian", "binomial", "poisson"))
  if(length(code) != 1 || is.na(code)){
    stop("Family type not recognized. Please input one of the following: 'gaussian', 'binomial', or 'poisson'.",
         call. = FALSE)
  }
  if(code == 1){
    return(list(family = 1L, y_real = as.numeric(y), y_int = integer(0)))
  }
  y <- as.numeric(y)
  if(code == 2 && !all(y %in% c(0, 1))){
    stop("For family = 'binomial', the outcome must be coded 0 or 1.", call. = FALSE)
  }
  if(code == 3 && (any(y < 0) || any(y != round(y)))){
    stop("For family = 'poisson', the outcome must be a non-negative integer.", call. = FALSE)
  }
  list(family = code, y_real = numeric(0), y_int = as.integer(y))
}
