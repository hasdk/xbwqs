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

#' Check that the installed rstan can compile models with the installed StanHeaders.
#'
#' rstan versions before 2.39 force the C++14 standard, while StanHeaders 2.33
#' and later require C++17. With that combination every Stan model fails to
#' compile with an opaque C++ error, so stop early with an actionable message.
#'
#' @noRd
check_rstan_compat <- function(rstan_ver = utils::packageVersion("rstan"),
                               headers_ver = utils::packageVersion("StanHeaders")){
  rstan_ver <- package_version(rstan_ver)
  headers_ver <- package_version(headers_ver)
  if(rstan_ver < "2.39.0" && headers_ver >= "2.33.0"){
    stop(paste0(
      "Incompatible Stan installation: rstan ", rstan_ver, " cannot compile models with StanHeaders ",
      headers_ver, ".\n",
      "Install a newer rstan from the Stan R-universe, restart R, and try again:\n",
      "  install.packages(\"rstan\", repos = c(\"https://stan-dev.r-universe.dev\", getOption(\"repos\")))"),
      call. = FALSE)
  }
  invisible(TRUE)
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
