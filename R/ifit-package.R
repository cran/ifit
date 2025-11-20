#' ifit-package
#'
#' The main package function `ifit` can be used to fit complex
#' parametric models from which observations can be simulated. The
#' implemented algorithm integrates a global search phase and a local search phase.
#' It can hence be used when only scarce prior information is
#' available.
#'
#' @keywords package
#' @aliases ifit-package NULL
#' @useDynLib ifit, .registration=TRUE
#' @importFrom Rcpp evalCpp
#' @references
#' Guido Masarotto (2015) 'Simulation-Based Fitting of Intractable
#' Models  via Sequential Sampling and Local Smoothing',
#' arXiv eprint 2511.08180, pp. 1-23, \doi{10.48550/arXiv.2511.08180} 
"_PACKAGE"


