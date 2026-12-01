#' apexog: plausibly exogenous bounds for average partial effects
#'
#' R port of the Stata command \code{apexog}: Conley-Hansen-Rossi (2012)
#' union-of-confidence-intervals and local-to-zero sensitivity bounds for the
#' average partial effect (or average interaction effect) of an endogenous
#' regressor in a binary-outcome model, estimated by a control-function probit
#' with two-step standard errors or by a recursive bivariate probit.  The
#' method is developed in Taylor and Wulff (2026)
#' \doi{10.48550/arXiv.2611.23438}.  The main function is
#' \code{\link{apexog}}.
#' @keywords internal
#' @importFrom stats coef vcov confint nobs
"_PACKAGE"
