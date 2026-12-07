#' Compute nonlinear trajectory with random effects and random errors
#'
#' @param alpha The numeric population intercept parameter.
#' @param a The numeric random effect for intercept.
#' @param g The numeric baseline study end parameter, which helps control where the population
#' trajectory when other parameter values are zero. In the current framing, this defines where
#' the control group ends the study.
#' @param beta The numeric treatment effect parameter, which determines by how much the treatment
#' group will differ from the control group at study end on average.
#' @param b The numeric random effect for treatment effect parameter.
#' @param e A numeric vector of within-subject random errors.
#' @param k A numeric shape parameter.
#' @param x A numeric covariate value, usually 0 for control and 1 for treatment group.
#' @param time A numeric vector of time points.
#'
#'
#' @return A numeric vector.
#'
#' @details
#' Generates observed outcome values according to the equation:
#' \deqn{
#'  y_i(t) = (g + X_i\beta + b_i) + \frac{2[(\alpha + a_i) - (g + X_i\beta + b_i)]}{1 + \exp\{kt\}} + \epsilon_i(t)
#' }
#' The arguments in the function align exactly with this equation. The primary benefit is that
#' this function can generate flexible trajectories that are nonlinear and that approach an
#' asymptote, which may approximate realistic changes under which improvement is initially
#' (relatively) rapid, but plateaus eventually. Given random effects \eqn{a_i, b_i} and random
#' within-subject errors \eqn{\epsilon_i} we can compute the observed values at the provided
#' time points and treatment values.
#'
#' @export
logistic_trajectory_mm <- function(
    alpha = 8,
    a,
    g,
    beta,
    b,
    k = 5,
    x,
    e,
    time
) {
  (g + x*beta + b) + 2*((alpha + a) - (g + x*beta + b))/(1 + exp(k*time)) + e
}
