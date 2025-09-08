#' Estimate the trendfilter
#'
#' @description
#' Given observations \eqn{y} at locations \eqn{x} the trendfilter
#' estimates the regression function \eqn{\theta(x) = E[Y\ |\ X = x]} by
#' by minimizing the smoothness-penalized negative log-likelihood
#' of the form:
#'
#' \deqn{\hat{\theta} = \arg\min_{\theta} \frac{1}{n} \sum_{i=1}^n (y_i -
#'   \theta_i)^2 + \lambda\Vert \mathbb{D}_n^{(k+1)}\theta\Vert_1, }
#'
#' where \eqn{\lambda} controls the balance between the fit to the data and the
#' amount of smoothness, and \eqn{\mathbb{D}_n^{(k+1)}} is the \eqn{(k+1)}-th order
#' discrete derivative matrix (a function of \eqn{x}).
#'
#' @param y vector/array of observations of length `n`
#' @param x vector/array of positions at which the `y` have been observed. These 
#' should be in increasing order, but will be sorted if necessary.
#' @param w vector of weights for the observations, defaults to `rep(1, n)`.
#'   Note that internally, these are rescaled to sum to 1.
#' @param k Integer. Degree of the piecewise polynomial curve to be
#'   estimated. For example, `k = 0` corresponds to a piecewise constant
#'   curve.
#' @param family Character or function. Specifies the loss function
#'   to use. Valid options are:
#'   * `"gaussian"` - least squares loss (the default),
#'   * `"binomial"` - logistic loss (classification),
#'   * `"poisson"`  - Poisson loss for count data
#'
#'   For any other type, a valid [stats::family()] object may be passed. Note
#'   that these will generally be much slower to estimate than the built-in
#'   options passed as strings. So for example, `family = "gaussian"` and
#'   `family = gaussian()` will produce the same results, but the first
#'   will be much faster.character.
#' @param method Character. Specifies the estimation algorithm to use.
#' @param nlambda Integer. Number of lambda values to use in the sequence.
#' @param lambda Vector. A user supplied sequence of tuning parameters which
#'   determines the balance between data fidelity and smoothness of the
#'   estimated curve; larger `lambda` results in a smoother estimate. The
#'   default, `NULL` results in an automatic computation based on `nlambda`,
#'   the largest value of `lambda` that would result in a maximally smooth
#'   estimate, and `lambda_min_ratio`. Supplying a value of `lambda` overrides
#'   this behaviour. It is likely better to supply a
#'   decreasing sequence of `lambda` values than a single (small) value. If
#'   supplied, the user-defined `lambda` sequence is automatically sorted in
#'   decreasing order.
#' @param lambda_max Optional value for the largest `lambda` to use.
#' @param lambda_min Optional value for the smallest `lambda` to use (> 0).
#' @param lambda_min_ratio If neither `lambda` nor `lambda_min` is specified,
#'   `lambda_min = lambda_max * lambda_min_ratio`.
#'   A very small value will lead to the solution `theta = y` (for the Gaussian
#'   loss). This argument has no effect if there is a user-defined `lambda`
#'   sequence.
#' @param standardize If `TRUE` (the default), `y` will be centered and scaled
#'   by its mean and standard deviation (and the operation inverted for `theta`
#'   internally). This can significantly speed convergence of the algorithm.
#' @param control A list of control parameters for the estimation algorithm.
#'   See the constructor [trendfilter_control_list()].
#' @param coords Optional specification of 2D spatial locations (latitude and
#'   longitude) for the observations. Supply either a list with elements
#'   `lat` and `lon`, each numeric vectors of length `n`, or a matrix /
#'   data.frame with at least two numeric columns (the first taken as latitude
#'   and the second as longitude). When provided, `y` is assumed to be observed
#'   on a (possibly irregular) grid in 2D. The current implementation stores
#'   the grid metadata (sorted lexicographically by `(lat, lon)`) in the
#'   returned object (`$grid`) but still fits a 1D trend filter along the
#'   lexicographic ordering. (True 2D spatial smoothing would require a
#'   different penalty operator and is not yet implemented.)
#'
#' @return An object with S3 class `trendfilter`. Among the list components:
#' * `y` the input data.
#' * `x` the vector of positions at which the data have been observed.
#' * `weights` the vector of observation weights
#' * `theta` the estimated curve evaluated at `x`. This is a matrix with
#'     each column corresponding to one value of `lambda`.
#' * `lambda` the values of `lambda` actually used in the algorithm.
#' * `korder` degree of the estimated piecewise polynomial curve.
#' * `dof` the estimated degrees of freedom of the solution
#' * `iters` the required number of iterations for each value of `lambda`.
#' * `objective` the value of the objective function for each value of `lambda`.
#' @export
#'
#' @seealso [tvdenoising::tvdenoising()]
#'
#' @references
#' Tibshirani (2014). "Adaptive piecewise polynomial estimation via trend
#'   filtering," _Annals of Statistics_, **42**(1):285–323.
#'   [Link](https://www.stat.berkeley.edu/~ryantibs/papers/dspline.pdf)
#'
#' Tibshirani (2022), "Divided differences, falling factorials, and
#'   discrete splines: Another look at trend filtering and related problems,"
#'  _Foundations and Trends® in Machine Learning_, **15**(6):694-846.
#'  [Link](https://www.stat.berkeley.edu/~ryantibs/papers/trendfilter.pdf)
#'
#' @examples
#' x <- 1:100 / 101 * 2 * pi
#' y <- sin(x) + .2 * rnorm(100)
#' out <- trendfilter(y, x)
#'
#' plot(out)
trendfilter <- function(y, n_rows,
                        x_lat = NULL, x_long = NULL,
                        weights = NULL,
                        k = 3L,
                        family = "gaussian", 
                        lambda = NULL,
                        control = trendfilter_control_list()) {
  n <- length(y)
  n_cols <- floor(n / n_rows)
  if (!is.integer(n / n_rows))
    cli_warn("The length of y must be divisible by n_rows.")
  
  n <- n_rows * n_cols
  y <- y[1:n]
  
  if (is.null(x_lat)) 
    x_lat <- rep(1:n_rows, times = n_cols)
  else 
    x_lat <- x_lat[1:n]
  if (is.null(x_long))
    x_long <- rep(1:n_cols, each = n_rows)
  else 
    x_long <- x_long[1:n]
  if (is.null(weights)) 
    weights <- rep(1, n)
  else 
    weights <- weights[1:n]

  family <- arg_match(family)
  if (family != "gaussian") {
    cli_abort("Data family {.val {family}} is not yet implemented.")
  }
  assert_numeric(y, finite = TRUE)
  assert_numeric(x_lat, finite = TRUE, len = n)
  assert_numeric(x_long, finite = TRUE, len = n)
  assert_numeric(w, lower = 0, finite = TRUE, len = n)
  assert_integerish(k, lower = 0L, upper = n - 1L, len = 1L)
  assert_numeric(lambda, finite = TRUE, lower = 0, null.ok = TRUE)
  assert_class(control, "trendfilter_control")

  out <- admm_lambda_out(
    y, x_lat, x_long, n_cols, n_rows,
    weights, k, lambda, 
    control$admm_control$max_iter, 
    control$admm_control$rho_scale,
    control$admm_control$tolerance,
    control$admm_control$space_tolerance_ratio,
    by_row = TRUE
  )

  #obj <- enlist(
  #  y = y,
  #  latitude = x_lat,
  #  longitude = x_long,
  #  weights = weights,
  #  k = k,
  #  lambda = lambda,
  #  theta = out$theta,
  #  iters = out$iters
  #)
  #structure(obj, class = "trendfilter")
}
