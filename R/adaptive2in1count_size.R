#' Sample size of the large trial for a target power
#'
#' Solves for the number of patients per group in the large trial at which the
#' 2-in-1 design attains a target power, holding the interim and the small trial
#' sizes fixed. The search uses the normal approximation, so the returned value
#' should be checked with \code{adaptive2in1count()} after rounding.
#'
#' Enlarging the large trial only helps when the trial expands, so the power
#' approaches the probability of expansion plus the contribution of the small
#' trial and cannot be raised beyond it. This limit does not depend on the size
#' of the large trial and is computed directly (the column \code{limit} of
#' \code{adaptive2in1count()}). A target at or above the limit is reported as
#' an error together with the limit, and a cutpoint that expands more often is
#' then the remedy. Otherwise the size is bracketed by doubling it from the
#' size of the small trial until the target is reached and then found by
#' bisection over whole numbers, so the returned size is the smallest one that
#' attains the target when the power increases with the size of the large
#' trial.
#'
#' @inheritParams adaptive2in1count
#' @param target Target power.
#' @param allocation Allocation of the large trial between the investigational
#'   and the control group, a vector of length two that is scaled to the
#'   returned size.
#' @param max_size Largest per-group size of the large trial that the
#'   doubling may reach. It guards against a target so close to the limit that
#'   the required size is impractical, and an error is reported when the target
#'   is not reached at this size.
#' @param endpoints Relationship between the two endpoints, either
#'   \code{"distinct"} or \code{"shared"}. Under \code{"distinct"} the two
#'   endpoints count different events and are independent given the frailty
#'   and the follow-up period.
#'   Under \code{"shared"} they count the same events over the two windows, so
#'   the Phase 2 count is part of the Phase 3 count. A single process then
#'   governs both endpoints, and the arguments \code{rate1},
#'   \code{dispersion1}, \code{shared} and \code{ratio1} are taken from
#'   \code{rate2}, \code{dispersion2} and \code{ratio2}.
#' @return A list with the required per-group sizes in \code{n3}, the attained
#'   \code{power}, the expected total sample size in \code{expected_size} and
#'   the limit of the power as the large trial grows in \code{limit}.
#' @export
#' @examples
#' adaptive2in1count_size(rate1 = 2.6, rate2 = 1.3, dispersion1 = 0.8,
#'                        dispersion2 = 0.8, shared = 0.4, n1 = 60, n2 = 90,
#'                        cutpoint = 1.4, target = 0.9, ratio1 = 0.65,
#'                        ratio2 = 0.75, window1 = 0.5, window2 = 1,
#'                        dropout = 0.3, dropout_shape = "exponential")
#'
#' # A cutpoint that rarely expands caps the power below the target, and the
#' # limit is reported instead of a size.
#' try(adaptive2in1count_size(rate1 = 2.6, rate2 = 1.3, dispersion1 = 0.8,
#'                            dispersion2 = 0.8, shared = 0.4, n1 = 60,
#'                            n2 = 90, cutpoint = 0.6, target = 0.9,
#'                            ratio1 = 0.65, ratio2 = 0.75, window1 = 0.5,
#'                            window2 = 1))
adaptive2in1count_size <- function(rate1, rate2, dispersion1, dispersion2,
                                   shared, n1, n2, cutpoint, target,
                                   ratio1, ratio2, window1 = 1, window2 = 1,
                                   dropout = 0,
                                   dropout_shape = c("complete", "uniform",
                                                     "exponential"),
                                   alpha = 0.025,
                                   small_endpoint = c("phase2", "phase3"),
                                   endpoints = c("distinct", "shared"),
                                   allocation = c(1, 1),
                                   max_size = 1e7) {
  dropout_shape <- match.arg(dropout_shape)
  small_endpoint <- match.arg(small_endpoint)
  endpoints <- match.arg(endpoints)
  if (!is.numeric(target) || length(target) != 1L || is.na(target) ||
      target <= 0 || target >= 1) {
    stop("'target' must be a single numeric value between 0 and 1.")
  }
  if (length(cutpoint) != 1L) {
    stop("'cutpoint' must be a single value.")
  }
  if (!is.numeric(max_size) || length(max_size) != 1L || is.na(max_size) ||
      max_size < 1) {
    stop("'max_size' must be a single number of at least one.")
  }
  allocation <- allocation / max(allocation)
  floor_size <- expand_group_size(n2, "n2")
  sizes_at <- function(size) pmax(round(size * allocation), floor_size)
  power_at <- function(size) {
    adaptive2in1count(rate1 = rate1, rate2 = rate2, dispersion1 = dispersion1,
                      dispersion2 = dispersion2, shared = shared, n1 = n1,
                      n2 = n2, n3 = sizes_at(size), cutpoint = cutpoint,
                      window1 = window1, window2 = window2, dropout = dropout,
                      dropout_shape = dropout_shape, alpha = alpha,
                      ratio1 = ratio1, ratio2 = ratio2,
                      small_endpoint = small_endpoint,
                      endpoints = endpoints)$results
  }
  # Expanding is the only route to the large trial, so the power approaches the
  # probability of expansion plus the contribution of the small trial and
  # cannot be raised beyond it. That limit does not depend on the size of the
  # large trial, so it is read off the evaluation at the smallest size, and a
  # target at or above it is reported rather than left to a search that would
  # not terminate.
  lower <- max(floor_size)
  if (max_size < lower) {
    stop("'max_size' must not be smaller than the small trial.")
  }
  start <- power_at(lower)
  limit <- start$limit
  if (limit <= target) {
    stop(sprintf(paste("the target power is not attainable at this cutpoint;",
                       "the power approaches %.4f as the large trial grows,",
                       "because the probability of expansion is %.4f."),
                 limit, start$go_probability))
  }
  upper <- lower
  if (start$rejection < target) {
    # Bracket the solution by doubling the size of the large trial, as in
    # Algorithm 1 of the article, and then bisect over whole numbers.
    repeat {
      lower <- upper
      upper <- min(2 * upper, max_size)
      if (power_at(upper)$rejection >= target) {
        break
      }
      if (upper >= max_size) {
        stop(sprintf(paste("the target power is not reached with %s patients",
                           "per group in the large trial although the limit",
                           "%.4f lies above it; increase 'max_size'."),
                     format(max_size, scientific = FALSE), limit))
      }
    }
    while (upper - lower > 1) {
      middle <- floor((lower + upper) / 2)
      if (power_at(middle)$rejection >= target) {
        upper <- middle
      } else {
        lower <- middle
      }
    }
  }
  size <- sizes_at(upper)
  final <- adaptive2in1count(rate1 = rate1, rate2 = rate2,
                             dispersion1 = dispersion1,
                             dispersion2 = dispersion2, shared = shared,
                             n1 = n1, n2 = n2, n3 = size, cutpoint = cutpoint,
                             window1 = window1, window2 = window2,
                             dropout = dropout, dropout_shape = dropout_shape,
                             alpha = alpha, ratio1 = ratio1, ratio2 = ratio2,
                             small_endpoint = small_endpoint,
                             endpoints = endpoints)
  list(n3 = size, power = final$results$rejection,
       expected_size = final$results$expected_size, limit = limit)
}
