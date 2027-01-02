#' Smallest lambda at which the all-zero solution is optimal
#' @description Zero is optimal when every group satisfies
#'   `||S(c_g, alpha * lambda)||_2 <= (1 - alpha) * lambda * w_g`, where `c = A'b`
#'   and `S` is soft thresholding. This holds for all lambda above some value,
#'   found by bisection. A group with no penalty at all (`alpha = 0` and weight
#'   0) is never zero, so it is left out.
#' @param Atb `A'b`, for the `A` and `b` that the solver sees.
#' @param group Length-p group-membership vector.
#' @param alpha Mixing parameter.
#' @param pfgroup Penalty factor of each group, ordered by `sort(unique(group))`.
#' @noRd
lambda_max <- function(Atb, group, alpha, pfgroup) {
  size <- abs(Atb)
  codes <- match(group, sort(unique(group)))
  weight <- (1 - alpha) * pfgroup[codes]
  keep <- size > 0 & (alpha > 0 | weight > 0)
  if (!any(keep)) {
    return(0)
  }
  size <- size[keep]
  codes <- codes[keep]
  weight <- weight[keep]

  lower <- 0
  # Zero is optimal here: either penalty alone is enough for each group.
  upper <- max(pmin(
    max(size) / alpha,
    sqrt(rowsum(size^2, codes)) / weight[match(sort(unique(codes)), codes)]
  ))
  while (upper - lower > 1e-10 * upper) {
    middle <- (lower + upper) / 2
    thresholded <- pmax(size - alpha * middle, 0)
    norms <- sqrt(rowsum(thresholded^2, codes))
    nonzero <- norms[as.character(codes), 1] > weight * middle
    if (any(nonzero)) {
      lower <- middle
      # The other groups are already zero at a smaller lambda.
      size <- size[nonzero]
      codes <- codes[nonzero]
      weight <- weight[nonzero]
    } else {
      upper <- middle
    }
  }
  upper
}
