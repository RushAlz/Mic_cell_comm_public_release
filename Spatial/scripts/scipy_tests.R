# Rank tests with the defaults of scipy 1.12 (the version of the published run), so P values match the original
# Python code. NaN in the input gives NA, as scipy's nan_policy = "propagate".

# scipy.stats.wilcoxon(d): exact when n <= 50 and no zeros, otherwise normal approximation on the non-zero differences
# with tie correction and no continuity correction (zero_method = "wilcox", correction = False)
scipy_wilcoxon <- function(d) {
  if (!length(d) || anyNA(d)) return(NA_real_)
  n <- length(d)
  if (n <= 50 && !any(d == 0)) {
    r <- rank(abs(d))
    k <- floor(sum(r[d > 0]))
    if (k == (n * (n + 1) / 2) %/% 2) return(1)
    return(min(1, 2 * min(psignrank(k, n), psignrank(k - 1, n, lower.tail = FALSE))))
  }
  d <- d[d != 0]
  if (!length(d)) return(NA_real_)  # scipy raises an error here
  n <- length(d); r <- rank(abs(d))
  t_ <- min(sum(r[d > 0]), sum(r[d < 0]))
  se <- n * (n + 1) * (2 * n + 1)
  tie <- table(r); se <- se - 0.5 * sum(tie * (tie^2 - 1))
  2 * pnorm(-abs((t_ - n * (n + 1) / 4) / sqrt(se / 24)))
}

# scipy.stats.mannwhitneyu(x, y): exact when either sample has <= 8 values and there are no ties, otherwise normal
# approximation with tie and continuity correction (the same as wilcox.test with these settings)
scipy_mannwhitneyu <- function(x, y) {
  if (!length(x) || !length(y) || anyNA(x) || anyNA(y)) return(NA_real_)
  exact <- (length(x) <= 8 || length(y) <= 8) && !anyDuplicated(c(x, y))
  suppressWarnings(wilcox.test(x, y, exact = exact, correct = TRUE)$p.value)
}

# scipy.stats.spearmanr(x, y): rho and the two-sided P of the t approximation
scipy_spearman <- function(x, y) {
  if (anyNA(x) || anyNA(y) || length(x) < 3) return(c(rho = NA_real_, p = NA_real_))
  rho <- suppressWarnings(cor(rank(x), rank(y)))
  t_ <- rho * sqrt(max(0, (length(x) - 2) / ((rho + 1) * (1 - rho))))
  c(rho = rho, p = 2 * pt(-abs(t_), length(x) - 2))
}
