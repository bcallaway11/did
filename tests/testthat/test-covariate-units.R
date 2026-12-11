unit_scaling_data <- function(panel) {
  d <- expand.grid(j = 1:16, G = c(0, 3), period = 1:3)
  unit <- d$j + 16L * (d$G > 0)
  d$id <- if (panel) unit else seq_len(nrow(d))
  d$x <- (d$j - 8) / 7 + (d$G > 0) / 8
  d$w <- 1 + (d$j %% 4) / 8
  d$w[unit == 16L] <- 0
  d$y <- with(d, 2 + 0.4 * x + period * (0.25 * x^2 + 0.2 * cos(j)) +
                0.65 * (G > 0 & period >= G))
  d
}

fit_unit_scaling <- function(d, panel, mode, xformla = ~x) {
  att_gt(yname = "y", tname = "period", idname = "id", gname = "G",
         data = d, panel = panel, xformla = xformla, weightsname = "w",
         est_method = "dr", faster_mode = mode, bstrap = FALSE, cband = FALSE)
}

test_that("changing covariate units preserves DR estimates and influence functions", {
  n_fits <- 0L
  real_fit <- did:::overlap_logit_fit
  local_mocked_bindings(overlap_logit_fit = function(x, y) {
    n_fits <<- n_fits + 1L
    real_fit(x, y)
  }, .package = "did")
  for (panel in c(TRUE, FALSE)) {
    original <- unit_scaling_data(panel)
    recoded <- original
    recoded$x <- 1e12 * recoded$x
    # This unused observation must not determine the covariate scale.
    recoded$x[recoded$w == 0] <- 1e100
    for (mode in c(TRUE, FALSE)) {
      n_fits <- 0L
      reference <- fit_unit_scaling(original, panel, mode)
      ordinary_fits <- n_fits
      n_fits <- 0L
      fit <- fit_unit_scaling(recoded, panel, mode)
      expect_gt(ordinary_fits, 0L)
      expect_identical(n_fits, ordinary_fits)
      expect_true(all(is.finite(reference$att)) && all(reference$se > 0))
      expect_equal(fit$att, reference$att, tolerance = 1e-10)
      expect_equal(fit$se, reference$se, tolerance = 1e-10)
      expect_equal(as.matrix(fit$inffunc), as.matrix(reference$inffunc),
                   tolerance = 1e-10)
    }
  }
})

test_that("an exactly duplicated covariate still rejects the affected DR cells", {
  for (panel in c(TRUE, FALSE)) {
    d <- unit_scaling_data(panel)
    d$duplicate <- d$x
    for (mode in c(TRUE, FALSE)) {
      warnings <- capture_warnings(fit <- fit_unit_scaling(d, panel, mode, ~x + duplicate))
      expect_true(any(grepl("singular or numerically ill-conditioned", warnings)))
      expect_true(all(is.na(fit$att)))
      expect_true(all(is.na(fit$se)))
      expect_true(all(is.na(as.matrix(fit$inffunc))))
    }
  }
})

test_that("extreme treated covariates preserve a full-rank control regression", {
  units <- data.frame(id = 1:100, G = rep(c(0, 2), each = 50),
                      x = rep(c(-1, 1), 50))
  post_y <- (units$G == 2) * (1 + rep(c(-0.5, 0.5), 50))

  treated_range <- c(reg = 1e12, dr = 1e8)
  for (method in names(treated_range)) {
    units$x[99:100] <- c(-1, 1) * treated_range[[method]]
    d <- rbind(transform(units, period = 1, y = 0),
               transform(units, period = 2, y = post_y))

    for (mode in c(TRUE, FALSE)) {
      expect_warning(
        fit <- att_gt(yname = "y", tname = "period", idname = "id", gname = "G",
                      data = d, xformla = ~x, est_method = method, faster_mode = mode,
                      bstrap = FALSE, cband = FALSE),
        "No pre-treatment periods available"
      )
      expect_equal(fit$att, 1)
      # Controls have zero residual. The 50 treated influence values are +/-1.
      expect_equal(fit$se, sqrt(50) / 100)
    }
  }
})

test_that("recovery checks overlap once on the fitted design on both sides of 0.999", {
  calls <- list()
  real_fit <- did:::overlap_logit_fit
  local_mocked_bindings(overlap_logit_fit = function(x, y) {
    calls[[length(calls) + 1L]] <<- x
    real_fit(x, y)
  }, .package = "did")

  for (treated in c(998L, 999L, 1000L)) {
    D <- c(rep(0:1, 40), rep(1, treated), 0)
    # The second cell has treated share just below, at, or just above 0.999.
    X <- cbind(1, c(rep(0, 80), rep(1, treated + 1L)))
    raw <- X
    raw[, 2] <- raw[, 2] * 1e160  # finite input, overflowing raw Gram matrix
    reference <- max(real_fit(X, D)$fitted.values) >= 0.999
    cache <- new.env(parent = emptyenv())
    calls <- list()
    first <- did:::check_cell_design(raw, D, "dr", FALSE, cache = cache, key = "cell")
    reused <- did:::check_cell_design(raw, D, "dr", FALSE, cache = cache, key = "cell")
    expect_identical(calls, list(X))
    expect_identical(first$x, X)
    expect_identical(first$overlap_fail, reference)
    expect_false(first$rcond_fail)
    expect_identical(reused, first)
  }
})

test_that("rescaling rejects a control-only alias masked by Gram matrix rounding", {
  set.seed(6)
  n <- 1500L
  D <- rep(0:1, each = n / 2)
  # The first two covariates are dyadic, so their sum is represented exactly.
  x <- round(runif(n, -1, 1) * 2^25) / 2^25
  y <- round(runif(n, -1, 1) * 2^25) / 2^25
  z <- x + y
  z[D == 1] <- runif(n / 2, -1, 1)
  X <- cbind(1, x, y, 2^30 * z)
  guard <- did:::check_cell_design(X, D, "dr", FALSE, i.weights = rep(1, n))
  expect_false(guard$overlap_fail)
  expect_true(guard$rcond_fail)
})
