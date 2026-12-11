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
  for (panel in c(TRUE, FALSE)) {
    original <- unit_scaling_data(panel)
    recoded <- original
    recoded$x <- 1e12 * recoded$x
    # This unused observation must not determine the covariate scale.
    recoded$x[recoded$w == 0] <- 1e100
    for (mode in c(TRUE, FALSE)) {
      reference <- fit_unit_scaling(original, panel, mode)
      fit <- fit_unit_scaling(recoded, panel, mode)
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
