# aggte() needs one group and one sampling weight per unit for repeated cross
# sections and unbalanced panels. The weight is the average over the unit's rows,
# and the units must stay in the influence function's row order.

make_unit_weight_data <- function() {
  set.seed(20261229)
  n <- 200
  d <- expand.grid(id = n:1, t = 1:5)
  d$g <- sample(c(0, 3, 4, 5), n, TRUE)[d$id]
  d$y <- rnorm(nrow(d)) + d$t + (d$g > 0 & d$t >= d$g) * (d$t - d$g + 1)
  d$w <- runif(nrow(d), 0.2, 2)
  d$state <- sample(state.name[1:20], n, TRUE)[d$id]
  d[sample(nrow(d), 850), ]
}

fit_unit_weights <- function(d, panel, faster_mode) {
  suppressWarnings(suppressMessages(att_gt(
    yname = "y", tname = "t", idname = if (panel) "id" else NULL, gname = "g",
    data = d, panel = panel, allow_unbalanced_panel = panel, weightsname = "w",
    clustervars = "state", bstrap = FALSE, cband = FALSE, faster_mode = faster_mode
  )))
}

test_that("aggte() weights groups by average unit weights in influence-function order", {
  d <- make_unit_weight_data()
  for (panel in c(TRUE, FALSE)) for (fm in c(TRUE, FALSE)) {
    m <- fit_unit_weights(d, panel, fm)
    if (panel) {
      ids <- as.numeric(rownames(m$inffunc))
      w <- as.numeric(tapply(d$w, d$id, mean)[as.character(ids)])
      g <- d$g[match(ids, d$id)]
    } else {
      md <- as.data.frame(m$DIDparams$data)
      w <- md$w
      g <- ifelse(is.finite(md$g), md$g, 0)
    }
    post <- which(m$t >= m$group)
    pg <- sapply(m$group[post], function(k) mean(w * (g == k)))
    att <- sum(m$att[post] * pg) / sum(pg)
    # influence function of the ratio sum(att * pg) / sum(pg)
    mass <- sapply(m$group[post], function(k) w * (g == k))
    inf <- as.numeric(as.matrix(m$inffunc[, post]) %*% pg + mass %*% (m$att[post] - att)) / sum(pg)

    agg <- aggte(m, type = "simple")
    expect_equal(agg$overall.att, att, tolerance = 1e-10)
    expect_equal(as.numeric(agg$inf.function$simple.att), inf, tolerance = 1e-10)
  }
})

test_that("aggte() handles integer weights whose sum exceeds the integer range", {
  d <- make_unit_weight_data()
  big <- transform(d, w = as.integer(1e9 + 1e8 * round(w, 2)))
  for (fm in c(TRUE, FALSE)) {
    int <- aggte(fit_unit_weights(big, TRUE, fm), type = "simple")
    dbl <- aggte(fit_unit_weights(transform(big, w = as.numeric(w)), TRUE, fm), type = "simple")
    expect_true(is.finite(int$overall.att))
    expect_equal(int$overall.att, dbl$overall.att)
    expect_equal(int$overall.se, dbl$overall.se)
  }
})
