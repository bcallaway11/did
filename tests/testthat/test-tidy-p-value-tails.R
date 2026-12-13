test_that("tidy methods retain positive pointwise p-values for large statistics", {
  mp <- structure(
    list(group = c(1, 1), t = c(2, 3), att = c(9, -9), se = c(1, 1),
         c = 1.96, alp = 0.05),
    class = "MP"
  )
  reference <- 2 * stats::pnorm(9, lower.tail = FALSE)
  expect_equal(tidy(mp)$p.value / reference, c(1, 1), tolerance = 1e-14)

  for (type in c("simple", "dynamic", "group", "calendar")) {
    agg <- structure(
      list(type = type, overall.att = 9, overall.se = 1,
           egt = 2, att.egt = -9, se.egt = 1, crit.val.egt = 1.96,
           DIDparams = list(alp = 0.05)),
      class = "AGGTEobj"
    )
    result <- tidy(agg)$p.value
    expected_count <- if (type == "group") 2L else 1L
    expect_equal(result / reference, rep(1, expected_count), tolerance = 1e-14)
  }
})
