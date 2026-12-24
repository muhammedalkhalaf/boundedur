test_that("the seed does not change the generator of the session", {
  set.seed(3)
  y <- pmin(pmax(5 + cumsum(rnorm(80, sd = 0.3)), 0), 10)
  f <- function(s) boundedur(y, lbound = 0, ubound = 10, nsim = 49, seed = s)$p_values
  set.seed(99)
  u <- runif(1)
  set.seed(99)
  a <- f(1)
  expect_identical(runif(1), u)
  expect_equal(a, f(1))
})
