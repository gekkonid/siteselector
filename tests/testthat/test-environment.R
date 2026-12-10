test_that("whitened distance is Mahalanobis distance", {
  set.seed(2)
  # strongly correlated variables, which plain scaling would double count
  x = rnorm(40)
  env = cbind(a = x, b = x + rnorm(40, sd = 0.3), c = rnorm(40))

  z = whiten(env, q = 1)

  expected = sqrt(stats::mahalanobis(env[2, ], env[1, ], stats::cov(env)))
  expect_equal(sqrt(sum((z[2, ] - z[1, ])^2)), expected)
})

test_that("whitening keeps the axes needed for the requested variance", {
  set.seed(3)
  env = cbind(rnorm(50), rnorm(50), rnorm(50), rnorm(50))
  expect_equal(ncol(whiten(env, q = 1)), 4)
  expect_lt(ncol(whiten(env, q = 0.5)), 4)
})

test_that("constant variables are ignored rather than breaking scaling", {
  env = cbind(varying = c(1, 2, 3, 5, 8), constant = 4)
  expect_equal(ncol(whiten(env, q = 1)), 1)
})

test_that("similarity is a symmetric kernel with ones on the diagonal", {
  z = whiten(toy_problem()$env, q = 1)
  k = similarity(z)
  expect_equal(unname(diag(k)), rep(1, nrow(z)))
  expect_equal(k, t(k))
  expect_true(all(k > 0 & k <= 1))
})

test_that("similarity falls steadily with environmental distance", {
  z = cbind(c(0, 0.1, 0.5, 2, 8))
  k = similarity(z)[1, ]
  expect_true(all(diff(k) < 0))
})

test_that("similarity stays informative at both fine and broad scales", {
  # fine scale: close neighbours are clearly more similar than moderately close
  # ones; broad scale: far sites still differ in similarity, rather than all
  # sitting at ~0 as with a single narrow kernel
  z = cbind(c(0, 0.1, 0.2, 5, 10))
  k = similarity(z)
  expect_gt(k[1, 2] - k[1, 3], 0.05)
  expect_gt(k[1, 4] - k[1, 5], 0.05)
})

test_that("exact duplicate sites do not collapse the kernel", {
  z = cbind(c(0, 0, 0, 1, 2, 3))
  k = similarity(z)
  expect_true(all(is.finite(k)))
  expect_equal(k[1, 2], 1)
  expect_lt(k[1, 4], 1)
})
