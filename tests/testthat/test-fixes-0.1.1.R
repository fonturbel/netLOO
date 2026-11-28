# Regression tests for the fixes in netLOO 0.1.1

test_that("binary nulls on a weighted web binarize the observed metrics too", {
  skip_if_not_installed("bipartite"); skip_if_not_installed("vegan")
  utils::data("Safariland", package = "bipartite", envir = environment())
  w <- Safariland
  r <- suppressWarnings(
    enhanced_null_models(w, n_null = 15, n_cores = 1, seed = 1))
  set.seed(1)
  q_bin <- bipartite::computeModules((w > 0) * 1)@likelihood
  expect_equal(r$modularity$observed, q_bin)
  expect_equal(r$modularity$scale, "binary")
  expect_equal(r$nestedness$scale, "binary")
})

test_that("quantitative nulls keep weights and report a weighted scale", {
  skip_if_not_installed("bipartite"); skip_if_not_installed("vegan")
  utils::data("Safariland", package = "bipartite", envir = environment())
  w <- Safariland
  nw <- generate_null_webs(w, 3, "r2dtable")
  expect_false(is_binary_web(nw[[1]]))
  expect_equal(sum(nw[[1]]), sum(w))
  r <- enhanced_null_models(w, n_null = 15, n_cores = 1, seed = 1,
                            null_method = 3)
  expect_equal(r$modularity$scale, "weighted")
  expect_equal(r$nestedness$scale, "binary")
})

test_that("keep_null attaches the null distributions", {
  skip_if_not_installed("bipartite"); skip_if_not_installed("vegan")
  w <- read_network_matrix(system.file("extdata", "data2017_clean.csv",
                                       package = "netLOO"))
  r <- enhanced_null_models(w, n_null = 12, n_cores = 1, seed = 3,
                            keep_null = TRUE)
  nv <- attr(r, "null_values")
  expect_equal(nrow(nv), 12)
  expect_equal(mean(nv$nestedness), r$nestedness$null_mean)
  expect_null(attr(enhanced_null_models(w, n_null = 12, n_cores = 1, seed = 3),
                   "null_values"))
})
