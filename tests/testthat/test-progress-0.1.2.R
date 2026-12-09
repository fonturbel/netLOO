# Progress reporting in enhanced_null_models() (netLOO 0.1.2)

test_that("progress output and chunking do not change the results", {
  skip_if_not_installed("bipartite"); skip_if_not_installed("vegan")
  w <- read_network_matrix(system.file("extdata", "data2017_clean.csv",
                                       package = "netLOO"))
  # n_cores = 1: chunks of 10 null webs with progress on, one chunk off
  r_on  <- suppressMessages(
    enhanced_null_models(w, n_null = 25, n_cores = 1, seed = 7,
                         keep_null = TRUE, progress = TRUE))
  r_off <- enhanced_null_models(w, n_null = 25, n_cores = 1, seed = 7,
                                keep_null = TRUE, progress = FALSE)
  expect_identical(attr(r_on, "null_values"), attr(r_off, "null_values"))
  expect_identical(r_on$modularity, r_off$modularity)
})

test_that("progress goes to stderr, not to stdout", {
  skip_if_not_installed("bipartite"); skip_if_not_installed("vegan")
  w <- read_network_matrix(system.file("extdata", "data2017_clean.csv",
                                       package = "netLOO"))
  out <- utils::capture.output(
    err <- utils::capture.output(
      enhanced_null_models(w, n_null = 12, n_cores = 1, seed = 1),
      type = "message"),
    type = "output")
  expect_false(any(grepl("null webs", out)))
  expect_true(any(grepl("12/12 null webs", err)))
})

test_that(".bd_fmt_secs formats durations", {
  expect_equal(netLOO:::.bd_fmt_secs(45), "45 s")
  expect_equal(netLOO:::.bd_fmt_secs(600), "10.0 min")
  expect_equal(netLOO:::.bd_fmt_secs(7200), "2.0 h")
})

test_that("parallel and sequential runs give the same null values", {
  skip_if_not_installed("bipartite"); skip_if_not_installed("vegan")
  skip_if_not_installed("foreach"); skip_if_not_installed("doParallel")
  skip_on_cran()
  w <- read_network_matrix(system.file("extdata", "data2017_clean.csv",
                                       package = "netLOO"))
  r1 <- enhanced_null_models(w, n_null = 30, n_cores = 1, seed = 5,
                             keep_null = TRUE, progress = FALSE)
  r2 <- enhanced_null_models(
    w, n_null = 30, n_cores = 2, seed = 5, keep_null = TRUE, progress = TRUE)
  expect_equal(nrow(attr(r2, "null_values")), 30)
  expect_identical(attr(r1, "null_values"), attr(r2, "null_values"))
})
