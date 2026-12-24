test_that("computeInfoVal2IFC uses a pre-seeded reference distribution without simulating one", {
  tmp <- withr::local_tempdir()
  rdata_path <- make_fixture_rdata(tmp, img_size = 32, n_trials = 6, nscales = 1, seed = 1)
  seed_reference_norms(rdata_path, n = 50, seed = 1)

  local_mocked_bindings(
    generateReferenceDistribution2IFC = function(...) stop("the reference should not be simulated")
  )

  target_ci <- list(ci = matrix(withr::with_seed(2, rnorm(32 * 32)), 32, 32))
  iv <- computeInfoVal2IFC(target_ci = target_ci, rdata = rdata_path)

  expect_type(iv, "double")
  expect_length(iv, 1)

  e <- new.env()
  load(rdata_path, envir = e)
  expected <- (norm(matrix(target_ci$ci), "f") - median(e$reference_norms)) / mad(e$reference_norms)
  expect_equal(iv, expected)
})

test_that("response_seed regenerates the null even when the .Rdata already has one, and never caches it", {
  # The trap this guards. computeInfoVal2IFC() only calls the generator when
  # reference_norms is absent or force_gen_ref_dist is TRUE -- and the first
  # call writes reference_norms into the file. So a response_seed that was
  # merely passed through would be accepted, documented, and silently ignored on
  # every call after the first. That is the same shape as force_gen_ref_dist
  # being ignored in this exact branch, and as plotZmap()'s documented-but-
  # unapplied `mask`. Asserting the seeded result *differs* from the cached one
  # is what makes this test non-vacuous.
  tmp <- withr::local_tempdir()
  rdata_path <- make_fixture_rdata(tmp, img_size = 32, n_trials = 6, nscales = 1, seed = 1)
  seed_reference_norms(rdata_path, n = 50, seed = 1)

  cached <- new.env()
  load(rdata_path, envir = cached)

  target_ci <- list(ci = matrix(withr::with_seed(2, rnorm(32 * 32)), 32, 32))

  iv_cached <- computeInfoVal2IFC(target_ci = target_ci, rdata = rdata_path)
  iv_seeded <- suppressWarnings(computeInfoVal2IFC(
    target_ci = target_ci, rdata = rdata_path, iter = 8, response_seed = 99
  ))

  expect_false(identical(iv_cached, iv_seeded))

  # The one-off check must not have become this stimulus set's reference
  # distribution: the file's norms are untouched, and a later default call
  # returns exactly what it did before.
  after <- new.env()
  load(rdata_path, envir = after)
  expect_identical(after$reference_norms, cached$reference_norms)
  expect_equal(computeInfoVal2IFC(target_ci = target_ci, rdata = rdata_path), iv_cached)
})

test_that("an explicit iter above a stored reference's count is reported, and the score kept", {
  rdata <- make_fixture_rdata(withr::local_tempdir(), n_trials = 6)
  seed_reference_norms(rdata, n = 50)
  ci <- list(ci = matrix(withr::with_seed(2, rnorm(32 * 32)), 32, 32))
  fewer <- "iter = 10000 was requested, but the reference used has fewer iterations, the number stored in the file \\(50\\)"
  score <- function(f, ...) {
    utils::capture.output(value <- f(..., rdata = rdata))
    unname(value)
  }

  expect_no_message(default <- score(computeInfoVal2IFC, ci))
  expect_message(asked <- score(computeInfoVal2IFC, ci, iter = 10000), fewer)
  expect_identical(asked, default)
  expect_no_message(score(computeInfoVal2IFC, ci, iter = 50))
  expect_no_message(score(computeInfoVal2IFC, ci, iter = NULL))

  expect_no_message(score(batchComputeInfoVal2IFC, list(ci, ci)))
  expect_length(testthat::capture_messages(
    batch <- score(batchComputeInfoVal2IFC, list(ci, ci), iter = 10000)
  ), 1)
  expect_identical(batch, c(default, default))
  expect_message(score(batchComputeInfoVal2IFC, list(ci, ci), iter = 10000), fewer)

  # A forced rebuild has the requested count, so there is nothing to report.
  rebuilt <- testthat::capture_messages(suppressWarnings(
    score(computeInfoVal2IFC, ci, iter = 60, force_gen_ref_dist = TRUE)
  ))
  expect_false(any(grepl("fewer iterations", rebuilt)))
})
