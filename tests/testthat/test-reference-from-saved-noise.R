# The InfoVal reference is built from the noise the stimulus file saved.
#
# It used to be built by re-generating the stimuli, which reopened every base
# image and rebuilt the noise basis from fields older files do not carry
# (issue #301). These pin that the numbers did not move for files the rebuild
# already reproduced, and that files it could not reach are now scored.

reference_of <- function(rdata, iter = 6, ...) {
  norms <- NULL
  suppressWarnings(utils::capture.output({
    norms <- rcicr::generateReferenceDistribution2IFC(rdata, iter = iter, ncores = 1,
                                                      save_rdata = FALSE, ...)
  }))
  norms
}

test_that("the reference and the stream it leaves behind are unchanged", {
  # Measured on the tree before the change, at full precision.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)

  expect_equal(reference_of(rdata), c(
    2.33438571356728, 1.85392028318574, 1.74389383373095,
    1.54790538103884, 1.74389383373095, 1.72263882900775
  ))

  # The responses are drawn from whatever the stimulus seed left, so what the
  # caller's stream holds afterwards is part of the contract.
  set.seed(99)
  invisible(reference_of(rdata, iter = 3))
  expect_equal(runif(3), c(0.912875924259424, 0.293603372760117, 0.459065726259723))
})

test_that("a stimulus file whose base image has moved is still scored", {
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)

  intact <- reference_of(rdata)

  e <- new.env()
  load(rdata, envir = e)
  expect_true(file.exists(e$base_face_files$base))
  unlink(e$base_face_files$base)

  # Not merely that it runs: the noise is the same noise, so the answer is too.
  expect_equal(reference_of(rdata), intact)
})

test_that("computeInfoVal2IFC is unaffected by a base image that has moved", {
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 6, nscales = 1, seed = 1)
  ci <- generateCI(1:6, rep(c(1, -1), 3), "base", rdata, save_as_png = FALSE, n_cores = 1)

  suppressWarnings(utils::capture.output({
    before <- computeInfoVal2IFC(ci, rdata, iter = 5)
  }))

  e <- new.env()
  load(rdata, envir = e)
  unlink(e$base_face_files$base)
  # The cached norms would hide the difference, so score from a clean copy.
  clean <- file.path(tmp, "clean.Rdata")
  file.copy(rdata, clean)
  suppressWarnings(utils::capture.output({
    after <- computeInfoVal2IFC(ci, clean, iter = 5, force_gen_ref_dist = TRUE)
  }))

  expect_equal(after, before)
})

test_that("a uniform base with contrast maximization off is scored", {
  tmp <- withr::local_tempdir()
  base_png <- file.path(tmp, "flat.png")
  png::writePNG(matrix(0.5, 32, 32), base_png)
  suppressWarnings(utils::capture.output(generateStimuli2IFC(
    base_face_files = list(flat = base_png), n_trials = 4, img_size = 32,
    stimulus_path = tmp, seed = 1, nscales = 1, ncores = 1,
    maximize_baseimage_contrast = FALSE, save_as_png = FALSE
  )))
  rdata <- list.files(tmp, pattern = "\\.Rdata$", full.names = TRUE)

  norms <- reference_of(rdata)
  expect_length(norms, 6)
  expect_true(all(is.finite(norms)))
})

test_that("each committed legacy fixture is scored", {
  # Their base_face_files point at temp directories from the machines that wrote
  # them, so every one of these failed with "does not exist" before the change.
  tmp <- withr::local_tempdir()
  for (f in list.files(test_path("fixtures"), pattern = "^legacy-rdata.*\\.Rdata$",
                       full.names = TRUE)) {
    copy <- file.path(tmp, basename(f))
    file.copy(f, copy)
    norms <- reference_of(copy, iter = 4)
    expect_length(norms, 4)
    expect_true(all(is.finite(norms)), info = basename(f))
  }
})

test_that("a pre-0.3.0 file spends 4092 draws per trial, not its 4096 columns", {
  # No fixture is pre-0.3.0, so the 4096-column layout is built here: those files
  # hold four parameters per trial that no patch index refers to, and
  # selectStimulusParams() drops them.
  tmp <- withr::local_tempdir()
  p <- generateNoisePattern(16, nscales = 5)
  expect_equal(max(p$patchIdx), 4092)

  n_trials <- 2
  seed <- 7
  stimuli_params <- list(base = withr::with_seed(3, {
    matrix(runif(n_trials * 4096) * 2 - 1, n_trials, 4096)
  }))
  base_faces <- list(base = matrix(0.5, 16, 16))
  base_face_files <- list(base = file.path(tmp, "gone.png"))
  img_size <- 16
  rdata <- file.path(tmp, "pre030.Rdata")
  save(base_face_files, base_faces, img_size, n_trials, p, seed, stimuli_params,
       file = rdata)

  norms <- reference_of(rdata, iter = 4)

  oracle <- function(draws_per_trial) {
    noise <- vapply(seq_len(n_trials), function(i) {
      as.vector(generateNoiseImage(stimuli_params$base[i, 1:4092], p))
    }, numeric(img_size^2))
    set.seed(seed)
    for (trial in seq_len(n_trials)) runif(draws_per_trial)
    vapply(seq_len(4), function(i) {
      responses <- ((runif(n_trials) > 0.5) * 2) - 1
      norm(noise %*% responses / ncol(noise), "f")
    }, numeric(1))
  }

  expect_equal(norms, oracle(4092))
  # Not vacuous: spending the raw 4096 would land somewhere else.
  expect_false(isTRUE(all.equal(norms, oracle(4096))))
})

test_that("a file without nscales uses its saved basis, not the default", {
  # Files written before 1.1.0 do not record nscales. The rebuild assumed 5 and
  # scored them against a basis their stimuli never used; the saved basis is the
  # one participants saw. Documented under Reproducibility impact.
  tmp <- withr::local_tempdir()
  base_png <- make_square_png(file.path(tmp, "base.png"), size = 32, seed = 1)
  suppressWarnings(utils::capture.output(generateStimuli2IFC(
    base_face_files = list(base = base_png), n_trials = 4, img_size = 32,
    stimulus_path = tmp, seed = 1, nscales = 3, ncores = 1, save_as_png = FALSE
  )))
  rdata <- list.files(tmp, pattern = "\\.Rdata$", full.names = TRUE)

  e <- new.env()
  load(rdata, envir = e)
  saved_width <- ncol(e$stimuli_params$base)
  rm("nscales", "sigma", envir = e)
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)

  norms <- reference_of(rdata, iter = 5)

  e2 <- new.env()
  load(rdata, envir = e2)
  noise <- vapply(seq_len(e2$n_trials), function(i) {
    as.vector(generateNoiseImage(e2$stimuli_params$base[i, ], e2$p))
  }, numeric(e2$img_size^2))
  set.seed(e2$seed)
  for (trial in seq_len(e2$n_trials)) runif(saved_width)
  expected <- vapply(seq_len(5), function(i) {
    responses <- ((runif(e2$n_trials) > 0.5) * 2) - 1
    norm(noise %*% responses / ncol(noise), "f")
  }, numeric(1))

  expect_equal(norms, expected)
  # The values the rebuild produced at the assumed nscales = 5, which these replace.
  expect_false(isTRUE(all.equal(norms, c(
    0.856963968913157, 0.855755848808479, 0.896672059991411,
    0.877211505127452, 0.896672059991411
  ))))
})

test_that("a reference cached before the change is regenerated once", {
  # Scoring writes the reference into the file, so an old analysis script rerun
  # on an old stimulus set would otherwise keep returning the value #301 exists
  # to correct: the cache short-circuits the calculation entirely.
  tmp <- withr::local_tempdir()
  base_png <- make_square_png(file.path(tmp, "base.png"), size = 32, seed = 1)
  suppressWarnings(utils::capture.output(generateStimuli2IFC(
    base_face_files = list(base = base_png), n_trials = 4, img_size = 32,
    stimulus_path = tmp, seed = 1, nscales = 3, ncores = 1, save_as_png = FALSE
  )))
  rdata <- list.files(tmp, pattern = "\\.Rdata$", full.names = TRUE)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)

  # Age the file: no nscales, and a cached distribution with no marker, which is
  # what a pre-1.1.0 file scored by an older rcicr looks like.
  e <- new.env()
  load(rdata, envir = e)
  rm("nscales", "sigma", envir = e)
  e$reference_norms <- rep(0.5, 5)
  e$reference_norms_seed <- NULL
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)

  messages_seen <- character()
  withCallingHandlers(
    utils::capture.output(first <- computeInfoVal2IFC(ci, rdata, iter = 5)),
    message = function(cond) {
      messages_seen <<- c(messages_seen, conditionMessage(cond))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("before rcicr built references",
                        messages_seen, fixed = TRUE)))

  after <- new.env()
  load(rdata, envir = after)
  expect_false(identical(after$reference_norms, rep(0.5, 5)))
  expect_identical(after$reference_norms_source, "saved_noise")

  # Once, not on every call: the marker it wrote settles it.
  second_messages <- character()
  withCallingHandlers(
    utils::capture.output(second <- computeInfoVal2IFC(ci, rdata, iter = 5)),
    message = function(cond) {
      second_messages <<- c(second_messages, conditionMessage(cond))
      invokeRestart("muffleMessage")
    }
  )
  expect_false(any(grepl("before rcicr built references",
                         second_messages, fixed = TRUE)))
  expect_equal(second, first)
})

test_that("a deliberately seeded reference is never discarded", {
  # reference_norms_seed records that someone asked for that exact null. It is
  # not a stale default, so the invalidation above must leave it alone.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)

  e <- new.env()
  load(rdata, envir = e)
  rm("nscales", "sigma", envir = e)
  e$reference_norms <- seq(0.4, 0.8, length.out = 5)
  e$reference_norms_seed <- 99
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)

  messages_seen <- character()
  withCallingHandlers(
    utils::capture.output(computeInfoVal2IFC(ci, rdata, iter = 5)),
    message = function(cond) {
      messages_seen <<- c(messages_seen, conditionMessage(cond))
      invokeRestart("muffleMessage")
    }
  )

  expect_false(any(grepl("before rcicr built references",
                         messages_seen, fixed = TRUE)))
  after <- new.env()
  load(rdata, envir = after)
  expect_equal(after$reference_norms, seq(0.4, 0.8, length.out = 5))
})

test_that("an unmarked cache is refreshed even when the file records nscales", {
  # The marker is the only positive evidence that a cache was built on this
  # file's own noise. A rebuild's correctness depended on the RNG kind of the
  # session that ran it, which set.seed() does not restore and the file does not
  # record, so a modern file's unmarked cache cannot be certified either.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)

  e <- new.env()
  load(rdata, envir = e)
  expect_true(exists("nscales", envir = e, inherits = FALSE))
  e$reference_norms <- rep(0.5, 5)
  e$reference_norms_seed <- NULL
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)

  suppressWarnings(utils::capture.output(first <- computeInfoVal2IFC(ci, rdata, iter = 5)))

  after <- new.env()
  load(rdata, envir = after)
  expect_false(identical(after$reference_norms, rep(0.5, 5)))
  expect_identical(after$reference_norms_source, "saved_noise")

  # And once marked it is kept, so the cost is paid once rather than per call.
  marked <- after$reference_norms
  messages_seen <- character()
  withCallingHandlers(
    utils::capture.output(second <- computeInfoVal2IFC(ci, rdata, iter = 5)),
    message = function(cond) {
      messages_seen <<- c(messages_seen, conditionMessage(cond))
      invokeRestart("muffleMessage")
    }
  )
  expect_false(any(grepl("before rcicr built references", messages_seen, fixed = TRUE)))
  again <- new.env()
  load(rdata, envir = again)
  expect_identical(again$reference_norms, marked)
  expect_equal(second, first)
})

test_that("a refresh that changes nothing is silent, and survives warn = 2", {
  # Most unmarked caches were already correct, and refreshing reproduces them
  # exactly. Warning on those would put a compatibility notice on stimulus sets
  # nothing happened to, and stop any script running with warnings as errors.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)

  # A genuine cache from this version, aged by removing only its marker.
  suppressWarnings(utils::capture.output(
    generateReferenceDistribution2IFC(rdata, iter = 20, ncores = 1, save_rdata = TRUE)
  ))
  e <- new.env()
  load(rdata, envir = e)
  genuine <- e$reference_norms
  rm("reference_norms_source", envir = e)
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)

  # warn = 2 with nothing catching warnings on the way: a calling handler that
  # muffles would defeat the option and make this pass whatever happens. So the
  # assertion is simply that the call completes -- any warning at all, including
  # the inherited iter of 20, would abort it.
  # The refresh computes a reference, so the notice naming the method is the one
  # message expected; nothing may say the values changed.
  seen <- character()
  expect_no_error(
    withr::with_options(list(warn = 2), {
      withCallingHandlers(utils::capture.output(iv <- computeInfoVal2IFC(ci, rdata)),
                          message = function(m) {
                            seen <<- c(seen, conditionMessage(m))
                            invokeRestart("muffleMessage")
                          })
    })
  )
  expect_length(seen, 1)
  expect_match(seen, 'computed with reference_method = "gram"')

  # It was refreshed and marked, and came back identical, so nothing is said.
  after <- new.env()
  load(rdata, envir = after)
  expect_same_arithmetic(after$reference_norms, genuine)
  expect_identical(after$reference_norms_source, "saved_noise")

  # A cache that differs from the rebuild in the last bit, as one rebuilt under
  # MKL can, has not changed either.
  e1 <- new.env()
  load(rdata, envir = e1)
  e1$reference_norms <- genuine * (1 + .Machine$double.eps)
  expect_false(identical(e1$reference_norms, genuine))
  rm("reference_norms_source", envir = e1)
  save(list = ls(e1, all.names = TRUE), file = rdata, envir = e1)
  rounded <- character()
  withCallingHandlers(
    utils::capture.output(computeInfoVal2IFC(ci, rdata)),
    message = function(cond) {
      rounded <<- c(rounded, conditionMessage(cond))
      invokeRestart("muffleMessage")
    }
  )
  expect_false(any(grepl("gave different values", rounded, fixed = TRUE)))

  # The discriminating case: a cache that really is different does warn.
  e2 <- new.env()
  load(rdata, envir = e2)
  e2$reference_norms <- rep(0.5, 20)
  rm("reference_norms_source", envir = e2)
  save(list = ls(e2, all.names = TRUE), file = rdata, envir = e2)

  moved <- character()
  withCallingHandlers(
    utils::capture.output(computeInfoVal2IFC(ci, rdata, iter = 20)),
    message = function(cond) {
      moved <<- c(moved, conditionMessage(cond))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("gave different values", moved, fixed = TRUE)))
})

test_that("the notice fires on a real superseded reference, not just a planted one", {
  # The cases above plant an obviously wrong cache to exercise the comparison.
  # This one plants what the old rebuild actually produced for this file --
  # measured on the tree before the change, at nscales = 3 with nscales stripped,
  # where the rebuild assumed the default 5 -- so the notice is shown to fire in
  # the situation it exists for, on values a researcher could really be holding.
  superseded <- c(
    0.856963968913157, 0.855755848808479, 0.896672059991411,
    0.877211505127452, 0.896672059991411
  )

  tmp <- withr::local_tempdir()
  base_png <- make_square_png(file.path(tmp, "base.png"), size = 32, seed = 1)
  suppressWarnings(utils::capture.output(generateStimuli2IFC(
    base_face_files = list(base = base_png), n_trials = 4, img_size = 32,
    stimulus_path = tmp, seed = 1, nscales = 3, ncores = 1, save_as_png = FALSE
  )))
  rdata <- list.files(tmp, pattern = "\\.Rdata$", full.names = TRUE)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)

  e <- new.env()
  load(rdata, envir = e)
  saved_width <- ncol(e$stimuli_params$base)
  rm("nscales", "sigma", envir = e)
  e$reference_norms <- superseded
  e$reference_norms_seed <- NULL
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)

  messages_seen <- character()
  withCallingHandlers(
    utils::capture.output(computeInfoVal2IFC(ci, rdata, iter = length(superseded))),
    message = function(cond) {
      messages_seen <<- c(messages_seen, conditionMessage(cond))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("gave different values", messages_seen, fixed = TRUE)))

  # And what replaced it is the file's own noise, not merely something else.
  after <- new.env()
  load(rdata, envir = after)
  noise <- vapply(seq_len(after$n_trials), function(i) {
    as.vector(generateNoiseImage(after$stimuli_params$base[i, ], after$p))
  }, numeric(after$img_size^2))
  set.seed(after$seed)
  for (trial in seq_len(after$n_trials)) runif(saved_width)
  expected <- vapply(seq_along(superseded), function(i) {
    responses <- ((runif(after$n_trials) > 0.5) * 2) - 1
    norm(noise %*% responses / ncol(noise), "f")
  }, numeric(1))

  expect_equal(after$reference_norms, expected)
  expect_false(isTRUE(all.equal(after$reference_norms, superseded)))
})

test_that("an automatic refresh keeps the cache's own iteration count", {
  # A file cached at more iterations than the default holds a more precise null.
  # A refresh nobody asked for must not trade that away: the InfoVal would move
  # for a reason unrelated to the noise the null is built on.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)

  # 40 rather than the 10000 default, so a refresh that ignored it is visible.
  suppressWarnings(utils::capture.output(
    generateReferenceDistribution2IFC(rdata, iter = 40, ncores = 1, save_rdata = TRUE)
  ))
  e <- new.env()
  load(rdata, envir = e)
  genuine <- e$reference_norms
  expect_length(genuine, 40)
  rm("reference_norms_source", envir = e)
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)

  suppressWarnings(utils::capture.output(computeInfoVal2IFC(ci, rdata)))

  after <- new.env()
  load(rdata, envir = after)
  expect_length(after$reference_norms, 40)
  expect_same_arithmetic(after$reference_norms, genuine)

  # Naming iter does not change that. On a call that finds a cache, iter has
  # never reached the simulation, so an old script carrying one is not asking
  # for a 12-value null -- and honouring it would make the refresh the thing
  # that finally gave the argument an effect.
  rm("reference_norms_source", envir = after)
  save(list = ls(after, all.names = TRUE), file = rdata, envir = after)
  suppressWarnings(utils::capture.output(computeInfoVal2IFC(ci, rdata, iter = 12)))
  asked <- new.env()
  load(rdata, envir = asked)
  expect_length(asked$reference_norms, 40)
  expect_same_arithmetic(asked$reference_norms, genuine)
})

test_that("a regeneration the caller asked for gets the documented default", {
  # The rule above is about refreshes nobody requested. Someone who passes
  # force_gen_ref_dist is asking for a fresh null, and gets the documented 10000
  # rather than the precision of whatever the file happened to be carrying.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)

  suppressWarnings(utils::capture.output(
    generateReferenceDistribution2IFC(rdata, iter = 40, ncores = 1, save_rdata = TRUE)
  ))
  e <- new.env()
  load(rdata, envir = e)
  rm("reference_norms_source", envir = e)
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)

  suppressWarnings(utils::capture.output(
    computeInfoVal2IFC(ci, rdata, force_gen_ref_dist = TRUE)
  ))

  after <- new.env()
  load(rdata, envir = after)
  expect_length(after$reference_norms, 10000)
})

test_that("a marker left on replaced norms does not vouch for them", {
  # An older rcicr re-saves every object it loaded, so a release predating the
  # marker preserves it while replacing reference_norms with a distribution of
  # its own. The file then looks vouched-for and is not. The fingerprint written
  # beside the marker is what catches that.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)

  suppressWarnings(utils::capture.output(
    generateReferenceDistribution2IFC(rdata, iter = 20, ncores = 1, save_rdata = TRUE)
  ))
  e <- new.env()
  load(rdata, envir = e)
  expect_identical(e$reference_norms_source, "saved_noise")

  # What an older writer leaves behind: marker kept, norms replaced.
  e$reference_norms <- rep(0.5, 20)
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)

  messages_seen <- character()
  withCallingHandlers(
    utils::capture.output(computeInfoVal2IFC(ci, rdata, iter = 20)),
    message = function(cond) {
      messages_seen <<- c(messages_seen, conditionMessage(cond))
      invokeRestart("muffleMessage")
    }
  )

  after <- new.env()
  load(rdata, envir = after)
  expect_false(identical(after$reference_norms, rep(0.5, 20)))
  expect_identical(after$reference_norms_fingerprint,
                   rcicr:::referenceSnapshot(after$reference_norms))
  expect_true(any(grepl("gave different values", messages_seen, fixed = TRUE)))
})

# A refresh nobody asked for must not turn a call that used to work into an
# error. The tests below cover that fallback from both ends: the branch itself,
# with the writability check mocked so it runs everywhere, and the real
# permission bits, which only stop a user the kernel actually stops.
deny_writes <- function(path) {
  same_file <- function(p) {
    identical(normalizePath(p, mustWork = FALSE), normalizePath(path, mustWork = FALSE))
  }
  testthat::local_mocked_bindings(
    writableFile = function(p) !same_file(p),
    .package = "rcicr",
    .env = parent.frame()
  )
}

# Leaves the file in the state a pre-marker archive is in, and returns the
# reference the marker vouched for so a test can tell the two values apart.
stale_the_cache <- function(rdata, planted = NULL) {
  suppressWarnings(utils::capture.output(
    generateReferenceDistribution2IFC(rdata, iter = 20, ncores = 1, save_rdata = TRUE)
  ))
  e <- new.env()
  load(rdata, envir = e)
  rebuilt <- e$reference_norms
  if (!is.null(planted)) e$reference_norms <- planted
  rm("reference_norms_source", envir = e)
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)
  rebuilt
}

test_that("a refresh that cannot be saved still returns the rebuilt InfoVal", {
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  rebuilt <- stale_the_cache(rdata, planted = rep(0.5, 20))
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)
  before <- unname(tools::md5sum(rdata))

  got <- local({
    deny_writes(rdata)
    infoval <- NULL
    said <- suppressWarnings(utils::capture.output(
      infoval <- computeInfoVal2IFC(ci, rdata, iter = 20)
    ))
    list(infoval = infoval, said = said)
  })
  infoval <- got$infoval
  said <- got$said

  expect_true(is.finite(infoval))
  expect_identical(unname(tools::md5sum(rdata)), before)
  expect_true(any(grepl("is not writable", said, fixed = TRUE)))

  # And it is the rebuilt null's value, not the planted cache's.
  e <- new.env()
  load(rdata, envir = e)
  e$reference_norms <- rebuilt
  e$reference_norms_source <- "saved_noise"
  e$reference_norms_fingerprint <- rcicr:::referenceSnapshot(rebuilt)
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)
  utils::capture.output(expected <- computeInfoVal2IFC(ci, rdata, iter = 20))
  expect_equal(infoval, expected)
})

test_that("a refresh that cannot be saved still reports when the values moved", {
  # The message says the returned InfoVal supersedes earlier ones. That is just
  # as true when the file could not be updated -- more so, since the stale
  # values stay on disk.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  rebuilt <- stale_the_cache(rdata, planted = rep(0.5, 20))
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)
  before <- unname(tools::md5sum(rdata))

  messages_seen <- character()
  local({
    deny_writes(rdata)
    withCallingHandlers(
      utils::capture.output(computeInfoVal2IFC(ci, rdata, iter = 20)),
      message = function(cond) {
        messages_seen <<- c(messages_seen, conditionMessage(cond))
        invokeRestart("muffleMessage")
      }
    )
  })
  # Unchanged on disk, so the notice came from the fallback and not from the
  # ordinary path having quietly written after all.
  expect_identical(unname(tools::md5sum(rdata)), before)
  expect_true(any(grepl("gave different values", messages_seen, fixed = TRUE)))
})

test_that("read-only permission bits reach the same fallback", {
  # The mocked tests above pin the branch; this one pins that a real read-only
  # archive is what selects it. Root is not stopped by the permission bits, so
  # there the call would succeed by writing and prove nothing.
  skip_on_os("windows")
  skip_if(unname(Sys.info()[["effective_user"]]) == "root",
          "root writes to read-only files, so the fallback is never reached")

  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  stale_the_cache(rdata)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)
  before <- unname(tools::md5sum(rdata))
  Sys.chmod(rdata, "0444")
  withr::defer(Sys.chmod(rdata, "0644"))

  said <- suppressWarnings(utils::capture.output(
    infoval <- computeInfoVal2IFC(ci, rdata, iter = 20)
  ))

  expect_true(is.finite(infoval))
  expect_identical(unname(tools::md5sum(rdata)), before)
  expect_true(any(grepl("is not writable", said, fixed = TRUE)))
})

# A reference that was never cached is in the same position as one being
# refreshed: it is fully simulated before the save is attempted, so an
# unwritable archive must not cost the caller the number it already has.
# Independent bases reach this through an empty reference_norms_by_base, which
# an archive predating per-base caches always has -- and which older rcicr
# scored from its unscoped cache without writing anything.
test_that("a reference that was never cached is scoreable on an unwritable archive", {
  cases <- list(
    list(
      name = "independent base, only a legacy unscoped cache",
      baseimage = "second",
      args = list(),
      make = function(tmp) {
        rdata <- make_independent_fixture(tmp)
        mutate_rdata(rdata, reference_norms = rep(0.5, 20),
                     .remove = "reference_norms_by_base")
        list(rdata = rdata, responses = rep(c(1, -1), 6), stimuli = 1:12)
      }
    ),
    list(
      name = "shared base, no cache at all",
      baseimage = NULL,
      args = list(),
      make = function(tmp) {
        rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
        mutate_rdata(rdata, .remove = c("reference_norms", "reference_norms_seed",
                                        "reference_norms_source", "reference_norms_fingerprint"))
        list(rdata = rdata, responses = c(1, -1, 1, -1), stimuli = 1:4)
      }
    ),
    list(
      name = "shared base, regeneration forced over a sound cache",
      baseimage = NULL,
      args = list(force_gen_ref_dist = TRUE),
      make = function(tmp) {
        rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
        list(rdata = rdata, responses = c(1, -1, 1, -1), stimuli = 1:4)
      }
    )
  )

  for (case in cases) {
    tmp <- withr::local_tempdir()
    fixture <- case$make(tmp)
    rdata <- fixture$rdata
    label <- if (is.null(case$baseimage)) "base" else case$baseimage
    ci <- generateCI(fixture$stimuli, fixture$responses, label, rdata,
                     save_as_png = FALSE, n_cores = 1)
    score <- function(path) {
      do.call(computeInfoVal2IFC, c(list(ci, path, iter = 20,
                                         baseimage = case$baseimage), case$args))
    }

    # The same archive scored where writing is allowed: the fallback owes the
    # caller this number, not merely a finite one.
    writable <- file.path(withr::local_tempdir(), basename(rdata))
    file.copy(rdata, writable)
    suppressWarnings(utils::capture.output(expected <- score(writable)))

    before <- unname(tools::md5sum(rdata))
    got <- local({
      deny_writes(rdata)
      infoval <- NULL
      said <- suppressWarnings(utils::capture.output(infoval <- score(rdata)))
      list(infoval = infoval, said = said)
    })

    expect_true(is.finite(got$infoval), info = case$name)
    expect_equal(got$infoval, expected, info = case$name)
    expect_identical(unname(tools::md5sum(rdata)), before, info = case$name)
    expect_true(any(grepl("is not writable", got$said, fixed = TRUE)), info = case$name)
  }
})

# Writability is only consulted when a save was wanted. A seeded draw is never
# stored, so a read-only archive must not relabel it as one that could not be.
test_that("a seeded draw on an unwritable archive still reports as unsaved by design", {
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)
  before <- unname(tools::md5sum(rdata))

  said <- local({
    deny_writes(rdata)
    suppressWarnings(utils::capture.output(
      computeInfoVal2IFC(ci, rdata, iter = 20, response_seed = 3)
    ))
  })

  expect_true(any(grepl("deliberately not been saved", said, fixed = TRUE)))
  expect_false(any(grepl("is not writable", said, fixed = TRUE)))
  expect_identical(unname(tools::md5sum(rdata)), before)
})

test_that("the cache fingerprint does not depend on formatting options", {
  # format() honours OutDec and scipen, so a text fingerprint written under one
  # setting and read under another would reject a cache that is its own.
  norms <- c(2.33438571356728, 1.5, 0.125)
  baseline <- rcicr:::referenceSnapshot(norms)

  withr::with_options(list(OutDec = ","), {
    expect_identical(rcicr:::referenceSnapshot(norms), baseline)
  })
  withr::with_options(list(scipen = -9), {
    expect_identical(rcicr:::referenceSnapshot(norms), baseline)
  })

  # And it still separates values a refresh must not confuse.
  expect_false(identical(rcicr:::referenceSnapshot(norms * 2), baseline))
  expect_false(identical(rcicr:::referenceSnapshot(norms[-1]), baseline))
  expect_false(identical(rcicr:::referenceSnapshot(rev(norms)), baseline))
})

test_that("the cache fingerprint detects changes outside the former sampled positions", {
  norms <- c(2.33438571356728, 1.5, 0.125, 9.75, 0.5)
  baseline <- rcicr:::referenceSnapshot(norms)
  changed <- norms
  changed[2] <- 7

  expect_identical(norms[c(1, 3, 5)], changed[c(1, 3, 5)])
  expect_false(identical(rcicr:::referenceSnapshot(changed), baseline))

  path <- withr::local_tempfile()
  saveRDS(baseline, path, version = 2)
  expect_identical(readRDS(path), rcicr:::referenceSnapshot(norms))
})

test_that("a cached reference is reused under a changed OutDec", {
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)
  suppressWarnings(utils::capture.output(
    generateReferenceDistribution2IFC(rdata, iter = 20, ncores = 1, save_rdata = TRUE)
  ))
  before <- unname(tools::md5sum(rdata))

  said <- withr::with_options(list(OutDec = ",", scipen = -9), {
    utils::capture.output(computeInfoVal2IFC(ci, rdata, iter = 20))
  })

  expect_true(any(grepl("Using reference distribution found in rdata file", said, fixed = TRUE)))
  expect_identical(unname(tools::md5sum(rdata)), before)
})

# Restores whatever kind the session had, not a hardcoded default: the suite
# should not decide the caller's RNGkind() on its way out.
local_rng_kind <- function(kind, envir = parent.frame()) {
  previous <- RNGkind()
  withr::defer(do.call(RNGkind, as.list(previous)), envir = envir)
  RNGkind(kind)
}

test_that("a refresh of a file without rng_kind reproduces the cache only under the stimuli's kind", {
  # What NEWS.md's unchanged guarantee is conditioned on, for files written
  # before the kind was recorded: the session doing the refresh decides, not
  # the session that built the reference being replaced.
  local_rng_kind("Mersenne-Twister")
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  mutate_rdata(rdata, .remove = "rng_kind")
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)
  suppressWarnings(utils::capture.output(
    generateReferenceDistribution2IFC(rdata, iter = 5, ncores = 1, save_rdata = TRUE)
  ))
  e <- new.env()
  load(rdata, envir = e)
  cached <- e$reference_norms

  refresh_under <- function(kind) {
    x <- new.env()
    load(rdata, envir = x)
    x$reference_norms <- cached
    rm("reference_norms_source", envir = x)
    save(list = ls(x, all.names = TRUE), file = rdata, envir = x)
    RNGkind(kind)
    suppressWarnings(utils::capture.output(computeInfoVal2IFC(ci, rdata, iter = 5)))
    y <- new.env()
    load(rdata, envir = y)
    y$reference_norms
  }

  expect_same_arithmetic(refresh_under("Mersenne-Twister"), cached)
  expect_false(identical(refresh_under("L'Ecuyer-CMRG"), cached))

  # A file that records its kind refreshes identically under either (#315).
  mutate_rdata(rdata, rng_kind = c("Mersenne-Twister", "Inversion", "Rejection"))
  expect_same_arithmetic(refresh_under("L'Ecuyer-CMRG"), cached)
})

test_that("a kind-changed refresh of a file without rng_kind reports that its values superseded the cache", {
  # The guarantee's escape hatch: where the kinds differ the numbers move, and
  # NEWS.md says the call reports it. Silence there would be the failure.
  local_rng_kind("Mersenne-Twister")
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  mutate_rdata(rdata, .remove = "rng_kind")
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)
  stale_the_cache(rdata)

  RNGkind("L'Ecuyer-CMRG")
  messages_seen <- character()
  withCallingHandlers(
    utils::capture.output(computeInfoVal2IFC(ci, rdata, iter = 20)),
    message = function(cond) {
      messages_seen <<- c(messages_seen, conditionMessage(cond))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("gave different values", messages_seen, fixed = TRUE)))
})

test_that("an automatic refresh leaves the caller's random stream alone", {
  # Before the refresh existed this was a cache hit that consumed nothing, so a
  # refresh nobody asked for must not move the stream an old analysis script
  # goes on to sample from. It holds even when the norms come back identical,
  # which is the case that says nothing to the user.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)
  stale_the_cache(rdata)

  set.seed(99)
  expected <- runif(3)

  set.seed(99)
  suppressWarnings(utils::capture.output(computeInfoVal2IFC(ci, rdata, iter = 20)))
  expect_identical(runif(3), expected)
})

test_that("a regeneration the caller asked for still moves the stream", {
  # The rule above is about refreshes nobody requested. An explicit
  # force_gen_ref_dist keeps the documented behaviour of seeding and drawing.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)

  set.seed(99)
  expected <- runif(3)

  set.seed(99)
  suppressWarnings(utils::capture.output(
    computeInfoVal2IFC(ci, rdata, iter = 20, force_gen_ref_dist = TRUE)
  ))
  expect_false(identical(runif(3), expected))
})

test_that("an independent-base cache is refreshed on the same terms", {
  # reference_norms_by_base stores its own entries, so the marker has to travel
  # with each of them. Without this the shared path refreshes and the per-base
  # path does not, and NEWS.md's "whatever version wrote it" is false.
  tmp <- withr::local_tempdir()
  rdata <- make_independent_fixture(tmp)
  ci <- generateCI(1:12, rep(c(1, -1), 6), "second", rdata,
                   save_as_png = FALSE, n_cores = 1)

  utils::capture.output(suppressWarnings(
    first <- computeInfoVal2IFC(ci, rdata, iter = 20, baseimage = "second")
  ))
  e <- new.env()
  load(rdata, envir = e)
  genuine <- e$reference_norms_by_base[["second"]]$norms
  expect_identical(e$reference_norms_by_base[["second"]]$source, "saved_noise")

  # What a writer predating the marker leaves: norms, no provenance.
  e$reference_norms_by_base[["second"]] <- list(norms = rep(0.5, 20), response_seed = NULL)
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)

  messages_seen <- character()
  withCallingHandlers(
    utils::capture.output(second <- computeInfoVal2IFC(ci, rdata, iter = 20, baseimage = "second")),
    message = function(cond) {
      messages_seen <<- c(messages_seen, conditionMessage(cond))
      invokeRestart("muffleMessage")
    }
  )

  after <- new.env()
  load(rdata, envir = after)
  expect_same_arithmetic(after$reference_norms_by_base[["second"]]$norms, genuine)
  expect_equal(second, first)
  expect_true(any(grepl("gave different values", messages_seen, fixed = TRUE)))
})

test_that("a vouched independent-base cache is reused untouched", {
  tmp <- withr::local_tempdir()
  rdata <- make_independent_fixture(tmp)
  ci <- generateCI(1:12, rep(c(1, -1), 6), "second", rdata,
                   save_as_png = FALSE, n_cores = 1)
  utils::capture.output(suppressWarnings(
    computeInfoVal2IFC(ci, rdata, iter = 20, baseimage = "second")
  ))
  before <- unname(tools::md5sum(rdata))

  said <- utils::capture.output(computeInfoVal2IFC(ci, rdata, iter = 20, baseimage = "second"))

  expect_identical(unname(tools::md5sum(rdata)), before)
  expect_false(any(grepl("Computing reference distribution", said, fixed = TRUE)))
})

test_that("a refresh that changed the values still returns one under warn = 2", {
  # The earlier warn = 2 test covers the branch where nothing moved. This is the
  # other one: the notice fires, and as a warning it would abort the call before
  # the corrected InfoVal -- already computed -- could be returned.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)
  stale_the_cache(rdata, planted = rep(0.5, 20))

  withr::local_options(warn = 2)
  utils::capture.output(
    expect_no_error(infoval <- computeInfoVal2IFC(ci, rdata, iter = 20))
  )
  expect_true(is.finite(infoval))
})

test_that("under warn = 2 the superseding notice is still said", {
  # Not aborting must not mean going quiet: the value supersedes earlier ones
  # and the caller has to hear so, message rather than warning.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)
  stale_the_cache(rdata, planted = rep(0.5, 20))

  withr::local_options(warn = 2)
  said <- character()
  withCallingHandlers(
    utils::capture.output(computeInfoVal2IFC(ci, rdata, iter = 20)),
    message = function(cond) {
      said <<- c(said, conditionMessage(cond))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("gave different values", said, fixed = TRUE)))
})

test_that("a read-only refresh under warn = 2 is scoreable every time", {
  # The case that has no way out on its own: nothing is written, so the notice
  # recurs on every call. As a warning under warn = 2 the archive could never be
  # scored at all.
  tmp <- withr::local_tempdir()
  rdata <- make_fixture_rdata(tmp, img_size = 32, n_trials = 4, nscales = 1, seed = 1)
  ci <- generateCI(1:4, c(1, -1, 1, -1), "base", rdata, save_as_png = FALSE, n_cores = 1)
  stale_the_cache(rdata, planted = rep(0.5, 20))

  withr::local_options(warn = 2)
  results <- local({
    deny_writes(rdata)
    out <- numeric(2)
    for (i in 1:2) {
      utils::capture.output(
        expect_no_error(out[i] <- computeInfoVal2IFC(ci, rdata, iter = 20))
      )
    }
    out
  })
  expect_true(all(is.finite(results)))
  expect_same_arithmetic(results[[1]], results[[2]])
})

test_that("an independent-base refresh under warn = 2 returns its value too", {
  tmp <- withr::local_tempdir()
  rdata <- make_independent_fixture(tmp)
  ci <- generateCI(1:12, rep(c(1, -1), 6), "second", rdata,
                   save_as_png = FALSE, n_cores = 1)
  utils::capture.output(suppressWarnings(
    computeInfoVal2IFC(ci, rdata, iter = 20, baseimage = "second")
  ))
  e <- new.env()
  load(rdata, envir = e)
  e$reference_norms_by_base[["second"]] <- list(norms = rep(0.5, 20), response_seed = NULL)
  save(list = ls(e, all.names = TRUE), file = rdata, envir = e)

  withr::local_options(warn = 2)
  utils::capture.output(
    expect_no_error(infoval <- computeInfoVal2IFC(ci, rdata, iter = 20, baseimage = "second"))
  )
  expect_true(is.finite(infoval))
})


test_that("migration notices are messages under every warning setting", {
  for (warn in c(0, 1, 2)) {
    withr::with_options(list(warn = warn), {
      testthat::local_mocked_bindings(
        generateReferenceDistribution2IFC = function(...) c(1, 2, 3),
        writableFile = function(path) TRUE,
        .package = "rcicr"
      )
      expect_message(
        utils::capture.output(rcicr:::resolveReferenceNorms(
          list(norms = c(3, 4, 5)), "unused", 10000, FALSE, NULL
        )),
        "gave different values"
      )
    })
  }
})

test_that("the shared resolver preserves iteration advice for requested simulations", {
  testthat::local_mocked_bindings(
    generateReferenceDistribution2IFC = function(...) {
      warning("You should set iter >= 10000 for InfoVal statistic to be reliable")
      c(1, 2, 3)
    },
    writableFile = function(path) TRUE,
    .package = "rcicr"
  )
  for (baseimage in list(NULL, "second")) {
    expect_warning(
      utils::capture.output(rcicr:::resolveReferenceNorms(
        NULL, "unused", 3, FALSE, NULL, baseimage
      )),
      "iter >= 10000"
    )
    expect_warning(
      utils::capture.output(rcicr:::resolveReferenceNorms(
        list(norms = c(1, 2, 3)), "unused", 3, TRUE, NULL, baseimage
      )),
      "iter >= 10000"
    )
    withr::with_options(list(warn = 2), {
      expect_no_error(utils::capture.output(rcicr:::resolveReferenceNorms(
        list(norms = c(1, 2, 3)), "unused", 3, FALSE, NULL, baseimage
      )))
    })
  }
})

test_that("read-only independent refreshes identify the base image", {
  testthat::local_mocked_bindings(
    generateReferenceDistribution2IFC = function(...) c(1, 2, 3),
    writableFile = function(path) FALSE,
    .package = "rcicr"
  )
  said <- utils::capture.output(rcicr:::resolveReferenceNorms(
    list(norms = c(1, 2, 3)), "archive.Rdata", 10000, FALSE, NULL, "second"
  ))
  expect_true(any(grepl("baseimage second", said, fixed = TRUE)))
  expect_true(any(grepl("is not writable", said, fixed = TRUE)))
})


test_that("automatic refresh does not hide unrelated warnings", {
  testthat::local_mocked_bindings(
    generateReferenceDistribution2IFC = function(...) {
      warning("You should set iter >= 10000 for InfoVal statistic to be reliable")
      warning("saved noise diagnostic")
      c(1, 2, 3)
    },
    writableFile = function(path) TRUE,
    .package = "rcicr"
  )
  for (baseimage in list(NULL, "second")) {
    expect_warning(
      utils::capture.output(rcicr:::resolveReferenceNorms(
        list(norms = c(1, 2, 3)), "unused", 99, FALSE, NULL, baseimage
      )),
      "saved noise diagnostic"
    )
    withr::with_options(list(warn = 2), {
      expect_error(utils::capture.output(rcicr:::resolveReferenceNorms(
        list(norms = c(1, 2, 3)), "unused", 99, FALSE, NULL, baseimage
      )), "saved noise diagnostic")
    })
  }
})

test_that("both public refresh paths restore RNG state on success and failure", {
  withr::local_preserve_seed()
  for (independent in c(FALSE, TRUE)) {
    tmp <- withr::local_tempdir()
    rdata <- if (independent) make_independent_fixture(tmp) else make_fixture_rdata(tmp)
    baseimage <- if (independent) "second" else NULL
    e <- new.env()
    load(rdata, envir = e)
    if (independent) {
      e$reference_norms_by_base <- list(second = list(norms = c(1, 2, 3)))
    } else {
      e$reference_norms <- c(1, 2, 3)
    }
    save(list = ls(e, all.names = TRUE), file = rdata, envir = e)

    for (fail in c(FALSE, TRUE)) {
      testthat::local_mocked_bindings(
        generateReferenceDistribution2IFC = function(rdata, iter, baseimage, ...) {
          expect_identical(iter, 3L)
          expect_identical(baseimage, if (independent) "second" else NULL)
          set.seed(123)
          runif(7)
          if (fail) stop("regeneration failed after drawing")
          c(1, 2, 3)
        },
        .package = "rcicr"
      )
      for (has_seed in c(FALSE, TRUE)) {
        if (has_seed) {
          set.seed(99)
          before <- get(".Random.seed", envir = globalenv())
        } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
          rm(".Random.seed", envir = globalenv())
        }
        call <- function() {
          utils::capture.output(computeInfoVal2IFC(
            list(ci = matrix(1, 32, 32)), rdata, iter = 99, baseimage = baseimage
          ))
        }
        if (fail) {
          expect_error(call(), "regeneration failed after drawing")
        } else {
          messages <- testthat::capture_messages(call())
          expect_length(messages, 1)
          expect_match(messages, "iter = 99 was requested")
        }
        expect_identical(exists(".Random.seed", envir = globalenv(), inherits = FALSE), has_seed)
        if (has_seed) expect_identical(get(".Random.seed", envir = globalenv()), before)
      }
    }
  }
})
