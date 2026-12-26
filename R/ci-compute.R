# Computing classification images from the selected noise parameters. The
# per-participant design lives here; the single-shot design is one call to
# generateCINoise() and stays inline in generateCI().

# One CI per participant, plus their average as the group CI.
#
# Returns both the group CI and the per-participant stack: the t.test z-map
# short-circuits to the latter instead of rebuilding a noise image per trial,
# so dropping it would sever that path silently.
computeParticipantCIs <- function(params, responses, participants, p, base,
                                  baseimage, img_size, mask, n_cores,
                                  save_individual_cis, targetpath,
                                  individual_scaling,
                                  individual_scaling_constant, antiCI) {
  pids <- as.numeric(factor(participants))
  npids <- length(unique(pids))
  # A single selected trial arrives as a parameter vector, which the per-row
  # selection below would index as a matrix.
  if (is.null(dim(params))) params <- matrix(params, nrow = 1)

  pb <- txtProgressBar(min = 0, max = npids, style = 3)

  cl <- startBackend(n_cores, npids)
  if (!is.null(cl)) {
    on.exit(stopClusterSafely(cl), add = TRUE)
  }

  shared <- list(p = p, base = base, baseimage = baseimage, img_size = img_size, mask = mask,
                 save_individual_cis = save_individual_cis, targetpath = targetpath,
                 individual_scaling = individual_scaling,
                 individual_scaling_constant = individual_scaling_constant, antiCI = antiCI,
                 # Tasks index factor()'s sorted levels; sort(unique()) keeps the
                 # caller's type, so numeric IDs format as before (#267).
                 ids = sort(unique(participants)))
  # In parallel each task carries its own participant's rows, so no worker is
  # sent the whole parameter matrix. Serially the rows are taken in the task,
  # so no second copy of the matrix is made.
  if (is.null(cl)) {
    tasks <- lapply(seq_len(npids), function(obs) list(obs = obs))
    shared <- c(shared, list(params = params, responses = responses, pids = pids))
  } else {
    tasks <- lapply(seq_len(npids), function(obs) {
      list(obs = obs, params = params[pids == obs, ], responses = responses[pids == obs])
    })
  }
  pid.cis <- unlist(mapTasks(cl, pb, participantTask, tasks, shared)) # nolint: object_name_linter.
  if (!is.null(cl)) {
    parallel::stopCluster(cl)
  }
  # Blanked so the on.exit() above does not tear down an already-stopped
  # cluster; it resolves cl at exit time, not at registration.
  cl <- NULL
  dim(pid.cis) <- c(img_size, img_size, npids) # nolint: object_name_linter.

  return(list(ci = apply(pid.cis, c(1, 2), mean), pid_cis = pid.cis)) #* sqrt(npids)
}

# The scaling each participant's CI got, or would get, as its own PNG. Only
# 'independent' derives a constant from the CI; the other methods record the
# caller's constant or NA, so they never scan the stack. The stack is unmasked
# (the loop masks only the copy it renders), so the mask is applied here first,
# read once rather than per participant, or a masked-out extreme would set the
# constant. Participants are in the stack's order, factor()'s sorted levels,
# which is the order the PNGs are named in.
individualScalingRecord <- function(pid_cis, participants, mask, img_size, individual_scaling,
                                    individual_scaling_constant) {
  if (scalingMethod(individual_scaling) != 'independent') {
    return(scalingRecord(NULL, individual_scaling, individual_scaling_constant))
  }
  kept <- if (hasMask(mask)) !is.na(applyMask(matrix(0, img_size, img_size), mask, img_size)) else TRUE
  constants <- vapply(seq_len(dim(pid_cis)[3]), function(i) {
    independentConstant(pid_cis[, , i][kept])
  }, numeric(1))
  list(method = 'independent', constant = stats::setNames(constants, sort(unique(participants))))
}

# One participant's CI, and its PNG when asked for, as mapTasks() calls it.
participantTask <- function(task, shared) {
  if (is.null(task$params)) {
    rows <- shared$pids == task$obs
    task$params <- shared$params[rows, ]
    task$responses <- shared$responses[rows]
  }
  ci <- generateCINoise(task$params, task$responses, shared$p)

  if (shared$save_individual_cis) {
    individual_ci <- if (hasMask(shared$mask)) applyMask(ci, shared$mask, shared$img_size) else ci
    scaled <- applyScaling(shared$base, individual_ci, shared$individual_scaling,
                           shared$individual_scaling_constant)
    saveToImage(shared$baseimage, combine(scaled, shared$base),
                paste0(shared$targetpath, '/individual_cis'), shared$ids[task$obs], shared$antiCI)
  }
  ci
}
