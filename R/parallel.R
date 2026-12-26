# Parallel execution helpers: choosing a core count, registering and
# tearing down the cluster, and running tasks on it with progress from the parent.

# Default number of CPU cores for the parallel loops.
#
# Normally detectCores() - 1, which is what this package has always used. Under
# R CMD check it returns 2: CRAN policy caps packages at two cores in examples,
# tests and vignettes, and R sets _R_CHECK_LIMIT_CORES_ while checking. The
# environment variable is only ever set by the checker, so this does not change
# what any user gets at the console -- it only keeps the package inside CRAN's
# limit while it is being checked.
default_ncores <- function() {
  if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_"))) {
    return(2L)
  }
  max(1L, parallel::detectCores() - 1)
}

# Start a cluster and return it, or NULL when running serially: with one core,
# makeCluster(1) would start a second R process only to ship every task to it.
#
# Numeric output is the same either way: no task draws random numbers (stimulus
# parameters are drawn under set.seed() before the loop starts), so there is no
# worker RNG stream to diverge from the sequential one.
startBackend <- function(ncores, tasks) {
  # Each worker holds its own copy of the basis, so one without a task is
  # memory spent for nothing.
  if (!is.null(ncores) && !is.na(ncores)) ncores <- min(ncores, tasks)
  if (is.null(ncores) || is.na(ncores) || ncores < 2) {
    return(NULL)
  }

  # parallel renders the worker's connection arguments into a command line as
  # text, so the parent's formatting options reach the child: under
  # OutDec = "," with scipen forcing scientific notation a port of 11000 is
  # written 1,1e+04, parses to NA, and the worker dies on setup_timeout >= 0
  # while the parent waits out its whole connection timeout (issue #316). Both
  # options govern rendering, never arithmetic, and nothing is computed between
  # here and the restore, so neutralising them cannot move a number.
  old <- options(scipen = 0, OutDec = ".")
  on.exit(options(old), add = TRUE)

  parallel::makeCluster(ncores, outfile = "")
}

# Stop a parallel cluster if it is still running.
# Intended for on.exit(), so that workers are released even when an error
# interrupts a parallel run. Without that, the socket connections leak and R
# reports "closing unused connections" warnings later (issue #50).
# Callers set their cluster variable to NULL after a normal stopCluster(), which
# turns the registered on.exit() call into a no-op.
# Input: cluster object, or NULL
# Output: nothing
stopClusterSafely <- function(cl) {
  if (!is.null(cl)) {
    try(parallel::stopCluster(cl), silent = TRUE)
  }
  invisible(NULL)
}

# fun(task, shared) for every task; the results in task order. `fun` has to be a
# package function: a closure would take its whole calling frame, noise basis
# included, to every worker (#405).
#
# The parent ticks the bar, because a tick in a worker reaches nobody (#178). It
# can do so only between calls, so the tasks go out in batches: four per worker
# keeps the bar moving while few workers wait for the last task of a batch.
mapTasks <- function(cl, pb, fun, tasks, shared) {
  results <- vector('list', length(tasks))
  if (is.null(cl)) {
    for (i in seq_along(tasks)) {
      results[i] <- list(fun(tasks[[i]], shared))
      setTxtProgressBar(pb, i)
    }
    return(results)
  }

  # Separate from the next call, which would otherwise load rcicr while its data
  # is being read, one worker after the other.
  parallel::clusterEvalQ(cl, {
    loadNamespace('rcicr')
    NULL
  })
  parallel::clusterCall(cl, setWorkerShared, shared)
  for (batch in split(seq_along(tasks), ceiling(seq_along(tasks) / (4 * length(cl))))) {
    results[batch] <- parallel::clusterApplyLB(cl, tasks[batch], runWorkerTask, task_fun = fun)
    tickProgress(pb, max(batch))
  }
  return(results)
}

# Its own function so that a test can interrupt a parallel run between batches.
tickProgress <- function(pb, done) setTxtProgressBar(pb, done)

# What a worker process keeps between tasks.
worker <- new.env(parent = emptyenv())

setWorkerShared <- function(shared) {
  worker$shared <- shared
  return(NULL)
}

runWorkerTask <- function(task, task_fun) task_fun(task, worker$shared)
