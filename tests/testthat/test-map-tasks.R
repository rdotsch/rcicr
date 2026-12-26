# mapTasks() hands tasks to a cluster in batches; the callers rely on the order
# of its results and on a task's error reaching them.

run_tasks <- function(cores, fun, tasks, shared = list()) {
  utils::capture.output({
    pb <- utils::txtProgressBar(max = length(tasks), style = 3)
    cl <- rcicr:::startBackend(cores, length(tasks))
    on.exit(rcicr:::stopClusterSafely(cl), add = TRUE)
    results <- rcicr:::mapTasks(cl, pb, fun, tasks, shared)
  })
  results
}

test_that("results come back in task order across batches", {
  skip_on_cran()
  # The early tasks sleep, so the workers finish out of order. 19 tasks on two
  # workers make three batches, the last one incomplete.
  task <- function(task, shared) {
    if (task <= 2) Sys.sleep(0.2)
    if (task == 5) NULL else task * shared$factor
  }
  environment(task) <- baseenv()
  expected <- lapply(1:19, function(i) if (i == 5) NULL else i * 10)
  expect_identical(run_tasks(1, task, 1:19, list(factor = 10)), expected)
  expect_identical(run_tasks(2, task, 1:19, list(factor = 10)), expected)
})

test_that("an error in a task stops the call and keeps its message", {
  skip_on_cran()
  task <- function(task, shared) if (task == 3) stop("task three is broken") else task
  environment(task) <- baseenv()
  expect_error(run_tasks(1, task, 1:4), "task three is broken")
  expect_error(run_tasks(2, task, 1:4), "task three is broken")
})
