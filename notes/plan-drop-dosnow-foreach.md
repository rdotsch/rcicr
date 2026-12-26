# Plan: run the parallel loops on `parallel` alone

## Why

`doSNOW` and `foreach` bring four packages: themselves, `snow` and `iterators`. Nothing else rcicr imports needs any of them, and none has had a release since February 2022. No advisory names them and CRAN lists them normally, so this is prevention: four packages fewer that can be archived, or taken over by someone else. `parallel` comes with R and already starts the workers.

`DECISIONS.md` chose `doSNOW` for one thing: its progress callback runs in the parent (#178). That has to keep working.

## Change

- `mapTasks(cl, pb, fun, tasks, shared)` in `R/parallel.R` replaces the four `foreach` calls. Serially it is a loop. In parallel it sends `shared` to each worker once, then hands out tasks with `parallel::clusterApplyLB()` in batches of four per worker, and ticks the bar between batches.
- The four loop bodies become package functions: `stimulusTask()`, `participantTask()` and `noiseTask()`, which the t-test z-map and the `"images"` reference share. A closure would take its calling frame, noise basis included, to every worker (#405).
- `DESCRIPTION` and `NAMESPACE` lose both imports. The code comments, `AGENTS.md`, `CLAUDE.md`, `CONTRIBUTING.md`, `DECISIONS.md` and `tools/setup-container-r.sh` follow. The release gate's reference versions still import both, so the container script keeps installing them.
- `NEWS.md` gets an entry.

Rejected: `doParallel` (no progress from the parent, and keeps `foreach`); `future` and `mirai` (each adds packages, and `future` leaves the backend to the user, where rcicr has `ncores`).

## Measured on a prototype

512px, 3 workers, two runs each, against 1.7.0:

| | `doSNOW` | `parallel` |
|---|---|---|
| `generateStimuli2IFC()`, 60 trials with PNGs | 13.2 s, 13.1 s | 13.8 s, 13.7 s |
| 12 participants, one with 3,000 trials and eleven with 150 | 7.1 s, 7.1 s | 7.9 s, 7.6 s |
| t-test z-map, 60 stimuli | 23.1 s, 23.2 s | 23.2 s, 23.0 s |

The CIs, the scaled CIs, the z-map and the hashes of all stimulus and individual-CI PNGs are `identical()`. The test suite passes. An earlier batch size of the same prototype passed the quick gate against v1.0.1 and v1.7.0.

Loading rcicr on the workers has to be a call of its own. Otherwise it happens while a worker reads `shared`, one worker after the other, which cost 1 to 2 seconds per call.

## What users can notice

- **The progress bar moves per batch.** With no more than four tasks per worker it goes from 0 to 100% at once, for example 12 participants on 3 workers. One task per worker and batch moves it more often, but took the participants run from about 7 to 8.4 to 8.8 seconds.
- An error in a worker reads "2 nodes produced errors; first error: ..." instead of "task 1 failed - ...".
- rcicr no longer replaces a `foreach` backend the user registered.

No number, argument, file or return value changes.

## Checks

- The full suite. One line changes: `test-stimulus-png-collision.R` interrupts a parallel run by mocking `progressOption()`, which goes away; it will mock `tickProgress()`.
- A new test that a worker's error reaches the caller with its message, and one that `mapTasks()` returns results in task order with more tasks than one batch.
- The quick gate against v1.0.1 and v1.7.0. It runs serially, so for the parallel path the evidence is the suite's serial-against-parallel tests and the comparison above.
- `R CMD check --as-cran`.

## Most likely to go wrong

- **Aborting `generateStimuli2IFC()` in parallel.** The cleanup kills the workers and removes the files; the interrupt now arrives inside `clusterApplyLB()`. The tests interrupt between batches, so an interrupt during a batch needs a check by hand.
- **Memory.** Peak use summed over all R processes was 3.0 GB with `doSNOW` and 3.1 to 3.2 GB with `parallel`. #405 brought it down, so an increase beyond that is a reason to stop.
