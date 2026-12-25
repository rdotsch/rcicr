# Generates multiple 2IFC classification images by participant or condition

Generate one classification image per participant or condition, for a
two-image forced-choice reverse correlation task.

## Usage

``` r
batchGenerateCI2IFC(
  data,
  by,
  stimuli,
  responses,
  baseimage,
  rdata,
  save_as_png = TRUE,
  targetpath,
  antiCI = FALSE,
  scaling = "autoscale",
  constant = 0.1,
  label = "",
  participants = NULL
)
```

## Arguments

- data:

  Data frame with one row per trial.

- by:

  Name of the column that splits the data into units, such as
  participants or conditions. One CI is computed per unit. Rows with no
  value in this column are left out, and a message says how many.

- stimuli:

  Name of the column holding the stimulus numbers of the presented
  stimuli.

- responses:

  Name of the column holding the responses: 1 where the original
  stimulus was chosen, -1 where the inverted one was. The column must be
  numeric with no missing or infinite values; the call stops before
  computing anything otherwise.

- baseimage:

  String naming the base image: not its file name, but its key in the
  `base_face_files` list passed to
  [`generateStimuli2IFC`](https://rdotsch.github.io/rcicr/reference/generateStimuli2IFC.md).

- rdata:

  Path to the `.Rdata` file written when the stimuli were generated. It
  holds the contrast parameters of every stimulus.

- save_as_png:

  Boolean: also save the CI as a PNG image.

- targetpath:

  Directory to save PNGs to. Required when `save_as_png = TRUE`; there
  is no default. The directory is created if it does not exist; to just
  try the function out, use
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html).

- antiCI:

  Boolean: compute the anti-CI, the classification image with its sign
  flipped, instead of the CI.

- scaling:

  Scaling method: `none`, `constant`, `matched`, `independent` or
  `autoscale` (default). `autoscale` computes the CIs unscaled and then
  puts them on one scale with
  [`autoscale`](https://rdotsch.github.io/rcicr/reference/autoscale.md).

- constant:

  Scaling constant for the noise. Used only when `scaling = 'constant'`.

- label:

  Optional string added to the PNG file names to make them easier to
  identify.

- participants:

  Optional name of a column holding a participant ID per trial. When
  given, each unit's CI is computed as
  [`generateCI`](https://rdotsch.github.io/rcicr/reference/generateCI.md)
  does with `participants`: one CI per participant in the unit, then
  their average. With `by` naming a condition, that gives one CI per
  condition with participants nested in it, and each participant counts
  equally however many trials they contributed. Every row needs an ID;
  the call stops before computing anything if any is missing. Default:
  `NULL`, all of a unit's trials pooled into one CI.

## Value

Named list with one classification image per unit. Each is itself a list
of pixel matrices: the raw noise (`ci`), the scaled noise (`scaled`),
the base image (`base`) and the two combined (`combined`).

## Details

Splits `data` by the `by` column, calls
[`generateCI2IFC`](https://rdotsch.github.io/rcicr/reference/generateCI2IFC.md)
for each part, and returns the CIs. By default each CI is also saved as
a PNG.

## See also

[`vignette("reverse-correlation-walkthrough", package = "rcicr")`](https://rdotsch.github.io/rcicr/articles/reverse-correlation-walkthrough.md),
section "Several participants at once";
[`vignette("recipes", package = "rcicr")`](https://rdotsch.github.io/rcicr/articles/recipes.md),
"Several classification images at once".

## Examples

``` r
# a synthetic square grayscale image stands in for a real base face photo
base_face <- tempfile(fileext = ".png")
png::writePNG(matrix(runif(32 * 32), 32, 32), base_face)

stimulus_path <- tempfile("stimuli")
generateStimuli2IFC(
  base_face_files = list(face = base_face),
  n_trials = 6,
  img_size = 32,
  stimulus_path = stimulus_path,
  seed = 1,
  ncores = 1,
  nscales = 1,
  save_as_png = FALSE
)
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |============                                                          |  17%
  |                                                                            
  |=======================                                               |  33%
  |                                                                            
  |===================================                                   |  50%
  |                                                                            
  |===============================================                       |  67%
  |                                                                            
  |==========================================================            |  83%
  |                                                                            
  |======================================================================| 100%
rdata_file <- list.files(stimulus_path, pattern = "\\.Rdata$", full.names = TRUE)[1]

# two "participants", three trials each
data <- data.frame(
  participant = rep(c("p1", "p2"), each = 3),
  stimulus = 1:6,
  response = sample(c(1, -1), 6, replace = TRUE)
)

cis <- suppressWarnings(batchGenerateCI2IFC(
  data = data, by = "participant", stimuli = "stimulus", responses = "response",
  baseimage = "face", rdata = rdata_file, save_as_png = FALSE
))
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |===================================                                   |  50%
  |                                                                            
  |======================================================================| 100%Using scaling factor constant:0.157022795426509
#> 
```
