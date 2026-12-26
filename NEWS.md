# Rootopia (development version)

* `plot_soil_classification()` sizes the map panel to the map, so a tall map
  sits next to its legend, and draws its text at full size: `layout()` had
  shrunk it to two thirds. The legend labels are no longer padded with spaces,
  and the tree's title and axis title ("distance (LAB units)") are centered on
  its panel, so the class names in the margin no longer push them off the
  figure.

* New order column `topological_order` from `root_graph_pipeline()` and
  `branch_order_map()`: the topological (link-magnitude) classification of
  Freschet et al. (2021, Fig. 4c). Every terminal segment is 1 and every other
  segment is the sum of its children, so the basal segment holds the number of
  tips. It is rooted like `strahler_order`, follows `crowns` and is scored with
  loops opened. `order`, `color_by` and `order_scheme` in
  `root_depth_metrics()` accept it.

* At a crossing, `root_graph_pipeline()` and `branch_order_map()` now weigh
  width as well as direction when choosing which arms continue through the
  node, through the existing `diam_weight` (default 0.5). A root that bends
  slightly where another crosses it stays one root when it keeps its width;
  before, the straightest pairing always won, which could join a thick arm on
  one side to a thin arm on the other. `diam_weight = 0` restores the old
  pairing. Because the pairing decides which segments are spliced, results can
  change for every order scheme, including `strahler_order` and
  `order_from_tip`, on images with shallow crossings between roots of different
  widths.

* `fit_sine_curve()` and `rhythmicity()` report every fit with a positive
  amplitude and period and a phase in [0, period). A fit that converged to a
  negative period gave a negative `peak_position`, and one with a negative
  amplitude placed `peak_position` at a minimum of the curve.

* New example data from one 300 dpi minirhizotron scan (Oulanka 2024,
  session 3, tube 54): `seg_Oulanka2024_Session03_T054` and
  `skl_Oulanka2024_Session03_T054`, with the matching RGB scan as
  `inst/extdata/rgb_Oulanka2024_Session03_T054.jpg`. They replace
  `rgb_Oulanka2023_Session03_T067`, whose roots did not line up with the
  segmentation of the same name. `seg_Oulanka2023_Session01/03_T067` and
  `skl_Oulanka2023_Session01/03_T067` remain for the rotation and turnover
  examples.

* `build_soil_centroids()` gains `max_dist = "auto"`, now the default. Each
  class is fitted as one Gaussian in LAB (mean and covariance, refitted once
  without picks beyond the 97.5% chi-square limit) and needs at least 10 picks.
  The table carries the covariance in columns `S_LL`, `S_AA`, `S_BB`, `S_LA`,
  `S_LB`, `S_AB`, with `MAX_DIST` set to `NA`. Numeric `max_dist` works as
  before.
* `classify_soil_rgb()` assigns pixels with such a table by Gaussian
  likelihood and leaves a pixel unclassified when it lies outside the class's
  `coverage` (new argument, default 0.999, one value or one per class). The
  new `class_weight` argument (default equal) shifts boundaries between
  classes by hand.
* `classify_soil_rgb()` converts each distinct color of an 8-bit image once
  instead of every pixel; labels are unchanged.
* `build_soil_centroids()` computes the pick spread with `stats::dist()`.

* `plot_soil_classification()` colors classes whose names are not in
  `class_colors` / `vibrant_colors` from a qualitative palette, one color per
  class. They were all drawn in the same gray.

* New `pick_crowns()`: click one crown point per root fragment, image by
  image, into a CSV. `root_graph_pipeline()` and `branch_order_map()` take
  them through the new `crowns` argument and seed `order_from_base` and
  `strahler_order` at the clicked root instead of at the thickest one.
  Fragments without a crown keep the thickest-root rule.
* New `pick_class_pixels()`: click training pixels per class, optionally
  restricted to the roots or the soil of a mask. `build_soil_centroids()`
  accepts the table it returns as `picks`.
* `image_threshold()` gains `method = "otsu"`, a cut read from the image's
  histogram (Otsu 1979), and uses it by default: the defaults change from
  `threshold = 0.4, method = "global"` to `threshold = NULL, method = "otsu"`.
  A call that gives `threshold` without `method` still applies that fixed
  global cut; a call that gave neither now gets the Otsu cut instead of 0.4.
  `method = "global"` and `deblur = TRUE` without a threshold still use 0.4.
* `root_graph_pipeline()` merges an X crossing that thinning has split into
  two junctions joined by a short bridge, before resolving crossings (new
  argument `merge_split_crossings`, default `TRUE`). The merge applies only
  when the bridge is no longer than a crossing of the two roots' widths at
  their angle leaves, the roots are straight, cross at 20 degrees or more and
  have similar widths, and no arm is a short spur. Edge tables of images with
  such crossings change: fewer segments and roots, fewer `NA` orders.
* `root_graph_pipeline()` gains `open_cycles` (default `TRUE`): the thinnest
  segment of each loop is unhooked at its thinner end for ordering only, so
  `order_from_tip` and `strahler_order` are defined on and below loops. A
  `cycle_cut` column marks the opened segments. Edge tables of images with
  loops change: those segments get orders instead of `NA`, and
  `branch_order_map()` summaries include them. `open_cycles = FALSE` leaves
  them unordered.
* `root_graph_pipeline()` gains `rgb`: with a color image on the same grid,
  the edge table gets `mean_R`, `mean_G` and `mean_B` per segment, measured on
  the skeleton away from junctions.
* `prune_terminal_segments()`, `prune_skeleton()` and `root_graph_pipeline()`
  gain a protrusion-ratio test (`min_protrusion_ratio`,
  `prune_min_protrusion_ratio`, default 0.5): a terminal segment that sticks
  out beyond its parent's surface by less than half the parent's radius is
  removed. It applies whenever pruning runs, so `prune_skeleton()` and pruning
  in `root_depth_metrics()` (`prune_spur_length_cm > 0`) remove such stubs
  from thick roots; set it to 0 for length and diameter tests only. Pipeline
  pruning stays off while `prune_iter = 0`.
* `crossing_diam_ratio` compares widths as (w1 + 1) / (w2 + 1) px, so a
  one-pixel width difference between thin roots does not fail the test.
* `render_order_overlay()` shrinks large images by block maximum (new
  argument `shrink`, default `"max"`), so 1-px skeleton lines stay visible in
  the PNG. `shrink = "sample"` gives the plain resampling.
* `clean_image()` gains two shape tests, both off by default:
  `keep_elongated = TRUE` spares elongated fragments up to
  `drop_objects_upto`, and `drop_blobs_upto_fill` removes compact blobs of at
  least `blob_min_size`, such as bubbles and grains.

# Rootopia 1.1.0

Beta release, available from the GitHub repository only. Not submitted to CRAN.

* Requires R >= 4.1 (the package uses the native `|>` pipe) and `terra` >= 1.8.
* `rhythmicity()` returns the position of the fitted peak as `peak_position`.
  Earlier GitHub versions named this element `peakTime`, so code that reads it
  must use the new name.
