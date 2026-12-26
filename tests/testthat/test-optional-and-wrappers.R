# Functions that need optional packages or real on-disk fixtures.
# These are guarded so the suite stays green in a minimal environment; fill in
# the fixtures to turn them into full tests.

# ---- optional-dependency functions (skip if the suggested pkg is absent) ----

test_that("root_scape_metrics runs when landscapemetrics is available", {
  skip_if_not_installed("terra")
  skip_if_not_installed("landscapemetrics")
  # landscapemetrics emits a static "use check_landscape()" advisory for any
  # non-geographic raster; muffle ONLY that message so genuine warnings surface.
  res <- withCallingHandlers(
    root_scape_metrics(make_binary_spatraster(), select_layer = 1),
    warning = function(w) {
      if (grepl("check_landscape", conditionMessage(w))) invokeRestart("muffleWarning")
    }
  )
  expect_s3_class(res, "data.frame")
})

test_that("analyze_soil_texture runs on an RGB raster", {
  skip_if_not_installed("terra")
  rgb <- terra::rast(make_rgb_array() * 255)
  expect_error(analyze_soil_texture(rgb), regexp = NA)   # expect no error
})

test_that("analyze_soil_texture reads a file path and an array like a raster", {
  skip_if_not_installed("terra")
  skip_if_not_installed("glcm")
  skip_if_not_installed("tiff")
  arr <- make_rgb_array() * 255
  f <- tempfile(fileext = ".tif")
  terra::writeRaster(terra::rast(arr), f, datatype = "INT1U", overwrite = TRUE)
  from_rast <- raster::values(analyze_soil_texture(terra::rast(arr), metrics = "variance"))
  expect_equal(raster::values(analyze_soil_texture(f,   metrics = "variance")), from_rast,
               tolerance = 1e-6)
  expect_equal(raster::values(analyze_soil_texture(arr, metrics = "variance")), from_rast,
               tolerance = 1e-6)
})

test_that("estimate_rotation_center runs when RStoolbox is available", {
  skip_if_not_installed("terra")
  skip_if_not_installed("RStoolbox")
  rgb <- terra::rast(make_rgb_array() * 255)
  expect_silent_or_warning <- suppressWarnings(estimate_rotation_center(rgb))
  expect_true(is.numeric(expect_silent_or_warning) || is.na(expect_silent_or_warning))
})

test_that("estimate_rotation_shift runs when imagefx is available", {
  skip_if_not_installed("terra")
  skip_if_not_installed("imagefx")
  rgb <- terra::rast(make_rgb_array() * 255)
  # select_layer must stay NULL here: the correlation is on the luma of all
  # three channels, so a single layer is rejected by design.
  res <- estimate_rotation_shift(rgb, rgb)
  expect_true(all(c("depth", "rotation", "peak") %in% names(res)))
})

# ---- wrappers exercised with the bundled example data ----

test_that("root_turnover (tc) compares two timepoints", {
  skip_if_not_installed("terra")
  data(skl_Oulanka2023_Session01_T067)
  data(skl_Oulanka2023_Session03_T067)
  t1 <- terra::rast(skl_Oulanka2023_Session01_T067)
  t2 <- terra::rast(skl_Oulanka2023_Session03_T067)
  res <- suppressWarnings(root_turnover(t1, t2, method = "tc",
                                        tc_method = "kimura", dpi = 150, unit = "cm"))
  expect_true(is.data.frame(res) || is.list(res))
})

test_that("root_turnover (dpc) runs on a single multi-layer image", {
  skip_if_not_installed("terra")
  data(TurnoverDPC_data)
  img <- terra::rast(TurnoverDPC_data)
  res <- suppressWarnings(root_turnover(img, method = "dpc", dpi = 150, unit = "cm"))
  expect_true(is.data.frame(res) || is.list(res))
})

test_that("root_depth_metrics runs on a one-image directory", {
  skip_if_not_installed("terra")
  data(seg_Oulanka2023_Session01_T067)
  dir <- tempfile("seg"); dir.create(dir)
  terra::writeRaster(terra::rast(seg_Oulanka2023_Session01_T067),
                     file.path(dir, "T067.tif"), overwrite = TRUE)
  res <- suppressWarnings(root_depth_metrics(
    path_seg         = dir,       # a plain directory, no trailing separator
    tube_names       = "T067",
    session          = "test",
    insertion_angles = 45,        # degrees from horizontal -> tube geometry
    soil_starts      = 0,
    dpi              = 150,
    calc_root_length         = FALSE,
    calc_diameter_stats      = FALSE,
    calc_density_metrics     = FALSE,
    calc_distribution_indices = FALSE,
    calc_advanced_metrics    = FALSE,
    verbose          = FALSE
  ))
  expect_s3_class(res, "data.frame")
  expect_gt(nrow(res), 0)
  expect_true(any(res$rootpx > 0))          # images were actually read, not skipped
})

test_that("geometry = 'flat' gives one depth bin per scan", {
  skip_if_not_installed("terra")
  data(seg_Oulanka2023_Session01_T067)
  dir <- tempfile("seg"); dir.create(dir)
  terra::writeRaster(terra::rast(seg_Oulanka2023_Session01_T067),
                     file.path(dir, "T067.tif"), overwrite = TRUE)
  # A tray has no depth axis, so the profile collapses whatever
  # depth_interval_cm asks for -- that is the point of naming the shape.
  res <- suppressWarnings(root_depth_metrics(
    path_seg          = dir,
    tube_names        = "T067",
    geometry          = "flat",
    depth_interval_cm = 5,
    dpi               = 150,
    calc_root_length          = FALSE,
    calc_diameter_stats       = FALSE,
    calc_density_metrics      = FALSE,
    calc_distribution_indices = FALSE,
    calc_advanced_metrics     = FALSE,
    verbose           = FALSE
  ))
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 1L)
  expect_length(unique(res$depth), 1L)
})

test_that("root_depth_metrics rejects an unknown geometry", {
  skip_if_not_installed("terra")
  # The geometry is resolved before the directory is read, so this fails on the
  # shape name rather than on an empty folder.
  expect_error(root_depth_metrics(path_seg = tempdir(), geometry = "cylinder"),
               "should be one of")
})


test_that("the default-on derived metric groups produce values", {
  # Both blocks used dplyr::.data$col, which raises "Can't subset .data outside
  # of a data mask context". The wrapper's own fault tolerance caught it and
  # NA'd the columns, so every user silently got an empty mrd and
  # total.length.density from a run that reported success.
  skip_if_not_installed("terra")
  data(seg_Oulanka2023_Session01_T067)
  # Downsampled 4x purely for speed; the assertions are about which columns get
  # computed, which does not depend on image size.
  small <- terra::aggregate(terra::rast(seg_Oulanka2023_Session01_T067),
                            fact = 4, fun = "max")
  dir <- tempfile("seg"); dir.create(dir)
  terra::writeRaster(small, file.path(dir, "T067.tif"), overwrite = TRUE)
  res <- suppressWarnings(root_depth_metrics(
    path_seg            = dir,
    tube_names          = "T067",
    insertion_angles    = 45,
    dpi                 = 150,
    depth_interval_cm   = 10,
    calc_diameter_stats = FALSE,   # needs imager
    verbose             = FALSE
  ))
  expect_true(all(c("mrd", "total.length.density") %in% names(res)))
  expect_false(all(is.na(res$mrd)))
  expect_false(all(is.na(res$total.length.density)))
})


test_that("depth_interval_cm = NULL collapses each scan to a single row", {
  # A tray of washed roots has no depth axis: the whole scan is one bin, and
  # the densities become whole-scan numbers (how densely the tray was packed).
  skip_if_not_installed("terra")
  data(flatbed_scan_example)
  # Downsampled 4x purely for speed; what is asserted does not depend on size.
  small <- terra::aggregate(terra::rast(flatbed_scan_example)[[1]],
                            fact = 4, fun = "max")
  dir <- tempfile("seg"); dir.create(dir)
  terra::writeRaster(small, file.path(dir, "tray_01.tif"), overwrite = TRUE)

  run <- function(...) suppressWarnings(root_depth_metrics(
    path_seg = dir, tube_names = "tray_01", dpi = 150,
    calc_diameter_stats = FALSE,        # needs imager
    verbose = FALSE, ...))

  whole <- run(depth_interval_cm = NULL)
  expect_equal(nrow(whole), 1L)
  expect_equal(whole$depth, 0)
  expect_gt(whole$rootlength.density, 0)
  # With one bin there is no profile shape left for these to describe.
  expect_false(any(c("mrd", "total.length.density", "rootlength.fraction")
                   %in% names(whole)))

  # The whole-scan densities are the profile's, pooled over its bins.
  profile <- run(depth_interval_cm = 5)
  expect_gt(nrow(profile), 1L)

  cover <- sum(profile$rootpx, na.rm = TRUE) /
    sum(profile$rootpx + profile$voidpx, na.rm = TRUE) * 100
  expect_equal(whole$rootpx.density, cover, tolerance = 1e-8)

  # Kimura is applied to each bin's own connection counts, so the sum over bins
  # matches the whole-scan estimate only up to how much the mix of orthogonal
  # and diagonal steps changes between bins.
  pooled <- sum(profile$rootlength, na.rm = TRUE) /
    (sum(profile$rootpx + profile$voidpx, na.rm = TRUE) / (150 / 2.54)^2)
  expect_equal(whole$rootlength.density, pooled, tolerance = 0.02)
})


test_that("batch root length is root_length() of the skeleton, in any direction", {
  # One 20 px line along the depth axis and one across it: 19 steps each,
  # 0.19 cm at 254 dpi. Repeated runs must agree exactly.
  skip_if_not_installed("terra")
  skip_if_not_installed("tiff")
  dir <- tempfile("seg"); dir.create(dir)
  along  <- matrix(0, 30, 30); along[15, 5:24]  <- 1
  across <- matrix(0, 30, 30); across[5:24, 15] <- 1
  terra::writeRaster(terra::rast(along),  file.path(dir, "a_along.tif"),  overwrite = TRUE)
  terra::writeRaster(terra::rast(across), file.path(dir, "b_across.tif"), overwrite = TRUE)
  run <- function(...) suppressMessages(suppressWarnings(root_depth_metrics(
    path_seg = dir, tube_names = c("along", "across"), dpi = 254,
    calc_diameter_stats = FALSE, calc_advanced_metrics = FALSE,
    verbose = FALSE, ...)))

  whole <- run(depth_interval_cm = NULL)
  expect_equal(whole$rootlength, c(0.19, 0.19))
  expect_identical(run(depth_interval_cm = NULL)$rootlength, whole$rootlength)

  # Binned along the depth axis, the bins of the along-line add up to the line.
  prof <- run(depth_interval_cm = 0.05)
  expect_equal(sum(prof$rootlength[prof$Tube == "along"], na.rm = TRUE), 0.19)
})

test_that("duplicate tube names are refused", {
  # Non-unique names key the tube-level joins onto one tube and multiply the
  # rows out, so they are caught before any image is read.
  skip_if_not_installed("terra")
  data(flatbed_scan_example)
  small <- terra::aggregate(terra::rast(flatbed_scan_example)[[1]],
                            fact = 8, fun = "max")
  dir <- tempfile("seg"); dir.create(dir)
  # Both names end in "fine.tif", so the derived default collapses to "Tfin".
  for (f in c("CLAS1A10-15fine.tif", "CLAS1B25-30fine.tif"))
    terra::writeRaster(small, file.path(dir, f), overwrite = TRUE)

  run <- function(...) suppressWarnings(root_depth_metrics(
    path_seg = dir, dpi = 150, depth_interval_cm = NULL,
    calc_diameter_stats = FALSE, verbose = FALSE, ...))

  expect_error(run(), "unique")                          # derived names collide
  expect_error(run(tube_names = c("A", "A")), "unique")  # passed in twice
  expect_error(run(tube_names = "A"), "unique")          # one name recycled
  expect_equal(run(tube_names = c("A", "B"))$Tube, c("A", "B"))
})


test_that("order_scheme names its own columns, and spurs can be pruned", {
  skip_if_not_installed("terra")
  data(flatbed_scan_example)
  small <- terra::aggregate(terra::rast(flatbed_scan_example)[[1]],
                            fact = 4, fun = "max")
  dir <- tempfile("seg"); dir.create(dir)
  terra::writeRaster(small, file.path(dir, "tray.tif"), overwrite = TRUE)

  run <- function(...) suppressWarnings(root_depth_metrics(
    path_seg = dir, tube_names = "tray", dpi = 150, depth_interval_cm = NULL,
    calc_diameter_stats = FALSE,        # needs imager
    calc_root_order_metrics = TRUE, verbose = FALSE, ...))

  strahler <- run()                                  # the default
  branch   <- run(order_scheme = "branch_order")

  # A column can never be read under the wrong definition.
  expect_true(all(c("mean.strahler_order", "max.strahler_order") %in% names(strahler)))
  expect_false("mean.branch_order" %in% names(strahler))
  expect_true("mean.branch_order" %in% names(branch))

  expect_gte(strahler$lateral_root_fraction, 0)
  expect_lte(strahler$lateral_root_fraction, 1)

  # Pruning works on the skeleton every metric is measured from, so it takes
  # both tips and length away.
  pruned <- run(prune_spur_length_cm = 0.3, prune_spur_iter = 2)
  tips <- function(r) r$main_root.n_tips + r$lateral_roots.n_tips
  expect_lt(tips(pruned), tips(strahler))
  expect_lt(pruned$rootlength, strahler$rootlength)
})


test_that("diameters are scaled by the run's own dpi", {
  # root_diameter() defaults to dpi = 300 and converts with 2.54 / dpi, so the
  # wrapper must pass the run's own dpi through. At 1200 dpi a dropped dpi
  # inflates every diameter 4x, and surface area and volume with it.
  skip_if_not_installed("terra")
  skip_if_not_installed("imager")
  data(flatbed_scan_example)
  small <- terra::aggregate(terra::rast(flatbed_scan_example)[[1]],
                            fact = 8, fun = "max")
  dir <- tempfile("seg"); dir.create(dir)
  terra::writeRaster(small, file.path(dir, "tray.tif"), overwrite = TRUE)

  run <- function(dpi) suppressWarnings(root_depth_metrics(
    path_seg = dir, tube_names = "tray", dpi = dpi,
    depth_interval_cm = NULL, verbose = FALSE))

  a <- run(300); b <- run(1200)
  # The same pixels read at four times the resolution are a quarter as wide.
  expect_equal(b$avg.diameter, a$avg.diameter / 4, tolerance = 1e-8)
  expect_equal(b$max.diameter, a$max.diameter / 4, tolerance = 1e-8)
  expect_equal(b$root.volume, a$root.volume / 4^3, tolerance = 1e-8)
})


test_that("binarize settings are per image, and bin_round sets the bin edges", {
  skip_if_not_installed("terra")
  # A grayscale tray: one dark root band, one mid-gray band.
  m <- matrix(255L, 200, 200)
  m[20:22, 20:180] <- 50L
  m[60:62, 20:180] <- 150L
  dir <- tempfile("seg"); dir.create(dir)
  for (f in c("a.tif", "b.tif"))
    terra::writeRaster(terra::rast(m), file.path(dir, f),
                       overwrite = TRUE, datatype = "INT1U")

  # A threshold of 100 keeps the dark band only; 200 keeps both.
  per_image <- suppressWarnings(root_depth_metrics(
    path_seg = dir, tube_names = c("a", "b"), dpi = 150,
    depth_interval_cm = NULL, binarize = TRUE,
    binarize_threshold = c(100, 200), calc_diameter_stats = FALSE,
    verbose = FALSE))
  expect_equal(per_image$rootpx, c(483, 966))

  expect_error(suppressWarnings(root_depth_metrics(
    path_seg = dir, tube_names = c("a", "b"), dpi = 150,
    binarize_threshold = c(100, 200, 150), verbose = FALSE)), "length 1 or 2")

  # "rounding" labels a bin by its center, so the top bin is half width;
  # "floor" labels it by its shallower edge and every bin is full width.
  prof <- function(br) suppressWarnings(root_depth_metrics(
    path_seg = dir, seg_file_index = 1, tube_names = "a", dpi = 150,
    depth_interval_cm = 2, bin_round = br, calc_diameter_stats = FALSE,
    calc_distribution_indices = FALSE, calc_advanced_metrics = FALSE,
    verbose = FALSE))
  px <- function(r) r$rootpx[1] + r$voidpx[1]
  expect_equal(px(prof("rounding")) * 2, px(prof("floor")))
})


test_that("rotation_fixed_width controls the rotation-axis crop", {
  # The crop width must come from the argument: any value wider than the image
  # clamps to the full frame, which looks like success but crops nothing. The
  # bundled tubes are all narrower than 1800 rows, so that failure is silent.
  skip_if_not_installed("terra")
  data(seg_Oulanka2023_Session01_T067)
  # Downsampled 4x: this test runs the whole wrapper twice, and at full size
  # that alone doubled the runtime of this file. The crop is a row count, so a
  # smaller image tests it just as well.
  small <- terra::aggregate(terra::rast(seg_Oulanka2023_Session01_T067),
                            fact = 4, fun = "max")
  dir <- tempfile("seg"); dir.create(dir)
  terra::writeRaster(small, file.path(dir, "T067.tif"), overwrite = TRUE)
  run <- function(...) suppressWarnings(root_depth_metrics(
    path_seg = dir, dpi = 150, insertion_angles = 45, depth_interval_cm = 10,
    calc_diameter_stats = FALSE, verbose = FALSE, ...))

  wide   <- run()                             # default 1800 > image height -> clamps
  narrow <- run(rotation_fixed_width = 150)   # fits, so it really crops

  expect_lt(sum(narrow$rootpx, na.rm = TRUE), sum(wide$rootpx, na.rm = TRUE))
})


test_that("one unreadable image is skipped and named, the rest still reported", {
  skip_if_not_installed("terra")
  skip_if_not_installed("tiff")
  # The per-image loop wraps every metric block in .safe(), keeps a local copy
  # of each calc_* flag and collects failures, so a bad frame degrades that
  # frame only. Nothing exercised that, so this is the design under test: with
  # two images and one of them corrupt, the good one must still produce rows.
  dir <- file.path(tempdir(), "safe-degrade")
  unlink(dir, recursive = TRUE); dir.create(dir, recursive = TRUE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  good <- terra::rast(matrix(c(rep(0, 40), rep(1, 20), rep(0, 40)), 10, 10))
  terra::writeRaster(good, file.path(dir, "good.tif"), overwrite = TRUE)
  # A .tif extension passes the file-name check, so the failure happens where
  # the image is actually decoded -- inside the loop, under .safe().
  writeLines("not an image", file.path(dir, "broken.tif"))

  expect_warning(
    res <- root_depth_metrics(
      path_seg = dir, tube_names = c("broken", "good"),
      depth_interval_cm = NULL, dpi = 300,
      calc_root_pixels = TRUE, calc_root_length = FALSE,
      calc_diameter_stats = FALSE, calc_density_metrics = FALSE,
      calc_distribution_indices = FALSE, calc_advanced_metrics = FALSE,
      verbose = FALSE),
    "broken.tif")

  expect_s3_class(res, "data.frame")
  expect_equal(res$Tube, "good")
  expect_gt(sum(res$rootpx, na.rm = TRUE), 0)
})

test_that("a run where every image fails returns nothing rather than an empty frame", {
  skip_if_not_installed("terra")
  dir <- file.path(tempdir(), "safe-allfail")
  unlink(dir, recursive = TRUE); dir.create(dir, recursive = TRUE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  writeLines("not an image", file.path(dir, "a.tif"))

  # The run names the skipped image and then reports that nothing is left.
  warns <- capture_warnings(
    res <- root_depth_metrics(path_seg = dir, tube_names = "a",
                              depth_interval_cm = NULL, verbose = FALSE,
                              calc_root_length = FALSE, calc_diameter_stats = FALSE,
                              calc_density_metrics = FALSE,
                              calc_distribution_indices = FALSE,
                              calc_advanced_metrics = FALSE))
  expect_match(warns, "skipped entirely: a.tif", all = FALSE)
  expect_match(warns, "No images were processed successfully", all = FALSE)
  expect_null(res)
})

# ---- optional metric groups of the batch function -------------------------------

# A folder with one segmented scan of parallel roots along the columns, 90 x 140.
one_scan_folder <- function(img = NULL) {
  if (is.null(img)) {
    img <- matrix(0, 90, 140)
    for (r in c(15, 40, 65)) img[r:(r + 3), 12:128] <- 1
  }
  dir <- tempfile("scans"); dir.create(dir)
  png::writePNG(img, file.path(dir, "a_T001.png"))
  dir
}

test_that("requested landscape and color metrics reach the batch table", {
  skip_if_not_installed("terra"); skip_if_not_installed("png")
  skip_if_not_installed("landscapemetrics")
  seg <- one_scan_folder()
  roots <- png::readPNG(file.path(seg, "a_T001.png")) > 0.5
  # Roots (200, 150, 100), soil (60, 40, 20)
  col <- array(c(ifelse(roots, 200, 60), ifelse(roots, 150, 40), ifelse(roots, 100, 20)), c(dim(roots), 3)) / 255
  rgb <- one_scan_folder(col)

  run <- function(..., bin = 1) suppressMessages(suppressWarnings(root_depth_metrics(
    path_seg = seg, path_rgb = rgb, dpi = 150, geometry = "window", tube_names = "T001",
    depth_interval_cm = bin, verbose = FALSE, ...)))
  res <- run(calc_landscape_metrics = TRUE, calc_color_metrics = TRUE)
  expect_true(all(c("enn_mn", "joinent", "relmutinf", "np", "contag", "np_density",
                    "red_root", "green_root", "red_bg", "hue_bg") %in% names(res)))
  expect_true(all(is.finite(res$np)))
  expect_equal(res$red_root, rep(200, nrow(res)), tolerance = 0.01)
  expect_equal(res$blue_bg, rep(20, nrow(res)), tolerance = 0.01)

  # The values are those of root_scape_metrics() for the same pixels.
  whole <- run(calc_landscape_metrics = TRUE, bin = NULL)
  own <- suppressWarnings(root_scape_metrics(terra::rast(roots * 1), metrics = c("lsm_l_np", "lsm_l_contag")))
  expect_equal(c(whole$np, whole$contag), c(own$np, own$contag))

  # A bin without roots has no value per unit of root, and never an infinite one.
  half <- matrix(0, 90, 140); half[40:43, 12:50] <- 1
  seg <- one_scan_folder(half)
  gaps <- run(calc_landscape_metrics = TRUE)
  expect_true(any(gaps$rootpx == 0))
  expect_equal(is.na(gaps$patch_density_norm), gaps$rootpx == 0)
  expect_false(any(is.infinite(gaps$ent_per_rootpx)))

  # Without the arguments the columns stay away.
  expect_false(any(c("np", "red_root") %in% names(run())))
})

test_that("an image without a color scan keeps its row in a color run", {
  skip_if_not_installed("terra"); skip_if_not_installed("png")
  seg <- one_scan_folder()
  file.copy(file.path(seg, "a_T001.png"), file.path(seg, "b_T002.png"))
  rgb <- one_scan_folder(array(0.5, c(90, 140, 3)))
  res <- suppressMessages(suppressWarnings(root_depth_metrics(
    path_seg = seg, path_rgb = rgb, dpi = 150, geometry = "window", tube_names = c("T001", "T002"),
    depth_interval_cm = NULL, calc_color_metrics = TRUE, verbose = FALSE)))
  expect_equal(res$Tube, c("T001", "T002"))
  expect_equal(is.na(res$red_root), c(FALSE, TRUE))
  expect_equal(res$rootlength[1], res$rootlength[2])
})

test_that("root angles work on rectangular images and agree with deep_drive()", {
  skip_if_not_installed("terra"); skip_if_not_installed("png")
  run <- function(seg, ...) suppressMessages(suppressWarnings(root_depth_metrics(
    path_seg = seg, dpi = 150, tube_names = "T001", depth_interval_cm = NULL,
    calc_root_angles = TRUE, verbose = FALSE, ...)))

  # Roots along the depth axis follow the steepest descent.
  along <- one_scan_folder()
  res <- run(along, geometry = "window")
  expect_gt(res$deep_drive, 0.95)
  expect_lt(res$mean.steepness.angle, 5)

  # Roots at 45 degrees in the image do not, and are 45 degrees off.
  m <- matrix(0, 90, 140)
  for (c0 in c(10, 50)) for (i in 0:60) m[15 + i, c0 + i + 0:3] <- 1
  slanted <- run(one_scan_folder(m), geometry = "window")
  expect_lt(slanted$deep_drive, 0.1)
  expect_equal(slanted$mean.steepness.angle, 90 * sin(pi / 4), tolerance = 0.05)

  # On a tube whose top lies off the image center, the depth map must keep its
  # orientation: roots near the top row run straight down, those far from it do not.
  top <- matrix(0, 90, 140); top[20:23, 12:128] <- 1
  far <- top[90:1, ]
  tube <- function(m) run(one_scan_folder(m), insertion_angles = 45, tube_diameter_cm = 1.2,
                          tube_center_offset = 20 / 90)
  expect_gt(tube(top)$deep_drive, 0.9)
  expect_lt(tube(far)$deep_drive, 0.1)
})

test_that("roots that are not white are named instead of silently counted as zero", {
  skip_if_not_installed("terra"); skip_if_not_installed("png")
  m <- matrix(0, 90, 140); m[40:43, 12:128] <- 1
  tape <- matrix(0, 90, 140); tape[, 1:5] <- 1
  cyan <- one_scan_folder(array(c(tape, m, m), c(90, 140, 3)))     # RootDetector, tape red
  run <- function(...) suppressMessages(root_depth_metrics(
    path_seg = cyan, dpi = 150, geometry = "window", tube_names = "T001",
    depth_interval_cm = NULL, verbose = FALSE, ...))
  expect_warning(none <- run(), "layer\\(s\\) 1, 2, 3 hold pixels.*seg_layer = 2")
  expect_equal(none$rootpx, 0)
  expect_equal(suppressWarnings(run(seg_layer = 2))$rootpx, sum(m))
})
