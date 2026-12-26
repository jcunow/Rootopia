# RGB material classification. Uses the soil_* names (post-rename); adjust if
# your package still uses the older names.

test_that("classify_soil_rgb returns map + metrics on an RGB raster", {
  skip_if_not_installed("terra")
  rgb <- terra::rast(make_rgb_array() * 255)
  res <- classify_soil_rgb(rgb, verbose = FALSE)
  expect_type(res, "list")
  expect_true(all(c("map", "metrics", "centroids") %in% names(res)))
  expect_s4_class(res$map, "SpatRaster")
})

test_that("build_soil_centroids returns a centroid table from picks", {
  picks <- list(
    dark = matrix(c(28, 22, 18, 32, 26, 21), ncol = 3, byrow = TRUE),
    root = matrix(c(180, 160, 130, 175, 155, 125), ncol = 3, byrow = TRUE)
  )
  max_dist <- c(dark = 14, root = 26)
  cents <- build_soil_centroids(picks, max_dist, verbose = FALSE)
  expect_s3_class(cents, "data.frame")
  expect_true(all(c("class", "L", "A", "B", "MAX_DIST") %in% names(cents)))
  expect_equal(nrow(cents), 2L)
})

test_that("build_soil_centroids errors when max_dist is missing a class", {
  picks <- list(dark = matrix(c(28, 22, 18), ncol = 3))
  expect_error(build_soil_centroids(picks, max_dist = c(other = 14), verbose = FALSE))
})

# --- Gaussian classes (build_soil_centroids(max_dist = "auto")) --------------

# Two well-separated colors with 40 noisy picks each, whole 0-255 values.
gauss_picks <- function(n = 40) {
  set.seed(1)
  noisy <- function(rgb) {
    m <- matrix(rep(rgb, each = n), ncol = 3) + stats::rnorm(n * 3, sd = 6)
    round(pmin(pmax(m, 0), 255))
  }
  list(dark = noisy(c(60, 45, 35)), root = noisy(c(190, 170, 140)))
}

# Left half dark, right half root, plus one pure blue pixel neither class holds.
gauss_image <- function() {
  picks <- gauss_picks(n = 200)
  arr <- array(0, dim = c(20, 20, 3))
  for (b in 1:3) {
    arr[, 1:10, b]  <- picks$dark[1:200, b]
    arr[, 11:20, b] <- picks$root[1:200, b]
  }
  arr[1, 1, ] <- c(0, 0, 255)
  terra::rast(arr)
}

test_that("max_dist = 'auto' returns means plus covariance columns", {
  cents <- build_soil_centroids(gauss_picks(), verbose = FALSE)
  expect_true(all(c("S_LL", "S_AA", "S_BB", "S_LA", "S_LB", "S_AB") %in% names(cents)))
  expect_true(all(is.na(cents$MAX_DIST)))
  expect_true(all(cents$S_LL > 0))
})

test_that("max_dist = 'auto' needs at least 10 picks per class", {
  picks <- gauss_picks()
  picks$root <- picks$root[1:5, ]
  expect_error(build_soil_centroids(picks, verbose = FALSE), "at least 10 picks")
})

test_that("Gaussian classes label the image and reject a foreign color", {
  skip_if_not_installed("terra")
  cents <- build_soil_centroids(gauss_picks(), verbose = FALSE)
  res <- classify_soil_rgb(gauss_image(), centroids = cents,
                           compute_metrics = FALSE, verbose = FALSE)
  ids <- matrix(terra::values(res$map)[, 1], 20, 20, byrow = TRUE)
  expect_equal(ids[1, 1], 0)                        # pure blue: unclassified
  expect_gt(mean(ids[-1, 1:10] == 1), 0.95)         # dark
  expect_gt(mean(ids[, 11:20] == 2), 0.95)          # root
})

test_that("distinct-color path gives the same labels as per-pixel assignment", {
  skip_if_not_installed("terra")
  cents <- build_soil_centroids(gauss_picks(), verbose = FALSE)
  img <- gauss_image()
  res <- classify_soil_rgb(img, centroids = cents,
                           compute_metrics = FALSE, verbose = FALSE)
  direct <- .assign_gaussian(.rgb_to_lab(terra::values(img)), cents,
                             coverage = rep(0.999, 2), class_weight = c(1, 1))
  expect_equal(as.integer(terra::values(res$map)[, 1]), direct)
})

test_that("class_weight moves the boundary between two equal classes", {
  cents <- data.frame(class = c("a", "b"), L = c(40, 60), A = 0, B = 0,
                      MAX_DIST = NA_real_,
                      S_LL = 100, S_AA = 100, S_BB = 100,
                      S_LA = 0, S_LB = 0, S_AB = 0)
  mid <- matrix(c(50, 0, 0), ncol = 3)
  cover <- c(0.999, 0.999)
  expect_equal(.assign_gaussian(mid, cents, cover, c(1, 2)), 2L)
  expect_equal(.assign_gaussian(mid, cents, cover, c(2, 1)), 1L)
})

test_that("coverage sets how far from a class a pixel may lie", {
  cents <- data.frame(class = "a", L = 50, A = 0, B = 0, MAX_DIST = NA_real_,
                      S_LL = 1, S_AA = 1, S_BB = 1, S_LA = 0, S_LB = 0, S_AB = 0)
  px <- matrix(c(53, 0, 0), ncol = 3)               # squared distance 9
  expect_equal(.assign_gaussian(px, cents, 0.999, 1), 1L)   # limit 16.3
  expect_equal(.assign_gaussian(px, cents, 0.9, 1), 0L)     # limit 6.25
})

test_that("coverage and class_weight are checked against the classes", {
  skip_if_not_installed("terra")
  cents <- build_soil_centroids(gauss_picks(), verbose = FALSE)
  img <- gauss_image()
  expect_error(classify_soil_rgb(img, cents, coverage = c(other = 0.99),
                                 compute_metrics = FALSE, verbose = FALSE),
               "unknown class")
  expect_error(classify_soil_rgb(img, cents, coverage = 1,
                                 compute_metrics = FALSE, verbose = FALSE),
               "between 0 and 1")
  expect_error(classify_soil_rgb(img, cents, class_weight = c(dark = -1),
                                 compute_metrics = FALSE, verbose = FALSE),
               "positive")
  res <- classify_soil_rgb(img, cents, coverage = c(root = 0.99),
                           compute_metrics = FALSE, verbose = FALSE)
  expect_s4_class(res$map, "SpatRaster")
})

test_that("a table with covariances for some classes only is an error", {
  skip_if_not_installed("terra")
  cents <- build_soil_centroids(gauss_picks(), verbose = FALSE)
  cents$S_LL[2] <- NA
  expect_error(classify_soil_rgb(gauss_image(), cents, compute_metrics = FALSE,
                                 verbose = FALSE), "some classes only")
})

test_that("coverage on a MAX_DIST table warns and is ignored", {
  skip_if_not_installed("terra")
  rgb <- terra::rast(make_rgb_array() * 255)
  expect_warning(classify_soil_rgb(rgb, coverage = 0.99, compute_metrics = FALSE,
                                   verbose = FALSE), "ignored")
})


test_that("build_soil_centroids accepts the table pick_class_pixels() returns", {
  set.seed(4)
  tab <- data.frame(image = "a", scope = "soil",
                    class = rep(c("dark", "light"), each = 30),
                    row = 1L, col = 1L,
                    R = c(stats::rnorm(30, 60, 3), stats::rnorm(30, 200, 3)),
                    G = c(stats::rnorm(30, 45, 3), stats::rnorm(30, 180, 3)),
                    B = c(stats::rnorm(30, 30, 3), stats::rnorm(30, 150, 3)))
  from_tab  <- build_soil_centroids(tab, verbose = FALSE)
  from_list <- build_soil_centroids(lapply(split(tab[, c("R", "G", "B")], tab$class),
                                           as.matrix), verbose = FALSE)
  expect_equal(from_tab, from_list)
})
