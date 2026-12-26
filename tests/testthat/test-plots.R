# Smoke tests for the plotting / file-output functions: build valid inputs,
# render to a temp PNG, and assert the file is produced without error. We do not
# check the visual content (that is impractical) -- only that it runs end-to-end.

make_order_map_for_plots <- function() {
  skip_if_not_installed("terra")
  skel <- make_binary_spatraster()
  branch_order_map(skel = skel, mask = skel, order = "branch_order", unit = "px")
}

test_that("render_order_overlay writes a PNG", {
  res  <- make_order_map_for_plots()
  segs <- attr(res$edges, "segments")
  dims <- attr(res$edges, "dims")
  f <- tempfile(fileext = ".png")
  # tiny synthetic graph -> harmless size/empty-layer warnings; this is a smoke test
  suppressWarnings(render_order_overlay(segs, res$edges$tip_order, dims, file = f))
  expect_true(file.exists(f))
})

test_that("render_order_overlay refuses an empty segment list", {
  # With no segments there is nothing to paint, and the function used to write
  # a picture of the mask with no overlay on it: a blank result that looked
  # like success. `segs` is NULL whenever the edge table came from
  # root_graph_pipeline() without keep_segments = TRUE.
  expect_error(render_order_overlay(NULL, 1:3, c(40L, 40L), tempfile()),
               "nothing to paint")
  expect_error(render_order_overlay(list(), 1:3, c(40L, 40L), tempfile()),
               "nothing to paint")
})

test_that("plot_order_window writes a PNG", {
  res <- make_order_map_for_plots()
  f <- tempfile(fileext = ".png")
  suppressWarnings(
    plot_order_window(res$edges, make_binary_spatraster(),
                      r_range = c(1, 24), c_range = c(1, 28), file = f)
  )
  expect_true(file.exists(f))
})

test_that("plot_soil_classification writes a PNG", {
  skip_if_not_installed("terra")
  rgb <- terra::rast(make_rgb_array() * 255)
  cls <- classify_soil_rgb(rgb, verbose = FALSE)
  f <- tempfile(fileext = ".png")
  suppressWarnings(plot_soil_classification(cls, save_png = f))
  expect_true(file.exists(f))
})

test_that("soil palette gives every class its own color, named or not", {
  cents <- data.frame(class = c("organic", "mineral", "root"),
                      L = c(30, 60, 70), A = c(5, 4, 2), B = c(12, 20, 25))
  named <- c(root = "#D4B483", unclassified = "#FF69B4")
  for (mode in c("contrast", "vibrant")) {
    pal <- .soil_palette(cents, mode, named, named)
    expect_named(pal, c("1", "2", "3", "0"))
    expect_equal(anyDuplicated(pal[1:3]), 0L)
    expect_equal(unname(pal["3"]), "#D4B483")          # named class keeps its color
    expect_equal(unname(pal["0"]), "#FF69B4")
  }
})


test_that("render_order_overlay keeps a 1-px line when it shrinks the image", {
  skip_if_not_installed("png")
  # shrink = "max" reduces the layers itself, so the PNG has one pixel per
  # block and the line is in every row. What shrink = "sample" shows depends
  # on how the graphics device scales the raster, so it is not tested.
  segs <- list(list(coords = cbind(1:3000, rep(301L, 3000))))
  f_max <- tempfile(fileext = ".png")
  render_order_overlay(segs, 2, c(3000L, 600L), f_max, max_side = 300)
  p <- png::readPNG(f_max)
  rows_with_line <- sum(rowSums(p[, , 1] < 0.95 | p[, , 2] < 0.95 |
                                p[, , 3] < 0.95) > 0)
  expect_equal(rows_with_line, 300)
})
