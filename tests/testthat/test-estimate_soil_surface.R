# estimate_soil_surface: detects the soil/tape boundary from an RGB scan.
# Needs RStoolbox; uses the bundled RGB example for realistic tape markers.

test_that("estimate_soil_surface returns soil/tape positions", {
  skip_if_not_installed("terra")
  skip_if_not_installed("RStoolbox")
  rgb_file <- system.file("extdata", "rgb_Oulanka2024_Session03_T054.jpg",
                          package = "Rootopia")
  skip_if(!nzchar(rgb_file), "example RGB not installed")
  rgb <- load_flexible_image(rgb_file, output_format = "spatrast",
                             scale = "to_255")
  res <- suppressWarnings(estimate_soil_surface(rgb, dpi = 300))
  expect_true(is.data.frame(res) || is.numeric(res))
})
