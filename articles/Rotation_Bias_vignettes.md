# Rotation Bias and Rhythmicity Analysis with Rootopia

## Rotation Bias Analysis

### Introduction

This vignette demonstrates how to detect and correct for rotational bias
in minirhizotron setups using the **Rootopia** package. In minirhizotron
studies, the scanner tube is inserted at an angle into the soil and can
rotate slightly between sessions. Because the CI-600 and similar
scanners do not cover a full 360° arc, sequential images from the same
tube may not perfectly overlap. Left uncorrected, this rotation
introduces a systematic spatial bias — roots near the scan edges are
observed in some sessions but not others.

Rootopia addresses this through four functions:

- [`estimate_rotation_center()`](https://jcunow.github.io/Rootopia/reference/estimate_rotation_center.md)
  — locates the rotational zero point from tape coverage in a single
  image
- [`estimate_rotation_shift()`](https://jcunow.github.io/Rootopia/reference/estimate_rotation_shift.md)
  — quantifies the pixel offset between two sessions using image
  correlation
- [`rotation_censor()`](https://jcunow.github.io/Rootopia/reference/rotation_censor.md)
  — crops images to the shared, overlap region
- [`slice_rotation()`](https://jcunow.github.io/Rootopia/reference/slice_rotation.md)
  — splits the tube surface into slices along the rotation axis
  (circumference), so that root traits can be summarized separately for
  each slice

The last point matters beyond rotation correction itself: once the tube
circumference is split into slices, the
[`rhythmicity()`](https://jcunow.github.io/Rootopia/reference/rhythmicity.md)
/
[`fit_sine_curve()`](https://jcunow.github.io/Rootopia/reference/fit_sine_curve.md)
family — normally introduced for time-series data — can be applied to
the sequence of per-slice root traits to test whether roots are
distributed **evenly around the tube circumference**, or whether there
is a systematic top-down / side-to-side pattern (e.g. more roots on the
underside of the tube). This is a *spatial*, not temporal, application
of those functions — see the [Circumferential zoning and
rhythmicity](#circumferential-zoning-and-rhythmicity) section below.

### Installation

``` r

# install.packages("remotes")
# remotes::install_github("jcunow/Rootopia")

library(Rootopia)
library(terra)
```

------------------------------------------------------------------------

### Workflow

#### 1. Estimate the rotational center from a single image

[`estimate_rotation_center()`](https://jcunow.github.io/Rootopia/reference/estimate_rotation_center.md)
detects the white adhesive tape attached to the upper side of the tube.
Because more tape is visible on one side, the function infers where the
top of the tube (rotational zero) lies. It returns a pixel row index.

Since a tube has a fixed geometry, this only needs to be done once per
tube — the rotational center does not change between sessions.

``` r

data(seg_Oulanka2023_Session01_T067)
img <- load_flexible_image(seg_Oulanka2023_Session01_T067, output_format = "spatrast")

r0 <- estimate_rotation_center(img)
print(paste("Estimated rotation center (row):", r0))
```

Key parameters:

| Parameter | Description |
|----|----|
| `tape_brightness` | Brightness threshold (0–1) for classifying tape pixels |
| `search_area` | Fraction of image width to analyze (tape is near one edge) |
| `nclasses` | Number of unsupervised clustering classes |
| `tape_quantile` | Quantile of the image used as the bright reference for tape |

------------------------------------------------------------------------

#### 2. Estimate the rotation shift between two sessions

When the same tube is scanned in two different sessions, the scanner may
have rotated.
[`estimate_rotation_shift()`](https://jcunow.github.io/Rootopia/reference/estimate_rotation_shift.md)
uses either cross-correlation (`"ccf"`) or phase correlation (`"phase"`)
on a shared depth window to find the pixel offset. Phase correlation is
generally more robust to brightness differences between sessions.

``` r

data(seg_Oulanka2023_Session01_T067)
data(seg_Oulanka2023_Session03_T067)

shift <- estimate_rotation_shift(
  seg_Oulanka2023_Session01_T067,
  seg_Oulanka2023_Session03_T067,
  cor_type          = "phase",
  fixed_depth_pixel = c(1000, 4000)
)

cat("Rotation shift (depth px, rotation px): ", shift[1:2], "\n")
#> Rotation shift (depth px, rotation px):  -18 -9

# Visual inspection. Leave select_layer at its default: the correlation needs
# all three channels. `overlay_layer` chooses which layer is drawn.
estimate_rotation_shift(seg_Oulanka2023_Session01_T067,
                        seg_Oulanka2023_Session03_T067,
                        cor_type = "phase",
                        overlay = TRUE,
                        overlay_layer = 2)
```

![](Rotation_Bias_vignettes_files/figure-html/unnamed-chunk-3-1.png)

The returned vector is `c(x.lag, y.lag)` — the horizontal (depth axis)
and vertical (rotation axis) pixel shifts. A large vertical shift means
the tube rotated substantially between sessions.

> **Planned**: a single helper that estimates
> [`estimate_rotation_shift()`](https://jcunow.github.io/Rootopia/reference/estimate_rotation_shift.md)
> between two sessions and then applies
> [`rotation_censor()`](https://jcunow.github.io/Rootopia/reference/rotation_censor.md)
> using that shift directly, so that aligning session coverage becomes a
> one-step operation. Until then, use the two functions as shown in
> steps 2 and 3.

------------------------------------------------------------------------

#### 3. Censor image edges to the shared overlap region

[`rotation_censor()`](https://jcunow.github.io/Rootopia/reference/rotation_censor.md)
crops each image so that only the rows present in every session are
retained. This eliminates the non-overlapping margins and makes root
counts directly comparable across sessions.

Two modes are available:

- **`fixed_rotation = FALSE`** — cuts proportionally based on the
  measured offset; output width varies
- **`fixed_rotation = TRUE`** — centers the crop on a specified row and
  forces a fixed output width; recommended when comparing multiple
  sessions

``` r

data(seg_Oulanka2023_Session01_T067)
img <- load_flexible_image(seg_Oulanka2023_Session01_T067, "spatrast")

# rotation center (absolute row) to center the crop on
r0 <- estimate_rotation_center(img)

# preview the crop (green = kept, red = cut) and apply it in one call.
# fixed_width must be <= image height (1144 rows here) to sit symmetrically.
censored <- rotation_censor(
  img,
  center_offset  = r0,
  cut_buffer     = 0.02,
  fixed_width    = 800,
  fixed_rotation = TRUE,
  overlay        = TRUE,
  main = "Rotation censor: kept window (green) vs cut (red)"
)
```

![](Rotation_Bias_vignettes_files/figure-html/unnamed-chunk-4-1.png)

> **Note on tube geometry.** The inner and outer tube diameters differ,
> so the observed root length slightly underestimates the true root
> length in the soil. A resize coefficient may be applied separately;
> [`rotation_censor()`](https://jcunow.github.io/Rootopia/reference/rotation_censor.md)
> does not handle this correction.

------------------------------------------------------------------------

### Circumferential zoning and rhythmicity

A minirhizotron image is a long, narrow strip that represents a slice of
the tube’s circumference, with depth running along one axis and the
rotation (circumferential) position running along the other.
`slice_rotation(img, n)` divides the image along this rotation axis into
`n` equal slices and returns them as a list of rasters, in rotation
order.

Looping over slices gives a sequence of root-trait values indexed by
circumferential position. The
[`rhythmicity()`](https://jcunow.github.io/Rootopia/reference/rhythmicity.md)
/
[`fit_sine_curve()`](https://jcunow.github.io/Rootopia/reference/fit_sine_curve.md)
functions — which fit
$`y = A \sin\!\left(\frac{2\pi}{P}(x + \phi)\right) + c`$ and test
whether $`A \neq 0`$ — are agnostic to what `x` represents. Applied to
this sequence with `x` = slice index and the period `P` fixed to the
number of slices `n` (one full turn around the tube), they test whether
roots are distributed **evenly around the tube** or concentrated on one
side (e.g. a systematic top-down bias from gravitropism, light incidence
on one face of the installation, or an installation-angle artifact).

#### Extract a root trait per circumferential slice

``` r

data(seg_Oulanka2023_Session01_T067)

root_layer <- load_flexible_image(seg_Oulanka2023_Session01_T067, scale = "binary", select_layer = 2,
                                  output_format = "spatrast")


# Trim the shallowest quarter of the depth axis (columns), where the tape and
# the noisiest soil sit. The rotation axis is left whole, since that is what the
# slices below are cut along.
e <- terra::ext(root_layer)
root_layer <- terra::crop(root_layer, terra::ext(e[1] + e[2] / 4, e[2], e[3], e[4]))
terra::plot(root_layer, maxcell = Inf)
```

![Segmented scan cropped to the circumferential slices used
below.](Rotation_Bias_vignettes_files/figure-html/unnamed-chunk-5-1.png)

``` r


# create circumferential zones
n_slices <- 48
slices <- slice_rotation(root_layer, n_slices)

# tallies from the binary mask: roots = 1, soil/background = 0
n_root <- function(s) { v <- terra::values(s, mat = FALSE); sum(v > 0,  na.rm = TRUE) }
n_soil <- function(s) { v <- terra::values(s, mat = FALSE); sum(v == 0, na.rm = TRUE) }

slice_traits <- data.frame(
  slice   = seq_len(n_slices),
  rootlen = sapply(slices, root_length, unit = "cm", dpi = 150,
                   show_messages = FALSE),  # cm
  rootpx  = sapply(slices, n_root),
  soilpx  = sapply(slices, n_soil)
)

# root length per observed area (root + soil pixels)
slice_traits$rld <- slice_traits$rootlen /
                    ((slice_traits$rootpx + slice_traits$soilpx) * (2.54/150)^2)
#slice_traits$rld.fraction <- slice_traits$rld / sum(slice_traits$rld, na.rm = TRUE)
```

#### Test for a circumferential (top-down) pattern

``` r

# With a numeric `fix_period` the period is not estimated, so `par_start` is
# not used -- the three remaining parameters are fitted from the data.
res <- rhythmicity(
  x          = slice_traits$slice,
  y          = slice_traits$rld,
  fix_period = n_slices,
  method     = "F"
)

cat(sprintf("Mean: %.4f | Amplitude: %.4f | Phase (slice): %.2f | R²: %.3f | p: %.4f\n",
            res$offset, res$amplitude, res$phase, res$R2, res$p_value))
#> Mean: 3.5079 | Amplitude: 2.0958 | Phase (slice): 38.36 | R²: 0.824 | p: 0.0000
cat(sprintf("Peak-to-trough spread is %.2f x the mean root length density\n",
            (res$amplitude * 2) / res$offset))
#> Peak-to-trough spread is 1.19 x the mean root length density
```

A significant, non-trivial amplitude indicates that root abundance
varies systematically with circumferential position — i.e. there is more
root material on one side of the tube than the other. `res$phase` (and
`res$peak_position`) identify *which* slice the pattern peaks at.

#### Visualize the fit

``` r

library(ggplot2)

# Smooth fitted sine over the slice index
fit_df <- data.frame(slice = seq(1, n_slices, length.out = 200))
fit_df$rld <- res$amplitude *
              sin(2 * pi / n_slices * (fit_df$slice + res$phase)) +
              res$offset

ggplot(slice_traits, aes(slice, rld)) +
  geom_point(color = "gray50") +
  geom_line(data = fit_df, color = "coral", linewidth = 1) +
  geom_hline(yintercept = res$offset, color = "gray40", linetype = 3) +
  annotate("segment", x = res$peak_position, xend = res$peak_position,
           y = res$offset, yend = res$offset + res$amplitude,
           linetype = 2, color = "gray40") +
  annotate("segment",
           x = res$peak_position + res$period / 2, xend = res$peak_position + res$period / 2,
           y = res$offset, yend = res$offset - res$amplitude,
           linetype = 2, color = "gray40") +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5,
           label = sprintf("A = %.4f, R² = %.3f, p = %.4f",
                           res$amplitude, res$R2, res$p_value)) +
  theme_minimal() +
  labs(x = "Circumferential slice (1 = top, going around the tube)",
       y = "Root Length Density (cm / cm2)",
       title = "Root distribution around tube circumference")
```

![Root length density against position around the tube
circumference.](Rotation_Bias_vignettes_files/figure-html/unnamed-chunk-7-1.png)

``` r



# cross section view
inner <- 6
ggplot(slice_traits, aes(slice, rld + inner)) +
    geom_col(fill = "steelblue") +
    coord_polar(start = pi) +
  xlab("") + ylab ("")+ ggtitle("Circumferential Root Length Distribution")+
  theme_light()+
  theme(axis.text = element_blank()) + 
  annotate("rect",
           xmin = -Inf, xmax = Inf,
           ymin = 0, ymax = inner,
           fill = "white", color = NA)
```

![The same distribution drawn on polar axes as a cross-section through
the
tube.](Rotation_Bias_vignettes_files/figure-html/unnamed-chunk-7-2.png)

> **Going further**: the same slice loop can be nested inside
> [`depth_zoning()`](https://jcunow.github.io/Rootopia/reference/depth_zoning.md)
> to split each circumferential slice by depth bin, producing a slice x
> depth grid —
> [`slice_rotation()`](https://jcunow.github.io/Rootopia/reference/slice_rotation.md)
> the image, then
> [`depth_zoning()`](https://jcunow.github.io/Rootopia/reference/depth_zoning.md)
> each slice, or the other way round. Fitting
> [`rhythmicity()`](https://jcunow.github.io/Rootopia/reference/rhythmicity.md)
> separately within each depth bin (x = slice, y = trait per slice)
> tests whether the circumferential pattern is consistent with depth or
> changes from shallow to deep — i.e. a genuine *top-down amplitude*
> gradient.

------------------------------------------------------------------------

### Future directions

Two extensions are planned and not yet implemented:

1.  **Combined rotation-shift + censor helper** (mentioned in step 2):
    estimate
    [`estimate_rotation_shift()`](https://jcunow.github.io/Rootopia/reference/estimate_rotation_shift.md)
    between two sessions and automatically apply
    [`rotation_censor()`](https://jcunow.github.io/Rootopia/reference/rotation_censor.md)
    with that shift, so aligning session coverage is a single call.
2.  **Estimating the rotation center from the amplitude peak**: if the
    circumferential analysis above reveals a strong, consistent
    sinusoidal pattern, the fitted phase (`res$phase` /
    `res$peak_position`) marks the circumferential position of peak root
    density. This could be used as a data-driven alternative or
    complement to
    [`estimate_rotation_center()`](https://jcunow.github.io/Rootopia/reference/estimate_rotation_center.md),
    which currently relies only on tape coverage. Though, field
    calibrations are absolutely the preferred option.

------------------------------------------------------------------------

### What to read next

- [Minirhizotron
  Scans](https://jcunow.github.io/Rootopia/articles/MinirhizotronScans_vignettes.md)
  — step-by-step depth analysis workflow
- [Batch
  Processing](https://jcunow.github.io/Rootopia/articles/BatchProcessing_vignette.md)
  — processing multiple images in one call
- [Image
  Stitching](https://jcunow.github.io/Rootopia/articles/Stitching_vignette.md)
  — combine overlapping frames from one tube before correcting rotation
- [Special
  Topics](https://jcunow.github.io/Rootopia/articles/SpecialTopics_vignette.md)
  — soil color, texture, halos and turnover
- [Function
  reference](https://jcunow.github.io/Rootopia/reference/index.md) —
  full documentation for every exported function
