# Rootopia: Depth-Resolved Root Trait Analysis for Minirhizotrons and Flatbed Scans in R

## Introduction

Roots determine how plants acquire water and nutrients and how much
carbon enters the soil, so where roots are, and not only how many,
matters for ecosystem function (Freschet *et al.* 2021). Roots are
studied either after excavation, as washed roots scanned on a flatbed
scanner, or in place, through minirhizotron tubes and rhizotron windows,
which follow the same roots through time without disturbing them
(Johnson *et al.* 2001). In-place images keep the roots in the soil, but
they record an image, not a soil profile. The camera sees the wall of a
tube or a window, often installed at an angle and captured in
overlapping frames, so a root’s position in the image is not its depth
in the soil. Depth has to be reconstructed from the geometry of the
installation, and every trait reported by depth inherits the accuracy of
that reconstruction.

Much of the hardest work has been automated in recent years.
Segmentation models now find roots in soil images with little manual
effort (e.g. Smith *et al.* 2022; Peters *et al.* 2023), and related
models measure finer structures such as root hairs (e.g. Tsang *et al.*
2026). What they return, however, is a map of roots in the image, not in
the soil. The steps that turn this map into a depth profile are left to
each user: joining the frames, assigning depth from the geometry,
measuring traits including but not limited to root length, and checking
whether roots are spread evenly around a tube or concentrated on one
side. Without a shared way to take these steps, depth profiles are
easily inaccurate and hard to compare between installations and studies,
and the information in the color image and in the spatial arrangement of
roots goes unused.

Rootopia is an R package that takes these steps. It stitches overlapping
frames into one image, assigns every pixel a depth in centimeters from
the geometry of the tube or window, and tests tube images for one-sided
root distributions. It then measures root traits per depth interval,
such as length, diameter, growth direction and turnover between
sessions, describes soil color and texture from the color image, and
compares whole depth distributions between tubes, sessions or
treatments. For flatbed scans of washed roots it measures the usual
morphological traits and adds tools for branching structure, such as
branch order and the separation of true branch points from roots that
merely cross.

The rest of this article is a tutorial in three parts. Part I is the
standard workflow: it follows one minirhizotron tube from stitched
frames to a depth profile, the endpoint most studies report. Part II
holds extensions built on that profile; they are optional and used less
often than the depth profile. Part III covers flatbed scans of washed
roots, which are processed differently and therefore have a part of
their own. A section after Part I, “Quality checks and bias”, collects
checks on the results of Part I, including a test for one-sided root
distributions around a tube.

## Part I: Minirhizotron depth profiles

This part follows the steps most minirhizotron analyses take, in the
order of Figure [1](#fig:workflow-chart): stitch the frames, segment the
roots, align sessions, build a depth map, divide it into depth
intervals, measure traits per interval and summarize the profile.

![Flow chart. Seven numbered steps run from stitching frames, segmenting
roots, cleaning, aligning sessions, computing the skeleton, building the
depth map to forming depth intervals. They lead to six rows of analyses
under one heading: three orange rows for the segmented image, the
skeleton and a summary over depth, two green rows for the Part II
extensions and the Part III branching analysis, and a purple row for
quality checks and
bias.](Rootopia_Overview_vignette_files/figure-html/workflow-chart-1.png)

Figure 1: The standard minirhizotron workflow. Blue boxes are
preparation steps in order (step 1 is needed only when a tube is imaged
in several frames) and gray boxes can be skipped. The rows below list
the analyses: orange rows are the traits of the standard workflow,
grouped by the image they are measured on, with the last one summarizing
any of those traits over depth; green rows are the extensions of Part II
and the branching analysis of Part III; the purple row lists the checks
in the section Quality checks and bias.

### The images and what they are used for

Three kinds of image appear throughout, and each feeds different
functions. In this article all three come from one scan of one tube: the
RGB image is the photograph, the segmented root image is what a
segmentation model returns for that photograph, and the skeleton is
derived from the segmented root image.
[`load_flexible_image()`](https://jcunow.github.io/Rootopia/reference/load_flexible_image.md)
reads image files (PNG, JPEG, BMP, and TIFF with the suggested **tiff**
package) and image objects already in R: `terra` and `raster` rasters,
`imager` images (`cimg`), `magick` images, matrices and arrays. It
returns the format requested with `output_format`, a `terra` raster in
this article, so the images can come from any source.

| Image | What it is | Used for |
|----|----|----|
| RGB image | the color photograph of the tube wall | soil color and texture |
| Segmented root image | every pixel labeled root (1) or not root (0) | root area, diameter |
| Skeleton | the one-pixel center line of every root | length, branching, growth direction |

A fourth kind, an exclusion mask, marks areas to leave out of an
analysis, such as tape on the tube. The segmented root image is the one
that every segmentation model returns. The skeleton comes from some
models and can always be computed from the segmented root image. The RGB
image is available only if the setup recorded it.

The example tube in this article comes with all three. The segmented
root image and the skeleton were produced by one run of RootDetector, a
trained segmentation model for root images (see “Segmenting the roots”).
The bundled images are stored at reduced resolution to keep the package
small, and at that resolution the one-pixel lines of the supplied
skeleton break into short pieces. The examples therefore use a skeleton
computed from the segmented root image with
[`skeletonize_image()`](https://jcunow.github.io/Rootopia/reference/skeletonize_image.md).

``` r

# Three layers from one RootDetector run on one tube; layer 2 carries the roots.
data(seg_Oulanka2023_Session03_T067)
data(skl_Oulanka2023_Session03_T067)
data(rgb_Oulanka2023_Session03_T067)

dpi <- 150   # the scan resolution; every cm value below depends on it

# Keep the full 3-band image (0/255) for the later figures.
seg_img <- load_flexible_image(seg_Oulanka2023_Session03_T067,
                               output_format = "spatrast", scale = "none")

# load_flexible_image() also selects the root channel and binarizes it to 0/1
# in one call, so pixel sums and the non-root image (abs(root_layer - 1)) are
# meaningful.
root_layer <- load_flexible_image(seg_Oulanka2023_Session03_T067,
                                  output_format = "spatrast",
                                  scale = "binary", select_layer = 2)

# The one-pixel center line, computed from the segmented root image. The
# bundled RootDetector skeleton is broken at the stored resolution, so it would
# undercount length.
skl <- skeletonize_image(root_layer, verbose = FALSE)

# The color functions read the photograph as it comes; drawing it wants 0-1.
# `scale` does both conversions, so neither is done by hand.
rgb      <- load_flexible_image(rgb_Oulanka2023_Session03_T067,
                                output_format = "spatrast", scale = "none")
rgb_disp <- load_flexible_image(rgb_Oulanka2023_Session03_T067,
                                output_format = "spatrast", scale = "to_01")
```

The main functions and the image each one needs:

| Function | Needs | Returns |
|----|----|----|
| [`count_pixels()`](https://jcunow.github.io/Rootopia/reference/count_pixels.md) | segmented root image | root area |
| [`root_length()`](https://jcunow.github.io/Rootopia/reference/root_length.md) | skeleton | root length |
| [`root_diameter()`](https://jcunow.github.io/Rootopia/reference/root_diameter.md) | segmented root image and skeleton | diameter along each root |
| [`branch_order_map()`](https://jcunow.github.io/Rootopia/reference/branch_order_map.md) | segmented root image and skeleton | branching graph and branch orders |
| [`create_depthmap()`](https://jcunow.github.io/Rootopia/reference/create_depthmap.md) | any image of the tube | depth of every pixel |
| [`classify_soil_rgb()`](https://jcunow.github.io/Rootopia/reference/classify_soil_rgb.md) | RGB image | soil material classes |
| [`analyze_soil_texture()`](https://jcunow.github.io/Rootopia/reference/analyze_soil_texture.md) | RGB image | texture measures |
| [`root_turnover()`](https://jcunow.github.io/Rootopia/reference/root_turnover.md) | two sessions, or one RootDetector change image | root production and loss |
| [`clean_image()`](https://jcunow.github.io/Rootopia/reference/clean_image.md) | segmented root image | the same image without small specks and holes |

Passing the wrong image usually gives a wrong number rather than an
error.
[`clean_image()`](https://jcunow.github.io/Rootopia/reference/clean_image.md)
removes isolated specks and fills small holes. It is optional, and on
minirhizotron images it should be used with care, because small
fragments of real roots entering the frame look like specks.

### Stitching overlapping frames

A tube is often imaged as several overlapping frames. Analyzed
separately, roots in each overlap would be counted twice.
[`stitch_root_scans()`](https://jcunow.github.io/Rootopia/reference/stitch_root_scans.md)
joins the frames of each tube into one image, so every part of the tube
wall appears once.

The function aligns each pair of consecutive frames by phase
correlation. It takes a band along the shared edge of both frames,
compares the two bands in the frequency domain, and finds the horizontal
and vertical shift at which they match best. The frames are placed at
that shift, and the overlapping band is then blended into one. Phase
correlation is the method used now; matching distinct features between
frames, with algorithms such as SIFT or ORB, is in development.

Files are grouped into tubes by a pattern in their names. `group_regex`
is a regular expression (Perl syntax; see
[`?regex`](https://rdrr.io/r/base/regex.html)) that picks the tube
identity out of each file name. Its default, `"T0\\d{2}"`, matches
labels such as `T067`. `pattern` optionally keeps only files whose names
contain a given text, such as `".tiff"`; left at `NULL`, every file is
used.

``` r

# See what a folder holds, then pick a range in the same call
stitch_root_scans("path/to/scans", tubes = "ask")

res <- stitch_root_scans(
  "path/to/scans",
  pattern     = ".tiff",        # read only these files
  group_regex = "T0\\d{2}",      # the tube identity inside each file name
  blend       = "max",          # keep the higher value in the overlap
  order_by    = "\\d+(?=\\.)"    # sort frames on their number, not the file name
)
```

Three arguments control the alignment. `edge_width` sets how wide the
band on each frame’s edge is that gets compared. It has to be at least
as wide as the real overlap, or the overlap cannot be found.
`preprocess` adjusts the bands before they are compared; on scans with
uneven lighting, the options `"hann"`, `"grad"` or `"center"` keep
differences in brightness from dominating the match. `min_overlap` and
`max_overlap` limit the range of plausible shifts, which helps where the
correlation alone is not decisive.

`blend` decides how the overlapping pixels are combined, and the choice
depends on whether roots are the higher or the lower pixel value.
`"linear"` (the default) fades one frame into the other and suits color
scans. `"max"` keeps the higher value of the two frames. It suits
segmented root images, where roots are 1 and background is 0, and any
image with bright roots on a dark background; fading there would turn
roots misaligned by a pixel into two faint copies. `"min"` keeps the
lower value and is the counterpart for dark roots on a bright
background, such as an unsegmented scan of washed roots on a white tray.
`"overlay"` lets one frame cover the other.

### Segmenting the roots

A segmented root image can come from three sources: a brightness
threshold in Rootopia, or one of two trained segmentation models that
run outside the package. All three return the same kind of image, so
every step after this one is the same. They differ in what they can
handle. A threshold needs good contrast between roots and background.
The models also work on low-contrast soil images such as minirhizotron
scans. Two models used on such images are:

- **RootDetector** (Peters *et al.* 2023), which returns the segmented
  root image and a skeleton, and, given scans from two time points, an
  image coding every root pixel as decayed, newly produced or unchanged.
- **RootPainter** (Smith *et al.* 2022), which is trained interactively
  and returns the segmented root image.

Because Rootopia reads common image formats (see above), the choice of
model is free.

For washed roots on a tray of uniform color, a brightness threshold is
enough.
[`image_threshold()`](https://jcunow.github.io/Rootopia/reference/image_threshold.md)
separates root from background by brightness, either with one cut for
the whole image or relative to the local surroundings; `invert = TRUE`
handles dark roots on a bright tray. This does not work on soil images,
where wet soil, old roots and organic debris overlap in brightness. Like
the models, it returns a segmented root image and no skeleton; the next
sections show how to compute one with
[`skeletonize_image()`](https://jcunow.github.io/Rootopia/reference/skeletonize_image.md).

``` r

# Dark roots on a bright tray.
image_threshold(scan, threshold = 0.4, method = "global",
                binary_01 = TRUE, invert = TRUE)

# The adaptive form then asks that a pixel be adaptive_k times darker than its
# surroundings, rather than that much brighter.
image_threshold(scan, method = "adaptive", adaptive_k = 1.15,
                window_size = 51, binary_01 = TRUE, invert = TRUE)
```

### Aligning sessions around the tube

A tube can turn slightly between sessions, and the scanner does not
cover the full circumference, so roots near the edges of the image can
be visible in one session and missing in the next. That looks like
growth or decay but is not. Cropping every session to the same band of
the tube removes it.

[`rotation_censor()`](https://jcunow.github.io/Rootopia/reference/rotation_censor.md)
keeps a fixed number of image rows centered on a reference position.
That position, the rotational center, can be set by hand for the first
session, or estimated from tape on the tube with
[`estimate_rotation_center()`](https://jcunow.github.io/Rootopia/reference/estimate_rotation_center.md).
For later measurement time points of the same tube,
[`estimate_rotation_shift()`](https://jcunow.github.io/Rootopia/reference/estimate_rotation_shift.md)
measures how far the tube has turned relative to the first, and adding
that shift to the first session’s center keeps the same band throughout.
With `fixed_rotation = TRUE`, every session keeps the same number of
rows, which makes sessions comparable (Figure [2](#fig:censor)).

``` r

# The window has to be centered on the tube's rotational zero, and that is a
# per-scan quantity: estimate_rotation_center() locates it from the tape on the
# tube's upper side, and estimate_rotation_shift() measures how far a later
# session has turned relative to the first, which is what you add to the first
# session's center. Both need RStoolbox and imagefx, so the midpoint stands in
# here to keep this article runnable on a thin install.
r0 <- round(dim(root_layer)[1] / 2, 0)

censored <- rotation_censor(
  root_layer,
  center_offset  = r0,
  cut_buffer     = 0.02,
  fixed_width    = 900,    # rows kept; must fit inside the image height
  fixed_rotation = TRUE,   # equal width across sessions is what makes
  overlay        = TRUE,   # counts comparable
  main = "Rotation censor: kept (green) vs cut (red)"
)
```

![The full scan with the retained window outlined in green and the
discarded margins shaded
red.](Rootopia_Overview_vignette_files/figure-html/censor-1.png)

Figure 2: Rows kept for analysis (green outline) and rows cut (red
shading). Every session is cropped to the same band of the tube wall
around its rotational center (here the image midpoint), so roots near
the edges do not appear or vanish between sessions. The band is 900 rows
wide (fixed_width, adjustable).

This example uses the image midpoint as the center. The rest of Part I
works on the full image, so the figures show the whole scan.

### The skeleton: supplied or computed

Length, branching and growth direction are all measured on the skeleton,
the one-pixel center line of each root. Some segmentation models return
a skeleton; otherwise
[`skeletonize_image()`](https://jcunow.github.io/Rootopia/reference/skeletonize_image.md)
computes one from the segmented root image by thinning each root from
its edges until one line remains. Rootopia uses a variant of the
Zhang-Suen algorithm (Zhang & Suen 1984); other tools use other thinning
methods, and further options may be added to Rootopia later.

Different methods produce slightly different center lines, mostly at
corners, junctions and the ends of short branches. The section “Quality
checks and bias” measures how much this changes root length.

### Root length and diameter

Two basic traits come straight from these images. Root length is
measured on the skeleton. Counting skeleton pixels alone would misjudge
length, because a diagonal step between pixels is longer than a straight
one, and a pixelated line runs in a staircase.
[`root_length()`](https://jcunow.github.io/Rootopia/reference/root_length.md)
therefore uses the estimator of Kimura *et al.* (1999), which weights
diagonal and straight steps so that the estimate does not depend on the
direction in which a root runs. For the example tube:

``` r

cat(sprintf("Root length: %.0f cm\n",
            root_length(skl, unit = "cm", dpi = dpi, show_messages = FALSE)))
#> Root length: 3455 cm
```

Root diameter needs the segmented root image and the skeleton together.
[`root_diameter()`](https://jcunow.github.io/Rootopia/reference/root_diameter.md)
first computes, for every root pixel, the distance to the nearest
non-root pixel (Figure [3](#fig:diameter-1), magnified in Figure
[4](#fig:diameter-2)). On the center line of a root, that distance
corresponds to the root radius, so the skeleton picks out the pixels
where the distance gives the diameter.

``` r

diam_result <- root_diameter(
  root_layer,
  skeleton_img = skl,
  unit         = "cm",
  dpi          = dpi,   # not optional: the default is 300
  select_layer = NULL
)

# A window away from the center, where the roots are. zoom_plot() takes
# fractions of the extent, and row 1 is the top, so the y fraction counts up
# from the bottom.
zoom_plot(diam_result$distance_map_rast, frac = 0.1,
          center = c(1200 / terra::ncol(root_layer),
                     1000 / terra::nrow(root_layer)))
```

![Local root thickness across the whole scan, with the magnified region
outlined.](Rootopia_Overview_vignette_files/figure-html/diameter-1.png)

Figure 3: Distance from each root pixel to the nearest non-root pixel,
in pixels: large in the middle of thick roots, small in thin ones. The
outlined region is magnified in the next figure.

![The same thickness map magnified to native
resolution.](Rootopia_Overview_vignette_files/figure-html/diameter-2.png)

Figure 4: Magnified region of the distance map above, at native
resolution.

### From image position to soil depth

#### How the depth map works

[`create_depthmap()`](https://jcunow.github.io/Rootopia/reference/create_depthmap.md)
assigns every pixel a depth in centimeters below the soil surface. In a
minirhizotron image, depth runs along the image width, from the soil
surface at the left, and the circumference of the tube runs down the
image height. A tube installed at an angle gains depth in two ways.
Moving along the tube goes deeper, at a rate set by the insertion angle.
Moving around the tube also changes depth, because the lower side of an
inclined tube lies deeper than its upper side. Going around the tube
traces a sine wave in depth, whose height grows with the tube diameter
and the insertion angle; because scanners cover less than a full turn,
the image shows a truncated part of that wave.

The insertion angle therefore decides how much the tube diameter
matters. A vertical tube gains depth only along its length, and every
point around it at the same position lies at the same depth. A
horizontal tube gains no depth along its length, and all depth
differences come from going around it. In short, going around the tube
sets the amplitude of the depth pattern in the image, and going along it
sets how quickly depth increases.

The three depth maps in Figure [5](#fig:angle-maps) show the same 7 cm
tube installed at 15, 45 and 75 degrees from vertical. At 15 degrees,
depth increases steadily along the tube and hardly varies around it; at
75 degrees, the bands across the image, the depth differences around the
tube, dominate.

``` r

# A 7 cm tube over 25 cm of its length: depth runs along the width, the
# circumference down the height, as in a real scan.
tube <- 7; sdpi <- 60
nr   <- round(tube * pi * sdpi / 2.54, 0) - 1          # one full turn
demo <- terra::rast(matrix(0, nrow = nr,
                           ncol = round(25 * sdpi / 2.54, 0)))

# Axes in centimeters rather than pixels, so the two directions can be read
# against each other.
terra::ext(demo) <- c(0, 25, 0, tube * pi)
angs <- c(15, 45, 75)

maps <- lapply(angs, function(a)
  create_depthmap(demo, geometry = "tube", tube_thicc = tube,
                  angle_from_vertical = a, dpi = sdpi, center_offset = 0))
lims <- range(vapply(maps, function(m) terra::minmax(m)[, 1], numeric(2)))

op <- graphics::par(mfrow = c(3, 1))
for (i in seq_along(angs))
  terra::plot(maps[[i]], range = lims, maxcell = Inf,
              xlab = "along the tube (cm)",
              ylab = "around the tube (cm)",
              main = sprintf("%d deg from vertical", angs[i]))
```

![Three depth maps of the same tube at insertion angles of 15, 45 and 75
degrees from vertical, on a shared color scale. The curvature banding
across the rows grows with the angle while the left-to-right depth
gradient
shrinks.](Rootopia_Overview_vignette_files/figure-html/angle-maps-1.png)

Figure 5: Depth maps of one 7 cm tube installed at 15, 45 and 75 degrees
from vertical. Color is depth below the soil surface in centimeters, on
one scale for all three. The horizontal axis runs along the tube and the
vertical axis around its circumference.

``` r

graphics::par(op)
```

Figure [6](#fig:angle-terms) shows the same effect for every insertion
angle: how much depth 7 cm of tube covers along its length, and how much
the 7 cm tube diameter adds going around it. The two are equal at 45
degrees.

``` r

budget <- terra::rast(matrix(0, nrow = nr,
                             ncol = round(tube * sdpi / 2.54, 0)))

ang_seq <- seq(0, 90, by = 5)
terms <- vapply(ang_seq, function(a) {
  m <- terra::as.matrix(
    create_depthmap(budget, geometry = "tube", tube_thicc = tube,
                    angle_from_vertical = a, dpi = sdpi, center_offset = 0),
    wide = TRUE)
  c(circ = diff(range(m[, 1])), len = diff(range(m[1, ])))
}, numeric(2))

op <- graphics::par(mar = c(4, 4, 2, 1))
plot(ang_seq, terms["circ", ], type = "l", lwd = 2, col = "coral3",
     ylim = c(0, max(terms)), xlab = "tube insertion angle from vertical (deg)",
     ylab = "depth spanned (cm)")
graphics::lines(ang_seq, terms["len", ], lwd = 2, col = "steelblue4")
graphics::abline(v = 45, col = "grey70", lty = 3)
graphics::legend("top", bty = "n", lwd = 2, cex = 0.8,
                 col = c("steelblue4", "coral3"),
                 legend = c("along 7 cm of tube length",
                            "around a 7 cm tube"))
```

![The two depth terms plotted against insertion angle: depth along 7 cm
of tube falls from 7 cm to 0 while depth around a 7 cm tube rises from 0
to 7 cm, crossing at 45
degrees.](Rootopia_Overview_vignette_files/figure-html/angle-terms-1.png)

Figure 6: Depth gained along 7 cm of tube length (blue) and depth gained
going around a 7 cm tube diameter (orange), against insertion angle from
vertical. The two are equal at 45 degrees (dotted line).

``` r

graphics::par(op)
```

`geometry` selects the shape: `"tube"` for minirhizotrons, `"window"`
for flat rhizotron windows, where only the gain along the length
applies, and `"flat"` for flatbed scans, which have no depth. The other
arguments are measurements of the installation:

- `angle_from_vertical`: the insertion angle, 0 for a vertical tube and
  90 for a horizontal one.
- `tube_thicc`: the tube diameter in centimeters.
- `dpi`: the scan resolution, which converts pixels to centimeters.
- `start_soil`: where the soil surface lies along the tube, in
  centimeters.
  [`estimate_soil_surface()`](https://jcunow.github.io/Rootopia/reference/estimate_soil_surface.md)
  estimates it from the image.
- `center_offset`: where the top of the tube lies in the image height,
  as a fraction of the circumference.

With these measurements, the example tube gets a continuous depth for
every pixel (Figure [7](#fig:depthmap)).

``` r

depth_map <- create_depthmap(
  img                 = root_layer,
  geometry            = "tube",  # "window" planar, "flat" no depth axis
  tube_thicc          = 7,       # cm - measure your own tube
  angle_from_vertical = 45,      # degrees from vertical; 0 is upright
  dpi                 = dpi,
  start_soil          = 2.9,     # cm - from in-situ calibration
  center_offset       = 0.5      # tube top halfway down the image
)

terra::plot(depth_map, main = "Depth map (cm)")
```

![Depth map in centimeters, shading from shallow at one end of the tube
to deep at the
other.](Rootopia_Overview_vignette_files/figure-html/depthmap-1.png)

Figure 7: Depth below the soil surface (cm) of every pixel of the
example tube, for a 7 cm tube inserted at 45 degrees from vertical. The
soil surface is at the left.

#### Depth intervals

The depth map gives every pixel its own depth, but traits are summarized
over depth intervals. Pooling roots over a few centimeters gives a
stable value, while very thin slices, a millimeter or so, would mostly
reflect where single roots happen to cross.
[`binning()`](https://jcunow.github.io/Rootopia/reference/binning.md)
groups the depth map into intervals of a chosen width, here 5 cm; these
intervals are also called bins, after the function name. With
`round_option = "floor"`, each interval is labeled by its shallow edge,
so the interval labeled 5 holds depths from 5 to 10 cm.

``` r

depth_bins <- binning(depthmap = depth_map, nn = 5, round_option = "floor")

depths <- sort(unique(terra::values(depth_bins, mat = FALSE)))
depths <- depths[!is.na(depths) & depths >= 0]
depths
#>  [1]  0  5 10 15 20 25 30 35 40 45 50 55 60
terra::plot(depth_bins, main = "Depth bins")
```

![The depth map reduced to discrete depth bins, drawn as bands of
constant
color.](Rootopia_Overview_vignette_files/figure-html/bins-1.png)

Figure 8: The depth map grouped into 5 cm depth intervals (bins; width
set by nn, adjustable). Each color is one interval, labeled by its
shallow edge in cm.

### Traits per depth interval

With the depth intervals in place, every trait introduced above can be
measured interval by interval. Two kinds of trait need different
handling. Traits that are sums or means of pixel values, such as root
area and the diameter computed above, come out for all intervals at once
with
[`terra::zonal()`](https://rspatial.github.io/terra/reference/zonal.html),
which applies a summary function to the pixel values of each interval.
Traits that depend on how pixels connect, such as root length, cannot be
computed from pixel values alone. For these, a loop over the depth
intervals cuts each interval out as its own image with
[`depth_zoning()`](https://jcunow.github.io/Rootopia/reference/depth_zoning.md)
and measures it separately. The batch wrapper
[`root_depth_metrics()`](https://jcunow.github.io/Rootopia/reference/root_depth_metrics.md),
introduced below, does this loop automatically.

Each interval’s observed area, root plus soil, is recorded alongside, so
that root amounts can be expressed as densities, for example as root
length per square centimeter of tube wall (root length density).

``` r

root_px <- terra::zonal(root_layer, depth_bins, "sum", na.rm = TRUE)
void_px <- terra::zonal(abs(root_layer - 1), depth_bins, "sum", na.rm = TRUE)
colnames(root_px) <- c("depth", "rootpx")
colnames(void_px) <- c("depth", "voidpx")

depth_data <- merge(root_px, void_px, by = "depth")
depth_data <- depth_data[depth_data$depth >= 0, ]
depth_data$area_cm2 <- (depth_data$rootpx + depth_data$voidpx) *
                        (2.54 / dpi)^2
head(depth_data, 4)
```

``` r

length_by_depth <- do.call(rbind, lapply(depths, function(d) {
  skl_d <- depth_zoning(skl, depth_map = depth_bins, depth = d)
  data.frame(depth      = d,
             rootlength = root_length(skl_d, unit = "cm", dpi = dpi,
                                      show_messages = FALSE))
}))

depth_data <- merge(depth_data, length_by_depth, by = "depth")
depth_data$rootlength.density <- depth_data$rootlength / depth_data$area_cm2
head(depth_data, 4)
```

``` r

terra::ext(diam_result$diameter_rast) <- terra::ext(depth_bins)

diam_by_depth <- terra::zonal(diam_result$diameter_rast, depth_bins,
                              "mean", na.rm = TRUE)
colnames(diam_by_depth) <- c("depth", "avg.diameter")

depth_data <- merge(depth_data, diam_by_depth, by = "depth")
head(depth_data, 4)
```

### Summarizing the profile

A depth profile is often summarized by its mean rooting depth: the depth
at which the root length sits on average, each interval weighted by its
root amount.
[`MRD()`](https://jcunow.github.io/Rootopia/reference/MRD.md) computes
it. Mean rooting depth is not the maximum rooting depth; it describes
where the bulk of the roots is, not how deep the deepest roots reach.
Total root length is only meaningful together with the area it was
observed on, so both are reported, with their ratio as the root length
density of the whole profile.

``` r

# Mean rooting depth - depth-weighted mean
ok      <- depth_data[!is.na(depth_data$rootlength.density) &
                        depth_data$rootlength.density > 0, ]
mrd_val <- MRD(w = ok$depth, roots = ok$rootlength.density)

# Total length is a sum of lengths. Summing a density and multiplying by the
# bin width is not a total of anything: density is cm of root per cm2 of
# window, so the product has no interpretation. The areal density of the whole
# profile is the total length over the total observed area.
total_len <- sum(depth_data$rootlength, na.rm = TRUE)
total_area <- sum(depth_data$area_cm2, na.rm = TRUE)
mean_rld  <- total_len / total_area

cat(sprintf(paste0("Mean rooting depth: %.1f cm | total root length: %.0f cm\n",
                   "Observed area: %.0f cm2 | root length density: %.3f cm cm-2\n"),
            mrd_val, total_len, total_area, mean_rld))
#> Mean rooting depth: 19.9 cm | total root length: 3447 cm
#> Observed area: 1600 cm2 | root length density: 2.155 cm cm-2
```

The profile itself is best shown as root length density per interval
(Figure [9](#fig:profile-plots-1)), or as the cumulative share of root
from the surface down (Figure [10](#fig:profile-plots-2)).
[`root_accumulation()`](https://jcunow.github.io/Rootopia/reference/root_accumulation.md)
computes the cumulative curve; with `stdrz = "additive"` it ends at 1,
so tubes with very different root amounts compare by the shape of the
profile alone.

``` r

library(ggplot2)

ggplot(depth_data, aes(x = depth, y = rootlength.density)) +
  geom_col(fill = "steelblue4") +
  coord_flip() +
  scale_x_reverse() +
  theme_minimal() +
  labs(x = "Soil depth (cm)", y = "Root length density (cm / cm2)",
       title = "Root length density profile")
```

![Root length density per depth bin, drawn as horizontal bars down the
profile.](Rootopia_Overview_vignette_files/figure-html/profile-plots-1.png)

Figure 9: Root length density (cm of root per square centimeter of tube
wall) in each 5 cm depth interval of the example tube; depth increases
downward.

``` r


depth_data$Tube <- "T067"
depth_data$rootpx.cumulative <- root_accumulation(
  depth_data,
  group    = "Tube",
  depth    = "depth",
  variable = "rootpx",
  stdrz    = "additive"   # counts: cumsum(x)
                          # additive: cumsum(x) / max(cumsum(x))
                          # relative: cumsum(x) / sum(cumsum(x))
)

ggplot(depth_data, aes(x = depth, y = rootpx.cumulative)) +
  geom_line(color = "steelblue4") +
  geom_point(color = "steelblue4") +
  theme_minimal() +
  labs(x = "Depth (cm)", y = "Cumulative root pixel fraction",
       title = "Root accumulation with depth")
```

![Cumulative root accumulation against
depth.](Rootopia_Overview_vignette_files/figure-html/profile-plots-2.png)

Figure 10: Cumulative share of all root pixels from the surface down to
each depth; the curve ends at 1.

### Putting it together

Every step above produced an image on the same grid, so they can be
shown side by side: the RGB image (Scan), the segmented root image
(Segmentation), the skeleton (Skeleton), the distance map converted to
diameter (Diameter), the depth intervals (Depth bins), and the root
length density profile they produce (Profile). Figure
[11](#fig:overview-panels-file) shows all six.

``` r

# Order is left to right. Drop an entry to leave that panel out.
panels <- c("rgb", "root", "skel", "diam", "depth", "profile")

rot <- function(r) {
  r <- terra::flip(terra::t(r), direction = "horizontal")
  terra::ext(r) <- c(0, ncol(r), 0, nrow(r))
  r
}

# Layer 1 of the segmentation carries roots and foreign objects, layer 2 roots
# only, so a pixel in the first and not the second is tape.
seg_max   <- max(terra::global(seg_img, "max", na.rm = TRUE)[[1]])
is_masked <- (seg_img[[1]] / seg_max > 0.5) & (seg_img[[2]] / seg_max < 0.5)

# A gamma below 1 lifts the mid-tones without clipping the bright end.
root_soft <- root_layer^0.6

# distance_map_rast is the local diameter in pixels across every root pixel, so
# thickness already covers the root rather than sitting on its center line.
diam_mm <- diam_result$distance_map_rast * 2.54 / dpi * 10
diam_mm[diam_mm <= 0] <- NA

# Root area 1, center line 2.
skl_cls <- root_layer
terra::ext(skl_cls) <- terra::ext(skl)
skl_cls[skl == 1] <- 2

full <- list(rgb = rgb_disp^0.7, root = root_soft, skel = skl_cls,
             diam = diam_mm, depth = depth_bins)
for (nm in c("root", "skel", "diam")) full[[nm]][is_masked] <- NA
full <- lapply(full, rot)

# Aggregating to about the on-page pixel count first means terra never drops
# pixels while drawing, which is what loses one-pixel-wide roots.
afun  <- c(rgb = "mean", root = "max", skel = "max", diam = "max", depth = "mean")
panel <- lapply(names(full), function(n)
  terra::aggregate(full[[n]], fact = 4, fun = afun[[n]], na.rm = TRUE))
names(panel) <- names(full)

area_ramp  <- grDevices::colorRampPalette(c("black", "#2E7DD1"))(100)
black_ramp <- c("black", "black")
skel_cols  <- c("black", "#2E7DD1", "#FF5A36")
diam_cols  <- grDevices::colorRampPalette(c("#f5e07a", "#80066b"),
                                          space = "Lab")(100)
band_cols  <- grDevices::colorRampPalette(
  c("#FFD92F", "#66BD63", "#00A6CA", "#2455A4"))(length(depths))
# Roots over the depth bands: transparent at 0, near-black at 1.
root_ramp  <- grDevices::rgb(0.07, 0.07, 0.07, alpha = seq(0, 1, length.out = 100))
leg_bg     <- grDevices::adjustcolor("black", 0.65)
mask_col   <- "grey85"
diam_rng   <- as.numeric(stats::quantile(terra::values(panel$diam, mat = FALSE),
                                         c(0.02, 0.98), na.rm = TRUE))
mar_p      <- c(0.4, 0.4, 1.8, 0.4)

# ---- zoom inset ----
zoom_on   <- TRUE
# c(across, down) as fractions of the panel. "densest" instead searches for the
# window holding the most skeleton pixels, which moves between scans; a fixed
# position is reproducible, and this one is the position used throughout.
zoom_ctr  <- c(0.8, 0.35)
zoom_w_default <- 0.10
# Window width per panel, as a fraction of the panel width. Magnification in a
# panel is inset_w / its entry, so each panel can be zoomed separately.
zoom_w    <- c(rgb = zoom_w_default, root = zoom_w_default,
               skel = zoom_w_default, diam = zoom_w_default,
               ang = 0.08, depth = zoom_w_default)
inset_w   <- 0.62
inset_pos <- "topright"     # topright, topleft, bottomright, bottomleft
zoom_col  <- "firebrick4"
zoom_lwd  <- 2

W <- ncol(full$root); H <- nrow(full$root)
zw  <- zoom_w_default * W
iw  <- inset_w * W
pad <- 0.03 * W
ix  <- if (grepl("right", inset_pos)) c(W - pad - iw, W - pad) else c(pad, pad + iw)
iy  <- if (grepl("top",   inset_pos)) c(H - pad - iw, H - pad) else c(pad, pad + iw)
inset_e <- terra::ext(ix[1], ix[2], iy[1], iy[2])

if (identical(zoom_ctr, "densest")) {
  # Count skeleton pixels in coarse blocks, sum them over a window-sized
  # neighborhood, and take the best window that does not sit under the inset.
  step <- 10
  dens <- terra::aggregate((full$skel == 2) * 1, fact = step, fun = "sum",
                           na.rm = TRUE)
  wk   <- 2 * round(zw / step / 2) + 1
  dens <- terra::focal(dens, w = wk, fun = "sum", na.rm = TRUE)
  xy   <- terra::xyFromCell(dens, seq_len(terra::ncell(dens)))
  v    <- terra::values(dens, mat = FALSE)
  under <- xy[, 1] > inset_e[1] - zw & xy[, 1] < inset_e[2] + zw &
           xy[, 2] > inset_e[3] - zw & xy[, 2] < inset_e[4] + zw
  edge  <- xy[, 1] < zw / 2 | xy[, 1] > W - zw / 2 |
           xy[, 2] < zw / 2 | xy[, 2] > H - zw / 2
  v[under | edge] <- NA
  best <- xy[which.max(v), ]
  zoom_ctr <- c(best[1] / W, 1 - best[2] / H)
}

# One square window per panel, all centered on zoom_ctr, moved inward if the
# window would hang over the panel edge.
make_win <- function(w) {
  h <- w * W / 2
  x <- min(max(zoom_ctr[1] * W,       h), W - h)
  y <- min(max((1 - zoom_ctr[2]) * H, h), H - h)
  terra::ext(x - h, x + h, y - h, y + h)
}
wins <- lapply(zoom_w, make_win)
win  <- wins$depth
cx   <- (win[1] + win[2]) / 2

# new = TRUE starts the inset on its black backdrop, FALSE adds a layer on top.
draw_inset <- function(r, win, new = TRUE, ...) {
  if (!zoom_on) return(invisible(NULL))
  if (new) graphics::rect(inset_e[1], inset_e[3], inset_e[2], inset_e[4],
                          col = "black", border = NA)
  w <- terra::crop(r, win); terra::ext(w) <- inset_e
  if (terra::nlyr(w) == 3) {
    terra::plotRGB(w, r = 1, g = 2, b = 3, scale = 1, add = TRUE,
                   axes = FALSE, maxcell = Inf)
  } else {
    terra::plot(w, add = TRUE, legend = FALSE, axes = FALSE, maxcell = Inf, ...)
  }
  graphics::rect(inset_e[1], inset_e[3], inset_e[2], inset_e[4],
                 border = zoom_col, lwd = zoom_lwd)
  graphics::rect(win[1], win[3], win[2], win[4],
                 border = zoom_col, lwd = zoom_lwd)
}

draw <- list()

draw$rgb <- function() {
  terra::plotRGB(panel$rgb, r = 1, g = 2, b = 3, scale = 1, axes = FALSE,
                 maxcell = Inf, mar = mar_p)
  draw_inset(full$rgb, win = wins$rgb)
  graphics::mtext("Scan", side = 3, line = 0.4)
}

draw$root <- function() {
  terra::plot(panel$root, col = area_ramp, colNA = mask_col, range = c(0, 1),
              legend = FALSE, axes = FALSE, maxcell = Inf, mar = mar_p)
  draw_inset(full$root, win = wins$root, col = area_ramp,
             colNA = mask_col, range = c(0, 1))
  graphics::mtext("Segmentation", side = 3, line = 0.4)
}

draw$skel <- function() {
  terra::plot(panel$skel, breaks = c(-0.5, 0.5, 1.5, 2.5), col = skel_cols,
              colNA = mask_col, legend = FALSE, axes = FALSE, maxcell = Inf,
              mar = mar_p)
  draw_inset(full$skel, win = wins$skel, breaks = c(-0.5, 0.5, 1.5, 2.5),
             col = skel_cols, colNA = mask_col)
  graphics::legend("bottomleft", legend = c("root", "skeleton"), bty = "n",
                   fill = skel_cols[2:3], border = NA, bg = leg_bg,
                   text.col = "white", cex = 0.65, inset = 0.02)
  graphics::mtext("Skeleton", side = 3, line = 0.4)
}

draw$diam <- function() {
  terra::plot(panel$root, col = black_ramp, colNA = mask_col, range = c(0, 1),
              legend = FALSE, axes = FALSE, maxcell = Inf, mar = mar_p)
  terra::plot(panel$diam, col = diam_cols, range = diam_rng, legend = FALSE,
              axes = FALSE, maxcell = Inf, add = TRUE)
  draw_inset(full$root, win = wins$diam, col = black_ramp,
             colNA = mask_col, range = c(0, 1))
  draw_inset(full$diam, win = wins$diam, new = FALSE, col = diam_cols,
             range = diam_rng)
  bx <- 0.08 * W; bw <- 0.10 * W; by <- 0.04 * H; bh <- 0.22 * H
  graphics::rect(bx - 0.05 * W, by - 0.02 * H, 0.72 * W, by + bh + 0.05 * H,
                 col = leg_bg, border = NA)
  graphics::rasterImage(grDevices::as.raster(matrix(rev(diam_cols), ncol = 1)),
                        bx, by, bx + bw, by + bh)
  graphics::text(bx + bw + 0.04 * W, by + bh * c(0, 0.5, 1), adj = c(0, 0.5),
                 col = "white", cex = 0.6,
                 labels = format(c(diam_rng[1], mean(diam_rng), diam_rng[2]),
                                 digits = 2))
  graphics::text(bx - 0.03 * W, by + bh + 0.03 * H, "mm", adj = c(0, 0.5),
                 col = "white", cex = 0.65)
  graphics::mtext("Diameter", side = 3, line = 0.4)
}

draw$depth <- function() {
  terra::plot(panel$depth, col = band_cols, colNA = mask_col, legend = FALSE,
              axes = FALSE, maxcell = Inf, mar = mar_p)
  terra::plot(panel$root, col = root_ramp, range = c(0, 1), legend = FALSE,
              axes = FALSE, maxcell = Inf, add = TRUE)
  # Depth changes smoothly, so an inset would show one flat band. The window is
  # marked instead, with the depth range it covers.
  if (zoom_on) {
    graphics::rect(win[1], win[3], win[2], win[4], border = zoom_col,
                   lwd = zoom_lwd)
    d_rng <- range(terra::values(terra::crop(full$depth, win), mat = FALSE),
                   na.rm = TRUE)
    lab <- sprintf("%.1f-%.1f cm", d_rng[1], d_rng[2])
    tw  <- graphics::strwidth(lab, cex = 0.65)
    th  <- graphics::strheight(lab, cex = 0.65)
    tx  <- min(max(cx, tw / 2 + th), W - tw / 2 - th)
    ty  <- min(win[4] + th, H - 2 * th)
    graphics::rect(tx - tw / 2 - th / 2, ty - th / 2,
                   tx + tw / 2 + th / 2, ty + th * 1.5,
                   col = grDevices::adjustcolor("white", 0.85), border = NA)
    graphics::text(tx, ty, lab, adj = c(0.5, 0), cex = 0.65)
  }
  graphics::legend("bottomleft", bty = "n", fill = band_cols, border = NA,
                   bg = leg_bg, text.col = "white", cex = 0.55, inset = 0.02,
                   legend = paste0(depths, " cm"))
  graphics::mtext("Depth bins", side = 3, line = 0.4)
}

draw$profile <- function() {
  graphics::par(mar = c(4, 4, 1.8, 1))
  plot(depth_data$rootlength.density, depth_data$depth, type = "o", pch = 16,
       ylim = rev(range(depth_data$depth)), col = "#2455A4",
       xlab = expression("cm cm"^-2), ylab = "depth (cm)", cex.axis = 0.8)
  graphics::mtext("Profile", side = 3, line = 0.4)
}
```

![Six panels of one minirhizotron scan: the RGB scan, the segmented root
area, the skeleton, local root thickness, the binned depth map, and the
root length density profile against depth.](figures/overview_panels.png)

Figure 11: One tube at each step of the workflow, depth running down the
page. Scan: the RGB photograph. Segmentation: root pixels in blue.
Skeleton: one-pixel center lines (orange) over root (blue). Diameter:
root diameter in mm, thin roots yellow and thick roots purple. Depth
bins: depth intervals of 5 cm (nn, adjustable), one color each, with
roots in black. Profile: root length density per depth interval. Red
boxes mark the window magnified in each inset.

``` r

op <- graphics::par(mfrow = c(1, length(panels)), mar = mar_p)
for (pn in panels) draw[[pn]]()
graphics::par(op)
```

For a larger dataset,
[`root_depth_metrics()`](https://jcunow.github.io/Rootopia/reference/root_depth_metrics.md)
runs all of these steps on every image in a folder and returns one table
of traits per depth interval and tube. Supplying the skeletons from the
segmentation model saves time, and further analyses, such as branching,
growth direction or color, can be switched on as needed.

``` r

result <- root_depth_metrics(
  path_seg            = "scans/segmented/2023_06/",
  path_skl            = "scans/skeleton/2023_06/",
  tube_names          = ids,      # one unique id per file
  dpi                 = 150,
  geometry            = "tube",
  insertion_angles    = 45,       # degrees from vertical
  tube_diameter_cm    = 7,
  soil_starts         = 2.9,      # cm
  depth_interval_cm   = 5,
  bin_round           = "floor",
  session             = "2023_06"
)
```

## Quality checks and bias

Most functions return a number for any input of the right type, so a
wrong image or a poor segmentation gives a wrong value without an error.
This section collects checks and a test for bias to run on the results
of Part I. The check for the branching network comes at the end of Part
III.

### Skeleton and length estimates

Skeleton methods produce slightly different center lines, mostly at
corners, junctions and the ends of short branches. To see how much this
matters, one full-resolution scan of the example tube (300 dpi, upper
half of the tube) was measured with three programs. The table lists
total root length and mean diameter.

| Skeleton | Length estimate | Root length (cm) | Mean diameter (mm) |
|----|----|----|----|
| RootDetector | RootDetector | 3213 | – |
| RootDetector | Rootopia (Kimura) | 3550 | – |
| Rootopia | Rootopia (Kimura) | 3505 | 0.221 |
| RhizoVision Explorer | RhizoVision Explorer | 3770 | 0.223 |

The skeletons themselves differ little: measured the same way, the
RootDetector and Rootopia skeletons give root lengths about 1 % apart.
Most of the spread between programs comes from how each estimates length
from a skeleton, and mean diameter agrees closely. Lengths from
different programs are therefore best not mixed in one analysis; within
one program and one skeleton method, they are consistent.

Figure [12](#fig:skeleton-compare-file) shows a magnified window of that
scan.

![A magnified window of the full-resolution scan with the segmented
roots in light gray and skeleton pixels colored by whether they occur
only in the RootDetector skeleton, only in the Rootopia skeleton, or in
both.](figures/skeleton_compare.png)

Figure 12: Two skeletons of the same roots in a magnified window of the
full-resolution scan: the one supplied by RootDetector (the segmentation
model that produced this scan’s segmentation) and the one computed by
Rootopia. Light gray is segmented root. Black pixels are in both
skeletons, orange pixels only in the RootDetector skeleton and blue
pixels only in the Rootopia skeleton. The two nearly coincide; the few
pixels that differ are mostly at line ends. Axes are pixel coordinates.

### Specks and holes

[`report_image_components()`](https://jcunow.github.io/Rootopia/reference/report_image_components.md)
summarizes the sizes of the specks and holes in a segmented image, which
helps in choosing the limits of
[`clean_image()`](https://jcunow.github.io/Rootopia/reference/clean_image.md).

### Roots around the tube circumference

In a tube, roots are not always spread evenly around the circumference.
More roots may grow along the upper or the lower side, for example
because of gravitropism or the insertion angle. Testing for such a
pattern takes two steps: dividing the image into bands around the
circumference, and testing whether a trait varies systematically between
them.

[`slice_rotation()`](https://jcunow.github.io/Rootopia/reference/slice_rotation.md)
divides the image into a chosen number of bands of rows, each a slice of
the circumference, here 48. Root length density is then measured in
every slice (Figure [13](#fig:slices)). Anything else that blocks the
view, such as tape on the tube, also creates a one-sided pattern, so
such areas should be cropped away first.

``` r

# Trim the shallowest quarter of the depth axis (columns), where the tape and
# the noisiest soil sit. The rotation axis is left whole, since that is what the
# slices below are cut along.
e <- terra::ext(root_layer)
rot_layer <- terra::crop(root_layer,
                         terra::ext(e[1] + e[2] / 4, e[2], e[3], e[4]))

# create circumferential zones
n_slices <- 48
slices <- slice_rotation(rot_layer, n_slices)

terra::plot(rot_layer, maxcell = Inf)

# Every fourth slice boundary, so the bands stay legible: each pair of
# adjacent red lines bounds four of the zones the trait below is measured in.
re    <- terra::ext(rot_layer)
edges <- seq(re[3], re[4], length.out = n_slices + 1)
graphics::abline(h = edges[seq(1, length(edges), by = 4)],
                 col = "red", lwd = 1, lty = 2)
```

![Segmented scan cropped to the circumferential slices used
below.](Rootopia_Overview_vignette_files/figure-html/slices-1.png)

Figure 13: The segmented scan cut into 48 slices around the
circumference (n_slices, adjustable). Red dashed lines mark every fourth
slice boundary, so each pair of lines encloses four slices.

``` r


# tallies from the segmented root image: roots = 1, soil/background = 0
n_root <- function(s) {
  v <- terra::values(s, mat = FALSE); sum(v > 0, na.rm = TRUE)
}
n_soil <- function(s) {
  v <- terra::values(s, mat = FALSE); sum(v == 0, na.rm = TRUE)
}

slice_traits <- data.frame(
  slice   = seq_len(n_slices),
  rootlen = sapply(slices, root_length, unit = "cm", dpi = dpi,
                   show_messages = FALSE),  # cm
  rootpx  = sapply(slices, n_root),
  soilpx  = sapply(slices, n_soil)
)

# root length per observed area (root + soil pixels)
slice_traits$rld <- slice_traits$rootlen /
                    ((slice_traits$rootpx + slice_traits$soilpx) *
                       (2.54 / dpi)^2)
```

[`rhythmicity()`](https://jcunow.github.io/Rootopia/reference/rhythmicity.md)
then fits a sine wave to the trait along the slices and tests whether
its amplitude differs from zero. The period of the sine, the length of
one full cycle, is set to the number of slices, so one cycle is one full
turn of the tube. The fit returns three quantities: the mean level
around the tube (`offset`), half the difference between the highest and
lowest point (`amplitude`), and the slice at which the curve peaks
(`peak_position`), shown in Figure [14](#fig:rhythm-plots-1) and as a
cross-section of the tube in Figure [15](#fig:rhythm-plots-2). The test
follows the likelihood-based rhythmicity tests of Ding *et al.* (2021).

``` r

res <- rhythmicity(
  x          = slice_traits$slice,
  y          = slice_traits$rld,
  fix_period = n_slices,
  method     = "F"
)

cat(sprintf("Mean %.4f | Amplitude %.4f | Phase %.2f | R2 %.3f | p %.4f\n",
            res$offset, res$amplitude, res$phase, res$R2, res$p_value))
#> Mean 6.0539 | Amplitude 2.4897 | Phase 39.79 | R2 0.669 | p 0.0000
```

``` r

# Smooth fitted sine over the slice index
fit_df <- data.frame(slice = seq(1, n_slices, length.out = 200))
fit_df$rld <- res$amplitude *
              sin(2 * pi / n_slices * (fit_df$slice + res$phase)) +
              res$offset

ggplot(slice_traits, aes(slice, rld)) +
  geom_point(color = "gray50") +
  geom_line(data = fit_df, color = "coral", linewidth = 1) +
  geom_hline(yintercept = res$offset, color = "gray40", linetype = 3) +
  annotate("text", x = 1, y = res$offset, hjust = 0, vjust = -0.5,
           size = 3, color = "gray30", label = "offset (mean around the tube)") +
  annotate("segment", x = res$peak_position, xend = res$peak_position,
           y = res$offset, yend = res$offset + res$amplitude,
           linetype = 2, color = "firebrick3") +
  annotate("text", x = res$peak_position, y = res$offset + res$amplitude,
           hjust = -0.08, vjust = 0.5, size = 3, color = "firebrick3",
           label = sprintf("peak at slice %.1f", res$peak_position)) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5,
           label = sprintf("A = %.4f, R2 = %.3f, p = %.4f",
                           res$amplitude, res$R2, res$p_value)) +
  theme_minimal() +
  labs(x = "Circumferential slice (1 = top row of the image)",
       y = "Root Length Density (cm / cm2)",
       title = "Root distribution around tube circumference")
```

![Root length density against position around the tube circumference,
with the fitted sine
curve.](Rootopia_Overview_vignette_files/figure-html/rhythm-plots-1.png)

Figure 14: Root length density in each circumferential slice (dots) with
the fitted sine wave (orange). The dotted line is the mean around the
tube (offset) and the dashed line marks the fitted peak (peak_position).

``` r


# cross section view
inner <- 6
ggplot(slice_traits, aes(slice, rld + inner)) +
  geom_col(fill = "steelblue") +
  # In polar coordinates a vertical line is a radius, so this marks the fitted
  # peak.
  geom_vline(xintercept = res$peak_position, color = "firebrick3",
             linetype = 2, linewidth = 0.8) +
  coord_polar(start = pi) +
  xlab("") + ylab("") +
  ggtitle("Circumferential Root Length Distribution") +
  theme_light() +
  theme(axis.text = element_blank()) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = inner,
           fill = "white", color = NA)
```

![The same distribution drawn on polar axes as a cross-section through
the
tube.](Rootopia_Overview_vignette_files/figure-html/rhythm-plots-2.png)

Figure 15: The same slice values as a cross-section of the tube. Each
bar is one slice and its length is root length density; the white disk
is the tube interior and the red line marks the fitted peak.

A significant amplitude means more roots on one side of the tube. If the
pattern is clearly an upper-side or lower-side effect, the position of
the peak can also locate the rotational center of the tube:
`peak_position` divided by the number of slices gives its position as a
fraction of the image height, counted from the top row. This works only
with a positive amplitude; a negative one means the fitted peak is in
fact the low point.

## Part II: Extensions for minirhizotron tubes

The analyses in this part are extensions of the standard workflow in
Part I. They are optional and used less often than the depth profile,
and each can be read on its own. They use the same images and depth map,
but describe the direction in which roots grow, how whole depth
distributions differ, how roots change between sessions, and the color
and texture of the soil.

### Growth direction and downward growth

Roots grow in a direction, and in a minirhizotron that direction says
whether they are heading deeper or spreading sideways along the tube
wall. Rootopia assigns each skeleton pixel one of eight directions
(called D8), at 45-degree steps, pointing to the neighboring pixel the
root continues toward. Figure [16](#fig:angle-panels) shows these
directions for part of the example tube: 0 degrees points up the image,
180 degrees straight down the depth axis, and 90 and 270 degrees around
the tube.

``` r

dd_all <- deep_drive(DepthMap = depth_map, RootMap = skl, return = "all")

# deep_drive() returns its map already transposed and flipped: turned the same
# way rot() turns every other panel. So it is used as it comes and NOT rotated
# again, while the root field underneath is the rotated one the workflow figure
# already built. Rotating both is how this panel ends up mirrored.
ang_full <- dd_all$angle_map
terra::ext(ang_full) <- terra::ext(full$root)
ang_full <- terra::ifel(full$skel == 2, ang_full, NA)   # center line only

# Index k + 1 is the class k * 45, so a direction keeps its color from tube to
# tube and two figures compare. 45 and 315 are left out of the wheel: a root
# cannot run up and outward at once, so where they occur at all it is noise.
ang_brk  <- seq(-22.5, 337.5, by = 45)
ang_cols <- c("#FFFFFF", "#FF8A3D", "#FFD60A", "#4D7CFF",
              "#3DDC84", "#E0218A", "#00E5FF", "#B388FF")
ang_skip <- c(45, 315)

# What is shown. Depth runs down the panel, so the shallow end is the top.
# The first rows are tape and mask rather than soil, and the tube is four
# times longer than it is wide: drawn whole it is a sliver, because terra
# draws at asp = 1 and the page can only give it height. Showing part of the
# length is what buys the scale back.
top_cut   <- 0.05    # drop this much of the length at the shallow end
show_frac <- 0.50    # how much of the length to draw
win_ctr   <- c(0.80, 0.42)   # window center, as fractions of what is shown
win_frac  <- 0.17            # window width, as a fraction of the panel width

y_hi <- H * (1 - top_cut)
y_lo <- max(0, y_hi - show_frac * H)
e    <- terra::ext(0, W, y_lo, y_hi)

hw <- win_frac * W / 2
wx <- min(max(win_ctr[1] * W, hw), W - hw)
wy <- min(max(y_hi - win_ctr[2] * (y_hi - y_lo), y_lo + hw), y_hi - hw)
win <- terra::ext(wx - hw, wx + hw, wy - hw, wy + hw)

a_ang     <- terra::aggregate(ang_full, fact = 4, fun = "modal", na.rm = TRUE)
ang_found <- setdiff(sort(unique(terra::values(terra::crop(a_ang, e),
                                               mat = FALSE))), ang_skip)

# The same two calls the workflow figure makes: the root raster flat black so
# the field is black and colNA paints only the masked tape, then the
# directions over it as the only color in the panel.
op <- graphics::par(mar = mar_p)
terra::plot(terra::crop(panel$root, e), col = black_ramp, colNA = mask_col,
            range = c(0, 1), legend = FALSE, axes = FALSE, maxcell = Inf,
            mar = mar_p)
terra::plot(terra::crop(a_ang, e), breaks = ang_brk, col = ang_cols,
            legend = FALSE, axes = FALSE, maxcell = Inf, add = TRUE)

# The inset, bottom right of what is shown. inset_e from the helper chunk is
# in whole-frame coordinates, so the box is built against this crop instead.
iw <- 0.52 * W
ie <- terra::ext(e[2] - 0.04 * W - iw, e[2] - 0.04 * W,
                 e[3] + 0.04 * W, e[3] + 0.04 * W + iw)
graphics::rect(ie[1], ie[3], ie[2], ie[4], col = "black", border = NA)
for (lyr in list(list(r = full$root, args = list(col = black_ramp,
                                                 colNA = mask_col,
                                                 range = c(0, 1))),
                 list(r = ang_full,  args = list(breaks = ang_brk,
                                                 col = ang_cols)))) {
  z <- terra::crop(lyr$r, win); terra::ext(z) <- ie
  do.call(terra::plot, c(list(z, add = TRUE, legend = FALSE, axes = FALSE,
                              maxcell = Inf), lyr$args))
}
graphics::rect(ie[1], ie[3], ie[2], ie[4], border = zoom_col, lwd = zoom_lwd)
graphics::rect(win[1], win[3], win[2], win[4], border = zoom_col,
               lwd = zoom_lwd)

# A wheel rather than a list of numbers: 0 degrees is up and the angle runs
# clockwise, so 180 is straight down the depth axis and 90 and 270 run around
# the circumference. Sectors with no wedge are directions that do not occur.
sz <- 0.20 * W
wc <- c(1.8 * sz, e[4] - 1.8 * sz)
graphics::rect(wc[1] - 1.7 * sz, wc[2] - 2.3 * sz,
               wc[1] + 1.7 * sz, wc[2] + 1.7 * sz, col = leg_bg, border = NA)
for (q in ang_found / 45) {
  tt <- seq((q * 45 - 22.5) * pi / 180, (q * 45 + 22.5) * pi / 180,
            length.out = 24)
  graphics::polygon(wc[1] + c(0.45 * sz * sin(tt), rev(sz * sin(tt))),
                    wc[2] + c(0.45 * sz * cos(tt), rev(sz * cos(tt))),
                    col = ang_cols[q + 1], border = NA)
  graphics::text(wc[1] + 1.35 * sz * sin(q * pi / 4),
                 wc[2] + 1.35 * sz * cos(q * pi / 4),
                 paste0(q * 45, "°"), col = "white", cex = 0.85)
}
graphics::text(wc[1], wc[2] - 1.95 * sz, "Angle (D8)", adj = c(0.5, 0.5),
               col = "white", cex = 0.95)
graphics::mtext("Root direction, shallow end", side = 3, line = 0.4)
```

![The D8 direction class of every skeleton pixel over the black root
field, for the shallow part of the tube with its topmost rows cropped
away. One window is outlined and magnified as an inset, and a color
wheel gives the directions that
occur.](Rootopia_Overview_vignette_files/figure-html/angle-panels-1.png)

Figure 16: Growth direction of each skeleton pixel, in the shallow part
of the example tube. Color is one of eight 45-degree direction classes
(D8), read from the wheel: 0 degrees is up the image, 180 degrees is
straight down the depth axis, and 90 and 270 degrees run around the
tube. Only directions that occur are on the wheel. The outlined window
is magnified in the inset.

``` r

graphics::par(op)
```

Knowing the growth direction and the depth map together shows how
eagerly roots grow downward when they meet an obstacle such as a tube
wall or a window.
[`deep_drive()`](https://jcunow.github.io/Rootopia/reference/deep_drive.md)
compares each root pixel’s direction with the direction in which depth
increases fastest at that point, and returns the share of root pixels
that follow it, between 0 and 1. The comparison counts only exact
agreement between the eight directions: a root growing slightly off the
steepest direction counts the same as one growing sideways. For the
example tube:

``` r

dd <- deep_drive(DepthMap = depth_map, RootMap = skl)

cat(sprintf("deep_drive: %.3f of root pixels head the deepest way\n", dd))
#> deep_drive: 0.279 of root pixels head the deepest way
```

Growth direction and
[`deep_drive()`](https://jcunow.github.io/Rootopia/reference/deep_drive.md)
need a depth gradient, so they apply to minirhizotrons and rhizotrons
but not to flatbed scans. Both can also be computed per depth interval.

### Comparing depth distributions

Mean rooting depth summarizes a profile by where the bulk of its roots
lies, but it says nothing about the shape of the profile. Two profiles
with the same mean rooting depth can differ completely: one with all
roots at intermediate depth, the other with roots near the surface and
again deep down. Such profiles take up water and nutrients from
different soil layers. Figure [17](#fig:profile-shapes) shows a
reference profile (blue) next to three others (orange): a bimodal
profile with the same mean rooting depth (solid), the same profile 10 cm
deeper (dotted), and a profile with equal root at every depth
(dot-dash).

``` r

z  <- seq(0, 60, by = 5)                    # 13 intervals, 5 cm each

# A surface-weighted reference, with no mass below 25 cm. Keeping the support
# in the upper half of the grid matters: a profile shifted past the bottom of
# the grid loses the mass that falls off, and renormalizing what is left
# changes its shape, so it is no longer the same profile moved down.
p0 <- exp(-abs(z - 10) / 7)
p0[z > 25] <- 0
reference <- p0 / sum(p0)

# Move the whole profile down by k intervals.
shift_by <- function(p, k) c(rep(0, k), head(p, length(p) - k))

shifted10 <- shift_by(reference, 2)         # 2 intervals = 10 cm
shifted35 <- shift_by(reference, 7)         # 7 intervals = 35 cm
even      <- rep(1 / length(z), length(z))  # equal root in every interval

# A two-layer profile: a surface mode and a second one at 45 cm. The weight on
# the deep mode is solved so this profile has exactly the reference's mean
# rooting depth -- same center of mass, different shape.
shallow <- exp(-z / 5);           shallow[z > 15] <- 0
deep    <- exp(-abs(z - 45) / 7); deep[z < 30]    <- 0
shallow <- shallow / sum(shallow)
deep    <- deep / sum(deep)

mean_depth <- function(p) sum(z * p)
w <- (mean_depth(reference) - mean_depth(shallow)) /
     (mean_depth(deep)      - mean_depth(shallow))
bimodal <- (1 - w) * shallow + w * deep

op <- graphics::par(mar = c(4, 4, 1, 1))
plot(reference, z, type = "l", col = "steelblue4", lwd = 2,
     ylim = rev(range(z)), xlim = c(0, max(reference, bimodal, shifted10)),
     xlab = "share of root length", ylab = "depth (cm)")
graphics::lines(bimodal,   z, col = "coral3", lwd = 2, lty = 1)
graphics::lines(shifted10, z, col = "coral3", lwd = 2, lty = 3)
graphics::lines(even,      z, col = "coral3", lwd = 2, lty = 4)
graphics::abline(h = mean_depth(reference), col = "grey60", lwd = 0.8)
graphics::legend("bottomright", bty = "n", lwd = 2, cex = 0.8,
                 col = c("steelblue4", rep("coral3", 3)), lty = c(1, 1, 3, 4),
                 legend = c("reference", "bimodal", "10 cm deeper",
                            "equal at all depths"))
```

![Root share per depth interval for a unimodal reference profile and a
bimodal profile, plotted with depth increasing downward. Both have the
same mean rooting
depth.](Rootopia_Overview_vignette_files/figure-html/profile-shapes-1.png)

Figure 17: Share of root length in each 5 cm depth interval for a
reference profile (blue) and three alternatives (orange): a bimodal
profile with the same mean rooting depth (solid), the reference 10 cm
deeper (dotted) and equal root at every depth (dot-dash). The gray line
is the mean rooting depth of the reference. Depth increases downward.

``` r

graphics::par(op)
```

The thin gray line marks the mean rooting depth of the reference, which
the bimodal profile shares.
[`compare_depth_distribution()`](https://jcunow.github.io/Rootopia/reference/compare_depth_distribution.md)
compares the whole distributions with the Wasserstein distance, also
called the earth-mover distance. It measures how much root has to be
moved, and how far, to turn one profile into the other, and is expressed
in centimeters of depth. Moving the same profile 10 cm deeper gives a
distance of 10 cm. Profiles of different shape give a distance that
reflects both how much of the root has to be moved and how far.

The distance can be read from the cumulative profiles: it is the area
between the two curves. In Figure [18](#fig:wasserstein), the reference
profile is compared with the same profile 10 and 35 cm deeper, with an
even profile, and with the bimodal profile from above.

``` r

# The package function, with the depth of each bin as `index` and no tail
# weighting, so every centimeter of depth counts the same. The result is in the
# units of `index`, which is centimeters here.
emd_cm <- function(a, b)
  compare_depth_distribution(a, b, metric = "wasserstein", index = z,
                             tail_weight = FALSE)

compare_panel <- function(b, label_b, title) {
  Fa <- cumsum(reference)
  Fb <- cumsum(b)
  plot(NA, xlim = c(0, 1), ylim = rev(range(z)),
       xlab = "cumulative share", ylab = "depth (cm)", main = title)
  graphics::polygon(c(Fa, rev(Fb)), c(z, rev(z)), col = "grey88",
                    border = NA)
  graphics::lines(Fa, z, col = "steelblue4", lwd = 2)
  graphics::lines(Fb, z, col = "coral3",     lwd = 2)
  graphics::legend("bottomright", bty = "n", lwd = 2, cex = 0.8,
                   col = c("steelblue4", "coral3"),
                   legend = c("reference", label_b))
  graphics::mtext(sprintf("%.1f cm to move", emd_cm(reference, b)),
                  side = 3, line = -1.3, cex = 0.75)
}

op <- graphics::par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
compare_panel(shifted10, "10 cm deeper",      "same shape, 10 cm down")
compare_panel(shifted35, "35 cm deeper",      "same shape, 35 cm down")
compare_panel(even, "equal at all depths",    "spread evenly")
compare_panel(bimodal, "bimodal",            "same mean depth, other shape")
```

![Four panels, each showing the cumulative share of root with depth for
a reference profile and a comparison profile, with the area between them
shaded: the same profile 10 cm deeper, 35 cm deeper, an even profile,
and a bimodal profile with the same mean rooting depth as the
reference.](Rootopia_Overview_vignette_files/figure-html/wasserstein-1.png)

Figure 18: The distance between two root profiles (Wasserstein or
earth-mover distance) is the shaded area between their cumulative
curves. Each panel compares the reference (blue) with another profile
(orange); the distance in cm, the average depth the root must move to
turn one profile into the other, is printed at the top.

``` r

graphics::par(op)
```

The bimodal profile has the same mean rooting depth as the reference,
yet the distance between them is 9.7 cm. The distributions are
normalized before the comparison, so the distance compares shape and
position only; differences in total root amount have to be reported
separately.

### Root turnover between sessions

Turnover describes how many roots are produced and lost between two
sessions. Standing root length can stay the same while the roots
themselves are replaced.
[`root_turnover()`](https://jcunow.github.io/Rootopia/reference/root_turnover.md)
works with two kinds of input.

- `method = "tc"` (timepoint comparison) takes segmented root images or
  skeletons of the same tube from two sessions and compares root
  amounts. It measures the net change, so it underestimates turnover
  when roots appear and disappear between sessions.
- `method = "dpc"` (decay, production, constant) takes one image in
  which every root pixel is labeled as decayed, newly produced or
  unchanged, as RootDetector produces from scans of two sessions. It
  separates production from loss, but also counts differences caused by
  imperfect matching, so it tends to overestimate turnover.

``` r

data(skl_Oulanka2023_Session01_T067)
t1 <- load_flexible_image(skl_Oulanka2023_Session01_T067,
                          output_format = "spatrast")
t2 <- load_flexible_image(skl_Oulanka2023_Session03_T067,
                          output_format = "spatrast")

root_turnover(img1 = t1, img2 = t2, method = "tc", tc_method = "kimura",
              dpi = dpi, unit = "cm")
#>   standingroot_t1 standingroot_t2 production newroot.per_t1
#> 1        35695.29        33619.31  -2075.975        -0.0582
#>   newroot.per_t2
#> 1        -0.0617
```

``` r

data(TurnoverDPC_data)
dpc <- load_flexible_image(TurnoverDPC_data, output_format = "spatrast",
                           scale = "none")
root_turnover(dpc, method = "dpc")
#>      tape constant production  decay newgrowth.ratio decay.ratio
#> 1 1763826   177422     246436 180452          0.5814      0.5042
#>   constant.ratio
#> 1         0.2936
```

### Soil color and texture

The RGB image also describes the soil. These analyses depend on the
color quality of the scans: scanners that render color inconsistently,
or mosaics whose frames were exposed differently, limit what they can
show.

[`classify_soil_rgb()`](https://jcunow.github.io/Rootopia/reference/classify_soil_rgb.md)
assigns every pixel to a material class by comparing its color with
reference colors in the CIELAB color space. The five default classes are
dark soil, red soil, root, silver tape and coarse debris. Pixels that
match no class closely, judged by a maximum distance per class, are left
unclassified. The default reference colors were calibrated on the
Oulanka 2023 minirhizotron scans, from one scanner, site and protocol,
so for other data they should be rebuilt with
[`build_soil_centroids()`](https://jcunow.github.io/Rootopia/reference/build_soil_centroids.md)
from colors picked in your own images. Dark and red soil lie close
together in color, about 10 CIELAB units apart in the defaults, so watch
the share of unclassified pixels when you separate them. A class is a
color category: the classification uses color only. Figure
[19](#fig:soil-classify) shows the class map beside the scan, and Figure
[20](#fig:soil-plot) how similar the classes are in color.

``` r

# downsample_fact speeds up the demo; drop it for full resolution
result <- classify_soil_rgb(rgb, downsample_fact = 4, verbose = FALSE)

# Raw beside classified over one window: a class map is only checkable against
# the colors it was derived from.
op <- graphics::par(mfrow = c(1, 2), mar = mar_p)
zoom_plot(rgb,        main = "Scan",       frac = 0.25, center = c(0.6, 0.45),
          overview = FALSE)
zoom_plot(result$map, main = "Classified", frac = 0.25, center = c(0.6, 0.45),
          overview = FALSE)
```

![The RGB scan and the class map side by side over the same window, so
each assigned class can be checked against the color it came
from.](Rootopia_Overview_vignette_files/figure-html/soil-classify-1.png)

Figure 19: The same window of the tube twice. Left: the RGB scan. Right:
each pixel assigned to a soil material class (for example dark soil, red
soil, root or tape); unmatched pixels are left unclassified.

``` r

graphics::par(op)
```

``` r

plot_soil_classification(result)
```

![Soil classification map beside a legend and a dendrogram of
inter-class distances in LAB color
space.](Rootopia_Overview_vignette_files/figure-html/soil-plot-1.png)

Figure 20: Soil classes and how similar they are in color. The tree
joins classes that lie close together in the perceptual CIELAB color
space at lower heights; classes joined only near the top differ most in
color.

[`analyze_soil_texture()`](https://jcunow.github.io/Rootopia/reference/analyze_soil_texture.md)
describes how brightness varies from pixel to pixel, which is what the
eye reads as a smooth or a coarse surface. It first converts the color
image to gray and reduces it to a small number of gray levels (`grays`).
Within a moving window (`window`), it then counts how often each pair of
gray levels occurs in neighboring pixels. This count is the gray-level
co-occurrence matrix (GLCM), and the **glcm** package summarizes it with
statistics. Variance is the spread of gray levels; second moment is high
when a few pairs of levels dominate, which means a uniform texture;
entropy is high when many pairs occur about equally often, which means
an irregular texture; correlation measures how well a pixel’s gray level
predicts that of its neighbor. Further statistics, such as contrast, are
available through `metrics`. The result is one raster per statistic,
each cell holding the value for the window centered on it (Figure
[21](#fig:soil-texture)).

``` r

tex <- analyze_soil_texture(
  rgb,
  grays   = 12,
  window  = c(5, 5),
  metrics = c("variance", "second_moment", "correlation", "entropy")
)
terra::plot(tex)
```

![Four GLCM texture rasters of the scan: variance, second moment,
correlation and
entropy.](Rootopia_Overview_vignette_files/figure-html/soil-texture-1.png)

Figure 21: Texture of the scan in a 5 x 5 pixel moving window (window,
adjustable), measured with four gray-level co-occurrence matrix (GLCM)
statistics: variance, second moment, correlation and entropy. Gray
levels are reduced to 12 (grays, adjustable) before the matrices are
built.

The soil directly around roots, the rhizosphere, can differ from the
bulk soil.
[`create_root_buffer()`](https://jcunow.github.io/Rootopia/reference/create_root_buffer.md)
draws a band of chosen width around every root, called the halo, so that
color or texture can be compared between roots, their halo and the
remaining soil. Figures [22](#fig:root-buffer-1) to
[24](#fig:root-buffer-3) show halos of 3 and 10 pixels, and Figure
[25](#fig:rgb-zones) compares the brightness of the three groups.

``` r

halo <- create_root_buffer(root_layer, width = 3, halo_only = TRUE,
                           kernel = "circle")
zoom_plot(halo, main = "Rhizosphere halo (width 3)", frac = 0.1)
```

![Rhizosphere halo of width 3 pixels around each root, with the
magnified region
outlined.](Rootopia_Overview_vignette_files/figure-html/root-buffer-1.png)

Figure 22: Halo only (roots excluded): the soil pixels within 3 pixels
of any root, measured over a square neighborhood (width, adjustable).
The outlined region is magnified in the next figure.

![The same halo magnified to native
resolution.](Rootopia_Overview_vignette_files/figure-html/root-buffer-2.png)

Figure 23: Magnified region of the 3-pixel halo above, at native
resolution.

``` r


# Same window as the 3 px halo above: default center and the same frac.
halo10 <- create_root_buffer(root_layer, width = 10, halo_only = TRUE,
                             kernel = "circle")
zoom_plot(halo10, main = "Rhizosphere halo (width 10)", frac = 0.1,
          overview = FALSE)
```

![The same window with a halo of width 10 pixels around each
root.](Rootopia_Overview_vignette_files/figure-html/root-buffer-3.png)

Figure 24: The same window with a 10-pixel halo (roots excluded).

``` r

# A 3 px halo with roots excluded, so the three groups do not overlap.
halo_only <- create_root_buffer(root_layer, width = 3, halo_only = TRUE,
                                kernel = "circle")

# The unweighted mean of the three channels. This is not luminosity: a
# perceptual luminance weights green far above blue, and `tube_coloration()`
# reports that weighted version. The unweighted mean is used here because the
# question is which channels differ, and a weighting would hide it.
bright <- terra::app(rgb_disp[[1:3]], fun = mean, na.rm = TRUE)
b <- terra::values(bright,     mat = FALSE)
r <- terra::values(root_layer, mat = FALSE) == 1
h <- terra::values(halo_only,  mat = FALSE) == 1
r[is.na(r)] <- FALSE
h[is.na(h)] <- FALSE

# Take the values, then drop NA, then thin: subsetting first means a group can
# never hand density() a missing value, and sampling values rather than indices
# avoids sample()'s behavior on a length-one vector.
set.seed(1)
pick <- function(sel, n = 40000) {
  v <- b[sel]
  v <- v[!is.na(v)]
  if (length(v) > n) sample(v, n) else v
}

groups <- list(root = pick(r), halo = pick(h), peat = pick(!r & !h))
dens   <- lapply(groups[vapply(groups, length, 1L) > 1L], stats::density)

plot(NA, xlim = range(unlist(lapply(dens, function(d) d$x))),
     ylim = c(0, max(vapply(dens, function(d) max(d$y), 1))),
     xlab = "brightness (mean of R, G, B)", ylab = "density", main = "")
cols <- c(root = "#C1440E", halo = "#2455A4", peat = "#8C6D46")
for (nm in names(dens)) graphics::lines(dens[[nm]], col = cols[[nm]], lwd = 2)
graphics::legend("topright", bty = "n", lwd = 2, col = cols[names(dens)],
                 legend = c(root = "root", halo = "halo around roots",
                            peat = "bulk peat")[names(dens)])
```

![Three density curves of pixel brightness: root pixels, the halo of
soil immediately around the roots, and the remaining bulk
peat.](Rootopia_Overview_vignette_files/figure-html/rgb-zones-1.png)

Figure 25: Distribution of pixel brightness (mean of the red, green and
blue values) for three groups: root pixels, the soil in the 3-pixel halo
around the roots (roots excluded), and all remaining soil (bulk peat).

## Part III: Flatbed scans

Flatbed scans of excavated, washed roots are the standard source for
morphological root traits such as length, diameter and their
distributions. They have no depth axis, but they show roots laid flat
and unobstructed, which also allows the branching structure to be
analyzed. Because the preparation differs from the tube workflow,
flatbed scans have a part of their own. Length, area and diameter use
the same functions as in Part I, with `geometry = "flat"` wherever depth
would be used. The table shows which preparation steps carry over.

| Step | Minirhizotron tubes (Part I) | Flatbed scans (this part) |
|----|----|----|
| Stitching frames | joins the overlapping frames of a tube | not used in this article |
| Segmentation | trained model, because soil images have low contrast | brightness threshold where the contrast is good (see “Segmenting the roots”) |
| Aligning sessions | crops sessions to the same band of the tube | not used: there is no tube to turn |
| Depth map and depth intervals | depth from the tube geometry | not used: there is no depth axis |
| Cleaning specks and holes | optional, used with care | used before the skeleton is computed |
| Skeleton | from the model or [`skeletonize_image()`](https://jcunow.github.io/Rootopia/reference/skeletonize_image.md) | [`skeletonize_image()`](https://jcunow.github.io/Rootopia/reference/skeletonize_image.md), then spur pruning |
| Branching structure | not shown in this article | [`branch_order_map()`](https://jcunow.github.io/Rootopia/reference/branch_order_map.md) and branch order |
| Length and diameter | [`root_length()`](https://jcunow.github.io/Rootopia/reference/root_length.md), [`root_diameter()`](https://jcunow.github.io/Rootopia/reference/root_diameter.md) | the same functions |

### Cleaning the segmented root image

Segmented flatbed images often contain isolated specks of a few pixels,
such as soil particles or dust, and small holes inside roots. Specks
would be counted as tiny separate roots, and holes become small loops in
the skeleton.
[`clean_image()`](https://jcunow.github.io/Rootopia/reference/clean_image.md)
removes both up to a chosen size. Figures [26](#fig:fb-clean-1) to
[28](#fig:fb-clean-3) show part of the example scan before and after
cleaning.

``` r

data(flatbed_scan_example)

seg_fb <- load_flexible_image(flatbed_scan_example, output_format = "spatrast",
                              scale = "binary", select_layer = 2)

# The top edge of the scan carries an artifact rather than root. Anything
# non-root that touches the roots can join otherwise separate roots into one
# component and move the base each path is measured from, so it goes before
# anything is traced.
e <- terra::ext(seg_fb)
seg_fb <- terra::crop(seg_fb, terra::ext(e[1], e[2], e[3],
                                        e[4] - 0.05 * (e[4] - e[3])))

fb_clean <- clean_image(seg_fb,
                        fill_holes_upto   = 50,
                        drop_objects_upto = 50,
                        protect_border    = FALSE)

# One window for every figure in this part, so the panels can be compared.
fb_frac <- 0.2
fb_ctr  <- c(0.7, 0.66)

zoom_plot(seg_fb,   main = "Before cleaning", frac = fb_frac,
          center = fb_ctr)
```

![Whole segmented flatbed scan with the magnified window
outlined.](Rootopia_Overview_vignette_files/figure-html/fb-clean-1.png)

Figure 26: Segmented flatbed scan before cleaning. The outlined window
is magnified in the next two figures.

![Magnified window before cleaning, with small specks
visible.](Rootopia_Overview_vignette_files/figure-html/fb-clean-2.png)

Figure 27: Magnified window before cleaning: small specks are visible.

``` r

zoom_plot(fb_clean, main = "After cleaning", frac = fb_frac, center = fb_ctr,
          overview = FALSE)
```

![Magnified window after cleaning, without
specks.](Rootopia_Overview_vignette_files/figure-html/fb-clean-3.png)

Figure 28: The same window after cleaning, which removes objects and
fills holes of up to 50 pixels (drop_objects_upto, fill_holes_upto;
adjustable).

### Skeleton and spur pruning

The skeleton of a cleaned image still carries short side branches,
spurs, where the outline of a root is uneven. They are not roots, but
each adds a tip and a branch point.
[`prune_skeleton()`](https://jcunow.github.io/Rootopia/reference/prune_skeleton.md)
removes terminal branches shorter than a chosen length. Figures
[29](#fig:fb-skeleton-1) and [30](#fig:fb-skeleton-2) compare the same
window before and after pruning.

``` r

fb_skl <- skeletonize_image(fb_clean, verbose = FALSE)

# The order map is built on the unpruned skeleton. Pruning removes short
# terminal branches, and which end of the order scale that affects depends on
# the scheme: under order_from_base, used below, terminal segments carry the
# highest numbers, so pruning first flattens the top of the classification.
# `prune_skeleton()` is still the right call before counting tips, and
# `prune_terminal_segments()` prunes inside the graph if you want both.
fb_skl_pruned <- prune_skeleton(fb_skl, mask = fb_clean, min_length = 50,
                                iter = 1)

prune_ctr <- fb_ctr + c(0.03, 0)
zoom_plot(fb_skl, main = "Before pruning", frac = fb_frac, center = prune_ctr,
          overview = FALSE)
```

![Magnified window of the flatbed skeleton with short spurs along the
roots.](Rootopia_Overview_vignette_files/figure-html/fb-skeleton-1.png)

Figure 29: Skeleton of the magnified window before pruning; short side
branches (spurs) run off the main roots.

``` r

zoom_plot(fb_skl_pruned, main = "After pruning", frac = fb_frac,
          center = prune_ctr, overview = FALSE)
```

![The same window after pruning, with the spurs
removed.](Rootopia_Overview_vignette_files/figure-html/fb-skeleton-2.png)

Figure 30: The same window after pruning, which removes terminal
branches shorter than 50 pixels (min_length, adjustable).

### From skeleton to branching structure

Branching structure is shown here for flatbed scans only.
[`branch_order_map()`](https://jcunow.github.io/Rootopia/reference/branch_order_map.md)
takes a skeleton and a segmented root image, so the function itself does
not depend on where the image came from, but the result is clearest
where a continuous root system, or a continuous fragment of one, is
visible, as in excavated roots. In a minirhizotron image a root can
leave the tube surface for a short stretch, which interrupts the path
along which branch order is counted.

[`branch_order_map()`](https://jcunow.github.io/Rootopia/reference/branch_order_map.md)
traces the skeleton into segments, the stretches of root between two
branch points or a branch point and a tip, and links them into a
branching network. One problem has to be solved on the way. Where two
roots cross in the image, the skeleton shows a point where four arms
meet, which looks like a branch point although nothing branched.

Rootopia separates the two cases by direction. At a point where four or
more arms meet, it pairs arms that continue in nearly opposite
directions, so that each root runs straight through the crossing; by
default, a root may bend by up to 60 degrees there. Arms that find no
partner are treated as branches. Where three arms meet, the point is
always a branch point, and the arm that best continues the parent root,
judged by straightness and diameter, is taken as the parent. Figure
[31](#fig:node-gallery-file) shows how this reads a set of synthetic
examples, each color one root.

``` r

# The segment graph over a whole tray is the slowest step in this article.
order_res <- branch_order_map(
  skel  = fb_skl,
  mask  = fb_clean,          # the segmented root image supplies diameters
  order = "order_from_base",
  unit  = "cm",
  dpi   = 1200
)
```

![Ten panels in two rows, each a synthetic node traced at default
settings. Each root is one hue, laterals are darker tones of the root
they leave, axes are drawn wider than branches, and the input
centerlines are dashed on top. The top row holds three three-arm
junctions, an axis with two forward-sweeping laterals, and a square
crossing. The bottom row holds a 20-degree crossing, the same crossing
with one root much thicker than the other, a crossing with two thin
laterals, a crossing with a lateral at 45 degrees, and three roots
meeting at one point with a stub on every
arm.](figures/node_gallery.png)

Figure 31: Ten synthetic junctions (points where center lines meet or
cross) as branch_order_map() reads them at default settings. Each hue is
one root, laterals are darker tones of the root they leave, and dashed
lines are the input center lines.

Very shallow crossings, below about 20 degrees, cannot be resolved: the
two center lines share several pixels, and the skeleton shows two
separate branch points instead of one crossing.

### Branch order

Branch order describes where a segment sits in the branching hierarchy.
Root ecology uses several classification schemes for this, which count
in opposite directions (Freschet *et al.* 2021): the developmental
approach counts outward from the base, the morphometric approach inward
from the tips, and the topological approach sums the links from the tips
inward (see their Fig. 4 and Box 1 for the definitions). Rootopia
computes four schemes at once, so a number is meaningful only together
with the scheme.

| Rootopia column | Counts from | Order 1 is | Corresponds to |
|----|----|----|----|
| `order_from_base` | the base outward, per root | the main axis | developmental approach |
| `strahler_order` | the tips inward, per segment | a terminal segment | morphometric approach |
| `order_from_tip` | the tips inward, per segment | a terminal segment | – |
| `root_max_order_from_tip` | the tips inward, per root | a root without branches | – |

`order_from_base` follows the developmental approach, but numbers the
main axis 1, where Freschet *et al.* (2021) number it 0.
`strahler_order` is the morphometric approach: terminal segments are 1,
and the order rises only where two segments of equal order meet.
`order_from_tip` instead rises at every branching, one above its highest
child, so it measures how deep the hierarchy goes;
`root_max_order_from_tip` carries that value along a whole root. The
topological approach, in which the order at the base equals the number
of tips, is not computed. Figure [32](#fig:orders-file) shows all four
schemes on one synthetic root system.

![The same synthetic branching system drawn four times, colored by
order_from_tip, strahler_order, order_from_base and
root_max_order_from_tip, with the orders each scheme produced printed
beneath.](figures/synthetic_orders.png)

Figure 32: One synthetic root system colored by each of the four branch
order schemes in the table above (order_from_tip, strahler_order,
order_from_base, root_max_order_from_tip). Color is the order of a
segment; the orders each scheme assigns are printed beneath.

The result of
[`branch_order_map()`](https://jcunow.github.io/Rootopia/reference/branch_order_map.md)
also contains, per segment, its length, diameter, number of tips and
branch points, summarized per order class.

### Root diameter

Root diameter, measured along the skeleton as in Part I, is one of the
main morphological traits of washed roots. Its distribution separates
fine from coarse roots, and
[`modal_peaks()`](https://jcunow.github.io/Rootopia/reference/modal_peaks.md)
finds the modes of the distribution where there is more than one. In the
example scan the distribution has one peak and a long tail toward coarse
roots (Figure [33](#fig:flatbed-diameter)).

``` r

diam_fb   <- root_diameter(fb_clean, skeleton_img = fb_skl_pruned,
                           unit = "cm", dpi = 1200, select_layer = NULL)
diam_vals <- diam_fb$diameters      # the per-skeleton-pixel values

cat(sprintf("diameter mean %.4f cm | sd %.4f | max %.4f cm\n",
            mean(diam_vals), stats::sd(diam_vals), max(diam_vals)))
#> diameter mean 0.0618 cm | sd 0.0164 | max 0.1108 cm

ggplot(data.frame(diameter = diam_vals), aes(x = diameter)) +
  geom_histogram(bins = 24, fill = "steelblue4", color = "white") +
  theme_minimal() +
  labs(x = "Diameter (cm)", y = "Count",
       title = "Root diameter distribution")
```

![Histogram of root diameters across the flatbed
window.](Rootopia_Overview_vignette_files/figure-html/flatbed-diameter-1.png)

Figure 33: Distribution of root diameters in the flatbed window, one
value per skeleton pixel.

Where two roots cross and the crossing cannot be resolved, the network
contains a closed loop that the plant did not grow.
[`network_metrics()`](https://jcunow.github.io/Rootopia/reference/network_metrics.md)
counts such loops, which makes it a quality check for the tracing: many
loops point to unresolved crossings or remaining holes in the segmented
root image.

## Reference

### What you can measure

The tables list the most commonly used outputs, not all of them; the
help page of each function describes its full output. Lengths, diameters
and depths follow the `unit` and `dpi` arguments; the tables assume
centimeters.

#### Per image or per depth interval

| Quantity | Unit | Meaning |
|----|----|----|
| `rootpx`, `voidpx` | pixels | root and non-root pixel counts |
| `rootpx.density` | % | root pixels as a share of the interval |
| `rootlength` | cm | skeleton length (Kimura *et al.* 1999) |
| `rootlength.density` | cm cm⁻² | root length per area of tube wall |
| `avg.diameter`, `max.diameter` | cm | root diameter along the skeleton |
| `root.surface.area` | cm² | surface area of the roots, as cylinders |
| `root.volume` | cm³ | volume of the roots, as cylinders |
| `deep_drive` | 0-1 | share of root pixels growing in the direction of fastest depth gain |
| `rcc`, `gcc`, `bcc` | fraction | share of red, green and blue in the mean color |

#### Per tube

| Quantity | Unit | Meaning |
|----|----|----|
| `mrd` | cm | mean rooting depth, weighted by root amount |
| `rootlength.fraction` | fraction | share of the total root length in an interval |
| Wasserstein distance | cm | difference between two depth distributions |
| `amplitude`, `offset`, `peak_position` | trait units, slice | sine fit around the tube circumference |

#### Per segment, from the branching network

| Quantity | Unit | Meaning |
|----|----|----|
| `length` | cm | segment length |
| `mean_diameter` | cm | mean diameter of the segment |
| `order_from_base`, `order_from_tip`, `strahler_order`, `root_max_order_from_tip` | count | branch order, by scheme |
| `n_tips`, `n_branch_points` | count | tips and branch points |

### Packages this builds on

Rootopia is mostly geometry and workflow. Much of the numerical work is
done by other packages, and knowing which one is behind a function tells
you where to look when you want to check a result.

| Package | What Rootopia uses it for | Required? |
|----|----|----|
| **terra** | every raster: reading, extents, [`zonal()`](https://rspatial.github.io/terra/reference/zonal.html), plotting | yes |
| **imager** | connected components, morphology, the distance transform behind [`root_diameter()`](https://jcunow.github.io/Rootopia/reference/root_diameter.md) | yes |
| **minpack.lm** | Levenberg-Marquardt fit in [`fit_sine_curve()`](https://jcunow.github.io/Rootopia/reference/fit_sine_curve.md) / [`rhythmicity()`](https://jcunow.github.io/Rootopia/reference/rhythmicity.md) | yes |
| **mclust** | Gaussian mixture clustering in [`modal_peaks()`](https://jcunow.github.io/Rootopia/reference/modal_peaks.md) | yes |
| **glcm** | the texture matrices in [`analyze_soil_texture()`](https://jcunow.github.io/Rootopia/reference/analyze_soil_texture.md) | yes |
| **imagefx** | phase and cross correlation in [`estimate_rotation_shift()`](https://jcunow.github.io/Rootopia/reference/estimate_rotation_shift.md) | yes |
| **raster** | the object type glcm and RStoolbox expect | yes |
| **dplyr**, **tidyr**, **stringr** | shaping the per-interval tables the wrappers return | yes |
| **landscapemetrics** | every metric in [`root_scape_metrics()`](https://jcunow.github.io/Rootopia/reference/root_scape_metrics.md) | suggested |
| **RStoolbox** | unsupervised classification in [`estimate_soil_surface()`](https://jcunow.github.io/Rootopia/reference/estimate_soil_surface.md) and [`estimate_rotation_center()`](https://jcunow.github.io/Rootopia/reference/estimate_rotation_center.md) | suggested |
| **png**, **tiff** | reading and writing those formats in stitching and overlays | suggested |
| **ggplot2** | figures in the vignettes only | suggested |

A suggested package is not installed with Rootopia. The functions that
need one check for it and stop with a message naming it rather than
failing further in, so a thin install still runs the depth-profile
workflow in Part I.

### Availability

Rootopia is an R package, available from
`https://github.com/jcunow/Rootopia` and not yet on CRAN. It requires R
\>= 4.1 for the native pipe and `terra` \>= 1.8.
[`help(package = "Rootopia")`](https://jcunow.github.io/Rootopia/reference)
lists every exported function with its arguments and return value, and
further worked examples ship with the package.

### References

Ding H, Meng L, Liu AC, *et al.* (2021) Likelihood-based tests for
detecting circadian rhythmicity and differential circadian patterns in
transcriptomic applications. *Briefings in Bioinformatics* 22: bbab224.
<doi:10.1093/bib/bbab224>

Freschet GT, Pagès L, Iversen CM, *et al.* (2021) A starting guide to
root ecology: strengthening ecological concepts and standardising root
classification, sampling, processing and trait measurements. *New
Phytologist* 232: 973-1122. <doi:10.1111/nph.17572>

Johnson MG, Tingey DT, Phillips DL, Storm MJ (2001) Advancing fine root
research with minirhizotrons. *Environmental and Experimental Botany*
45: 263-289. <doi:10.1016/S0098-8472(01)00077-6>

Kimura K, Kikuchi S, Yamasaki S (1999) Accurate root length measurement
by image analysis. *Plant and Soil* 216: 117-127.
<doi:10.1023/A:1004778925316>

Peters B, Blume-Werry G, Gillert A, *et al.* (2023) As good as human
experts in detecting plant roots in minirhizotron images but efficient
and reproducible: the convolutional neural network “RootDetector”.
*Scientific Reports* 13: 1399. <doi:10.1038/s41598-023-28400-x>

Smith AG, Han E, Petersen J, *et al.* (2022) RootPainter: deep learning
segmentation of biological images with corrective annotation. *New
Phytologist* 236: 774-791.

Tsang I, Percival-Alwyn L, Rawsthorne S, Cockram J, Leigh F, Atkinson JA
(2026) pyRootHair: machine learning accelerated software for
high-throughput phenotyping of plant root hair traits. *GigaScience* 15:
giaf141. <doi:10.1093/gigascience/giaf141>

Zhang TY, Suen CY (1984) A fast parallel algorithm for thinning digital
patterns. *Communications of the ACM* 27: 236-239.
<doi:10.1145/357994.358023>

#### Software

Entries as [`citation()`](https://rdrr.io/r/utils/citation.html) prints
them, with the package versions used here. Where a package names a paper
or a book instead of its manual, that is what is cited.

Barthelme S (2024) *imager: Image Processing Library Based on ‘CImg’*. R
package version 1.0.2.

Elzhov TV, Mullen KM, Spiess A, Bolker B (2023) *minpack.lm: R Interface
to the Levenberg-Marquardt Nonlinear Least-Squares Algorithm Found in
MINPACK, Plus Support for Bounds*. R package version 1.2-4.

Hesselbarth MHK, Sciaini M, With KA, Wiegand K, Nowosad J (2019)
landscapemetrics: an open-source R tool to calculate landscape metrics.
*Ecography* 42: 1648-1657.

Hijmans R (2025) *raster: Geographic Data Analysis and Modeling*. R
package version 3.6-31.

Hijmans R, Brown A, Barbosa M (2026) *terra: Spatial Data Analysis*. R
package version 1.9-11.

Müller K, Schwalb-Willmann J, Wegmann M, Leutner B (2024) RStoolbox: an
R package for remote sensing data analysis. *Methods in Ecology and
Evolution*. <doi:10.1111/2041-210X.14451>

Scrucca L, Fraley C, Murphy TB, Raftery AE (2023) *Model-Based
Clustering, Classification, and Density Estimation Using mclust in R*.
Chapman and Hall/CRC. <doi:10.1201/9781003277965>

Urbanek S (2022) *png: Read and write PNG images*. R package version
0.1-8.

Urbanek S, Johnson K (2023) *tiff: Read and Write TIFF Images*. R
package version 0.1-12.

Wickham H (2016) *ggplot2: Elegant Graphics for Data Analysis*.
Springer-Verlag, New York.

Wickham H (2025) *stringr: Simple, Consistent Wrappers for Common String
Operations*. R package version 1.6.0.

Wickham H, François R, Henry L, Müller K, Vaughan D (2023) *dplyr: A
Grammar of Data Manipulation*. R package version 1.1.4.

Wickham H, Vaughan D, Girlich M (2024) *tidyr: Tidy Messy Data*. R
package version 1.3.1.

Witsil AJ (2020) *imagefx: Extract Features from Images*. R package
version 0.4.1.

Zvoleff A (2020) *glcm: Calculate Textures from Grey-Level Co-Occurrence
Matrices (GLCMs)*. R package version 1.6.5.
