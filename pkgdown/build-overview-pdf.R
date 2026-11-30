# Render the Overview article to PDF and place it where pkgdown will publish it.
#
# pkgdown copies everything in pkgdown/assets/ to the site root, so the article
# can link to ../Rootopia_Overview.pdf. Run this before pkgdown::build_site().
#
# Needs a LaTeX installation. tinytex::install_tinytex() provides one if you
# have none, and tinytex::reinstall_tinytex() refreshes one that reports a new
# TeX Live release.
#
# This renders with the default pdflatex and the default serif. A specific
# font such as Georgia needs latex_engine: xelatex in the article's
# pdf_document2 block plus mainfont at its YAML top level -- mainfont is a
# pandoc variable, not a pdf_document2() argument. xelatex routes through
# xdvipdfmx, which is where an out-of-date TinyTeX tends to fail; for a serif
# close to Georgia without leaving pdflatex, add to the article's YAML:
#
#   header-includes:
#     - \usepackage{XCharter}

# Run this from the package root.
src <- "vignettes/Rootopia_Overview_vignette.Rmd"
if (!file.exists(src))
  stop("Run this from the package root; ", src, " is not here.", call. = FALSE)

# rmarkdown resolves output_dir against the input file's directory in some
# versions, so hand it an absolute path.
dir.create("pkgdown/assets", showWarnings = FALSE, recursive = TRUE)
out <- normalizePath("pkgdown/assets")

for (pkg in c("rmarkdown", "bookdown"))
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(pkg, " is required to render the PDF.", call. = FALSE)
if (!nzchar(Sys.which("pdflatex")) && !requireNamespace("tinytex", quietly = TRUE))
  stop("No LaTeX found. Install one, or run tinytex::install_tinytex().")

# bookdown's PDF format numbers figures and resolves \@ref(fig:...) in the text;
# the plain pdf_document would print "Figure ??" for every reference.
#
# `Rscript pkgdown/build-overview-pdf.R nocode` writes Rootopia_Overview_nocode.pdf:
# the same article with code chunks hidden. Figures and printed output stay.
nocode <- "nocode" %in% commandArgs(trailingOnly = TRUE)
fmt <- "bookdown::pdf_document2"
if (nocode) {
  # A format object replaces the YAML pdf_document2 block, so repeat its options.
  fmt <- bookdown::pdf_document2(toc = TRUE, toc_depth = 3, fig_width = 5)
  fmt$knitr$opts_chunk$echo <- FALSE
  # Empty source hook: drops code blocks even where a chunk option or the
  # article's own setup chunk turns echo back on.
  fmt$knitr$knit_hooks$source <- function(x, options) ""
}
pdf_name <- if (nocode) "Rootopia_Overview_nocode.pdf" else "Rootopia_Overview.pdf"

rmarkdown::render(
  input         = src,
  output_format = fmt,
  output_file   = pdf_name,
  output_dir    = out,
  quiet         = FALSE
)

message("Wrote ", file.path(out, pdf_name))