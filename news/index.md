# Changelog

## Rootopia 1.1.0

Beta release, available from the GitHub repository only. Not submitted
to CRAN.

- Requires R \>= 4.1 (the package uses the native `|>` pipe) and `terra`
  \>= 1.8.
- [`rhythmicity()`](https://jcunow.github.io/Rootopia/reference/rhythmicity.md)
  returns the position of the fitted peak as `peak_position`. Earlier
  GitHub versions named this element `peakTime`, so code that reads it
  must use the new name.
