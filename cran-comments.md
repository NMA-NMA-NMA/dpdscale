## Test environments

* Local Windows 11 x64, R 4.5.2
* win-builder, R-devel
* GitHub Actions: Windows, macOS and Ubuntu (R release, R-devel, R oldrel)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Changes in this version

* The DOI of the preprint cited in the DESCRIPTION, the CITATION file, the
  help pages and the vignette has been updated, as the previous one no
  longer resolves.
* As requested in the review of version 0.1.0, the graphical parameters
  changed in the vignette are restored with `oldpar <- par(...)` and
  `par(oldpar)`.

## Additional comments

The URLs of the data set `rainfall` are still given as text in the help
pages, as data.gov.in is not always reachable from the URL checks.
