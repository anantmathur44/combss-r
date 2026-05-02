## Test environments

* macOS 14 (local), R 4.4.2 — `R CMD check --as-cran` clean
* GitHub Actions: ubuntu-latest (devel, release, oldrel-1), macos-latest, windows-latest

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new release, so the only NOTE is the standard
  "Maintainer: 'Sarat Moka <s.moka@unsw.edu.au>'" / new submission note.

(Locally, two additional NOTEs appear that do not occur on CRAN's
infrastructure: a Dropbox clock-skew warning about future file
timestamps, and an HTML validation note caused by the older `tidy`
shipped with the system. Both are absent on the GitHub Actions runners
and CRAN's reference machines.)

## Reverse dependencies

None (new package).
