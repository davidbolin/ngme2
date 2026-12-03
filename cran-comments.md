# CRAN submission for ngme2 1.0.2

This patch updates ngme2 1.0.1. It corrects NIG parameter traces and intervals,
SGLD trajectory extraction, and the continuation of fitted chains. It also
updates convergence diagnostics and their documentation.

## Checks on the submission tarball

The ngme2_1.0.2.tar.gz source archive was built with R CMD build.
Its SHA-256 digest is
`25424f4ca49b1ae843043d3ca8a9d9d082aaa4bc02e0aa8b69256b98fe82b27c`.

Both runs used R CMD check --as-cran on macOS arm64 with R 4.6.0.

| Build configuration | Errors | Warnings | Notes |
| --- | ---: | ---: | ---: |
| Homebrew R with its detected libomp | 0 | 1 | 1 |
| Same R installation, serial build (NGME_SKIP_LIBOMP_LINK=1) | 0 | 0 | 1 |

Examples, tests, vignette rebuilding and PDF manual generation passed in
both runs. The Homebrew OpenMP build warned about the compiler flag
`-fopenmp` added when Homebrew libomp is detected and R supplies no OpenMP
C++ flags. Both runs noted that the local HTML validator was outdated and
the R package V8 was unavailable for checking math rendering. Optional
Suggested packages were not forced. INLA, inlabru, plyr, viridis, lme4,
plotly, MetricGraph, zoo, mvtnorm, kableExtra and reshape2 were unavailable.
