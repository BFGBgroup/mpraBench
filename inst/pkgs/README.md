# Packages shipped with mpraBench

The two packages below are separate works by other authors. They are only available on GitHub and are shipped here as
complete source packages, so that mpraBench can install them without access to GitHub. They are installed as packages of
their own, and no code of theirs is part of mpraBench. Each keeps its own licence; the MIT licence of mpraBench does not
apply to them. Full licence texts are in `licenses/`.

| File | Authors | Source | Licence | Changes |
|---|---|---|---|---|
| `QuASAR_0.1.tar.gz` | Chris Harvey, Greg Moyerbrailean and Roger Pique-Regi; Copyright (c) 2014 Wayne State University | https://github.com/piquelab/QuASAR, commit a458b8a | MIT (`licenses/QuASAR_MIT.txt`) | `mpra/`, `scripts/` and the RStudio project file left out; R code and help pages unchanged |
| `atMPRA_1.7_nodata.tar.gz` | Dandi Qiao and Peter J. Castaldi | https://github.com/redaq/atMPRA, `atMPRA_1.7.tar.gz`, md5 01976fe118ef784f26c60ec58925bf16 | GPL-2 according to its DESCRIPTION; its GitHub repository carries the GPL-3 text (`licenses/atMPRA_GPL-2.txt`, `licenses/atMPRA_GPL-3.txt`) | modified on 2026-12-13 by the authors of mpraBench: example data (29 MB), vignettes and `build/` removed, `LazyData` and `Packaged` dropped from DESCRIPTION; R code and help pages unchanged |

Please cite Kalita et al. 2018 (QuASAR-MPRA) and Qiao et al. 2020 (atMPRA) when you use these methods.
