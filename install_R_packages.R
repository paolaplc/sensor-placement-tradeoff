# Installs the R packages used by the analysis. Run once:  Rscript install_R_packages.R
# INLA is not on CRAN, see https://www.r-inla.org/download-install
options(repos = c(
  CRAN = "https://cloud.r-project.org",
  INLA = "https://inla.r-inla-download.org/R/stable"
))

packages <- c("INLA", "inlabru", "fmesher", "sf",          # traffic model
              "ggplot2", "cowplot", "ragg", "scales", "viridisLite")   # figures
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, dependencies = TRUE)

stopifnot(all(vapply(packages, requireNamespace, logical(1), quietly = TRUE)))
cat("All packages are installed.\n")
