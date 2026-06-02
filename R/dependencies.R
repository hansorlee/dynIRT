# Package dependencies for the dynIRT core model.
# Source this first (load_all.R does so automatically).
#
required_packages <- c("pgdraw", "extraDistr", "Matrix", "progress", "mgcv")

invisible(lapply(required_packages, function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
  library(pkg, character.only = TRUE)
}))
