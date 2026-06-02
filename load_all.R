# Load the dynIRT core model into the current session.
#
# Usage (from the project root):
#   source("load_all.R")
# then call fit_sirt_group_rw(), simulate_data(), etc.
#
# This sources the canonical implementation in R/ in dependency order. It
# replaces the old per-script source("dynIRT-rw/jason_SIRT_group.R") calls.

local({
  root <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) getwd())
  files <- c(
    "R/dependencies.R",      # package loading; must come first
    "R/sampling-helpers.R",  # Gibbs full-conditional samplers
    "R/sampler.R",           # fit_sirt_* entry points
    "R/simulate.R",          # data-generating processes
    "R/recovery.R"           # evaluation / ranking utilities
  )
  for (f in files) source(file.path(root, f))
  message("dynIRT core loaded: ", paste(basename(files), collapse = ", "))
})
