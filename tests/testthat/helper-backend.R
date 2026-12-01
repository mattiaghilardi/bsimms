skip_if_no_backend <- function() {
  has_cmdstanr <- requireNamespace("cmdstanr", quietly = TRUE)
  has_rstan <- requireNamespace("rstan", quietly = TRUE)
  if (!has_cmdstanr && !has_rstan) {
    testthat::skip("cmdstanr or rstan required")
  }
  ## rstan model compilation is unreliably slow/fragile on Windows (same
  ## reasoning as the explicit-rstan tests' own skip_on_os("windows")) --
  ## without cmdstanr, resolve_backend("auto") would fall back to rstan,
  ## hitting that same fragility for a test that doesn't even care which
  ## backend runs it. Confirmed directly on win-builder.
  if (!has_cmdstanr) {
    testthat::skip_on_os("windows")
  }
}
