skip_if_no_backend <- function() {
  backend <- available_backend()
  if (is.null(backend)) {
    testthat::skip("cmdstanr or rstan required")
  }
  ## rstan model compilation is unreliably slow/fragile on Windows (same
  ## reasoning as the explicit-rstan tests' own skip_on_os("windows")) --
  ## without cmdstanr, resolve_backend("auto") would fall back to rstan,
  ## hitting that same fragility for a test that doesn't even care which
  ## backend runs it. Confirmed directly on win-builder.
  if (identical(backend, "rstan")) {
    testthat::skip_on_os("windows")
  }
}
