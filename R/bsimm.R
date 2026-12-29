#' Fit a Bayesian stable isotope mixing model
#'
#' The main entry point. Builds a bespoke Stan program for the requested
#' model (see [make_stancode()]), compiles it, and draws posterior samples
#' via MCMC (`cmdstanr` preferred, `rstan` as a fallback).
#'
#' @inheritParams make_stancode
#' @param backend One of `"auto"` (default: uses `cmdstanr` if installed,
#'   otherwise falls back to `rstan`; errors if neither is installed),
#'   `"cmdstanr"`, or `"rstan"` (the latter two force that specific
#'   backend, erroring if it isn't installed).
#' @param chains Positive integer, number of MCMC chains (default 4).
#' @param iter_warmup Positive integer, warmup iterations per chain (default
#'   1000).
#' @param iter_sampling Positive integer, post-warmup sampling iterations
#'   per chain (default 1000).
#' @param seed Optional integer seed.
#' @param cores Positive integer, number of cores for parallel chains
#'   (default `getOption("mc.cores", 1)`).
#' @param refresh How often to print sampler progress (in iterations);
#'   default lets the backend choose.
#' @param ... Further arguments passed on to `cmdstanr`'s
#'   `$sample()` or `rstan::stan()`, depending on `backend`. Some such
#'   arguments are backend-specific and not portable between the two.
#' @return An object of class `bsimms_fit`: a list with elements `fit` (the
#'   raw backend fit object), `backend`, `spec` (internal model
#'   specification), `stancode`, `standata`, `prior`, and `call`.
#' @inherit make_stancode references
#' @export
#' @examplesIf rlang::is_installed("cmdstanr") || (rlang::is_installed("rstan", version = "2.26") && !identical(.Platform$OS.type, "windows"))
#' \donttest{
#' sim <- simulate_bsimms_data(
#'   ~1,
#'   n_mixture_obs = 10,
#'   source_names = c("Beaver", "Deer", "Hare"),
#'   isotope_names = c("d13C", "d15N"),
#'   seed = 1
#' )
#' fit <- bsimm(
#'   sim$formula,
#'   mixture_data = sim$mixture_data,
#'   source_data = sim$source_data,
#'   tdf_data = sim$tdf_data,
#'   isotope_names = sim$isotope_names,
#'   source_means_sds = sim$source_means_sds,
#'   tdf_means_sds = sim$tdf_means_sds,
#'   conc_dep = sim$conc_dep,
#'   error_structure = sim$error_structure,
#'   source_col = sim$source_col,
#'   chains = 2,
#'   iter_warmup = 500,
#'   iter_sampling = 500
#' )
#' }
bsimm <- function(
  formula,
  mixture_data,
  source_data,
  tdf_data,
  isotope_names,
  source_means_sds = FALSE,
  tdf_means_sds = TRUE,
  conc_dep = FALSE,
  center = TRUE,
  scale = TRUE,
  error_structure = c("process_residual", "process_only", "residual_only"),
  prior = NULL,
  source_col = "Source",
  backend = c("auto", "cmdstanr", "rstan"),
  chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  seed = NULL,
  cores = getOption("mc.cores", 1),
  refresh = NULL,
  ...
) {
  error_structure <- rlang::arg_match(error_structure)
  backend <- rlang::arg_match(backend)
  mc <- match.call()

  spec <- build_bsimms_spec(
    formula = formula,
    mixture_data = mixture_data,
    source_data = source_data,
    tdf_data = tdf_data,
    isotope_names = isotope_names,
    source_means_sds = source_means_sds,
    tdf_means_sds = tdf_means_sds,
    conc_dep = conc_dep,
    center = center,
    scale = scale,
    error_structure = error_structure,
    source_col = source_col
  )
  prior_df <- merge_bsimms_prior(default_bsimms_prior(spec), prior, spec)
  code <- bsimms_stancode_from_spec(spec, prior_df)
  class(code) <- c("bsimms_stancode", "character")
  sdata <- standata_from_spec(spec, prior_df)
  class(sdata) <- c("bsimms_standata", "list")

  backend <- resolve_backend(backend)

  fit <- if (backend == "cmdstanr") {
    fit_cmdstanr(
      code,
      sdata,
      chains,
      iter_warmup,
      iter_sampling,
      seed,
      cores,
      refresh,
      ...
    )
  } else {
    fit_rstan(
      code,
      sdata,
      chains,
      iter_warmup,
      iter_sampling,
      seed,
      cores,
      refresh,
      ...
    )
  }

  structure(
    list(
      fit = fit,
      backend = backend,
      spec = spec,
      stancode = code,
      standata = sdata,
      prior = prior_df,
      call = mc
    ),
    class = "bsimms_fit"
  )
}

#' Which Stan backend is installed at an eligible version (`cmdstanr`
#' preferred, `rstan` as a fallback).
#'
#' @return `"cmdstanr"` or `"rstan"` if an eligible installation is found,
#'   or `NULL` if neither is available.
#' @noRd
available_backend <- function() {
  if (rlang::is_installed("cmdstanr")) {
    return("cmdstanr")
  }
  ## The "2.26" floor must match the `rstan (>= 2.26)` requirement in
  ## DESCRIPTION.
  if (rlang::is_installed("rstan", version = "2.26")) {
    return("rstan")
  }
  NULL
}

#' Resolve `bsimm()`'s `backend = "auto"` into a concrete, installed
#' backend (`cmdstanr` preferred, `rstan` as a fallback), or validate that
#' an explicitly requested backend is actually installed and, for
#' `rstan`, meets `bsimms`'s minimum version requirement.
#'
#' @param backend `"auto"`, `"cmdstanr"`, or `"rstan"`.
#' @return `"cmdstanr"` or `"rstan"`.
#' @noRd
resolve_backend <- function(backend) {
  if (backend == "auto") {
    backend_found <- available_backend()
    if (!is.null(backend_found)) {
      return(backend_found)
    }
    cli::cli_abort(
      c(
        paste0(
          "Fitting requires either {.pkg cmdstanr} or {.pkg rstan} to be ",
          "installed."
        ),
        "*" = "{.code install.packages(\"rstan\")}",
        "*" = "or",
        "*" = paste0(
          "{.code install.packages(\"cmdstanr\", ",
          "repos = c(\"https://mc-stan.org/r-packages/\", ",
          "getOption(\"repos\")))}"
        ),
        "*" = "{.code cmdstanr::install_cmdstan()}",
        "i" = paste0(
          "You can still call {.fn make_stancode}/{.fn make_standata} ",
          "and fit the model yourself."
        )
      ),
      call = NULL
    )
  }
  rlang::check_installed(
    backend,
    version = if (identical(backend, "rstan")) "2.26" else NULL,
    reason = paste0("to use `backend = \"", backend, "\"`.")
  )
  backend
}

#' Compile and sample a model via `cmdstanr`.
#'
#' @param code A `bsimms_stancode` string (as returned by
#'   `bsimms_stancode_from_spec()`).
#' @param sdata A `bsimms_standata` list (as returned by
#'   `standata_from_spec()`).
#' @param chains,iter_warmup,iter_sampling,seed,cores,refresh Same meaning
#'   as the corresponding arguments of `bsimm()`.
#' @param ... Further arguments passed on to `cmdstanr`'s `$sample()`.
#' @return The `CmdStanMCMC` fit object returned by `$sample()`.
#' @noRd
fit_cmdstanr <- function(
  code,
  sdata,
  chains,
  iter_warmup,
  iter_sampling,
  seed,
  cores,
  refresh,
  ...
) {
  stan_file <- cmdstanr::write_stan_file(unclass(code))
  mod <- cmdstanr::cmdstan_model(stan_file)
  args <- list(
    data = unclass(sdata),
    chains = chains,
    parallel_chains = max(1, cores),
    iter_warmup = iter_warmup,
    iter_sampling = iter_sampling
  )
  if (!is.null(seed)) {
    args$seed <- seed
  }
  if (!is.null(refresh)) {
    args$refresh <- refresh
  }
  do.call(mod$sample, c(args, list(...)))
}

#' Compile and sample a model via `rstan`.
#'
#' @param code A `bsimms_stancode` string (as returned by
#'   `bsimms_stancode_from_spec()`).
#' @param sdata A `bsimms_standata` list (as returned by
#'   `standata_from_spec()`).
#' @param chains,iter_warmup,iter_sampling,seed,cores,refresh Same meaning
#'   as the corresponding arguments of `bsimm()` (`iter_warmup`/
#'   `iter_sampling` combined into `rstan::stan()`'s `iter`/`warmup`).
#' @param ... Further arguments passed on to `rstan::stan()`.
#' @return The `stanfit` object returned by `rstan::stan()`.
#' @noRd
fit_rstan <- function(
  code,
  sdata,
  chains,
  iter_warmup,
  iter_sampling,
  seed,
  cores,
  refresh,
  ...
) {
  args <- list(
    model_code = unclass(code),
    data = unclass(sdata),
    chains = chains,
    iter = iter_warmup + iter_sampling,
    warmup = iter_warmup,
    cores = max(1, cores)
  )
  if (!is.null(seed)) {
    args$seed <- seed
  }
  if (!is.null(refresh)) {
    args$refresh <- refresh
  }
  do.call(rstan::stan, c(args, list(...)))
}
