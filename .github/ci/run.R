phase <- commandArgs(trailingOnly = TRUE)[[1L]]
snapshot <- "https://packagemanager.posit.co/cran/2026-07-29"
lockfile <- ".github/ci/linux-lock.json"
check_args <- c("--no-manual", "--as-cran")
stan_version <- "2.40.0"
stan_root <- file.path(getwd(), ".ci-stan")
stan_path <- file.path(stan_root, paste0("cmdstan-", stan_version))
Sys.setenv(CMDSTAN = stan_path)
Sys.setenv(
  "_R_CHECK_CRAN_INCOMING_REMOTE_" = "false",
  NOT_CRAN = "true"
)

if (phase %in% c("lock", "restore")) {
  stopifnot(getRversion() == "4.5.0")
  options(repos = c(CRAN = snapshot, cmdstanr = "https://mc-stan.org/r-packages/"))
  library_dir <- Sys.getenv("R_LIBS_USER")
  stopifnot(nzchar(library_dir))
  dir.create(library_dir, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(library_dir, .libPaths()))
  if (!requireNamespace("pak", quietly = TRUE)) {
    install.packages("pak", lib = library_dir, type = "source")
  }
  if (phase == "lock") {
    pak::lockfile_create(
      c("deps::.", "any::pkgdown", "any::rcmdcheck", "any::cmdstanr"),
      lockfile = lockfile,
      dependencies = c("Depends", "Imports", "LinkingTo", "Suggests", "Config/Needs/website")
    )
    quit(save = "no")
  }
  pak::lockfile_install(lockfile, lib = library_dir)
} else if (phase == "stan") {
  cmdstanr::check_cmdstan_toolchain()
  compiler <- if (.Platform$OS.type == "windows") "stanc.exe" else "stanc"
  if (!file.exists(file.path(stan_path, "bin", compiler))) {
    dir.create(stan_root, showWarnings = FALSE)
    cmdstanr::install_cmdstan(dir = stan_root, version = stan_version, cores = 2L)
  }
  cmdstanr::set_cmdstan_path(stan_path)
  stopifnot(as.character(cmdstanr::cmdstan_version()) == stan_version)
} else if (phase == "check") {
  rcmdcheck::rcmdcheck(args = check_args, error_on = "warning", check_dir = "_ci-check")
} else if (phase == "site") {
  status <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "."))
  if (status != 0L) quit(status = status)
  pkgdown::build_site(
    override = list(destination = "_site"),
    new_process = FALSE,
    install = FALSE,
    quiet = FALSE,
    preview = FALSE
  )
} else {
  stop("Unknown CI phase: ", phase)
}
