# With no N argument, launch independent runs so each releases its memory on exit.
run_default_sizes <- function(script) {
  if (length(commandArgs(TRUE))) return(invisible(NULL))
  root <- getwd()
  on.exit(setwd(root))
  for (n in c(400L, 800L)) {
    out <- file.path(root, paste0(tools::file_path_sans_ext(basename(script)), "_N", n))
    if (!dir.exists(out) && !dir.create(out)) stop("Cannot create ", out)
    setwd(out)
    status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(script), n))
    if (status != 0L) stop("Simulation failed for N=", n, " in ", out)
  }
  quit(save = "no")
}

# Rscript simulation_main.R [results directory]; defaults to ./results
# Setting scripts source this file only for run_default_sizes().
if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) > 1L) stop("Usage: Rscript simulation_main.R [results directory]")
  script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  code <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))
  out <- if (length(args)) args[1] else "results"
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create ", out)
  setwd(out)
  out <- getwd()
  run_script <- function(script, args = character()) {
    message("Running ", script)
    status <- system2(file.path(R.home("bin"), "Rscript"),
                      shQuote(c(file.path(code, script), args)))
    if (status != 0L) stop("Simulation failed in ", script)
  }
  for (script in c("setting_1.R", "setting_23.R", "setting_45.R", "setting_6.R")) {
    run_script(script)
  }
  files <- Sys.glob(file.path(out, "setting_*_N*", "simu*_N*_*.xlsx"))
  rds <- Sys.glob(file.path(out, "setting_*_N*", "simu*_N*_*_ise.rds"))
  # Prefer current RDS tables when a directory also contains older Excel output.
  files <- c(rds, files[!sub("\\.xlsx$", "_ise.rds", files) %in% rds])
  if (!length(files)) stop("No simulation tables found under ", out)
  rows <- lapply(files, function(f) {
    stem <- sub("(_ise\\.rds|\\.xlsx)$", "", basename(f))
    m <- regmatches(stem, regexec("^(simu[1-6])_N([0-9]+)_([0-9.]+)_([1-4])(_Hetero)?$", stem))[[1]]
    if (!length(m)) stop("Unexpected simulation filename: ", f)
    d <- if (endsWith(f, ".rds")) readRDS(f) else openxlsx::read.xlsx(f)
    data.frame(setting = m[2], N = as.integer(m[3]), tau = as.numeric(m[4]),
               combo = as.integer(m[5]), het = m[6] != "", d, check.names = FALSE)
  })
  tab <- do.call(rbind, rows)
  tab$PVE_star <- ifelse(tab$combo <= 2, 0.95, 0.99)
  tab$PVE <- ifelse(tab$combo %% 2 == 1, 0.95, 0.99)
  tab <- tab[order(tab$setting, tab$het, tab$N, tab$tau, tab$combo), ]
  write.csv(tab, file.path(out, "ise_tables.csv"), row.names = FALSE)
  message(nrow(tab), " rows written to ", file.path(out, "ise_tables.csv"))
  run_script("weights_diagnosis.R", out)

  source(file.path(code, "slope_bands.R"))
  slope_bands(out = out, B = as.integer(Sys.getenv("SLOPE_B", 1000)))

  source(file.path(code, "pairs_tables.R"))
  pairs_tables(out = out, N = c(400L, 800L), q_to = as.integer(Sys.getenv("SIM_Q", 200)))
}
