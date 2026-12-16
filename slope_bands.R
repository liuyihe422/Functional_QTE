script_file <- if (sys.nframe() > 0L) sys.frame(1)$ofile else sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
slope_code_dir <- dirname(normalizePath(script_file))

slope_bands <- function(N = c(400L, 800L), q = seq_len(as.integer(Sys.getenv("SIM_Q", 200))), B = 1000L, level = 0.95, out = "results", saved = NULL) {
  stopifnot(identical(as.numeric(level), 0.95))
  code <- slope_code_dir
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (is.null(saved)) {
    stopifnot(length(N) > 0L, all(N > 1), length(q) > 0L, all(q >= 1), B >= 2, level > 0, level < 1)
    suppressMessages({library(mvtnorm); library(quantreg); library(parallel)})
    source(file.path(code, "FCBPS.R")); source(file.path(code, "npFCBPS.R"))
    grab <- function(f, names) { env <- new.env(); for (e in parse(file.path(code, f)))
      if (is.call(e) && as.character(e[[1]]) %in% c("=", "<-") && as.character(e[[2]])[1] %in% names) eval(e, env); env }
    e1 <- grab("setting_1.R", c("getFPC", "getC_ln", "getX", "getY_quantile", "FPCA"))
    c_np <- as.numeric(Sys.getenv("NP_C", "0.01"))
    cores <- max(1L, parallel::detectCores() - 1L, na.rm = TRUE)
    tgrid <- 0:50/50; taus <- c(0.25, 0.5, 0.75)
    rows <- vector("list", length(N))
    files <- character()
    al <- (1 - level) / 2
    for (sample_index in seq_along(N)) {
      n <- N[sample_index]
      repetitions <- vector("list", length(q))
      for (replicate_index in seq_along(q)) {
        replicate_id <- q[replicate_index]
        set.seed(2025 + replicate_id)
        C <- rmvnorm(n, rep(0, 6), diag(6)); FPC <- e1$getFPC(C)$A; conf <- e1$getC_ln(C)$C
        X <- e1$getX(FPC, tgrid)$X; Y <- e1$getY_quantile(FPC, conf, taus = taus)$Y
        L <- e1$FPCA(X, 0.95)$L
        fpca_L <- function(X, L) { dX <- sweep(X, 2, colMeans(X)); ev <- eigen(cov(dX), symmetric = TRUE)
          efn <- ev$vectors[, 1:L, drop = FALSE] * sqrt(ncol(X)); list(scr = dX %*% efn / ncol(X), efn = efn) }
        slopes <- function(X, Y, conf) {   # array [t, tau, method]
          f <- fpca_L(X, L)
          w <- list(para = FCBPS(f$scr, conf)$weights, np = npFCBPS.Functional(f$scr, conf, rho = c_np / nrow(X))$w)
          out <- array(NA, c(length(tgrid), 3, 2), dimnames = list(NULL, taus, names(w)))
          for (m in names(w)) for (j in 1:3) out[, j, m] <- f$efn %*% coef(rq(Y ~ f$scr, tau = taus[j], weights = w[[m]]))[-1]
          out
        }
        set.seed(200000 + replicate_id); idx <- replicate(B, sample.int(n, n, replace = TRUE))
        bt <- mclapply(seq_len(B), function(b) { i <- idx[, b]
          tryCatch(slopes(X[i, ], Y[i], conf[i, , drop = FALSE]), error = function(e) NULL) }, mc.cores = min(B, cores))
        if (sum(!vapply(bt, is.null, TRUE)) < 2L) stop("Too few successful bootstrap draws")
        bt <- simplify2array(bt[!vapply(bt, is.null, TRUE)])
        beta <- drop(e1$getX(matrix(c(2, 1, 0.5, 0.5, 0, 0), 1), tgrid)$X)
        r <- list(N=n, q=replicate_id, L=L, level=level, tgrid=tgrid, taus=taus, beta=beta, boot=bt)
        lower <- apply(bt, 1:3, quantile, al)
        upper <- apply(bt, 1:3, quantile, 1 - al)
        covered <- lower <= beta & beta <= upper
        repetitions[[replicate_index]] <- data.frame(
          N = n, level = level,
          expand.grid(t = tgrid, tau = taus, method = dimnames(bt)[[3]]),
          covered = as.vector(covered), length = as.vector(upper - lower))
        if (replicate_id == 1L || length(q) == 1L) {
          file <- file.path(out, sprintf("bands_N%d.rds", n))
          saveRDS(r, file)
          files <- c(files, file)
        }
      }
      draws <- do.call(rbind, repetitions)
      summary <- aggregate(cbind(covered, length) ~ N + level + t + tau + method, draws, mean)
      summary$coverage <- 100 * summary$covered
      summary$covered <- NULL
      summary$n_rep <- length(q)
      rows[[sample_index]] <- summary
    }
    write.csv(do.call(rbind, rows), file.path(out, "slope_coverage.csv"), row.names = FALSE)
    if (nzchar(Sys.getenv("NO_PLOT"))) return(invisible(files))
  } else {
    files <- Sys.glob(file.path(saved, "bands_N*.rds"))
    if (!length(files)) stop("No saved slope bands in ", saved)
  }
  figure_dir <- file.path(out, "Slope_Boostrap_Figure")
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  for (f in files) {
    r <- readRDS(f)
    al <- (1 - level) / 2
    bt <- r$boot
    for (j in 1:3) {
      bp <- apply(bt[, j, "para", ], 1, quantile, c(al, 1 - al)); bn <- apply(bt[, j, "np", ], 1, quantile, c(al, 1 - al))
      stem <- file.path(figure_dir, sprintf("%sbootstrap%d", r$taus[j], r$N))
      for (ext in c("png", "pdf")) {
        if (ext == "png") png(paste0(stem, ".png"), width = 3000, height = 1800, res = 300)
        else pdf(paste0(stem, ".pdf"), width = 10, height = 6, useDingbats = FALSE)
        par(mar = c(4.5, 4.5, 1, 1))
        plot(r$tgrid, r$beta, type = "l", lwd = 2, ylim = range(bp, bn, r$beta), xlab = "t", ylab = expression(beta[tau](t)))
        matlines(r$tgrid, t(bp), lty = 2, lwd = 2, col = 1); matlines(r$tgrid, t(bn), lty = 3, lwd = 2, col = 1)
        legend("topright", c("True", "Para", "Np"), lty = 1:3, lwd = 2, bty = "n")
        dev.off()
      }
      cat(sprintf("N=%d tau=%.2f B=%d: truth inside Para band at %d/51 points, Np band at %d/51; mean width Para %.2f Np %.2f\n",
        r$N, r$taus[j], dim(bt)[4], sum(r$beta >= bp[1, ] & r$beta <= bp[2, ]), sum(r$beta >= bn[1, ] & r$beta <= bn[2, ]),
        mean(bp[2, ] - bp[1, ]), mean(bn[2, ] - bn[1, ])))
    }
  }
  invisible(files)
}

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE)
  if (!length(a)) slope_bands() else if (a[1] == "plot") {
    stopifnot(length(a) >= 2)
    slope_bands(saved = a[2], out = if (length(a) >= 3) a[3] else a[2])
  } else {
    slope_bands(as.integer(a[1]), if (length(a)>=2) as.integer(a[2]) else seq_len(as.integer(Sys.getenv("SIM_Q", 200))),
                if (length(a)>=3) as.integer(a[3]) else 1000L,
                if (length(a)>=4) as.numeric(a[4]) else 0.95,
                if (length(a)>=5) a[5] else ".")
  }
}
