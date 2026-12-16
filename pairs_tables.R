script_file <- if (sys.nframe() > 0L) sys.frame(1)$ofile else sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
pairs_code_dir <- dirname(normalizePath(script_file))

pairs_tables <- function(out = "results", N = NULL, q_from = 1L, q_to = q_from,
                         B = as.integer(Sys.getenv("COV_B", 1000))) {
  code <- pairs_code_dir
  intervals <- function(est, boot) {
    sdb <- apply(boot, 1:3, sd)
    z <- qnorm(0.975)
    list(normal = list(lo = est - z * sdb, hi = est + z * sdb),
         percentile = list(lo = apply(boot, 1:3, quantile, 0.025),
                           hi = apply(boot, 1:3, quantile, 0.975)))
  }
  grab <- function(f, names) {
    env <- new.env()
    for (e in parse(file.path(code, f)))
      if (is.call(e) && as.character(e[[1]]) %in% c("=", "<-") &&
          as.character(e[[2]])[1] %in% names) eval(e, env)
    env
  }
  e1 <- grab("setting_1.R", c("getFPC", "getC_ln", "getX", "getY_quantile", "FPCA"))
  pt <- readRDS(file.path(code, "pair_truth.rds"))

  P <- 6; tgrid <- 0:50/50; taus <- c(0.25, 0.5, 0.75); pve <- 0.95
  trap <- c(0.5, rep(1, length(tgrid) - 2), 0.5) / (length(tgrid) - 1)
  dmat <- sapply(pt$pairs, function(p) drop(e1$getX(matrix(p$x1 - p$x2, 1), tgrid)$X))  # 51 x 4

  figure_dir <- file.path(out, "Pairs_Figure")
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  draw_pairs <- function(ext) {
    file <- file.path(figure_dir, paste0("pair_trajectories.", ext))
    if (ext == "png") png(file, width = 10, height = 6.7, units = "in", res = 300)
    else pdf(file, width = 10, height = 6.7, useDingbats = FALSE)
    on.exit(dev.off())
    layout(matrix(c(1:4, 5, 5), ncol = 2, byrow = TRUE), heights = c(1, 1, 0.17))
    par(mar = c(3.7, 4, 2.2, 1), mgp = c(2.3, 0.75, 0))
    grid <- seq(0, 1, length.out = 501)
    for (i in seq_along(pt$pairs)) {
      pair <- pt$pairs[[i]]
      curves <- e1$getX(rbind(pair$x1, pair$x2), grid)$X
      matplot(grid, t(curves), type = "l", col = "black", lty = c(1, 3), lwd = 2,
              xlab = "t", ylab = "X(t)", main = paste0("Pair", i))
    }
    par(mar = rep(0, 4))
    plot.new()
    legend("center", expression(x[1](t), x[2](t)), horiz = TRUE,
           col = "black", lty = c(1, 3), lwd = 2, bty = "n")
  }
  for (ext in c("png", "pdf")) draw_pairs(ext)

  if (!is.null(N)) {
    stopifnot(all(N > 1), q_from >= 1, q_to >= q_from, B >= 2)
    dir.create(file.path(out, "coverage"), recursive = TRUE, showWarnings = FALSE)
    qs <- seq.int(q_from, q_to)
    suppressMessages({library(mvtnorm); library(quantreg); library(parallel)})
    source(file.path(code, "FCBPS.R"), local = TRUE)
    source(file.path(code, "npFCBPS.R"), local = TRUE)
    cores <- max(1L, parallel::detectCores() - 1L, na.rm = TRUE)
    fpca_L <- function(X, L) {           # Yihe's FPCA with L fixed
      dX <- sweep(X, 2, colMeans(X))
      ev <- eigen(cov(dX), symmetric = TRUE)
      efn <- ev$vectors[, 1:L, drop = FALSE] * sqrt(ncol(X))
      list(scr = dX %*% efn / ncol(X), efn = efn)
    }

    # FQTE estimates for one sample: array [pair, tau, method]
    fit_one <- function(X, Y, conf, L) {
      f <- fpca_L(X, L)
      w <- list(u = rep(1 / nrow(X), nrow(X)),
                para = FCBPS(f$scr, conf)$weights,
                np = npFCBPS.Functional(f$scr, conf, rho = as.numeric(Sys.getenv("NP_C", "0.01")) / nrow(X))$w)
      out <- array(NA, c(4, 3, 3), dimnames = list(names(pt$pairs), taus, names(w)))
      for (m in names(w)) for (j in seq_along(taus)) {
        b <- coef(rq(Y ~ f$scr, tau = taus[j], weights = w[[m]]))[-1]
        out[, j, m] <- colSums(drop(f$efn %*% b) * dmat * trap)
      }
      out
    }

    for (n in N) for (q in qs) {
      t0 <- Sys.time()
      set.seed(2025 + q)                                   # as in setting_1.R single_simulation
      C <- rmvnorm(n, mean = rep(0, P), sigma = diag(P))
      FPC <- e1$getFPC(C)$A
      conf <- e1$getC_ln(C)$C
      X <- e1$getX(FPC, tgrid = tgrid)$X
      Y <- e1$getY_quantile(FPC, conf, taus = taus)$Y
      L <- e1$FPCA(X, pve = pve)$L
      est <- fit_one(X, Y, conf, L)

      set.seed(100000 + q)
      idx <- replicate(B, sample.int(n, n, replace = TRUE))  # drawn up front: results do not depend on cores
      boot <- mclapply(seq_len(B), function(b) {
        i <- idx[, b]
        tryCatch(fit_one(X[i, ], Y[i], conf[i, , drop = FALSE], L), error = function(e) NULL)
      }, mc.cores = min(B, cores))
      ok <- !vapply(boot, is.null, TRUE)
      if (sum(ok) < 2L) stop("Too few successful bootstrap draws for q=", q)
      boot <- simplify2array(boot[ok])                     # [pair, tau, method, b]

      ci <- intervals(est, boot)
      saveRDS(list(N = n, q = q, L = L, B_ok = sum(ok), est = est, boot = boot,
                   normal = ci$normal, percentile = ci$percentile,
                   secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))),
              file.path(out, "coverage", sprintf("cov_N%d_q%03d.rds", n, q)))
      cat(sprintf("N=%d q=%d L=%d ok=%d/%d %.0fs\n", n, q, L, sum(ok), B,
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
  }
  combo <- c("1" = "PVE*=0.95, PVE=0.95", "2" = "PVE*=0.95, PVE=0.99",
             "3" = "PVE*=0.99, PVE=0.95", "4" = "PVE*=0.99, PVE=0.99")

  rows <- list()
  for (f in Sys.glob(file.path(out, "setting_1_N*", "simu1_N*_beta.rds"))) {
    m <- regmatches(basename(f), regexec("simu1_N([0-9]+)_([0-9.]+)_([1-4])_beta.rds", basename(f)))[[1]]
    b <- readRDS(f)
    for (het in c(FALSE, TRUE)) for (meth in c("u", "np", "para")) {
      est <- t(b[[if (het) "het" else "homo"]][[meth]] * trap) %*% dmat   # Q x 4
      for (p in colnames(dmat)) {
        tt <- pt$truth; tr <- tt$truth[tt$pair == p & tt$het == het & abs(tt$tau - as.numeric(m[3])) < 1e-9]
        e <- est[, p]
        rows[[length(rows) + 1]] <- data.frame(N = as.integer(m[2]), tau = as.numeric(m[3]),
          combo = combo[m[4]], het = het, pair = p, method = meth, truth = tr,
          bias = mean(e) - tr, var = mean((e - mean(e))^2), rmse = sqrt(mean((e - tr)^2)))
      }
    }
  }
  if (length(rows)) {
    tab <- do.call(rbind, rows)
    write.csv(tab, file.path(out, "pairs_table.csv"), row.names = FALSE)
    print(subset(tab, pair == "pair1" & !het & combo == combo[1]), row.names = FALSE)
  }

  cf <- Sys.glob(file.path(out, "coverage", "cov_N*_q*.rds"))
  if (length(cf)) {
    cov <- list()
    for (f in cf) {
      r <- readRDS(f)
      ci <- intervals(r$est, r$boot)
      for (type in c("normal", "percentile")) {
        lo <- ci[[type]]$lo; hi <- ci[[type]]$hi
        for (p in dimnames(lo)[[1]]) for (j in seq_along(dimnames(lo)[[2]])) for (meth in dimnames(lo)[[3]]) {
          tau <- as.numeric(dimnames(lo)[[2]][j])
          tt <- pt$truth; tr <- tt$truth[tt$pair == p & !tt$het & abs(tt$tau - tau) < 1e-9]
          cov[[length(cov) + 1]] <- data.frame(N = r$N, q = r$q, pair = p, tau = tau, method = meth, type = type,
            cover = lo[p, j, meth] <= tr & tr <= hi[p, j, meth], length = hi[p, j, meth] - lo[p, j, meth])
        }
      }
    }
    cov <- do.call(rbind, cov)
    ct <- aggregate(cbind(cover, length) ~ N + pair + tau + method + type, data = cov, FUN = mean)
    ct$n_rep <- aggregate(cover ~ N + pair + tau + method + type, data = cov, FUN = length)$cover
    ct$cover <- 100 * ct$cover
    write.csv(ct, file.path(out, "pairs_coverage.csv"), row.names = FALSE)
    print(subset(ct, pair == "pair1" & method != "u"), row.names = FALSE)
  }
}

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE)
  if (!length(a)) pairs_tables(N = c(400L, 800L), q_to = as.integer(Sys.getenv("SIM_Q", 200))) else if (length(a) == 1L) pairs_tables(a[1]) else {
    if (length(a) != 4L) stop("Usage: Rscript pairs_tables.R [results directory [N q_from q_to]]")
    pairs_tables(a[1], as.integer(a[2]), as.integer(a[3]), as.integer(a[4]))
  }
}
