# Balance and weight diagnostics from the saved raw output of the main run.
# For every replicate and both weight truncations (PVE* = 0.95, 0.99):
#   - F-statistic of the (weighted) regression of each weight-model score on the
#     covariates: OLS, parametric WLS, nonparametric WLS (Figure boxplot4 / S1);
#   - effective sample size and largest weight relative to the mean;
#   - largest absolute weighted correlation between a score and a covariate;
#   - selected lambda (theta) of the nonparametric method, optim convergence code.
# Usage: Rscript weights_diagnosis.R [results directory]   (reads */*_raw.rds, writes balance_long.csv, weights_summary.csv)

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
code <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[1]))) else getwd()
grab <- function(f, names) {
  env <- new.env()
  for (e in parse(file.path(code, f)))
    if (is.call(e) && as.character(e[[1]]) %in% c("=", "<-") &&
        as.character(e[[2]])[1] %in% names) eval(e, env)
  env
}
FPCA <- grab("setting_1.R", "FPCA")$FPCA
args <- commandArgs(TRUE)
out <- if (length(args)) args[1] else "results"
files <- Sys.glob(file.path(out, "*", "*_raw.rds"))

if (!length(files)) stop("No *_raw.rds files found in subdirectories of ", out)

wcor <- function(A, C, w) {
  w <- w / sum(w)
  sc <- function(M) { M <- sweep(M, 2, colSums(M * w)); sweep(M, 2, sqrt(colSums(M^2 * w)), "/") }
  max(abs(t(sc(A) * w) %*% sc(C)))
}
fstat <- function(y, C, w) unname(summary(lm(y ~ C, weights = w))$fstatistic[1])

bal <- list(); wsum <- list()
for (f in files) {
  r <- readRDS(f); tag <- sub("_raw.rds", "", basename(f))
  for (stage in 1:2) {
    pve <- c(0.95, 0.99)[stage]; res <- r[[paste0("results_", stage)]]
    for (q in seq_along(res)) {
      d <- r$simu_data[[q]]; C <- as.matrix(d$conf)
      A <- FPCA(d$X, pve = pve)$scr
      W <- list(OLS = rep(1, nrow(A)), Parametric = res[[q]]$w.para, Nonparametric = as.numeric(res[[q]]$w.np))
      for (m in names(W)) {
        w <- W[[m]]
        bal[[length(bal) + 1]] <- data.frame(tag = tag, pve_star = pve, q = q, method = m,
                                             score = seq_len(ncol(A)),
                                             F = sapply(seq_len(ncol(A)), function(k) fstat(A[, k], C, w)))
        wsum[[length(wsum) + 1]] <- data.frame(tag = tag, pve_star = pve, q = q, method = m, L = ncol(A),
                                               ess = sum(w)^2 / sum(w^2), maxw = max(w) / mean(w),
                                               max_wcor = wcor(A, C, w),
                                               theta = if (m == "Nonparametric" && length(res[[q]]$w.theta)) res[[q]]$w.theta else NA_real_,
                                               conv = if (m == "Parametric") res[[q]]$w.conv else NA)
      }
    }
  }
  cat(tag, "done\n")
}
d <- do.call(rbind, bal)
write.csv(d, file.path(out, "balance_long.csv"), row.names = FALSE)
ws <- do.call(rbind, wsum)
write.csv(ws, file.path(out, "weights_summary.csv"), row.names = FALSE)
print(aggregate(cbind(ess, maxw, max_wcor, theta) ~ tag + pve_star + method, data = ws,
                FUN = median, na.action = na.pass))

# One figure per shared weight design, sample size and PVE.
suppressMessages(library(ggplot2))
figure_dir <- file.path(out, "F_Statistics_Figure")
dir.create(figure_dir, showWarnings = FALSE)
d$method <- factor(d$method, levels = c("OLS", "Parametric", "Nonparametric"),
                   labels = c("Unweighted", "Para", "Np"))
ordinals <- c("First", "Second", "Third", "Fourth", "Fifth", "Sixth")
for (tag in unique(d$tag)) {
  setting <- sub("^simu", "setting", sub("_N.*", "", tag))
  n <- as.integer(sub(".*_N", "", tag))
  for (ps in c(0.95, 0.99)) {
    x <- d[d$tag == tag & d$pve_star == ps, ]
    if (!nrow(x)) next
    scores <- sort(unique(x$score))
    x$fpc <- factor(x$score, levels = scores, labels = paste(ordinals[scores], "FPC"))
    p <- ggplot(x, aes(method, F)) +
      geom_boxplot(fill = "white", colour = "black", outlier.size = 0.7) +
      facet_wrap(~ fpc, ncol = ceiling(length(scores) / 2), scales = "free_y", axes = "all_x") +
      expand_limits(y = 0) +
      labs(x = NULL, y = "F Statistic") +
      theme_minimal(base_size = 11) +
      theme(plot.background = element_rect(fill = "white", colour = NA),
            panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank(),
            panel.grid.major.y = element_line(colour = "grey80", linetype = "dashed"),
            strip.text = element_text(face = "bold", colour = "black"),
            axis.text = element_text(colour = "black"))
    filename <- sprintf("%s_F_Statistics_PVE%.2f_N%d", setting, ps, n)
    for (ext in c("png", "pdf")) {
      ggsave(file.path(figure_dir, paste0(filename, ".", ext)), p,
             width = 12, height = 8, dpi = 300)
    }
  }
}
