# Monte Carlo truths for the rerun.
#
# The estimand is the marginal quantile of the potential outcome, Q_tau{Y(x)}.
# Under a homoscedastic error this is linear in x with slope beta(t) at every tau.
# Under the heteroscedastic error it is not exactly linear, so the truth for the
# slope is the pseudo-true slope: the check-loss projection of Y(x) on the scores
# when x and C are drawn independently (the population that ideal weights mimic).
# Truths for the trajectory pairs (Setting 1) are exact Monte Carlo differences of
# marginal quantiles, using common random numbers for the two trajectories.
#
# Data generators are taken unchanged from Yihe's scripts.
# Usage: Rscript het_truth.R   (writes het_truth.rds and pair_truth.rds to the script directory)

suppressMessages({library(mvtnorm); library(quantreg)})
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
code <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[1]))) else getwd()
grab <- function(f, names) {
  env <- new.env()
  for (e in parse(file.path(code, f)))
    if (is.call(e) && as.character(e[[1]]) %in% c("=", "<-") &&
        as.character(e[[2]])[1] %in% names) eval(e, env)
  env
}
gen <- c("getFPC", "getC_ln", "getX", "getY_quantile", "getY_quantile_Hetero",
         "getY2_quantile", "getY2_quantile_Hetero", "r_bimodal", "getC_bimodal", "getFPC_bimodal")
e1 <- grab("setting_1.R", gen); e23 <- grab("setting_23.R", gen)
e45 <- grab("setting_45.R", gen); e6 <- grab("setting_6.R", gen)
environment(e6$getC_bimodal) <- e6; environment(e6$getFPC_bimodal) <- e6

tgrid <- 0:50/50
taus <- c(0.25, 0.5, 0.75)
n <- as.integer(Sys.getenv("TRUTH_N", 1e6))
beta_k <- c(2, 1, 0.5, 0.5, 0, 0)
basis <- function(b) drop(e1$getX(matrix(b, 1), tgrid)$X)

# draws (FPC, conf) with x independent of C, and the outcome functions for a setting
draw <- function(s, n) {
  if (s == "simu6") {
    A <- e6$getFPC_bimodal(n, e6$getC_bimodal(n)$C)$A
    return(list(A = A, conf = e6$getC_bimodal(n)$C, env = e6, y = "getY_quantile"))
  }
  env <- switch(s, simu1 = e1, simu2 = e23, simu3 = e23, simu4 = e45, simu5 = e45)
  A <- env$getFPC(rmvnorm(n, rep(0, 6), diag(6)))$A
  conf <- env$getC_ln(rmvnorm(n, rep(0, 6), diag(6)))$C
  list(A = A, conf = conf, env = env, y = if (s %in% c("simu3", "simu5")) "getY2_quantile" else "getY_quantile")
}

settings <- paste0("simu", 1:6)
het_truth <- list(); coef_tab <- NULL
for (s in settings) {
  set.seed(20261206)
  d <- draw(s, n)
  # Common random numbers: the homoscedastic and heteroscedastic outcomes share A, C
  # and epsilon. The homoscedastic projection is exactly beta (b = 2, 1, .5, .5, 0, 0),
  # so truth = beta + (b_het - b_homo) cancels most of the Monte Carlo error.
  b0 <- list()
  for (het in c(FALSE, TRUE)) {
    f <- d$env[[paste0(d$y, if (het) "_Hetero" else "")]]
    set.seed(99); Y <- f(d$A, d$conf, taus = taus)$Y
    for (tau in taus) {
      b <- coef(rq(Y ~ d$A, tau = tau, method = "fn"))[-1]
      if (!het) b0[[as.character(tau)]] <- b
      bc <- if (het) beta_k + b - b0[[as.character(tau)]] else b
      coef_tab <- rbind(coef_tab, data.frame(setting = s, het = het, tau = tau, t(round(bc, 4))))
      if (het) het_truth[[s]][[as.character(tau)]] <- basis(bc)
    }
  }
  cat(s, "done\n")
}
names(coef_tab)[4:9] <- paste0("b", 1:6)
print(coef_tab, row.names = FALSE)
saveRDS(het_truth, file.path(code, "het_truth.rds"))
write.csv(coef_tab, file.path(code, "truth_coefficients.csv"), row.names = FALSE)

# ---- trajectory pairs (Setting 1); scores on phi_1..phi_6, A fixed at one SD for Pairs 3-4
sdA <- sqrt(c(16, 12, 8, 4, 1, 0.5))
z <- qnorm(c(0.75, 0.25))
pairs <- list(
  pair1 = list(x1 = rep(1, 6), x2 = rep(-1, 6)),
  pair2 = list(x1 = rep(z[1], 6), x2 = rep(z[2], 6)),
  pair3 = list(x1 = c(1.5, 1, 1, 1, 1, 1) * sdA, x2 = c(-1.5, 1, 1, 1, 1, 1) * sdA),
  pair4 = list(x1 = c(1.5, 1.5, 1, 1, 1, 1) * sdA, x2 = c(-1.5, -1.5, 1, 1, 1, 1) * sdA))
m <- as.integer(Sys.getenv("PAIR_N", 4e6))
set.seed(7); conf <- e1$getC_ln(rmvnorm(m, rep(0, 6), diag(6)))$C
pair_truth <- NULL
for (p in names(pairs)) {
  q <- list()
  for (het in c(FALSE, TRUE)) {
    f <- e1[[paste0("getY_quantile", if (het) "_Hetero" else "")]]
    for (k in 1:2) {
      A <- matrix(pairs[[p]][[k]], m, 6, byrow = TRUE)
      set.seed(11)  # common random numbers for x1 and x2
      q[[paste(het, k)]] <- quantile(f(A, conf, taus = taus)$Y, taus, names = FALSE)
    }
    pair_truth <- rbind(pair_truth, data.frame(
      pair = p, het = het, tau = taus,
      analytic = sum(beta_k * (pairs[[p]]$x1 - pairs[[p]]$x2)),
      mc = q[[paste(het, 1)]] - q[[paste(het, 2)]]))
  }
}
pair_truth$truth <- ifelse(pair_truth$het, pair_truth$mc, pair_truth$analytic)
print(pair_truth, row.names = FALSE)
saveRDS(list(pairs = pairs, truth = pair_truth), file.path(code, "pair_truth.rds"))
