library(mvtnorm)
library(quantreg)
library(parallel)
library(doParallel)
library(foreach)
library(pbapply)
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
code <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[1]))) else getwd()
source(file.path(code, "simulation_main.R"))
run_default_sizes(file.path(code, "setting_6.R"))
source(file.path(code, "FCBPS.R"))
source(file.path(code, "npFCBPS.R"))
# rerun: Monte Carlo heteroscedastic truths from het_truth.R
HET_TRUTH = readRDS(file.path(code, "het_truth.rds"))

# ==============================================================================
# 辅助函数：生成双峰混合高斯分布
r_bimodal = function(n){
  # 50% 概率均值-2，50% 概率均值2，标准差为1
  components = sample(1:2, size=n, prob=c(0.5, 0.5), replace=TRUE)
  mu = c(-2, 2)
  return(rnorm(n, mean=mu[components], sd=1))
}

# 构造协变量 (双峰分布，单个混杂 conf[,1])
getC_bimodal = function(N){
  C = matrix(NA, nrow = N, ncol = 1)
  C[,1] = r_bimodal(N)
  R = list()
  R$C = C
  return(R)
}

# 主成分得分 (基于协变量生成，且误差项为双峰)
getFPC_bimodal = function(N, conf){
  A = matrix(NA, nrow = N, ncol = 6)

  # A1 与 协变量相关，且叠加了双峰误差
  # 这种结构 (Bimodal T | C) 是参数化方法的死穴
  epsilon = r_bimodal(N) * 0.5
  raw_A1 = 0.5 * conf[,1] + epsilon

  # 缩放 A1 以匹配原始设定的方差规模 (sqrt(16)=4)
  A[,1] = (raw_A1 / sqrt(2.5)) * 4  # rerun: population sd of raw_A1 (was sd(raw_A1))

  # rerun v2: A2-A6 bimodal (was normal), independent of C, so C affects A only through A1.
  # Same shape as r_bimodal (0.5 N(-2,1) + 0.5 N(2,1), variance 5), rescaled to variance lambda_k.
  A[,2] = r_bimodal(N) * sqrt(12/5)
  A[,3] = r_bimodal(N) * sqrt(8/5)
  A[,4] = r_bimodal(N) * sqrt(4/5)
  A[,5] = r_bimodal(N) * sqrt(1/5)
  A[,6] = r_bimodal(N) * sqrt(1/2/5)

  R = list()
  R$A = A
  return(R)
}

# 构造函数型数据 (保持不变)
getX = function(FPC, tgrid){
  X = outer(FPC[,1], sqrt(2)*sin(2*pi*tgrid)) + outer(FPC[,2], sqrt(2)*cos(2*pi*tgrid)) +
    outer(FPC[,3], sqrt(2)*sin(4*pi*tgrid)) + outer(FPC[,4], sqrt(2)*cos(4*pi*tgrid)) +
    outer(FPC[,5], sqrt(2)*sin(6*pi*tgrid)) + outer(FPC[,6], sqrt(2)*cos(6*pi*tgrid))
  R = list()
  R$X = X
  return(R)
}

#Y真值同方差 (simu6 里注释掉的 sigma = 1 版本)
# taus 为分位数向量：Y 只生成一次（保证跨分位数不变），
# Y_quantile_true 返回 N × length(taus) 矩阵，每列对应一个分位数
getY_quantile = function(FPC, conf, taus = c(0.25, 0.5, 0.75)){
  N = nrow(conf)

  mu = 1 + 2*FPC[,1] + 1*FPC[,2] + 0.5*FPC[,3] + 0.5*FPC[,4] + 2*conf[,1]
  sigma = 1
  epsilon = rnorm(N, 0, 1)

  Y = mu + sigma * epsilon
  # 预先算好各分位数点的真值，用哪个分位数就取哪一列
  Y_quantile_true = sapply(taus, function(tau) mu + sigma * qnorm(tau, mean = 0, sd = 1))
  colnames(Y_quantile_true) = as.character(taus)

  R = list()
  R$Y = Y
  R$Y_quantile_true = Y_quantile_true
  R$sigma = sigma
  return(R)
}

#Y真值异方差 (simu6 原始激活的 sigma = 0.3*abs(...) 版本)
getY_quantile_Hetero = function(FPC, conf, taus = c(0.25, 0.5, 0.75)){
  N = nrow(conf)

  mu = 1 + 2*FPC[,1] + 1*FPC[,2] + 0.5*FPC[,3] + 0.5*FPC[,4] + 2*conf[,1]

  sigma =  0.3*abs(0.5*FPC[,1] + 0.4*FPC[,2] + 0.2*FPC[,3] + 0.1*FPC[,4] + 0.5*conf[,1])

  epsilon = rnorm(N, 0, 1)

  Y = mu + sigma * epsilon

  Y_quantile_true = sapply(taus, function(tau) mu + sigma * qnorm(tau, mean = 0, sd = 1))
  colnames(Y_quantile_true) = as.character(taus)

  R = list()
  R$Y = Y
  R$Y_quantile_true = Y_quantile_true
  R$sigma = sigma
  return(R)
}

# FPCA (保持不变)
FPCA = function(X, pve){

  demeanX = as.matrix(X - matrix(apply(X,2,mean), nrow=nrow(X), ncol=ncol(X), byrow=TRUE))

  eigenX = eigen(cov(demeanX))

  L = which.max(cumsum(eigenX$values)/sum(eigenX$values) > pve)

  eigenfunX = eigenX$vectors[,1:L]

  eigenvalX = eigenX$values[1:L]/ncol(X)

  eigenfunX.rescale = eigenfunX*sqrt(ncol(X))

  scr = demeanX%*%eigenfunX.rescale/ncol(X)

  R = list()
  R$perc = eigenX$values/sum(eigenX$values)
  R$efn = eigenfunX.rescale
  R$eval = eigenvalX
  R$scr = scr
  R$L = L
  return(R)
}

# 单次模拟函数 - 用于并行化
# taus 为分位数向量：数据与权重只生成/估计一次，Y_quantile_true 按分位数预存为矩阵
single_simulation = function(q, N, P, taus, tgrid, pve){
  library(mvtnorm)
  library(quantreg)
  set.seed(2025+q)

  # simu6：先生成双峰协变量，再据其生成双峰主成分得分
  conf = getC_bimodal(N)$C
  FPC = getFPC_bimodal(N, conf)$A

  X = getX(FPC, tgrid = tgrid)$X

  # 同方差生成 (Y_quantile_true 为 N × length(taus) 矩阵)
  Y_data = getY_quantile(FPC, conf, taus = taus)
  Y = Y_data$Y
  Y_quantile_true = Y_data$Y_quantile_true
  sigma = Y_data$sigma

  # 异方差生成 (Y_quantile_true_Hetero 为 N × length(taus) 矩阵)
  Y_data_Hetero = getY_quantile_Hetero(FPC, conf, taus = taus)
  Y_Hetero = Y_data_Hetero$Y
  Y_quantile_true_Hetero = Y_data_Hetero$Y_quantile_true
  sigma_Hetero = Y_data_Hetero$sigma

  # 保存模拟数据 (同方差 = Y/Y_Hetero；权重只算一次共用)
  simu_data = list(
    Y = Y,
    X = X,
    conf = conf,
    Y_quantile_true = Y_quantile_true,
    sigma = sigma,
    taus = taus,
    Y_Hetero = Y_Hetero,
    Y_quantile_true_Hetero = Y_quantile_true_Hetero,
    sigma_Hetero = sigma_Hetero
  )

  temp = FPCA(X, pve = pve)
  treat = temp$scr

  # 计时FCBPS
  start_time_para = Sys.time()
  fcbps = FCBPS(treat, conf, return_fit = TRUE)
  end_time_para = Sys.time()
  time_para = as.numeric(difftime(end_time_para, start_time_para, units = "secs"))

  # 计时npFCBPS (simu6 原设定 rho = 0.5)
  start_time_np = Sys.time()
  npfcbps = npFCBPS.Functional(treat, conf, rho = as.numeric(Sys.getenv("NP_C", "0.01"))/N)  # rerun: was rho = 0.5
  end_time_np = Sys.time()
  time_np = as.numeric(difftime(end_time_np, start_time_np, units = "secs"))

  # 返回结果 (注意权重仅通过X和conf计算一次)
  result = list(
    w.para = fcbps$weights,
    w.conv = fcbps$fit$convergence,  # rerun: was fcbps$J (always NULL)
    w.np = npfcbps$w,
    w.theta = npfcbps$theta,
    time_para = time_para,
    time_np = time_np
  )

  return(list(result = result, simu_data = simu_data))
}

# ===============================================
# 分析函数：给定并行阶段一次估计好的权重与数据，
# 对指定分位数 tau、指定 FPCA 得分的 pve_fpca，计算同方差与异方差两张表，
# 并写出 <tag>_ise.rds 与 <tag>_Hetero_ise.rds。
# 权重与 tau 无关，这里只随 tau 改变 rq() 拟合。
# ===============================================
run_analysis = function(tau, results, simu_data, pve_fpca, Q, beta_quantile, tag,
                        y_field = "Y", y_hetero_field = "Y_Hetero"){
  # rerun: heteroscedastic truth = Monte Carlo pseudo-true slope (het_truth.R), not the homoscedastic slope
  beta_quantile_Hetero = HET_TRUTH[[sub("_N.*", "", tag)]][[as.character(tau)]]

  beta.hatw.para = replicate(Q, list())
  beta.hatw.np = replicate(Q, list())
  beta.hatu = replicate(Q, list())

  # 异方差版本
  beta.hatw.para_Hetero = replicate(Q, list())
  beta.hatw.np_Hetero = replicate(Q, list())
  beta.hatu_Hetero = replicate(Q, list())

  for(q in 1:Q){
    w.para = results[[q]]$w.para
    w.np = results[[q]]$w.np
    X = simu_data[[q]]$X

    # 同方差数据提取
    Y = simu_data[[q]][[y_field]]

    # 异方差数据提取
    Y_Hetero = simu_data[[q]][[y_hetero_field]]

    fpcaX = FPCA(X, pve = pve_fpca)
    treat = fpcaX$scr
    efnX = fpcaX$efn

    # ============ 同方差计算 ============
    fitw.para = rq(Y~treat, tau = tau, weights = w.para)
    fitw.np = rq(Y~treat, tau = tau, weights = w.np)
    fitu = rq(Y~treat, tau = tau)

    beta.hatw.para[[q]] = efnX%*%fitw.para$coefficients[-1]
    beta.hatw.np[[q]] = efnX%*%fitw.np$coefficients[-1]
    beta.hatu[[q]] = efnX%*%fitu$coefficients[-1]

    # ============ 异方差计算 ============
    fitw.para_Hetero = rq(Y_Hetero~treat, tau = tau, weights = w.para)
    fitw.np_Hetero = rq(Y_Hetero~treat, tau = tau, weights = w.np)
    fitu_Hetero = rq(Y_Hetero~treat, tau = tau)

    beta.hatw.para_Hetero[[q]] = efnX%*%fitw.para_Hetero$coefficients[-1]
    beta.hatw.np_Hetero[[q]] = efnX%*%fitw.np_Hetero$coefficients[-1]
    beta.hatu_Hetero[[q]] = efnX%*%fitu_Hetero$coefficients[-1]
  }

  # --- 同方差结果整理 ---
  beta.hatw.para.m = do.call(cbind, beta.hatw.para)
  beta.hatw.np.m = do.call(cbind, beta.hatw.np)
  beta.hatu.m = do.call(cbind, beta.hatu)

  beta.hatw.para.mean = apply(beta.hatw.para.m, 1, mean)
  beta.hatw.np.mean = apply(beta.hatw.np.m, 1, mean)
  beta.hatu.mean = apply(beta.hatu.m, 1, mean)

  bias.para = (beta.hatw.para.mean - beta_quantile)
  bias.np = (beta.hatw.np.mean - beta_quantile)
  bias.u = (beta.hatu.mean - beta_quantile)

  ISE.para = apply(beta.hatw.para.m, 2, function(X) mean((X-beta_quantile)^2))
  ISE.np = apply(beta.hatw.np.m, 2, function(X) mean((X-beta_quantile)^2))
  ISE.u = apply(beta.hatu.m, 2, function(X) mean((X-beta_quantile)^2))

  table_out = cbind(
    rbind(median(ISE.u), median(ISE.np), median(ISE.para)),
    rbind(mean(ISE.u), mean(ISE.np), mean(ISE.para)),
    rbind(mean(bias.u^2), mean(bias.np^2), mean(bias.para^2))
  )
  rownames(table_out) = c("Unweighted-QR", "Np-QR", "Para-QR")
  colnames(table_out) = c("MISE", "AISE", "ISB")

  df_table = data.frame(Method = rownames(table_out), table_out, check.names = FALSE, row.names = NULL)
  saveRDS(df_table, paste0(tag, "_ise.rds"))

  # --- 异方差结果整理 ---
  beta.hatw.para.m_Hetero = do.call(cbind, beta.hatw.para_Hetero)
  beta.hatw.np.m_Hetero = do.call(cbind, beta.hatw.np_Hetero)
  beta.hatu.m_Hetero = do.call(cbind, beta.hatu_Hetero)

  beta.hatw.para.mean_Hetero = apply(beta.hatw.para.m_Hetero, 1, mean)
  beta.hatw.np.mean_Hetero = apply(beta.hatw.np.m_Hetero, 1, mean)
  beta.hatu.mean_Hetero = apply(beta.hatu.m_Hetero, 1, mean)

  bias.para_Hetero = (beta.hatw.para.mean_Hetero - beta_quantile_Hetero)
  bias.np_Hetero = (beta.hatw.np.mean_Hetero - beta_quantile_Hetero)
  bias.u_Hetero = (beta.hatu.mean_Hetero - beta_quantile_Hetero)

  ISE.para_Hetero = apply(beta.hatw.para.m_Hetero, 2, function(X) mean((X-beta_quantile_Hetero)^2))
  ISE.np_Hetero = apply(beta.hatw.np.m_Hetero, 2, function(X) mean((X-beta_quantile_Hetero)^2))
  ISE.u_Hetero = apply(beta.hatu.m_Hetero, 2, function(X) mean((X-beta_quantile_Hetero)^2))

  table_out_Hetero = cbind(
    rbind(median(ISE.u_Hetero), median(ISE.np_Hetero), median(ISE.para_Hetero)),
    rbind(mean(ISE.u_Hetero), mean(ISE.np_Hetero), mean(ISE.para_Hetero)),
    rbind(mean(bias.u_Hetero^2), mean(bias.np_Hetero^2), mean(bias.para_Hetero^2))
  )
  rownames(table_out_Hetero) = c("Unweighted-QR", "Np-QR", "Para-QR")
  colnames(table_out_Hetero) = c("MISE", "AISE", "ISB")

  df_table_Hetero = data.frame(Method = rownames(table_out_Hetero), table_out_Hetero, check.names = FALSE, row.names = NULL)
  saveRDS(df_table_Hetero, paste0(tag, "_Hetero_ise.rds"))

  # rerun: keep the slope estimates for the pairs and later checks
  saveRDS(list(homo = list(u = beta.hatu.m, np = beta.hatw.np.m, para = beta.hatw.para.m),
               het = list(u = beta.hatu.m_Hetero, np = beta.hatw.np.m_Hetero, para = beta.hatw.para.m_Hetero),
               truth = beta_quantile, truth_Hetero = beta_quantile_Hetero), paste0(tag, "_beta.rds"))
  invisible(list(table = table_out, table_Hetero = table_out_Hetero))
}

# 需要输出的分位数点 (权重与 tau 无关，故只需在此循环取用)
taus_out = c(0.25, 0.5, 0.75)

# Simu 参数设置 (第一部分: pve = 0.95)
Q = as.integer(Sys.getenv("SIM_Q", 200))  # rerun: env override for timing tests only
N = as.integer(commandArgs(trailingOnly = TRUE)[1])  # rerun: N from the command line
P = 6
taus = c(0.25, 0.5, 0.75)   # 一次性预设多个分位数点，权重与其无关
tgrid = 0:50/50
pve = 0.95

# 设置并行计算
num_cores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", detectCores() - 1))

cl = makeCluster(num_cores)
registerDoParallel(cl)

# 导出函数到并行worker (双峰生成函数一并导出)
clusterExport(cl, c("code", "single_simulation", "r_bimodal", "getC_bimodal", "getFPC_bimodal", "getX",
                    "getY_quantile", "getY_quantile_Hetero", "FPCA",
                    "FCBPS", "npFCBPS.Functional", "N", "P", "taus", "tgrid", "pve"))

invisible(clusterEvalQ(cl, {
  source(file.path(code, "FCBPS.R"))
  source(file.path(code, "npFCBPS.R"))
}))

start_time_total = Sys.time()

simulation_results = pblapply(cl = cl, X = 1:Q, FUN = function(q) {
  single_simulation(q, N, P, taus, tgrid, pve)
})

end_time_total = Sys.time()

total_time = as.numeric(difftime(end_time_total, start_time_total, units = "secs"))

stopCluster(cl)

cat(paste("\n第一阶段并行计算完成！总耗时:", round(total_time, 2), "秒\n"))

# 提取结果
results_1 = lapply(simulation_results, function(x) x$result)
simu_data_1 = lapply(simulation_results, function(x) x$simu_data)

# 输出时间统计
time_para_vec = sapply(results_1, function(x) x$time_para)
time_np_vec = sapply(results_1, function(x) x$time_np)

#beta真值 (同方差推导；同/异方差分析共用，沿用原有设定)
tgrid = 0:50/50
beta_quantile = 2*sqrt(2)*sin(2*pi*tgrid) + sqrt(2)*cos(2*pi*tgrid) +
  0.5*sqrt(2)*sin(4*pi*tgrid) + 0.5*sqrt(2)*cos(4*pi*tgrid)


# ===============================================
# Simu 参数设置 (第二部分: pve = 0.99重新计算权重进行Simulation)
# ===============================================
Q = as.integer(Sys.getenv("SIM_Q", 200))  # rerun: env override for timing tests only
N = as.integer(commandArgs(trailingOnly = TRUE)[1])  # rerun: N from the command line
P = 6
taus = c(0.25, 0.5, 0.75)
tgrid = 0:50/50
pve = 0.99

num_cores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", detectCores() - 1))
cl = makeCluster(num_cores)
registerDoParallel(cl)

clusterExport(cl, c("code", "single_simulation", "r_bimodal", "getC_bimodal", "getFPC_bimodal", "getX",
                    "getY_quantile", "getY_quantile_Hetero", "FPCA",
                    "FCBPS", "npFCBPS.Functional", "N", "P", "taus", "tgrid", "pve"))

invisible(clusterEvalQ(cl, {
  source(file.path(code, "FCBPS.R"))
  source(file.path(code, "npFCBPS.R"))
}))

start_time_total = Sys.time()

simulation_results_2 = pblapply(cl = cl, X = 1:Q, FUN = function(q) {
  single_simulation(q, N, P, taus, tgrid, pve)
})

end_time_total = Sys.time()
total_time = as.numeric(difftime(end_time_total, start_time_total, units = "secs"))
stopCluster(cl)

cat(paste("\n第二阶段并行计算完成！总耗时:", round(total_time, 2), "秒\n"))

# 提取结果2
results_2 = lapply(simulation_results_2, function(x) x$result)
simu_data_2 = lapply(simulation_results_2, function(x) x$simu_data)
# rerun: keep data and weights for balance, ESS and pairs checks (stage-2 data equal stage-1 data: same seeds)
saveRDS(list(results_1 = results_1, results_2 = results_2, simu_data = simu_data_1), paste0("simu6_N", N, "_raw.rds"))


# ===============================================
# 结果分析：权重已一次估计完成，循环多个分位数复用同一套权重与数据
#   _1 = 权重pve0.95 / 得分pve0.95
#   _2 = 权重pve0.95 / 得分pve0.99
#   _3 = 权重pve0.99 / 得分pve0.95
#   _4 = 权重pve0.99 / 得分pve0.99
# 每个分位数 4 个分析 × {同方差, 异方差} = 8 个表；3 个分位数共 24 个表。
# 文件命名如 simu6_0.25_1_ise.rds / simu6_0.25_1_Hetero_ise.rds
# ===============================================
for (tau in taus_out) {
  run_analysis(tau, results_1, simu_data_1, 0.95, Q, beta_quantile, paste0("simu6_N", N, "_", tau, "_1"))
  run_analysis(tau, results_1, simu_data_1, 0.99, Q, beta_quantile, paste0("simu6_N", N, "_", tau, "_2"))
  run_analysis(tau, results_2, simu_data_2, 0.95, Q, beta_quantile, paste0("simu6_N", N, "_", tau, "_3"))
  run_analysis(tau, results_2, simu_data_2, 0.99, Q, beta_quantile, paste0("simu6_N", N, "_", tau, "_4"))

  cat(paste0("\n分位数 tau = ", tau, " 完成，已写出 8 个表 (simu6_", tau, "_1 ... _4 及其 _Hetero)\n"))
}

cat("\n全部完成！simu6 共输出 24 个表格。\n")
