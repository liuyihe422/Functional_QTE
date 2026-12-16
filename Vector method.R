library(mvtnorm)
if (!requireNamespace("kernlab",quietly=TRUE)) stop("Please install the kernlab package")
library(parallel)
library(pbapply)

# 支持 Rscript /完整路径/simu_vector_all.R 或 RStudio source()。
source_files = Filter(Negate(is.null),lapply(sys.frames(),function(fr) fr$ofile))
cli_file = grep("^--file=",commandArgs(FALSE),value=TRUE)
script_file = if (length(source_files)) tail(source_files,1)[[1]] else
  if (length(cli_file)) sub("^--file=","",cli_file[1]) else if (interactive() && requireNamespace("rstudioapi", quietly=TRUE) && rstudioapi::isAvailable())
    rstudioapi::getSourceEditorContext()$path else "Vector method.R"
if (!file.exists(script_file)) script_file = gsub("~+~", " ", script_file, fixed=TRUE)
script_dir = dirname(normalizePath(script_file,mustWork=TRUE))
source(file.path(script_dir,"FCBPS.R"))
source(file.path(script_dir,"npFCBPS.R"))


getFPC = function(X){
  N = nrow(X)
  A = matrix(NA, nrow = N, ncol = 6)
  A[,1] = sqrt(16)*X[,1]
  A[,2] = sqrt(12)*X[,2]
  A[,3] = sqrt(8)*X[,3]
  A[,4] = sqrt(4)*X[,4]
  A[,5] = sqrt(1)*X[,5]
  A[,6] = sqrt(1/2)*X[,6]
  list(A = A)
}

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

# 构造函数型数据 (在 tgrid 上求值 -> N x 51 矩阵)
getX = function(FPC, tgrid){
  X = outer(FPC[,1], sqrt(2)*sin(2*pi*tgrid)) + outer(FPC[,2], sqrt(2)*cos(2*pi*tgrid)) +
    outer(FPC[,3], sqrt(2)*sin(4*pi*tgrid)) + outer(FPC[,4], sqrt(2)*cos(4*pi*tgrid)) +
    outer(FPC[,5], sqrt(2)*sin(6*pi*tgrid)) + outer(FPC[,6], sqrt(2)*cos(6*pi*tgrid))
  list(X = X)
}

# 构造协变量 (高斯情形):
#   conf_type = "linear"    : C1 = Craw1 + eps            (Simu1/2/3)
#   conf_type = "nonlinear" : C1 = (Craw1 + 0.5)^2 + eps  (Simu4/5)
#   n_conf    = 1 或 3
make_conf = function(Craw, n_conf, conf_type){
  N = nrow(Craw)
  C = matrix(NA, nrow = N, ncol = n_conf)
  if (conf_type == "linear")    C[,1] = Craw[,1] + rnorm(N, 0, 1)
  if (conf_type == "nonlinear") C[,1] = (Craw[,1] + 0.5)^2 + rnorm(N, 0, 1)
  if (n_conf >= 2) C[,2] = 0.2*Craw[,2] + rnorm(N, mean=0, sd=sqrt(0.5))
  if (n_conf >= 3) C[,3] = 0.2*Craw[,3] + rnorm(N, mean=0, sd=sqrt(0.5))
  C
}

# 结果方程:
#   outcome = "Y1": mu = 1 + 2A1 + A2 + 0.5A3 + 0.5A4 + 2conf1
#   outcome = "Y2": 在上式基础上 + (conf2)^2                     (Simu3/5)
#   hetero  = FALSE: sigma = 1 (同方差)
#   hetero  = TRUE : sigma = 0.3*abs(0.5A1+0.4A2+0.2A3+0.1A4+0.5conf1) (异方差)
make_Y = function(FPC, conf, outcome, hetero){
  N = nrow(conf)
  mu = 1 + 2*FPC[,1] + 1*FPC[,2] + 0.5*FPC[,3] + 0.5*FPC[,4] + 2*conf[,1]
  if (outcome == "Y2") mu = mu + (conf[,2])^2
  sigma = if (hetero) 0.3*abs(0.5*FPC[,1] + 0.4*FPC[,2] + 0.2*FPC[,3] + 0.1*FPC[,4] + 0.5*conf[,1]) else 1
  mu + sigma * rnorm(N, 0, 1)
}

# 依场景生成 (FPC, conf)。RNG 调用顺序与原 simu 文件保持一致。
gen_data = function(N, P, scen){
  if (scen$conf_type == "bimodal") {
    conf = getC_bimodal(N)$C
    FPC  = getFPC_bimodal(N, conf)$A
  } else {
    Craw = rmvnorm(N, mean = rep(0, P), sigma = diag(P))
    FPC  = getFPC(Craw)$A
    conf = make_conf(Craw, scen$n_conf, scen$conf_type)
  }
  list(FPC = FPC, conf = conf)
}


# 精确 check loss + L2 惩罚的凸二次规划对偶；kernlab::ipop 使用内点法。
# 不标准化原始 51 列，截距不惩罚。用原始/对偶目标间隙验证每次求解。
check_loss = function(r, tau) r * (tau - (r < 0))
ridge_design = function(X){
  sx = svd(X,nv=0)
  keep = sx$d > max(dim(X))*max(sx$d)*.Machine$double.eps
  list(u=sx$u[,keep,drop=FALSE],d=sx$d[keep])
}
ridge_cv_design = function(X,fold_id){
  list(full=ridge_design(X),folds=lapply(seq_len(max(fold_id)),function(k)
    ridge_design(X[fold_id!=k,,drop=FALSE])))
}
ridge_fit = function(X, Y, tau, weights = NULL, lambda, design = NULL){
  X = as.matrix(X); n = nrow(X)
  if (is.null(weights)) weights = rep(1/n,n)
  if (any(!is.finite(weights)) || any(weights<=0)) stop("Invalid regression weights")
  weights = as.numeric(weights/sum(weights))
  # 对偶: min a'XX'a/(2 lambda)-Y'a,
  # sum(a)=0, -(1-tau)*w <= a <= tau*w。
  # H 采用低秩因子表达，保留全部 X 列，且无需逆转奇异协方差。
  if (is.null(design)) design = ridge_design(X)
  H = sweep(design$u,2,design$d/sqrt(lambda),"*")
  if (ncol(H)==n) H = tcrossprod(H)
  opt = kernlab::ipop(c=-Y,H=H,A=matrix(1,1,n),b=0,
                     l=-(1-tau)*weights,u=tau*weights,r=0,
                     sigf=9,maxiter=150)
  if (kernlab::how(opt) != "converged") stop("Ridge QP failed: ",kernlab::how(opt))
  a = as.numeric(kernlab::primal(opt))
  slopes = as.numeric(crossprod(X,a))/lambda
  residual = Y-as.numeric(X %*% slopes)
  ord = order(residual)
  intercept = residual[ord][which(cumsum(weights[ord])>=tau)[1]]
  primal = sum(weights*check_loss(residual-intercept,tau))+lambda/2*sum(slopes^2)
  dual = sum(Y*a)-lambda/2*sum(slopes^2)
  gap = primal-dual
  feasible = abs(sum(a))<1e-7 && all(a>=-(1-tau)*weights-1e-7) && all(a<=tau*weights+1e-7)
  if (!feasible || !is.finite(gap) || abs(gap)>1e-5*(1+abs(primal)))
    stop(sprintf("Ridge QP accuracy failed: tau=%g lambda=%g gap=%g",tau,lambda,gap))
  list(coefficients=c(intercept,slopes),lambda=lambda,duality_gap=gap)
}

ridge_cv = function(X, Y, tau, weights = NULL, fold_id, lambdas = ridge_lambdas, design = NULL){
  n = nrow(X)
  if (is.null(weights)) weights = rep(1/n,n)
  weights = as.numeric(weights/sum(weights))
  if (is.null(design)) design = ridge_cv_design(X,fold_id)
  losses = matrix(0, max(fold_id), length(lambdas))
  for (k in seq_len(max(fold_id))) {
    val = fold_id == k; tr = !val
    for (j in seq_along(lambdas)) {
      fit = ridge_fit(X[tr,,drop=FALSE],Y[tr],tau,weights[tr],lambdas[j],design=design$folds[[k]])
      residual = Y[val]-as.numeric(cbind(1,X[val,,drop=FALSE]) %*% fit$coefficients)
      losses[k,j] = sum(weights[val]*check_loss(residual,tau))
    }
  }
  scores = colSums(losses)
  j = which.min(scores)
  fit = ridge_fit(X,Y,tau,weights,lambdas[j],design=design$full)
  fit$cv_loss = scores[j]
  fit$lambda_boundary = j %in% c(1,length(lambdas))
  fit
}

# 全部有效方向的精确重参数化，供两种权重共同使用。
weight_coordinates = function(X){
  Xc = scale(X,center=TRUE,scale=FALSE)
  ss = svd(Xc, nv=0)
  keep = ss$d > max(dim(Xc))*max(ss$d)*.Machine$double.eps
  ss$u[,keep,drop=FALSE]*sqrt(nrow(X)-1)
}
# 非参数矩条件的冗余列消元：保留同一约束空间，且补偿 rho 保持原 51 列惩罚不变。
vector_np_weights = function(X, coords, conf, rho){
  cs = scale(conf %*% solve(chol(var(conf))))
  full_norm = sum(cor(X, cs)^2)
  coord_norm = sum(cor(coords, cs)^2)
  rho_equiv = if (full_norm > 0 && coord_norm > 0) rho * coord_norm / full_norm else rho
  npFCBPS.Functional(coords, conf, rho = rho_equiv)
}

validate_weights = function(w){
  if (any(!is.finite(w)) || any(w <= 0) || abs(sum(w)-1)>1e-6)
    stop("Weight estimation returned invalid weights")
  invisible(w)
}

# ------------------------------------------------------------------------------
# 2. 单次模拟 (并行): 生成数据 + 计算 FCBPS / npFCBPS 权重
#    51 维向量输入，权重求解时处理精确秩亏。
# ------------------------------------------------------------------------------
single_simulation = function(q, N, P, tgrid, scen){
  library(mvtnorm)
  set.seed(2025 + q)

  d    = gen_data(N, P, scen)
  FPC  = d$FPC
  conf = d$conf

  X = getX(FPC, tgrid = tgrid)$X

  Y_homo = make_Y(FPC, conf, "Y1", hetero = FALSE)
  Y_hetero = make_Y(FPC, conf, "Y1", hetero = TRUE)
  # Draw both outcome families before sampling CV folds, in GitHub order.
  if (scen$n_conf == 3) {
    Y2_homo = make_Y(FPC, conf, "Y2", hetero = FALSE)
    Y2_hetero = make_Y(FPC, conf, "Y2", hetero = TRUE)
    if (scen$outcome == "Y2") {
      Y_homo = Y2_homo
      Y_hetero = Y2_hetero
    }
  }

  # 51 维输入；在权重计算内部消除精确线性冗余。
  treat = X

  rho = as.numeric(Sys.getenv("NP_C", "0.01")) / N

  coords = weight_coordinates(treat)
  fcbps   = FCBPS(coords, conf)
  npfcbps = vector_np_weights(treat, coords, conf, rho = rho)

  validate_weights(fcbps$weights)
  validate_weights(npfcbps$w)
  fold_id = sample(rep(seq_len(ridge_folds), length.out=N))
  design = ridge_cv_design(X,fold_id)
  ridge_fits = lapply(list(Y_homo=Y_homo,Y_hetero=Y_hetero),function(Y)
    setNames(lapply(taus_out,function(tau) list(
      Unweighted=ridge_cv(X,Y,tau,fold_id=fold_id,design=design),
      Np=ridge_cv(X,Y,tau,npfcbps$w,fold_id=fold_id,design=design),
      Para=ridge_cv(X,Y,tau,fcbps$weights,fold_id=fold_id,design=design))),as.character(taus_out)))
  list(
    result=list(w.para=fcbps$weights,w.np=npfcbps$w),
    simu_data=list(X=X,Y_homo=Y_homo,Y_hetero=Y_hetero,
                   fold_id=fold_id,ridge_fits=ridge_fits)
  )
}


# ------------------------------------------------------------------------------
# 3. 分析: 给定权重与数据, 对某个 tau、某种方差结构,
#    返回 3 x 3 矩阵:
#      行序: Unweighted, Np, Para
# ------------------------------------------------------------------------------
analyze_block = function(results, simu_data, Q, beta_true, tau, y_field){
  bh_u = bh_np = bh_pa = vector("list", Q)
  fit_diagnostics = list()
  for (q in 1:Q) {
    X = simu_data[[q]]$X
    Y = simu_data[[q]][[y_field]]
    nc = ncol(X)

    # 51 个斜率系数乘以 ncol -> 函数取值尺度的向量因果效应
    recon = function(fit) nc * fit$coefficients[-1]

    fits = simu_data[[q]]$ridge_fits[[y_field]][[as.character(tau)]]
    bh_u[[q]] = recon(fits$Unweighted)
    bh_np[[q]] = recon(fits$Np)
    bh_pa[[q]] = recon(fits$Para)
    fit_diagnostics[[q]] = do.call(rbind,lapply(names(fits),function(m)
      data.frame(replication=q,method=m,tau=tau,outcome=y_field,
                 lambda=fits[[m]]$lambda,cv_loss=fits[[m]]$cv_loss,
                 boundary=fits[[m]]$lambda_boundary,duality_gap=fits[[m]]$duality_gap)))
  }

  metric = function(bh_list){
    M    = do.call(cbind, bh_list)                                 # 51 x Q
    se   = apply(M, 2, function(b) mean((b - beta_true)^2))        # 每次重复的 SE
    bias = rowMeans(M) - beta_true                                 # 平均偏差 (逐网格点)
    c(MedSE = median(se), MSE = mean(se), SB = mean(bias^2))
  }

  out = rbind(
    Unweighted = metric(bh_u),
    Np         = metric(bh_np),
    Para       = metric(bh_pa)
  )
  attr(out,"ridge_diagnostics") = do.call(rbind,fit_diagnostics)
  out
}


# ------------------------------------------------------------------------------
# 4. 汇总曲线和配对效应
result_rows = list()
pair_rows = list()
result_block = function(metrics, group, N, vstruct){
  data.frame(setting = group, N = N, tau = rep(taus_out, each = 3),
             het = vstruct == "Heteroscedastic",
             method = rep(c("u", "np", "para"), times = length(taus_out)),
             metrics, row.names = NULL)
}

# 5. 全局参数与场景定义
# ==============================================================================
Q         = as.integer(Sys.getenv("VECTOR_Q", "200"))
P         = 6
taus_out  = c(0.25, 0.5, 0.75)      # 三个分位数
tgrid     = 0:50/50                 # 51 个打点
N_vec     = as.integer(strsplit(Sys.getenv("VECTOR_N", "400,800"),",")[[1]]) # 两种样本量
ridge_folds = as.integer(Sys.getenv("VECTOR_FOLDS", "5"))
ridge_lambdas = 10^seq(-4,2,length.out=7)
run_pairs = tolower(Sys.getenv("VECTOR_RUN_PAIRS","true")) == "true"
output_dir = Sys.getenv("VECTOR_OUTPUT_DIR", script_dir)
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
stopifnot(Q>=1,all(N_vec>=max(12,2*ridge_folds)),ridge_folds>=2)
# 向量因果效应真值 = 真实因果效应函数在打点处的取值 (51 维)
beta_quantile = 2*sqrt(2)*sin(2*pi*tgrid) + sqrt(2)*cos(2*pi*tgrid) +
  0.5*sqrt(2)*sin(4*pi*tgrid) + 0.5*sqrt(2)*cos(4*pi*tgrid)

het_reference = readRDS(file.path(script_dir, "het_truth.rds"))
pair_reference = readRDS(file.path(script_dir, "pair_truth.rds"))

# Simu1 - Simu6 场景 (与原 simu1_..._optimized 系列一致)
scenarios = list(
  list(name = "Simu1", conf_type = "linear",    n_conf = 1, outcome = "Y1"),
  list(name = "Simu2", conf_type = "linear",    n_conf = 3, outcome = "Y1"),
  list(name = "Simu3", conf_type = "linear",    n_conf = 3, outcome = "Y2"),
  list(name = "Simu4", conf_type = "nonlinear", n_conf = 3, outcome = "Y1"),
  list(name = "Simu5", conf_type = "nonlinear", n_conf = 3, outcome = "Y2"),
  list(name = "Simu6", conf_type = "bimodal",   n_conf = 1, outcome = "Y1")
)

export_objs = c("single_simulation", "gen_data", "getFPC", "getX", "make_conf", "make_Y",
                "getC_bimodal", "getFPC_bimodal", "r_bimodal",
                "FCBPS", "npFCBPS.Functional", "P", "tgrid", "ridge_folds", "weight_coordinates", "vector_np_weights", "validate_weights", "script_dir",
                "ridge_design", "ridge_cv_design", "ridge_fit", "ridge_cv",
                "check_loss", "ridge_lambdas", "taus_out")

# 默认使用检测到的总逻辑核心数减1；VECTOR_CORES 可显式覆盖。
detected_cores = detectCores()
if (is.na(detected_cores)) detected_cores = 1L
num_cores = max(1L, as.integer(Sys.getenv("VECTOR_CORES", detected_cores-1L)))


# 实时进度由父进程统一显示，避免多个工作进程互相覆盖 Console。
format_duration = function(seconds){
  if (!is.finite(seconds)) return("--:--:--")
  seconds = max(0,round(seconds))
  sprintf("%02d:%02d:%02d",seconds %/% 3600,(seconds %% 3600) %/% 60,seconds %% 60)
}
progress = new.env(parent=emptyenv())
progress$start = Sys.time()
progress$reps = 0L
progress$files = 0L
progress$total_reps = length(scenarios)*length(N_vec)*Q
progress$total_files = length(scenarios)+if(run_pairs) 4L else 0L
progress$last = -Inf
progress$width = 0L
show_progress = function(label="",stage_done=0L,force=FALSE){
  elapsed = as.numeric(difftime(Sys.time(),progress$start,units="secs"))
  if (!force && elapsed-progress$last<1) return(invisible(NULL))
  progress$last = elapsed
  ratio = (progress$reps+progress$files)/(progress$total_reps+progress$total_files)
  filled = floor(24*ratio)
  bar = paste0(strrep("=",filled),strrep("-",24-filled))
  remaining = if(progress$reps==0) Inf else
    elapsed/progress$reps*(progress$total_reps-progress$reps)
  eta = if(progress$reps==progress$total_reps && progress$files<progress$total_files)
    "汇总结果中" else format_duration(remaining)
  line = sprintf("[%s] %5.1f%% | 模拟 %d/%d | 汇总组 %d/%d | %s %d/%d | 已用 %s | 预计剩余 %s",
    bar,100*ratio,progress$reps,progress$total_reps,progress$files,progress$total_files,
    label,stage_done,Q,format_duration(elapsed),eta)
  cat("\r",line,strrep(" ",max(0,progress$width-nchar(line,type="width"))),sep="")
  flush.console()
  progress$width = nchar(line,type="width")
  if (ratio==1) cat("\n")
  invisible(NULL)
}

# 按完成顺序收集每次重复，即时更新进度，并立即派发下一任务。
run_stage = function(scen, N){
  label = sprintf("%s N=%d",scen$name,N)
  completed = 0L
  sim = vector("list",Q)
  record = function(q,value){
    if (inherits(value,"try-error") || is.null(value) || is.null(value$result))
      stop("Replication failed: ",label," q=",q," ",paste(value,collapse=" "))
    sim[[q]] <<- value
    completed <<- completed+1L
    progress$reps = progress$reps+1L
    show_progress(label,completed,force=TRUE)
  }
  show_progress(label,0L,force=TRUE)
  if (num_cores == 1L) {
    for(q in seq_len(Q)) record(q,single_simulation(q,N,P,tgrid,scen=scen))
  } else if (.Platform$OS.type != "windows") {
    active = list()
    on.exit({
      if(length(active)) {
        for(job in active) try(tools::pskill(job$process$pid),silent=TRUE)
        try(mccollect(lapply(active,`[[`,"process"),wait=FALSE),silent=TRUE)
      }
    },add=TRUE)
    next_q = 1L
    while(completed<Q) {
      while(next_q<=Q && length(active)<num_cores) {
        q = next_q
        job = mcparallel(single_simulation(q,N,P,tgrid,scen=scen),mc.set.seed=FALSE,silent=TRUE)
        active[[as.character(job$pid)]] = list(process=job,q=q)
        next_q = next_q+1L
      }
      done = mccollect(lapply(active,`[[`,"process"),wait=FALSE)
      if(length(done)) for(pid in names(done)) {
        q = active[[pid]]$q
        active[[pid]] = NULL
        record(q,done[[pid]])
      }
      show_progress(label,completed)
      if(completed<Q && !length(done)) Sys.sleep(0.1)
    }
  } else {
    cl = makeCluster(min(num_cores,Q))
    on.exit(stopCluster(cl),add=TRUE)
    clusterExport(cl,c(export_objs,"N","scen"),envir=environment())
    invisible(clusterEvalQ(cl, {
      library(mvtnorm)
      source(file.path(script_dir,"FCBPS.R"))
      source(file.path(script_dir,"npFCBPS.R"))
    }))
    # Windows 分批派发；每批内负载均衡，批完成时更新进度。
    batches = split(seq_len(Q),ceiling(seq_len(Q)/num_cores))
    for(batch in batches) {
      values = parLapplyLB(cl,batch,function(q) single_simulation(q,N,P,tgrid,scen=scen))
      for(i in seq_along(batch)) record(batch[i],values[[i]])
    }
  }
  cat("\n")
  list(results=lapply(sim,`[[`,"result"),simu_data=lapply(sim,`[[`,"simu_data"))
}

# ==============================================================================
# 6. 主循环: 场景 x 样本量 -> 并行阶段 -> 同/异方差各输出一表
# ==============================================================================
overall_start = Sys.time()

# 缓存 Simu1 的权重与数据 (revise_1_treat 局部因果效应设置与 Simu1 相同, 后面复用)
simu1_cache = list()

for (scen in scenarios) {
  for (N in N_vec) {

    cat(sprintf("\n==================== %s | N = %d ====================\n", scen$name, N))

    st = run_stage(scen, N)
    if (run_pairs && scen$name == "Simu1") simu1_cache[[as.character(N)]] = st

    # ---- 同方差 / 异方差 各生成一张表 ----
    for (vstruct in c("Homoscedastic", "Heteroscedastic")) {
      y_field = if (vstruct == "Homoscedastic") "Y_homo" else "Y_hetero"

      blocks = lapply(taus_out, function(tau) {
        truth = if (y_field == "Y_hetero") het_reference[[tolower(scen$name)]][[as.character(tau)]] else beta_quantile
        stopifnot(length(truth) == length(tgrid), all(is.finite(truth)))
        analyze_block(st$results, st$simu_data, Q, truth, tau, y_field)
      })
      M9x3 = do.call(rbind,blocks)

      result_rows[[length(result_rows)+1L]] = result_block(M9x3,scen$name,N,vstruct)
    }
  }
  progress$files = progress$files+1L
  show_progress(paste0("已汇总 ",scen$name),Q,force=TRUE)
  cat("\n")
}

cat("\nSimu1-Simu6 完成：已汇总六个场景。\n")


# ==============================================================================
# 7. 附加: revise_1_treat 向量情形 —— 四组局部因果效应 (Pair1 - Pair4)
# ------------------------------------------------------------------------------
# 使用本脚本 Simu1 的设置（单混杂、Y1），复用其数据和权重。
# 四组“向量 treatment”为对比方向函数 D_m 在打点处取值构成的 51 维向量。
# 局部因果效应 delta_m = ∫ beta(t) D_m(t) dt (梯形积分), 用向量因果效应估计 beta_hat 代入。
# 评价指标: Bias / Var / RMSE (与 revise_1_treat 一致)。
# ==============================================================================

# 梯形积分 (网格 50, dx = 1/50), 同 revise_1_treat
integrate_1d = function(y, dx = 1/50) sum((y[-1] + y[-length(y)]) / 2) * dx

# 四个对比方向 D1-D4 (在 tgrid 上取值), 同 revise_1_treat
D_list = lapply(pair_reference$pairs, function(pair)
  drop(getX(matrix(pair$x1 - pair$x2, nrow=1), tgrid)$X))

# 对给定 tau、方差结构, 返回 4 个 Pair 的 3x3 矩阵 (行: 3 个方法; 列: Bias/Var/RMSE)
analyze_pairs_block = function(results, simu_data, Q, tau, y_field, D_list, true_deltas){
  Dmat = do.call(cbind, D_list)                       # 51 x 4

  methods = c("u", "np", "pa")
  delta = setNames(lapply(methods, function(m) matrix(NA, Q, 4)), methods)
  for (q in 1:Q) {
    X = simu_data[[q]]$X
    Y = simu_data[[q]][[y_field]]
    nc = ncol(X)
    recon = function(fit) as.numeric(nc * fit$coefficients[-1])
    fits = simu_data[[q]]$ridge_fits[[y_field]][[as.character(tau)]]
    bh = list(u=recon(fits$Unweighted),np=recon(fits$Np),pa=recon(fits$Para))
    for (m in methods) delta[[m]][q, ] = sapply(1:4, function(k) integrate_1d(bh[[m]] * Dmat[, k]))
  }

  metr = function(est, truth) c(truth = truth, bias = mean(est) - truth,
                                var = mean((est - mean(est))^2), rmse = sqrt(mean((est - truth)^2)))

  # 每个 Pair 一个 3x3 矩阵
  lapply(1:4, function(k){
    rbind(
      Unweighted = metr(delta$u[, k],  true_deltas[k]),
      Np         = metr(delta$np[, k], true_deltas[k]),
      Para       = metr(delta$pa[, k], true_deltas[k])
    )
  })
}

if (run_pairs) {
cat("\n===== 附加: revise_1_treat 向量情形 (四组局部因果效应 Pair1-4) =====\n")
for (N in N_vec) {
  st = simu1_cache[[as.character(N)]]     # 复用 Simu1 已算权重与数据

  for (vstruct in c("Homoscedastic", "Heteroscedastic")) {
    y_field = if (vstruct == "Homoscedastic") "Y_homo" else "Y_hetero"

    # per_tau[[t]] 为该 tau 下 4 个 Pair 的 3x3 列表
    per_tau = lapply(taus_out, function(tau) {
      ref = pair_reference$truth
      ref = ref[ref$het == (y_field == "Y_hetero") & ref$tau == tau, ]
      true_deltas = ref$truth[match(names(D_list), ref$pair)]
      stopifnot(all(is.finite(true_deltas)))
      analyze_pairs_block(st$results, st$simu_data, Q, tau, y_field, D_list, true_deltas)
    })

    for (k in 1:4) {
      metrics = do.call(rbind, lapply(per_tau, function(x) x[[k]]))
      tab = result_block(metrics, paste0("pair", k), N, vstruct)
      names(tab)[names(tab) == "setting"] = "pair"
      pair_rows[[length(pair_rows)+1L]] = tab[, c("N", "tau", "het", "pair",
                                                 "method", "truth", "bias", "var", "rmse")]
      show_progress("汇总Pair",Q,force=TRUE)
    }
  }
}
for(k in 1:4) {
  progress$files = progress$files+1L
  show_progress(paste0("已汇总 Pair",k),Q,force=TRUE)
}
}

slope_table = do.call(rbind, result_rows)
slope_table$setting = tolower(slope_table$setting)
slope_table$Q = Q
slope_path = file.path(output_dir, "vector_slope.csv")
write.csv(slope_table[, c("setting", "N", "tau", "het", "method", "Q", "MedSE", "MSE", "SB")],
          slope_path, row.names = FALSE)
message("结果已写入 ", slope_path)
if (run_pairs) {
  pairs_path = file.path(output_dir, "vector_pairs.csv")
  write.csv(do.call(rbind, pair_rows), pairs_path, row.names = FALSE)
  message("结果已写入 ", pairs_path)
}
