# ==============================================================================
# run_fixed_w_unif_T_100_A_510_parallel.R
# Executa três modelos em paralelo com w fixo (0.9, 0.85, 0.99) usando dados ICAR
# ==============================================================================

rm(list = ls())
inicio_global <- Sys.time()
setwd("C:/Users/vlara/OneDrive/Estatistica UFMG/Mestrado/Pesquisa/Simulacao/main/main")
# ---------------------------
# 0. Pacotes
# ---------------------------
pkgs <- c("nimble", "coda", "parallel", "dplyr", "ggplot2", "tidyr", "readr", "stringr")
for(p in pkgs) {
  if(!require(p, character.only = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}

# Limitar threads para evitar oversubscription
Sys.setenv(OMP_NUM_THREADS = "1")
Sys.setenv(MKL_NUM_THREADS = "1")
if(requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1)
}

# ---------------------------
# 1. Carregar dados gerados (com efeito espacial)
# ---------------------------
cat("Carregando dados de ValoresIniciais_ICAR.R...\n")
source("geracao_w_unif_T_100_A_510.R")  # gera constants_nimble, data_nimble, inits_list_nimble, valores verdadeiros

# Extrair objetos necessários
n_regions <- constants_nimble$n_regions
n_times   <- constants_nimble$n_times
p         <- constants_nimble$p
K         <- constants_nimble$K
h         <- constants_nimble$h
adj       <- constants_nimble$adj
num       <- constants_nimble$num
weights   <- constants_nimble$weights   # vetor de 1's
L         <- constants_nimble$L

# Verdadeiros
beta_true   <- get("beta_true", envir = .GlobalEnv)
gamma_true  <- get("gamma_true", envir = .GlobalEnv)
s_true      <- get("s_true", envir = .GlobalEnv)
tau_s_true  <- get("tau_s_true", envir = .GlobalEnv)
lambda_true <- get("lambda_true", envir = .GlobalEnv)
epsilon_true<- get("epsilon_true", envir = .GlobalEnv)

cat("Dados carregados. n_regions =", n_regions, ", n_times =", n_times, "\n")

# ---------------------------
# 2. Código do modelo Nimble (w fixo, sem prior para w)
# ---------------------------
code_spatial_fixed_w <- nimbleCode({
  # Priors regressão
  for (j in 1:p) {
    beta[j] ~ dnorm(mu_beta[j], sd = 10)
  }
  
  # Priors clusters (gamma)
  gamma[1] ~ dunif(min = a_unif, max = b_unif)
  for(j in 2:K) {
    gamma[j] ~ dunif(min = 0, max = (1 - sum(gamma[1:(j-1)])))
  }
  
  # Priors espaciais (ICAR)
  sigma_s ~ T(dt(0,1,1),0,)
  tau_s <- 1 / (sigma_s^2)
  s[1:n_regions] ~ dcar_normal(adj[1:L], weights[1:L], num[1:n_regions], tau_s, zero_mean = 1)
  
  # Verossimilhança
  for (i in 1:n_regions) {
    epsilon[i] <- 1 - inprod(h[i, 1:K], gamma[1:K])
    
    for(t in 1:n_times) {
      lambda[i, t] ~ dgamma(1, 1)   # dummy, será substituído pelo FFBS
      
      log(mu[i, t]) <- log(lambda[i, t]) + log(E[i, t]) + log(epsilon[i]) +
        inprod(beta[1:p], x[i, t, 1:p]) + s[i]
      
      Y[i, t] ~ dpois(mu[i, t])
      logLik_Y[i, t] <- dpois(Y[i, t], mu[i, t], log = TRUE)
    }
  }
})

#Definindo diretório

# ---------------------------
# 3. Função worker (executa um cenário com w fixo)
#    Inclui a definição do sampler FFBS dentro dela para evitar problemas de serialização
# ---------------------------
run_fixed_w <- function(w_fixed, output_dir) {
  # Carrega pacotes necessários no worker
  library(nimble)
  library(coda)
  library(dplyr)
  library(ggplot2)
  library(readr)
  
  # --- Definição do amostrador FFBS (com s[i] incluso) ---
  ffbs_sampler_Lambda_it <- nimbleFunction(
    contains = sampler_BASE,
    setup = function(model, mvSaved, target, control) {
      n_regions <- control$n_regions
      n_times   <- control$n_times
      p         <- control$p
      a0        <- control$a0
      b0        <- control$b0
      w         <- control$w
      buf_size <- n_regions * (n_times + 1)
      at_buf <- nimNumeric(buf_size, 0)
      bt_buf <- nimNumeric(buf_size, 0)
      
      calcNodes   <- model$getDependencies(target, self = FALSE)
      targetNodes <- model$expandNodeNames(target)
      
      setupOutputs(at_buf, bt_buf)
    },
    
    run = function() {
      declare(i, integer())
      declare(t, integer())
      declare(k, integer())
      declare(prod_val, double())
      declare(g_it, double())
      declare(att_t, double())
      declare(btt_t, double())
      declare(shape_tmp, double())
      declare(rate_tmp, double())
      declare(lambda_futuro, double())
      declare(nu, double())
      declare(idx, integer())
      declare(idx_next, integer())
      
      for(i in 1:n_regions) {
        idx <- (i-1)*(n_times+1) + 1
        at_buf[idx] <<- a0
        bt_buf[idx] <<- b0
        
        for(t in 1:n_times) {
          idx      <- (i-1)*(n_times+1) + t
          idx_next <- idx + 1
          
          att_t <- w * at_buf[idx]
          btt_t <- w * bt_buf[idx]
          
          prod_val <- 0
          for(k in 1:p) prod_val <- prod_val + model$x[i, t, k] * model$beta[k]
          
          # g_it com efeito espacial s[i]
          g_it <- model$E[i, t] * model$epsilon[i] * exp(prod_val + model$s[i])
          
          at_buf[idx_next] <<- att_t + model$Y[i, t]
          bt_buf[idx_next] <<- btt_t + g_it
        }
        
        # Backward sampling
        idx <- (i-1)*(n_times+1) + n_times + 1
        shape_tmp <- at_buf[idx]
        rate_tmp  <- bt_buf[idx]
        model$lambda[i, n_times] <<- rgamma(1, shape = shape_tmp, rate = rate_tmp)
        
        for(t_idx in 1:(n_times-1)) {
          t_back  <- n_times - t_idx
          idx_buf <- (i-1)*(n_times+1) + t_back + 1
          lambda_futuro <- model$lambda[i, t_back + 1]
          
          shape_tmp <- (1 - w) * at_buf[idx_buf]
          rate_tmp  <- bt_buf[idx_buf]
          
          nu <- rgamma(1, shape = shape_tmp, rate = rate_tmp)
          model$lambda[i, t_back] <<- nu + w * lambda_futuro
        }
      }
      
      model$calculate(calcNodes)
      copy(from = model, to = mvSaved, row = 1, nodes = targetNodes, logProb = TRUE)
    },
    methods = list(reset = function() {})
  )
  # --- Fim da definição do sampler ---
  
  cat("\n--- Iniciando cenário com w =", w_fixed, "---\n")
  
  # Criar diretórios de saída
  scenario_dir <- file.path(output_dir, paste0("w_", gsub("\\.", "_", w_fixed)))
  dir.create(scenario_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(scenario_dir, "lambdas"), showWarnings = FALSE)
  dir.create(file.path(scenario_dir, "traceplots"), showWarnings = FALSE)
  
  # Preparar constantes: adicionar w como vetor fixo
  # (as constantes são recebidas do ambiente global, via export)
  constants <- constants_nimble
  
  
  # Dados e inits (usar primeira cadeia como inicial)
  data  <- data_nimble
  inits <- inits_list_nimble[[1]]   # inits verdadeiros (ou pode usar o segundo com ruído)
  
  # Construir modelo
  model <- nimbleModel(code = code_spatial_fixed_w,
                       constants = constants,
                       data = data,
                       inits = inits,
                       check = FALSE)
  Cmodel <- compileNimble(model)
  
  # Configurar MCMC
  conf <- configureMCMC(model)
  conf$removeSamplers("lambda")
  conf$addSampler(target = "lambda",
                  type = ffbs_sampler_Lambda_it,
                  control = list(n_regions = n_regions,
                                 n_times = n_times,
                                 p = p,
                                 a0 = constants$a0,
                                 b0 = constants$b0,
                                 w = constants$w))
  # Change the default RW samplers to help convergence of the chains:
  conf$removeSampler("gamma")
  conf$addSampler(target = c("gamma"), type = "AF_slice")
  conf$printSamplers()
  # 1. Definir apenas as regiões de interesse para não explodir a memória
  regions_interest <- c(1, 8, 15, 19, 22, 31, 34, 40, 46, 55, 65, 75)
  
  # 2. Criar os nomes específicos dos lambdas ("lambda[1, 1]", "lambda[1, 2]", etc.)
  lambda_monitors <- character()
  for(r in regions_interest) {
    for(t in 1:n_times) {
      lambda_monitors <- c(lambda_monitors, paste0("lambda[", r, ", ", t, "]"))
    }
  }
  
  # 3. Adicionar aos monitores do NIMBLE (Removemos o 'lambda' global e inserimos o específico)
  
  conf$addMonitors(c("beta", "gamma", "s", "tau_s", "logLik_Y"))
  conf$addMonitors(lambda_monitors)
  
  # Construir e compilar MCMC
  Rmcmc <- buildMCMC(conf)
  Cmcmc <- compileNimble(Rmcmc, project = model)
  
  # Parâmetros de execução
  niter   <- 20000   # pode aumentar para 50000 em produção
  nburnin <- 5000
  nchains <- 2
  
  cat("Rodando MCMC (", niter, " iterações, ", nchains, " cadeias)...\n")
  samples <- runMCMC(Cmcmc,
                     niter = niter,, thin =10,
                     nburnin = nburnin,
                     nchains = nchains,
                     inits = inits_list_nimble,   # usa duas listas de inits
                     samplesAsCodaMCMC = TRUE,
                     summary = FALSE,
                     WAIC = FALSE)
  
  # Salvar amostras
  saveRDS(samples, file = file.path(scenario_dir, "samples.rds"))
  
  # Converter para matriz (todas as cadeias)
  samples_mat <- as.matrix(samples)
  
  # ==========================================================
  # 4. PÓS-PROCESSAMENTO ROBUSTO (OTIMIZADO)
  # ==========================================================
  
  library(coda)
  library(ggplot2)
  library(readr)
  library(stringr)
  
  samples_mat <- as.matrix(samples)
  
  # ==========================================================
  # Criar mcmc.list corretamente
  # ==========================================================
  
  mcmc_list_full <- mcmc.list(lapply(1:nchains, function(chain)
    as.mcmc(samples[[chain]])
  ))
  
  # ==========================================================
  # Função de métricas HPD
  # ==========================================================
  
  compute_metrics <- function(samples_vec, true_value) {
    
    if(var(samples_vec) < 1e-12){
      return(data.frame(
        Mean = mean(samples_vec),
        SD   = sd(samples_vec),
        HPD_Lower = NA,
        HPD_Upper = NA,
        Bias = mean(samples_vec) - true_value,
        MSE  = (mean(samples_vec) - true_value)^2,
        Coverage = NA
      ))
    }
    
    mcmc_obj <- as.mcmc(samples_vec)
    hpd <- HPDinterval(mcmc_obj, prob = 0.95)
    
    mean_est <- mean(samples_vec)
    sd_est   <- sd(samples_vec)
    
    data.frame(
      Mean = mean_est,
      SD   = sd_est,
      HPD_Lower = hpd[1],
      HPD_Upper = hpd[2],
      Bias = mean_est - true_value,
      MSE  = (mean_est - true_value)^2 + sd_est^2,
      Coverage = as.integer(true_value >= hpd[1] & true_value <= hpd[2])
    )
  }
  
  # ==========================================================
  # Gelman robusto
  # ==========================================================
  
  safe_gelman <- function(mcmc_obj){
    tryCatch({
      gelman.diag(mcmc_obj, autoburnin = FALSE)$psrf[,1]
    }, error = function(e){
      rep(NA, nvar(mcmc_obj))
    })
  }
  
  # ==========================================================
  # Parâmetros estruturais
  # ==========================================================
  
  beta_names  <- paste0("beta[",1:p,"]")
  gamma_names <- paste0("gamma[",1:K,"]")
  
  params_struct <- c(beta_names, gamma_names, "tau_s")
  
  # ==========================================================
  # 4.1 Beta
  # ==========================================================
  
  beta_metrics <- do.call(rbind,lapply(1:p,function(j){
    compute_metrics(samples_mat[,beta_names[j]],beta_true[j])
  }))
  
  beta_metrics <- cbind(Parameter=beta_names,beta_metrics)
  
  beta_metrics$ESS  <- effectiveSize(mcmc_list_full[,beta_names])
  beta_metrics$Rhat <- safe_gelman(mcmc_list_full[,beta_names])
  
  write_csv(beta_metrics,file.path(scenario_dir,"beta_metrics.csv"))
  
  # ==========================================================
  # 4.2 Gamma
  # ==========================================================
  
  gamma_metrics <- do.call(rbind,lapply(1:K,function(k){
    compute_metrics(samples_mat[,gamma_names[k]],gamma_true[k])
  }))
  
  gamma_metrics <- cbind(Parameter=gamma_names,gamma_metrics)
  
  gamma_metrics$ESS  <- effectiveSize(mcmc_list_full[,gamma_names])
  gamma_metrics$Rhat <- safe_gelman(mcmc_list_full[,gamma_names])
  
  write_csv(gamma_metrics,file.path(scenario_dir,"gamma_metrics.csv"))
  
  # ==========================================================
  # 4.3 s espacial
  # ==========================================================
  
  s_names <- paste0("s[",1:n_regions,"]")
  
  s_metrics <- do.call(rbind,lapply(1:n_regions,function(i){
    compute_metrics(samples_mat[,s_names[i]],s_true[i])
  }))
  
  s_metrics <- cbind(Region=1:n_regions,s_metrics)
  
  s_metrics$ESS  <- effectiveSize(mcmc_list_full[,s_names])
  s_metrics$Rhat <- NA
  
  ESS_s_mean <- mean(s_metrics$ESS,na.rm=TRUE)
  corr_s <- cor(s_true,s_metrics$Mean)
  
  write_csv(s_metrics,file.path(scenario_dir,"s_metrics.csv"))
  
  # ==========================================================
  # 4.4 tau_s
  # ==========================================================
  
  tau_metrics <- compute_metrics(samples_mat[,"tau_s"],tau_s_true)
  
  tau_metrics <- cbind(Parameter="tau_s",tau_metrics)
  
  tau_metrics$ESS  <- effectiveSize(mcmc_list_full[,"tau_s"])
  tau_metrics$Rhat <- safe_gelman(mcmc_list_full[,"tau_s"])
  
  write_csv(tau_metrics,file.path(scenario_dir,"tau_metrics.csv"))
  
  # ==========================================================
  # 4.5 Lambda (vetorizado)
  # ==========================================================
  
  lambda_names <- lambda_monitors
  lambda_mat <- samples_mat[,lambda_names,drop=FALSE]
  
  idx <- str_match(lambda_names,"lambda\\[(\\d+),\\s*(\\d+)\\]")
  
  regions <- as.numeric(idx[,2])
  times   <- as.numeric(idx[,3])
  
  lambda_means <- colMeans(lambda_mat)
  
  lambda_hpd <- t(apply(lambda_mat,2,function(x){
    HPDinterval(as.mcmc(x))[1,]
  }))
  
  lambda_true_vec <- mapply(function(i,t) lambda_true[i,t],regions,times)
  
  lambda_summary <- data.frame(
    Region=regions,
    Time=times,
    True=lambda_true_vec,
    Mean=lambda_means,
    Lower=lambda_hpd[,1],
    Upper=lambda_hpd[,2]
  )
  
  write_csv(lambda_summary,file.path(scenario_dir,"lambda_selected.csv"))
  
  ESS_lambda_mean <- mean(effectiveSize(mcmc_list_full[,lambda_names]),na.rm=TRUE)
  
  # ==========================================================
  # 4.6 THETA (vetorizado)
  # ==========================================================
  
  beta_cols  <- grep("^beta\\[",colnames(samples_mat),value=TRUE)
  beta_draws <- samples_mat[,beta_cols,drop=FALSE]
  
  n_iter <- nrow(samples_mat)
  n_lambda <- length(lambda_names)
  
  theta_mat <- matrix(NA,n_iter,n_lambda)
  theta_true <- numeric(n_lambda)
  
  for(j in seq_len(n_lambda)){
    
    i <- regions[j]
    t <- times[j]
    
    x_it <- data_nimble$x[i,t,]
    
    lin_pred <- beta_draws %*% x_it
    
    theta_mat[,j] <- lambda_mat[,j]*exp(lin_pred)
    
    theta_true[j] <- lambda_true[i,t]*exp(sum(x_it*beta_true))
  }
  
  theta_mean <- colMeans(theta_mat)
  
  theta_hpd <- t(apply(theta_mat,2,function(x){
    HPDinterval(as.mcmc(x))[1,]
  }))
  
  theta_summary <- data.frame(
    Region=regions,
    Time=times,
    True=theta_true,
    Mean=theta_mean,
    Lower=theta_hpd[,1],
    Upper=theta_hpd[,2],
    w_fit=w_fixed
  )
  
  write_csv(theta_summary,file.path(scenario_dir,"theta_selected.csv"))
  
  # ==========================================================
  # 4.7 WAIC + LPML
  # ==========================================================
  
  loglik_names <- grep("logLik_Y",colnames(samples_mat),value=TRUE)
  
  if(length(loglik_names)>0){
    
    loglik_mat <- samples_mat[,loglik_names,drop=FALSE]
    
    lppd <- sum(apply(loglik_mat,2,function(x){
      m <- max(x)
      m + log(mean(exp(x-m)))
    }))
    
    p_waic <- sum(apply(loglik_mat,2,var))
    
    waic <- -2*(lppd-p_waic)
    
    CPO_inv <- apply(loglik_mat,2,function(x){
      mean(exp(-x))
    })
    
    LPML <- sum(log(1/CPO_inv))
    
    write_csv(
      data.frame(WAIC=waic,LPML=LPML,lppd=lppd,pWAIC=p_waic),
      file.path(scenario_dir,"criteria.csv")
    )
    
  }else{
    
    waic <- NA
    LPML <- NA
    
  }
  
  # ==========================================================
  # 4.8 Diagnósticos globais
  # ==========================================================
  
  ESS_struct <- effectiveSize(mcmc_list_full[,params_struct])
  Rhat_struct <- safe_gelman(mcmc_list_full[,params_struct])
  
  ESS_global_min <- min(ESS_struct,na.rm=TRUE)
  Rhat_global_max <- max(Rhat_struct,na.rm=TRUE)
  
  # ==========================================================
  # 4.9 Resultado final
  # ==========================================================
  
  result_df <- data.frame(
    w=w_fixed,
    WAIC=waic,
    LPML=LPML,
    Corr_s=corr_s,
    MSE_beta=mean(beta_metrics$MSE),
    MSE_gamma=mean(gamma_metrics$MSE),
    MSE_s=mean(s_metrics$MSE),
    Coverage_beta=mean(beta_metrics$Coverage,na.rm=TRUE),
    Coverage_gamma=mean(gamma_metrics$Coverage,na.rm=TRUE),
    Coverage_s=mean(s_metrics$Coverage,na.rm=TRUE),
    Coverage_tau=tau_metrics$Coverage,
    ESS_beta_min=min(beta_metrics$ESS,na.rm=TRUE),
    ESS_gamma_min=min(gamma_metrics$ESS,na.rm=TRUE),
    ESS_tau=tau_metrics$ESS,
    ESS_s_mean=ESS_s_mean,
    ESS_lambda_mean=ESS_lambda_mean,
    ESS_global_min=ESS_global_min,
    Rhat_max=Rhat_global_max
  )
  #gráficos
  df_beta <- data.frame(
    Value = as.vector(samples_mat[, beta_names]),
    Parameter = rep(beta_names, each = nrow(samples_mat))
  )
  
  p_beta_density <- ggplot(df_beta, aes(x = Value)) +
    geom_density(fill = "grey70") +
    facet_wrap(~ Parameter, scales = "free") +
    theme_bw() +
    labs(title = paste("Posterior densities - beta (w =", w_fixed, ")"))
  
  ggsave(file.path(scenario_dir, "dens_beta.png"),
         p_beta_density, width = 8, height = 6)
  df_gamma <- data.frame(
    Value = as.vector(samples_mat[, gamma_names]),
    Parameter = rep(gamma_names, each = nrow(samples_mat))
  )
  
  p_gamma_density <- ggplot(df_gamma, aes(x = Value)) +
    geom_density(fill = "grey70") +
    facet_wrap(~ Parameter, scales = "free") +
    theme_bw() +
    labs(title = paste("Posterior densities - gamma (w =", w_fixed, ")"))
  
  ggsave(file.path(scenario_dir, "dens_gamma.png"),
         p_gamma_density, width = 8, height = 6)
  df_s <- data.frame(
    True = s_true,
    Estimated = s_metrics$Mean
  )
  
  p_s_scatter <- ggplot(df_s, aes(x = True, y = Estimated)) +
    geom_point() +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    theme_bw() +
    labs(title = paste("s_true vs s_hat (corr =",
                       round(corr_s, 3), ")"))
  
  ggsave(file.path(scenario_dir, "s_scatter.png"),
         p_s_scatter, width = 6, height = 6)
  lambda_names <- grep("^lambda\\[", colnames(samples_mat), value = TRUE)
  lambda_summary <- data.frame()
  
  for(nm in lambda_names) {
    
    idx <- stringr::str_match(nm, "lambda\\[(\\d+),\\s*(\\d+)\\]")
    i <- as.numeric(idx[2])
    t <- as.numeric(idx[3])
    if(i %in% regions_interest) {
    # Novamente, IF removido.
    mcmc_obj <- as.mcmc(samples_mat[, nm])
    hpd <- HPDinterval(mcmc_obj)
    
    lambda_summary <- rbind(lambda_summary,
                            data.frame(
                              Region = i,
                              Time   = t,
                              True   = lambda_true[i, t],
                              Mean   = mean(samples_mat[, nm]),
                              Lower  = hpd[1],
                              Upper  = hpd[2]
                            )
    )
  }}
  
  write_csv(lambda_summary, file.path(scenario_dir, "lambda_selected.csv"))
  
  p_lambda <- ggplot(lambda_summary, aes(x = Time)) +
    geom_ribbon(aes(ymin = Lower, ymax = Upper),
                fill = "grey70", alpha = 0.5) +
    geom_line(aes(y = Mean), color = "black") +
    geom_line(aes(y = True), color = "red",
              linetype = "dashed") +
    facet_wrap(~ Region, scales = "free_y", ncol = 3) +
    theme_bw() +
    labs(title = paste("Lambda estimado (w =", w_fixed, ")"))
  
  ggsave(file.path(scenario_dir, "painel_lambda.png"),
         p_lambda, width = 12, height = 10)
  trace_params <- c(beta_names, gamma_names, "tau_s")
  
  df_trace <- data.frame(
    Iter = rep(1:nrow(samples_mat), times = length(trace_params)),
    Value = as.vector(samples_mat[, trace_params]),
    Parameter = rep(trace_params,
                    each = nrow(samples_mat))
  )
  
  p_trace <- ggplot(df_trace,
                    aes(x = Iter, y = Value)) +
    geom_line(alpha = 0.3) +
    facet_wrap(~ Parameter, scales = "free_y") +
    theme_bw() +
    labs(title = paste("Traceplots (w =", w_fixed, ")"))
  
  ggsave(file.path(scenario_dir, "traceplots.png"),
         p_trace, width = 10, height = 6)
  ESS_all <- effectiveSize(mcmc_list_full[, params_struct])
  
  df_ess <- data.frame(ESS = ESS_all)
  
  p_ess <- ggplot(df_ess, aes(x = ESS)) +
    geom_histogram(bins = 20, fill = "grey70") +
    theme_bw() +
    labs(title = "Distribuição do ESS (parâmetros estruturais)")
  
  ggsave(file.path(scenario_dir, "hist_ESS_struct.png"),
         p_ess, width = 6, height = 4)
  return(result_df)  
}


# ---------------------------
# 5. Execução paralela dos três cenários
# ---------------------------
w_values <- c(0.7, 0.9)
n_cores <- min(length(w_values), parallel::detectCores() - 1)
if(n_cores < 1) n_cores <- 1

cat("\n=== Iniciando cluster com", n_cores, "núcleos ===\n")
output_dir <- "C:/Users/vlara/OneDrive/Estatistica UFMG/Mestrado/Pesquisa/Simulacao/main/resultados_fixed_w_unif_T_100_A_510"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
cl <- makeCluster(n_cores)

# Exportar objetos necessários para os workers (NÃO exportar a nimbleFunction)
clusterExport(cl, c("constants_nimble", "data_nimble", "inits_list_nimble",
                    "n_regions", "n_times", "p", "K",
                    "beta_true", "gamma_true", "s_true", "tau_s_true", "lambda_true",
                    "code_spatial_fixed_w",   # código do modelo (é um objeto nimbleCode, também cuidado, mas geralmente funciona)
                    "run_fixed_w","output_dir"))

# Carregar pacotes nos workers
clusterEvalQ(cl, {
  library(nimble)
  library(coda)
  library(dplyr)
  library(ggplot2)
  library(readr)
  setwd("C:/Users/vlara/OneDrive/Estatistica UFMG/Mestrado/Pesquisa/Simulacao/main/main")
  Sys.setenv(OMP_NUM_THREADS = "1")
  Sys.setenv(MKL_NUM_THREADS = "1")
  if(requireNamespace("RhpcBLASctl", quietly = TRUE)) RhpcBLASctl::blas_set_num_threads(1)
})

# Executar em paralelo
resultados <- parLapply(cl, w_values, function(w) {
  run_fixed_w(w, output_dir)
})

stopCluster(cl)

# ==========================================================
# 6. CONSOLIDAÇÃO DOS LAMBDAS E GRÁFICO COMPARATIVO FINAL
# ==========================================================

library(dplyr)
library(readr)
library(ggplot2)
library(stringr)
library(grid)

cat("\nConsolidando resultados de lambda...\n")

# ---------------------------
# 6.1 Ler todos os lambda_selected.csv
# ---------------------------

lambda_all <- lapply(w_values, function(w) {
  
  path <- file.path(output_dir,
                    paste0("w_", gsub("\\.", "_", w)),
                    "lambda_selected.csv")
  
  df <- read_csv(path, show_col_types = FALSE)
  
  df$w_fit <- factor(w)   # garantir fator consistente
  
  return(df)
  
}) %>%
  bind_rows()

# Ordenar fatores para legenda consistente
lambda_all$w_fit <- factor(lambda_all$w_fit,
                           levels = sort(unique(lambda_all$w_fit)))

# ---------------------------
# 6.2 Ajuste leve para estética
# ---------------------------

lambda_all <- lambda_all %>%
  arrange(Region, Time, w_fit)

# ---------------------------
# 6.3 Gráfico comparativo final
# ---------------------------

cat("Gerando gráfico comparativo de lambda...\n")

p_lambda_compare <- ggplot(lambda_all,
                           aes(x = Time,
                               y = Mean,
                               color = w_fit,
                               fill  = w_fit,
                               group = w_fit)) +
  
  # HPD
  geom_ribbon(aes(ymin = Lower, ymax = Upper),
              alpha = 0.15,
              color = NA) +
  
  # Média posterior
  geom_line(linewidth = 0.8) +
  
  
  # Verdadeiro
  geom_line(
    data = lambda_all %>%
      distinct(Region, Time, True),
    aes(x = Time, y = True, group = Region),
    inherit.aes = FALSE,
    color = "black",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  
  facet_wrap(~ Region,
             scales = "free_y",
             ncol = 3) +
  
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 11),
    legend.text  = element_text(size = 10),
    strip.text   = element_text(size = 9),
    panel.spacing = unit(0.9, "lines")
  ) +
  
  labs(
    title = expression(paste("Comparação das trajetórias posteriores de ",
                             lambda[i,t])),
    subtitle = "Linha preta tracejada: valor verdadeiro",
    x = "Tempo",
    y = expression(lambda[i,t]),
    color = "w (ajuste)",
    fill  = "w (ajuste)"
  )

# ---------------------------
# 6.4 Salvar em alta resolução
# ---------------------------

ggsave(
  filename = file.path(output_dir, "lambda_comparativo.png"),
  plot     = p_lambda_compare,
  width    = 14,
  height   = 10,
  dpi      = 300
)

cat("Gráfico salvo em resultados_fixed_w_unif_T_100_A_510/lambda_comparativo.png\n")

# ==========================================================
# 7. CONSOLIDAÇÃO E PAINEL COMPARATIVO DE THETA
# ==========================================================

cat("\nConsolidando resultados de theta...\n")

theta_all <- lapply(w_values, function(w) {
  
  path <- file.path(output_dir,
                    paste0("w_", gsub("\\.", "_", w)),
                    "theta_selected.csv")
  
  df <- read_csv(path, show_col_types = FALSE)
  df$w_fit <- factor(w)
  df
  
}) %>%
  bind_rows()

theta_all$w_fit <- factor(theta_all$w_fit,
                          levels = sort(unique(theta_all$w_fit)))

theta_all <- theta_all %>%
  arrange(Region, Time, w_fit)

cat("Gerando gráfico comparativo de theta...\n")

p_theta_compare <- ggplot(theta_all,
                          aes(x = Time,
                              y = Mean,
                              color = w_fit,
                              fill  = w_fit,
                              group = w_fit)) +
  
  geom_ribbon(aes(ymin = Lower, ymax = Upper),
              alpha = 0.15,
              color = NA) +
  
  geom_line(linewidth = 0.8) +
  
  geom_line(
    data = theta_all %>%
      distinct(Region, Time, True),
    aes(x = Time, y = True, group = Region),
    inherit.aes = FALSE,
    color = "black",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  
  facet_wrap(~ Region,
             scales = "free_y",
             ncol = 3) +
  
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 9),
    panel.spacing = unit(0.9, "lines")
  ) +
  
  labs(
    title = expression(paste("Comparação das trajetórias posteriores de ",
                             theta[i,t])),
    subtitle = "Linha preta tracejada: valor verdadeiro",
    x = "Tempo",
    y = expression(theta[i,t]),
    color = "w (ajuste)",
    fill  = "w (ajuste)"
  )

ggsave(file.path(output_dir, "theta_comparativo.png"),
       p_theta_compare,
       width = 14,
       height = 10,
       dpi = 300)

cat("\n========================================\n")
cat("Tempo total de execução:\n")
print(Sys.time() - inicio_global)
cat("========================================\n")
