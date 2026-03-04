# ==============================================================================
# GeraçãoCenario2.R
# ==============================================================================
library(nimble)
library(MASS) # Necessário para ginv (inversa generalizada) e mvrnorm
# Função para gerar amostra de um modelo ICAR próprio
# C: matriz de adjacência (diagonal zero)
# sig: variância marginal desejada (inverso da precisão)
sample_icar <- function(C, sig = 1) {
  num <- rowSums(C)
  n <- ncol(C)
  
  Q <- -C
  diag(Q) <- num
  
  Q_aux <- eigen(Q)$vectors[, order(eigen(Q)$values)]
  D_aux <- sort(eigen(Q)$values)
  
  rnd <- rnorm(n - 1, 0, sqrt(sig * (1 / D_aux[-1])))
  rnd <- Q_aux %*% c(0, rnd)
  return(as.vector(rnd))
}
cat("--- Carregando Estrutura de Vizinhança Fornecida ---\n")

# 1. DADOS DE VIZINHANÇA (Fornecidos pelo usuário)
N_regions <- 75
num <- c(6,5,5,4,5,4,3,7,3,7,5,6,3,4,4,4,8,6,4,8,6,4,7,3,6,9,5,7,2,3,2,4,5,2,7,8,3,5,9,5,8,5,4,2,6,2,9,3,9,6,6,7,5,6,6,5,2,7,5,3,9,5,5,4,4,5,6,4,4,6,5,6,3,9,2)
adj <- c(2,3,5,12,17,18,1,4,5,6,17,1,5,7,12,19,2,6,17,31,1,2,3,6,7,2,4,5,7,3,5,6,9,12,15,19,21,30,58,8,15,19,11,18,27,28,39,58,74,10,17,18,20,28,1,3,8,18,19,58,14,17,20,13,20,23,42,8,9,21,36,22,26,45,68,1,2,4,11,13,18,20,31,1,10,11,12,17,58,3,8,9,12,11,13,14,17,23,28,67,73,8,15,27,30,36,58,16,26,42,45,14,20,32,35,42,67,73,57,64,71,36,41,49,51,63,66,16,22,33,45,47,62,65,68,70,10,21,36,39,58,10,11,20,39,55,67,74,41,48,8,21,58,4,17,23,35,55,67,26,44,65,68,70,40,54,23,32,42,45,47,55,56,15,21,25,27,37,39,51,66,36,51,71,40,43,52,54,72,10,27,28,36,53,60,61,66,74,34,38,46,52,54,25,29,48,49,51,54,64,72,14,22,23,35,45,38,52,59,72,33,68,16,22,26,35,42,47,40,52,26,35,45,49,50,56,61,62,74,29,41,54,25,41,47,50,59,61,63,69,72,47,49,52,59,62,70,25,36,37,41,64,71,38,40,43,46,50,59,70,39,61,63,66,69,34,38,40,41,48,72,28,32,35,56,67,74,35,47,55,61,74,24,71,8,10,12,18,21,27,30,43,49,50,52,72,39,61,74,39,47,49,53,56,60,69,74,75,26,47,50,65,70,25,49,53,66,69,24,41,51,71,26,33,62,70,25,36,39,53,63,20,23,28,32,55,73,16,26,33,44,49,53,61,63,26,33,50,52,62,65,24,37,51,57,64,38,41,43,49,54,59,20,23,67,10,28,39,47,55,56,61,60,75,61,74)

set.seed(1)
cat("--- Iniciando Simulação com Efeito Espacial ICAR ---\n")

# --- PASSO 2: DEFINIR PARÂMETROS GERAIS ---
n_times   <- 100 
p         <- 3   
K         <- 4   

# Parâmetros de Regressão e Dinâmicos
beta_true  <- c(-1.0, 1.0, 0.5) 
w_true     <- runif(N_regions,0.7,0.99)
a0_true    <- 1.0
b0_true    <- 1.0

# --- PASSO 3: SIMULAÇÃO DO EFEITO ESPACIAL (s) USANDO sample_icar ---
cat("--- Gerando Efeito Espacial (s) via sample_icar ---\n")

# Construir Matriz de Adjacência (V) a partir de adj e num (já existente)
V <- matrix(0, nrow = N_regions, ncol = N_regions)
idx_adj <- 1
for(i in 1:N_regions){
  if(num[i] > 0){
    vizinhos <- adj[idx_adj:(idx_adj + num[i] - 1)]
    V[i, vizinhos] <- 1
    idx_adj <- idx_adj + num[i]
  }
}

# Definir precisão espacial verdadeira (tau_s_true) e converter para variância (sig)
tau_s_true <- 5.0      # precisão
sig_s_true <- 1 / tau_s_true  # variância correspondente

# Gerar s a partir do ICAR próprio
s_true <- sample_icar(V, sig = sig_s_true)

# (Opcional) Garantir que a soma seja zero, embora a função já retorne um vetor centrado
s_true <- s_true - mean(s_true)

# Resumo do s gerado
print(summary(s_true))



# --- PASSO 4: CLUSTERS E GAMMAS ---
# Simulação simplificada de clusters baseada nos dados fornecidos ou aleatória
# Como clAI foi fornecido no prompt, vamos usar uma lógica similar ou aleatória para teste
# Aqui vou gerar aleatório para manter o script independente, mas mantendo K=4
h_cumulativo <- matrix(0, nrow = N_regions, ncol = K)
cluster_ids  <- sample(1:K, N_regions, replace = TRUE) # Simulado
for(i in 1:N_regions) {
  k <- cluster_ids[i]
  h_cumulativo[i, 1:k] <- 1
}

# Gammas Fixos
gamma_true <- c(0.05, 0.10, 0.10, 0.15) 

# --- PASSO 5: EPSILON E PREDITOR LINEAR ---
epsilon_true <- numeric(N_regions)
for(i in 1:N_regions) {
  epsilon_true[i] <- 1 - sum(h_cumulativo[i, ] * gamma_true)
}

# Simulando Covariáveis (x) e Offset (E)
x_true <- array(rnorm(N_regions * n_times * p), dim = c(N_regions, n_times, p))
E_raw  <- matrix(runif(N_regions * n_times, 150, 250), nrow = N_regions)
E_true <- E_raw / mean(E_raw) 

# --- CÁLCULO DE g_it COM INCLUSÃO DE s[i] ---
g_it_true <- array(NA, dim = c(N_regions, n_times))

for(i in 1:N_regions) {
  for(t in 1:n_times) {
    prod_val <- sum(x_true[i, t, ] * beta_true)
    
    # AQUI ENTRA O EFEITO ESPACIAL s_true[i]
    # log(mu) = log(lambda) + log(E) + log(epsilon) + X*beta + s
    g_it_true[i, t] <- E_true[i, t] * epsilon_true[i] * exp(prod_val + s_true[i])
  }
}

# --- PASSO 6: SIMULAR LAMBDA E Y ---
lambda_true <- matrix(NA, nrow = N_regions, ncol = n_times)
Y_ini       <- matrix(NA, nrow = N_regions, ncol = n_times)

at_true  <- matrix(NA, nrow = N_regions, ncol = n_times + 1)
bt_true  <- matrix(NA, nrow = N_regions, ncol = n_times + 1)

for(i in 1:N_regions) {
  at_true[i, 1] <- a0_true
  bt_true[i, 1] <- b0_true
  
  for(t in 1:n_times) {
    att_true_val <- w_true[i] * at_true[i, t]
    btt_true_val <- w_true[i] * bt_true[i, t]
    
    lambda_true[i, t] <- rgamma(1, shape = att_true_val, rate = btt_true_val)
    
    # Média Poisson
    mu_it <- lambda_true[i, t] * g_it_true[i, t]
    Y_ini[i, t] <- rpois(1, mu_it)
    
    at_true[i, t+1] <- att_true_val + Y_ini[i, t]
    bt_true[i, t+1] <- btt_true_val + g_it_true[i, t]
  }
}

# --- PASSO 7: PREPARAR OBJETOS PARA O NIMBLE ---

# O modelo ICAR no Nimble precisa de um vetor de pesos (geralmente 1 para vizinhos)
weights_nimble <- rep(1, length(adj)) 

constants_nimble <- list(
  n_regions = N_regions, 
  n_times   = n_times, 
  p         = p, 
  K         = K, 
  h         = h_cumulativo,
  mu_beta   = rep(0, p),
  a_unif    = 0.0, b_unif = 0.1,  
  a0        = a0_true, b0 = b0_true, 
  w = 0.9,
  
  # DADOS ESPACIAIS PARA NIMBLE
  adj       = adj,
  num       = num,
  weights   = weights_nimble,
  L         = length(adj)
)

data_nimble <- list(
  Y = Y_ini, 
  E = E_true, 
  x = x_true
)

# Inits 1 (Valores Verdadeiros)
inits_nimble_1 <- list(
  beta   = beta_true,
  gamma  = gamma_true,
  lambda = lambda_true,
  tau_s  = tau_s_true,
  s      = s_true
)

# Inits 2 (Valores Aleatórios)
inits_nimble_2 <- list(
  beta   = rnorm(p, 0, 0.5),
  gamma  = gamma_true * 0.9,
  lambda = matrix(rgamma(N_regions * n_times, 1, 1), nrow = N_regions),
  tau_s  = 1,
  s      = rep(0, N_regions) # Começar s em 0 é seguro para MCMC
)

inits_list_nimble <- list(inits_nimble_1, inits_nimble_2)

cat("--- Geração de Dados Concluída ---\n")