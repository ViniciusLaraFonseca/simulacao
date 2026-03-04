#carregando pacote 
library(sf)
library(geobr)
library(nimble)
library(MASS)
library(dplyr)
library(tidyverse)
library(spdep)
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

Sys.getenv("http_proxy")
Sys.getenv("https_proxy")
# 1. Carregar municípios
reg_shape <- read_immediate_region(year = 2017, simplified = TRUE)
#usar 2017 para bater com 510 regioes imediatas

reg_shape <- reg_shape %>% rename(code_imediata = code_immediate)
str(reg_shape)

reg_shape$code_imediata  <- as.numeric(reg_shape$code_imediata)
str(reg_shape)


# 2. Construir vizinhanças (queen)
nb <- poly2nb(reg_shape, queen = TRUE)

# 3. Objetos para o NIMBLE
num <- sapply(nb, length)
adj <- unlist(nb)
weights <- rep(1, length(adj))
l_adj <- length(adj)

N_regions <- length(reg_shape$code_imediata)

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