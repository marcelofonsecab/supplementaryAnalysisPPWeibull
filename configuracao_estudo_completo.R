# Configuração da rodada integral da dissertação.
B_ESTUDO <- 1000L
N_WORKERS <- 4L
SALVAR_A_CADA <- 24L
SEED_ESTUDO <- 20261211L

N_ATUAL <- c(20L, 30L, 50L, 100L, 200L)
N_HISTORICO <- 50L
CENSURA_ATUAL <- c(.50, .70, .90)
CENSURA_HISTORICO <- .30
FORMA_ATUAL <- 1
ESCALA_ATUAL <- 1

# Os dois fatores da mesma linha sao pareados.
PERFIS <- data.frame(
  perfil = 1:6,
  fator_escala_hist = c(1, 1.5, .5, 1, 1, 1.5),
  fator_forma_hist = c(1, 1, 1, 1.5, .5, 1.5))
CENARIOS_ESTUDO <- montar_cenarios_estudo(
  perfis = PERFIS, n_atual = N_ATUAL, n_hist = N_HISTORICO,
  forma_atual = FORMA_ATUAL, escala_atual = ESCALA_ATUAL,
  censura_atual = CENSURA_ATUAL, censura_hist = CENSURA_HISTORICO, tipo = "I")

# kappa = a+b, usando as concentracoes das Betas comparadas por
# Bennett et al. (2021, sec. 2.2.2) e Shen et al. (2026, analises normal e de melanoma).
# A media das Betas desta sensibilidade e calibrada por KL em cada replica.
CONCENTRACOES_ESTUDO <- c(.6, 1, 2, 4, 11)
CONCENTRACAO_REFERENCIA <- 4

CONFIG_ESTUDO <- list(
  prioris = c("IJ", "CJ", "Ramos", "Flat"),
  betas = betas_padrao(),
  incluir_kl = TRUE,
  kl = controle_kl(metodo = "MLE", modo = "beta",
                   concentracao = CONCENTRACAO_REFERENCIA, epsilon = 1e-6),
  concentracoes_kl = CONCENTRACOES_ESTUDO,
  ramos = NULL,
  # Registre suas log-densidades em d(forma) d(escala) e selecione seus nomes em prioris.
  prioris_personalizadas = list(),
  # Limites da escala e tempos de confiabilidade da versao anterior divididos por 100.
  # Os limites definem o suporte da priori, em unidades da escala atual.
  limites = list(forma = c(.05, 20), escala = c(.0001, 1000)*ESCALA_ATUAL),
  tempos = c(.5, 1)*ESCALA_ATUAL,
  controle = controle_vida("padrao"),
  nivel = .95,
  incluir_pooling = FALSE,
  integracao_compartilhada = TRUE)

DESENHOS_ESTUDO <- c("incondicional", "condicional")
