# Execute na raiz, depois de aplicar_toledo.R ou restaurar_toledo.R.
source("carregar.R", encoding = "UTF-8")
source("figuras/tabelas_trabalho.R", encoding = "UTF-8")
args <- if (any(grepl("^--file=.*gerar_resultados_toledo[.]R$", commandArgs())))
  commandArgs(trailingOnly = TRUE) else character()
base_toledo <- if (length(args)) args[1L] else Sys.getenv("WEIBULL_TOLEDO", "resultados/toledo_n50_n20_nomes")
pasta <- file.path(base_toledo, "primeiro")
entrada <- file.path(pasta, "ajuste_completo.rds")
if (!file.exists(entrada)) stop("Execute primeiro aplicar_toledo.R ou restaurar_toledo.R.")
ajuste <- readRDS(entrada)
graficos_vida(ajuste, pasta = file.path(pasta, "graficos"))
salvar_tabela_toledo(pasta)
source("figuras/comparar_curvas_toledo.R", encoding = "UTF-8")
# Aceita os IDs de apresentacao da aplicacao final ou os IDs anteriores.
ids <- names(ajuste$ajustes)
kl11 <- intersect(c("Ramos__KL_Beta_K_11", "Ramos__KL_Beta_EB_kappa_11"), ids)
stopifnot(length(kl11) == 1L)
beta10 <- "Ramos__Beta(10,1)"
salvar_comparacao_toledo(ajuste, file.path(pasta, "comparacoes_duas_curvas_ICr95"),
  comparacoes = list(kl11_vs_beta_10_1 = c(kl11, beta10)),
  rotulos = setNames(c("KL 11 (Ramos)", "Beta(10,1) (Ramos)"), c(kl11, beta10)))
source("figuras/episodios_toledo.R", encoding = "UTF-8")
salvar_esquema_toledo(read.csv(file.path(base_toledo, "eventos_A1.csv")),
                     file.path(pasta, "graficos", "organizacao_dos_episodios.png"))
# Gera linearizacao original e reduzida usando a mesma pasta.
(function() {
  anterior <- Sys.getenv("WEIBULL_TOLEDO", unset = NA_character_)
  on.exit(if (is.na(anterior)) Sys.unsetenv("WEIBULL_TOLEDO") else Sys.setenv(WEIBULL_TOLEDO = anterior))
  Sys.setenv(WEIBULL_TOLEDO = base_toledo)
  source("linearizacao_km_toledo.R", local = TRUE, encoding = "UTF-8")
})()
