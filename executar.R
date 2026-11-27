source("carregar.R", encoding = "UTF-8")
source("configuracao_estudo_completo.R", encoding = "UTF-8")

# No terminal: Rscript executar.R teste | completo | zero
# No RStudio: Sys.setenv(WEIBULL_RODADA = "completo"); source("executar.R")
args <- if (any(grepl("^--file=.*executar[.]R$", commandArgs())))
  commandArgs(trailingOnly = TRUE) else character()
rodada <- if (length(args)) args[1L] else Sys.getenv("WEIBULL_RODADA", "teste")
if (length(args) > 1L || !rodada %in% c("teste", "completo", "zero"))
  stop("Use Rscript executar.R teste, completo ou zero.")
workers <- suppressWarnings(as.integer(Sys.getenv("WEIBULL_WORKERS", as.character(N_WORKERS))))
if (is.na(workers) || workers < 1L) stop("WEIBULL_WORKERS deve ser um inteiro positivo.")
lancador <- Sys.getenv("WEIBULL_RSCRIPT", "")
if (nzchar(lancador)) options(vida.rscript = normalizePath(lancador, mustWork = TRUE))

# O teste usa dois tamanhos e as primeiras sementes da rodada completa.
# O índice do cenário e B_ESTUDO são mantidos para preservar essas sementes.
cenarios <- CENARIOS_ESTUDO
ordem <- with(cenarios, order(!(perfil == 1 & n_atual == 20 & censura_atual == .90), cenario))
cenarios <- cenarios[ordem, , drop = FALSE]
if (rodada != "completo") {
  manter <- with(cenarios, perfil == 1 & n_atual %in% c(20L, 30L) & censura_atual == .90)
  cenarios <- cenarios[manter, , drop = FALSE]
}

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
pasta <- Sys.getenv("WEIBULL_DESTINO", file.path("resultados", rodada))
simular_desenhos(cenarios, B = B_ESTUDO, seed = SEED_ESTUDO, config = CONFIG_ESTUDO,
                 pasta = pasta, n_workers = workers, salvar_a_cada = 21L,
                 desenhos = if (rodada == "zero") "zero" else DESENHOS_ESTUDO,
                 replicas = if (rodada == "completo") B_ESTUDO else 4L)
message("Saída da simulação: ", normalizePath(pasta))
