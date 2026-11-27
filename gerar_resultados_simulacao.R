# No terminal: Rscript gerar_resultados_simulacao.R resultados/completo
# No RStudio: source("gerar_resultados_simulacao.R", encoding = "UTF-8")
for (arquivo in c("ler_resultados", "graficos_simulacao", "mapas_simulacao",
                 "tabela_simulacao", "tabelas_trabalho"))
  source(file.path("figuras", paste0(arquivo, ".R")), encoding = "UTF-8")

if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Instale ggplot2 com install.packages('ggplot2').")
args <- if (any(grepl("^--file=.*gerar_resultados_simulacao[.]R$", commandArgs())))
  commandArgs(trailingOnly = TRUE) else character()
pasta <- if (length(args)) args[1L] else Sys.getenv("WEIBULL_RESULTADOS", "resultados/teste")
dados <- ler_metricas(pasta)
destino <- file.path(pasta, "dissertacao")
graficos <- file.path(destino, "figuras")
tabelas <- file.path(destino, "tabelas")
dir.create(graficos, recursive = TRUE, showWarnings = FALSE)
dir.create(tabelas, recursive = TRUE, showWarnings = FALSE)

salvar_perfis(read.csv(file.path(pasta, "cenarios_planejados.csv")), file.path(graficos, "perfis.png"))
salvar_disponibilidade_kl(pasta, tabelas)
for (desenho in intersect(unique(dados$desenho), c("condicional", "incondicional"))) {
  for (perfil in intersect(unique(dados$perfil), c(1L, 3L, 5L))) {
    salvar_tabela_estimadores(dados, tabelas, perfil, desenho)
  }
}
if ("condicional" %in% dados$desenho) {
  salvar_mapas_simulacao(dados, file.path(graficos, "mapas"))
  salvar_tabela_cobertura_perfis(dados, tabelas)
  recortes <- data.frame(perfil = c(1L, 1L, 3L, 5L), par = c("forma", "escala", "escala", "forma"))
  for (i in seq_len(nrow(recortes))) {
    perfil <- recortes$perfil[i]
    par <- recortes$par[i]
    manter <- with(dados, abs(censura_alvo_atual - .90) < 1e-8 & desenho == "condicional" &
                     falhas_atuais == "todas" & regra %in% regras_comparacao)
    z <- dados[which(manter & dados$perfil == perfil & dados$parametro == par), , drop = FALSE]
    if (!nrow(z)) next
    for (tipo in c("reqm", "vies", "cobertura", "largura", "painel")) {
      metrica <- c(reqm = "rmse_mediana", vies = "vies_mediana", cobertura = "cobertura", largura = "largura_media")
      if (tipo != "painel" && !any(is.finite(z[[metrica[[tipo]]]]))) next
      grafico_simulacao(dados, tipo, perfil = perfil, parametro = par, pasta = graficos)
    }
  }
  if (any(dados$perfil == 1L & dados$desenho == "condicional" & dados$censura_alvo_atual == .90)) {
    for (desenho in intersect(c("condicional", "incondicional"), dados$desenho))
      salvar_tabela_simulacao(dados, perfil = 1, censura = 90,
        base = c("Flat", "IJ", "CJ", "Ramos"), regra = "KL 11",
        desenho = desenho, pasta = tabelas)
  }
}
message("Figuras e tabelas em: ", normalizePath(destino))
