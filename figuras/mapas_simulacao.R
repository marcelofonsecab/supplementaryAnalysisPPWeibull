# Mapas de calor no formato da dissertação.
# Usa os dados de figuras/ler_resultados.R; depende apenas de ggplot2
# e de sua dependência scales. Nenhum ajuste estatístico é refeito.

grafico_calor <- function(
    dados, n = 20L, base = c("Flat", "IJ", "CJ", "Ramos"),
    parametro = "forma", metrica = "rmse", perfis = 1:6,
    censuras = c(.5, .7, .9),
    regras = c("sem_historico", "Beta(1,1)", "Beta(0.5,0.5)", "KL 11"),
    desenho = "condicional", estrato = "todas", mostrar_valores = TRUE,
    difere = NA_real_, limite_vies = NULL, faixa_cobertura = c(90, 100)) {

  # Métricas da mediana posterior (estimador principal da dissertação).
  colunas <- c(rmse = "rmse_mediana", vies = "vies_mediana",
               cobertura = "cobertura", largura_media = "largura_media")
  metrica <- match.arg(metrica, names(colunas))
  parametro <- match.arg(parametro, c("forma", "escala"))
  desenho <- match.arg(desenho, c("condicional", "incondicional"))
  stopifnot(length(n) == 1L, length(difere) == 1L)
  obrigatorias <- c("metodo", "nivel", "falhas_atuais", "B_total", "desenho",
    "n_atual", "parametro", "base", "perfil", "censura_alvo_atual", "regra",
    unname(colunas[metrica]))
  faltam <- setdiff(obrigatorias, names(dados))
  if (length(faltam)) stop("Colunas ausentes: ", paste(faltam, collapse = ", "))

  manter <- dados$metodo == "quadratura" & dados$nivel == .95 &
    dados$falhas_atuais == estrato & dados$B_total > 0 &
    dados$desenho == desenho & dados$n_atual == n &
    dados$parametro == parametro & dados$base %in% base &
    dados$perfil %in% perfis & dados$censura_alvo_atual %in% censuras &
    dados$regra %in% regras
  z <- dados[which(manter), , drop = FALSE]
  if (!nrow(z)) stop("Nenhum dado encontrado para os filtros selecionados.")
  chave <- z[c("perfil", "censura_alvo_atual", "base", "regra")]
  if (anyDuplicated(chave)) stop("Mais de um resultado por célula do mapa.")
  z$valor <- z[[colunas[[metrica]]]]
  if (!any(is.finite(z$valor))) stop("Nenhuma métrica finita na seleção.")
  z$valor[!is.finite(z$valor)] <- NA_real_

  # Ordenação e rótulos do código original.
  rotulos <- c(sem_historico = "Sem histórico", "Beta(1,1)" = "Beta(1, 1)",
    "Beta(0.5,0.5)" = "Beta(0,5; 0,5)", "KL 11" = "KL 11")
  nomes <- stats::setNames(regras, regras)
  comuns <- intersect(names(rotulos), regras)
  nomes[comuns] <- rotulos[comuns]
  base_levels <- c("Flat", "IJ", "CJ", "Ramos")
  z$base <- factor(z$base, levels = rev(base_levels[base_levels %in% base]))
  z$regra <- factor(z$regra, levels = regras, labels = unname(nomes[regras]))
  z$perfil_rotulo <- factor(z$perfil, levels = perfis,
                           labels = paste0("Perfil ", perfis))
  z$censura <- factor(z$censura_alvo_atual, levels = censuras,
                       labels = paste0("Censura ", 100 * censuras, "%"))
  eh_vies <- metrica == "vies"
  eh_cobertura <- metrica == "cobertura"
  formatar_legenda <- function(x) sprintf("%.2f", x)

  # A cobertura no CSV original é uma proporção. Converter uma única vez.
  if (eh_cobertura) {
    if (any(z$valor < 0 | z$valor > 1, na.rm = TRUE))
      stop("A coluna cobertura do resumo deve conter proporções entre 0 e 1.")
    z$valor <- 100 * z$valor
  }
  if (!is.na(difere) && !eh_cobertura) {
    z$valor <- if (eh_vies) z$valor - difere else abs(z$valor - difere)
  }

  # Escalas de cores do código original.
  if (eh_vies) {
    limite <- if (is.null(limite_vies)) max(abs(z$valor), na.rm = TRUE) else abs(limite_vies)
    if (!is.finite(limite) || limite == 0) limite <- .02
    escala_cor <- ggplot2::scale_fill_gradient2(
      low = "#084594", mid = "#FFFFFF", high = "#99000D", midpoint = 0,
      limits = c(-limite, limite), oob = scales::squish,
      breaks = function(x) {
        b <- unique(round(pretty(x, n = 4), 2))
        b[b >= x[1] & b <= x[2]]
      }, labels = formatar_legenda, name = "Viés", na.value = "grey95")
    z$cor_texto <- ifelse(abs(z$valor) >= .75 * limite, "white", "#263238")
  } else if (eh_cobertura) {
    if (length(faixa_cobertura) != 2L || any(!is.finite(faixa_cobertura)) ||
        faixa_cobertura[1] < 0 || faixa_cobertura[1] > 90 || faixa_cobertura[2] != 100)
      stop("Use uma faixa como c(90, 100) ou c(0, 100).")
    pontos <- sort(unique(c(faixa_cobertura[1], 90, 95, 100)))
    cores <- ifelse(pontos <= 90, "#99000D", ifelse(pontos == 95, "#FFFFFF", "#084594"))
    marcas <- if (faixa_cobertura[1] == 90) c(90, 92.5, 95, 97.5, 100) else
      sort(unique(c(faixa_cobertura[1], 50, 80, 95, 100)))
    marcas <- marcas[marcas >= faixa_cobertura[1]]
    escala_cor <- ggplot2::scale_fill_gradientn(
      colours = cores, values = scales::rescale(pontos, from = faixa_cobertura),
      limits = faixa_cobertura, oob = scales::squish, breaks = marcas,
      labels = formatar_legenda, name = "Cobertura (%)", na.value = "grey95",
      guide = ggplot2::guide_colourbar(barheight = grid::unit(65, "mm")))
    z$cor_texto <- ifelse(z$valor <= 91 | z$valor >= 99, "white", "#263238")
  } else {
    escala_cor <- ggplot2::scale_fill_gradientn(
      colours = c("#D6EAF5", "#82C4D8", "#A8D5BA", "#F3C77B", "#D46A55"),
      values = c(0, .25, .50, .80, 1), labels = formatar_legenda,
      name = if (metrica == "rmse") "REQM" else "Largura Média", na.value = "grey95")
    z$cor_texto <- "#263238"
  }

  # Perfis nas linhas dos painéis, censura nas colunas e prioris de base no eixo Y.
  p <- ggplot2::ggplot(z, ggplot2::aes(x = regra, y = base, fill = valor)) +
    ggplot2::geom_tile(colour = "white", linewidth = .7) + escala_cor +
    ggplot2::facet_grid(perfil_rotulo ~ censura) +
    ggplot2::labs(title = paste0("Tamanho amostral: n = ", n),
                  x = "Priori de desconto", y = "Priori base") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      strip.text = ggplot2::element_text(face = "bold"), legend.position = "right")
  if (mostrar_valores) {
    z$texto <- ifelse(is.na(z$valor), "", sprintf("%.2f", ifelse(abs(z$valor) < .005, 0, z$valor)))
    p <- p + ggplot2::geom_text(data = z, ggplot2::aes(label = texto, colour = cor_texto),
                                size = 3.5, fontface = "bold") +
      ggplot2::scale_colour_identity()
  }
  p
}

# Mantém a interface chamada por gerar_resultados_simulacao.R e os nomes de saída.
salvar_mapas_simulacao <- function(dados, pasta, desenho = "condicional", estrato = "todas",
                                  faixa_cobertura = c(90, 100), limite_vies = NULL,
                                  width = 11, height = 10, dpi = 300) {
  grupos <- list(
    betas = c("Beta(1,1)", "Beta(0.5,0.5)", "Beta(10,1)", "Beta(1,10)"),
    kl = c("KL 0.6", "KL 1", "KL 2", "KL 4", "KL 11"))
  metricas <- c(rmse = "rmse_mediana", vies = "vies_mediana",
                cobertura = "cobertura", largura_media = "largura_media")
  dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
  manter <- with(dados, metodo == "quadratura" & nivel == .95 &
                   falhas_atuais == estrato & B_total > 0)
  # Comparar o campo desenho ao argumento fora de with() para evitar mascaramento.
  dados <- dados[which(manter & dados$desenho == desenho), , drop = FALSE]
  for (grupo in names(grupos)) for (n in sort(unique(dados$n_atual))) {
    for (par in intersect(c("forma", "escala"), unique(dados$parametro))) {
      z <- dados[which(dados$n_atual == n & dados$parametro == par &
                         dados$regra %in% grupos[[grupo]]), , drop = FALSE]
      if (!nrow(z)) next
      for (m in names(metricas)) {
        if (!any(is.finite(z[[metricas[[m]]]]))) next
        p <- grafico_calor(z, n = n, parametro = par, metrica = m,
                          regras = grupos[[grupo]], desenho = desenho, estrato = estrato,
                          perfis = sort(unique(z$perfil)),
                          censuras = sort(unique(z$censura_alvo_atual)),
                          faixa_cobertura = faixa_cobertura, limite_vies = limite_vies)
        nome <- paste(grupo, par, metricas[[m]], n, sep = "_")
        ggplot2::ggsave(file.path(pasta, paste0(nome, ".png")), p,
                        width = width, height = height, dpi = dpi)
      }
    }
  }
  invisible(pasta)
}

salvar_perfis <- function(plano, arquivo) {
  pares <- unique(plano[c("perfil", "forma_historico", "escala_historico", "forma_atual", "escala_atual")])
  png(arquivo, width = 1350, height = 900, res = 145)
  on.exit(dev.off())
  par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
  t <- seq(0, 4, length.out = 201)
  for (i in order(pares$perfil)) {
    p <- pares[i, ]
    plot(t, pweibull(t, p$forma_atual, p$escala_atual, lower.tail = FALSE),
         type = "l", col = "#0072B2", lwd = 2, ylim = c(0, 1),
         xlab = "Tempo", ylab = "Confiabilidade", main = paste0("P", p$perfil))
    lines(t, pweibull(t, p$forma_historico, p$escala_historico, lower.tail = FALSE),
          col = "#D55E00", lwd = 2, lty = 2)
    legend("topright", c("Atual", "Histórico"), col = c("#0072B2", "#D55E00"),
           lty = c(1, 2), lwd = 2, bty = "n", cex = .8)
  }
  invisible(arquivo)
}
