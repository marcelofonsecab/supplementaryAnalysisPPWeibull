salvar_mapas_simulacao <- function(dados, pasta, desenho = "condicional", estrato = "todas") {
  grupos <- list(
    betas = c("Beta(1,1)", "Beta(0.5,0.5)", "Beta(10,1)", "Beta(1,10)"),
    kl = c("KL 0.6", "KL 1", "KL 2", "KL 4", "KL 11")
  )
  metricas <- c(rmse_mediana = "REQM da mediana posterior",
                vies_mediana = "Viés da mediana posterior",
                cobertura = "Cobertura (%)", largura_media = "Largura média")
  dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
  manter <- with(dados, metodo == "quadratura" & nivel == .95 & falhas_atuais == estrato & B_total > 0)
  dados <- dados[which(manter & dados$desenho == desenho), , drop = FALSE]
  for (grupo in names(grupos)) for (n in sort(unique(dados$n_atual))) {
    for (par in unique(dados$parametro)) {
      z <- subset(dados, n_atual == n & parametro == par & regra %in% grupos[[grupo]])
      if (!nrow(z)) next
      z$regra <- factor(z$regra, levels = grupos[[grupo]])
      z$censura <- paste0(round(100 * z$censura_alvo_atual), "%")
      for (m in names(metricas)) {
        z$valor <- z[[m]] * if (m == "cobertura") 100 else 1
        if (!any(is.finite(z$valor))) next
        z$texto <- ifelse(is.finite(z$valor), formatC(z$valor, digits = 2, format = "f"), "")
        p <- ggplot2::ggplot(z, ggplot2::aes(x = regra, y = factor(perfil), fill = valor)) +
          ggplot2::geom_tile(colour = "white") + ggplot2::geom_text(ggplot2::aes(label = texto), size = 2.8) +
          ggplot2::facet_grid(base ~ censura) +
          ggplot2::labs(title = paste(metricas[[m]], "—", par),
                        subtitle = paste("n atual =", n, "|", desenho, "| falhas:", estrato),
                        x = "Regra de desconto", y = "Perfil", fill = NULL) +
          ggplot2::theme_bw(base_size = 11) +
          ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
        p <- if (m == "vies_mediana")
          p + ggplot2::scale_fill_gradient2(low = "#9DC9E2", mid = "white", high = "#EFAB84") else
          p + ggplot2::scale_fill_gradient(low = "white", high = "#8AB6AA")
        nome <- paste(grupo, par, m, n, sep = "_")
        ggplot2::ggsave(file.path(pasta, paste0(nome, ".png")), p, width = 11, height = 8, dpi = 200)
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
