salvar_esquema_toledo <- function(eventos, arquivo, motor = 2L) {
  z <- eventos[eventos$motor == motor, , drop = FALSE]
  z <- z[order(z$hora_global), , drop = FALSE]
  if (!nrow(z)) stop("Motor ausente.")
  horas <- c(0, z$hora_global)
  cores <- c("#4D6275", "#2166AC")
  png(arquivo, width = 1500, height = 450, res = 145)
  on.exit(dev.off())
  par(mar = c(5, 2, 3, 2))
  plot(c(0, max(horas) * 1.05), c(-1, 1), type = "n", yaxt = "n", bty = "n",
       xlab = "Horas acumuladas", ylab = "", main = paste("Episódios do motor", motor))
  for (i in seq_len(nrow(z))) {
    cor <- cores[if (z$ordem_historia[i] == 1L) 1L else 2L]
    segments(horas[i], 0, horas[i + 1L], 0, col = cor, lwd = 4)
    if (i == 1L || z$ordem_historia[i] != z$ordem_historia[i - 1L]) {
      text(mean(horas[c(i, i + 1L)]), -.45,
           if (i == 1L) "Histórico" else "Após a preventiva", col = cor, cex = .95)
    }
  }
  points(z$hora_global, rep(0, nrow(z)), pch = ifelse(z$falha == 1L, 19, 17), cex = 1.3)
  text(z$hora_global, rep(.28, nrow(z)), ifelse(z$falha == 1L, "Falha", "Preventiva"),
       cex = .9)
  invisible(arquivo)
}
