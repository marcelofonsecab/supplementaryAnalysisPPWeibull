# Curvas de confiabilidade posterior e intervalos pontuais de credibilidade.
salvar_comparacao_toledo <- function(ajuste, saida,
    comparacoes = list(kl11_vs_beta_10_1 = c("Ramos__KL_Beta_EB_kappa_11", "Ramos__Beta(10,1)")),
    rotulos = c("Ramos__KL_Beta_EB_kappa_11" = "KL 11 (Ramos)",
                "Ramos__Beta(10,1)" = "Beta(10,1) (Ramos)"),
    nivel = .95, n_tempos = 201L, multiplicador_tempo = 1.2,
    mostrar_limites_tracejados = FALSE) {
  if (is.null(ajuste$grade$pontos) || is.null(ajuste$ajustes) ||
      !length(ajuste$ajustes)) {
    stop("O RDS nao possui grade/pesos posteriores. Verifique guardar_ajustes=TRUE.")
  }

  dir.create(saida, recursive = TRUE, showWarnings = FALSE)

  modelos_disponiveis <- names(ajuste$ajustes)
  write.csv(data.frame(modelo = modelos_disponiveis),
            file.path(saida, "modelos_disponiveis.csv"), row.names = FALSE)
  cat("\nMODELOS DISPONIVEIS NO RDS:\n")
  print(modelos_disponiveis)

  if (!length(comparacoes) || is.null(names(comparacoes)) ||
      any(!nzchar(names(comparacoes))) || anyDuplicated(names(comparacoes))) {
    stop("Informe uma lista nomeada de comparacoes no inicio do script.")
  }
  for (nome in names(comparacoes)) {
    par_modelos <- comparacoes[[nome]]
    if (length(par_modelos) != 2L || anyDuplicated(par_modelos) ||
        anyNA(par_modelos) || any(!nzchar(par_modelos))) {
      stop("A comparacao '", nome, "' precisa conter DOIS modelos distintos.")
    }
    faltantes <- setdiff(par_modelos, modelos_disponiveis)
    if (length(faltantes)) {
      stop("Modelo(s) indisponivel(is) na comparacao '", nome, "': ",
           paste(faltantes, collapse = ", "),
           "\nVeja modelos_disponiveis.csv em: ", saida)
    }
  }

  grade <- ajuste$grade$pontos
  if (!all(c("forma", "escala") %in% names(grade)) ||
      any(!is.finite(grade$forma)) || any(!is.finite(grade$escala)) ||
      any(grade$forma <= 0) || any(grade$escala <= 0)) {
    stop("Grade Weibull invalida: parametros forma/escala precisam ser positivos.")
  }

  todos_tempos <- c(ajuste$dados$atual$tempo, ajuste$dados$historico$tempo)
  if (!length(todos_tempos) || !any(is.finite(todos_tempos))) {
    stop("Nao ha tempos validos no ajuste.")
  }
  tempos <- seq(0, multiplicador_tempo * max(todos_tempos[is.finite(todos_tempos)]),
                length.out = n_tempos)

  # Quantil da posterior discreta aproximada pela quadratura:
  # o menor valor de x cuja probabilidade acumulada seja >= p.
  quantil_ponderado <- function(x, w, probs) {
    ord <- order(x)
    xs <- x[ord]
    ws <- w[ord]
    ac <- cumsum(ws) / sum(ws)
    vapply(probs, function(p) xs[which(ac >= p)[1L]], numeric(1))
  }

  resumir_curva <- function(modelo) {
    w <- ajuste$ajustes[[modelo]]$peso
    if (is.null(w) || length(w) != nrow(grade) ||
        any(!is.finite(w)) || any(w < 0) || sum(w) <= 0) {
      stop("Pesos posteriores invalidos para: ", modelo)
    }
    w <- w / sum(w)
    probs <- c((1 - nivel)/2, 0.5, 1 - (1 - nivel)/2)
    uma_linha <- function(t) {
      if (t == 0) {
        s <- rep(1, length(w))
      } else {
        z <- grade$forma * (log(t) - log(grade$escala))
        s <- exp(-exp(pmin(z, 700)))
      }
      q <- quantil_ponderado(s, w, probs)
      c(media = sum(s * w), mediana = q[2], inferior = q[1], superior = q[3])
    }
    matriz <- t(vapply(tempos, uma_linha, numeric(4)))
    data.frame(modelo = modelo, tempo_horas = tempos, matriz,
               row.names = NULL, check.names = FALSE)
  }

  nome_legenda <- function(modelo) {
    valor <- unname(rotulos[modelo])
    if (is.na(valor)) modelo else valor
  }

  # Calcular uma vez por modelo; reutilizar em varias comparacoes.
  modelos_usados <- unique(unlist(comparacoes, use.names = FALSE))
  curvas <- setNames(lapply(modelos_usados, resumir_curva), modelos_usados)

  plotar_comparacao <- function(tab1, tab2, par_modelos, titulo) {
    cores <- c("#2166AC", "#D95F02")
    par(mar = c(4.8, 5.0, 3.2, 1.5), mgp = c(2.8, .8, 0))
    plot(range(tempos), c(0, 1), type = "n", las = 1, bty = "l",
         xlab = "Tempo (horas)",
         ylab = "Confiabilidade R(t)", main = titulo,
         cex.main = 1.02)
    abline(h = seq(0, 1, .2), col = "#E4E4E4", lwd = .8)
    # Faixas antes das linhas, para ambas as curvas permanecerem visiveis.
    for (i in seq_along(par_modelos)) {
      tab <- if (i == 1L) tab1 else tab2
      polygon(c(tab$tempo_horas, rev(tab$tempo_horas)),
              c(tab$inferior, rev(tab$superior)),
              col = grDevices::adjustcolor(cores[i], alpha.f = .16),
              border = NA)
    }
    for (i in seq_along(par_modelos)) {
      tab <- if (i == 1L) tab1 else tab2
      lines(tab$tempo_horas, tab$media, col = cores[i], lwd = 2.7,
            lty = if (i == 1L) 1 else 2)
      if (mostrar_limites_tracejados) {
        lines(tab$tempo_horas, tab$inferior, col = cores[i], lwd = .8, lty = 3)
        lines(tab$tempo_horas, tab$superior, col = cores[i], lwd = .8, lty = 3)
      }
    }
    legend("topright", legend = vapply(par_modelos, nome_legenda, character(1)),
           col = cores, lty = c(1, 2), lwd = 2.7, bty = "n", cex = .87,
           bg = "white")
  }

  exportacoes <- list()
  for (nome in names(comparacoes)) {
    par_modelos <- comparacoes[[nome]]
    tab1 <- curvas[[par_modelos[1L]]]
    tab2 <- curvas[[par_modelos[2L]]]
    titulo <- NA
    arquivo_base <- gsub("[^A-Za-z0-9_-]", "_", nome)
    png_path <- file.path(saida, paste0(arquivo_base, ".png"))
    pdf_path <- file.path(saida, paste0(arquivo_base, ".pdf"))
    csv_path <- file.path(saida, paste0(arquivo_base, ".csv"))

    grDevices::png(png_path, width = 1800, height = 1100, res = 180)
    tryCatch(plotar_comparacao(tab1, tab2, par_modelos, titulo),
             finally = grDevices::dev.off())

    grDevices::pdf(pdf_path, width = 10, height = 6.2, useDingbats = FALSE)
    tryCatch(plotar_comparacao(tab1, tab2, par_modelos, titulo),
             finally = grDevices::dev.off())

    tab1$comparacao <- nome
    tab2$comparacao <- nome
    junto <- rbind(tab1, tab2)
    write.csv(junto, csv_path, row.names = FALSE, fileEncoding = "UTF-8")
    exportacoes[[nome]] <- junto
    message("Gerado: ", png_path, " | ", pdf_path, " | ", csv_path)
  }
  write.csv(do.call(rbind, exportacoes),
            file.path(saida, "todas_comparacoes.csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
  invisible(do.call(rbind, exportacoes))
}
