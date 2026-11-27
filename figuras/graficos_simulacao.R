regras_comparacao <- c("sem_historico", "Beta(1,1)", "KL 11")

grafico_simulacao <- function(dados, tipo = c("reqm", "intervalos", "kappa", "ganho", "vies", "cobertura", "largura", "painel"),
                              perfil = 1, censura = 90, parametro = "forma",
                              bases = c("Flat", "IJ", "CJ", "Ramos"), regras = NULL,
                              n = 20, desenho = "condicional", estrato = "todas",
                              estimador = c("mediana", "media"), pasta = "graficos") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Instale ggplot2 com install.packages('ggplot2').")
  tipo <- match.arg(tipo)
  estimador <- match.arg(estimador)
  desenho <- match.arg(desenho, c("condicional", "incondicional"))
  if (tipo == "painel" && length(parametro) != 1L) stop("Escolha forma ou escala para o painel.")
  if (length(perfil) != 1L || length(censura) != 1L || !is.finite(censura) ||
      !length(parametro) || !all(parametro %in% c("forma", "escala")) ||
      length(estrato) != 1L || length(n) != 1L) stop("Confira perfil, censura, parâmetro, n e estrato.")
  q <- if (censura > 1) censura / 100 else censura
  if (q <= 0 || q >= 1) stop("Use a censura como 0.90 ou 90.")
  chave <- c("perfil", "censura_alvo_atual", "parametro", "base", "regra", "n_atual",
             "desenho", "falhas_atuais", "metodo", "nivel")
  faltam <- setdiff(chave, names(dados))
  if (length(faltam)) stop("Colunas ausentes em dados_grafico: ", paste(faltam, collapse = ", "),
                           ". Use o objeto de ler_metricas(resumo = ..., replicas = ...).")
  manter <- dados$perfil == perfil & abs(dados$censura_alvo_atual - q) < 1e-8 &
    dados$parametro %in% parametro & dados$base %in% bases & dados$desenho == desenho &
    dados$falhas_atuais == estrato & tolower(dados$metodo) == "quadratura" & abs(dados$nivel - 0.95) < 1e-8
  z <- as.data.frame(dados[which(manter), , drop = FALSE])
  z$regra <- as.character(z$regra)
  z$n_atual <- as.numeric(as.character(z$n_atual))
  if (any(!is.finite(z$n_atual))) stop("A coluna n_atual precisa conter tamanhos numéricos.")
  tamanhos <- sort(unique(z$n_atual))
  fixar_n <- tipo %in% c("intervalos", "kappa")
  if (fixar_n) z <- z[z$n_atual == n, , drop = FALSE]
  if (is.null(regras)) regras <- regras_comparacao
  if (tipo == "ganho") regras <- setdiff(regras, "sem_historico")
  if (tipo == "kappa") regras <- regras[startsWith(regras, "KL ")]
  z <- z[z$regra %in% regras, , drop = FALSE]
  if (!nrow(z)) stop("Sem linhas em ", tipo, " para os filtros informados. Confira unique(dados_grafico$regra).")
  chaves <- c("n_atual", "parametro", "base", "regra")
  if (anyDuplicated(z[chaves])) stop("Há mais de uma linha por tamanho, parâmetro, base e regra. Confira o resumo.")
  z$base <- factor(z$base, levels = unique(bases))
  z$regra <- factor(z$regra, levels = unique(regras))
  z$parametro <- factor(z$parametro, c("forma", "escala"), c("Forma", "Escala"))

  # rmse e vies, sem sufixo, são aliases da mediana nos resumos do estudo.
  pegar <- function(nome, curto = nome) {
    coluna <- paste(nome, estimador, sep = "_")
    if (coluna %in% names(z)) return(z[[coluna]])
    if (estimador == "mediana" && curto %in% names(z)) return(z[[curto]])
    stop("Falta a coluna ", coluna, " para o gráfico ", tipo, ".")
  }
  titulo <- c(painel = paste("Desempenho na estimação da", parametro[1L]),
              reqm = "Erro de estimação por tamanho amostral", vies = "Viés por tamanho amostral",
              cobertura = "Cobertura por tamanho amostral", largura = "Largura por tamanho amostral",
              intervalos = "Largura e cobertura dos intervalos", kappa = "Efeito da concentração do desconto",
              ganho = "Ganho na REQM em relação ao ajuste sem histórico")
  ponto <- if (estimador == "mediana") "mediana posterior" else "média posterior"
  subtitulo <- paste0("P", perfil, "  |  censura esperada de ", round(100*q), "%  |  ", desenho,
                "  |  falhas atuais: ", estrato, if (fixar_n) paste0("  |  n = ", n) else "")
  ylab <- switch(tipo, painel = NULL, reqm = paste("REQM da", ponto), vies = paste("Viés da", ponto),
                 ganho = paste("Ganho na REQM da", ponto, "(%)"),
                 intervalos = , cobertura = "Cobertura empírica (%)", "Largura média do ICr de 95%")
  xlab <- "Tamanho da amostra atual"
  z$x <- z$n_atual
  serie <- "regra"
  legenda <- "Desconto"
  nota <- NULL
  if (tipo %in% c("cobertura", "intervalos", "painel")) {
    if (!"cobertura" %in% names(z)) stop("Falta a coluna cobertura.")
    if (any(z$cobertura < 0 | z$cobertura > 1, na.rm = TRUE)) stop("A coluna cobertura deve estar em proporção.")
    nota <- "Cobertura entre os intervalos avaliáveis. Linha tracejada em 95%."
  }
  if (tipo %in% c("largura", "intervalos", "kappa", "painel") && !"largura_media" %in% names(z)) stop("Falta a coluna largura_media.")
  z$y <- switch(tipo, painel = NULL, reqm = pegar("rmse"), vies = pegar("vies"), ganho = pegar("ganho_rmse_pareado_pct"),
                cobertura = , intervalos = 100 * z$cobertura, z$largura_media)
  if (tipo == "ganho") {
    pares <- pegar("n_pares", "n_pares_sem_historico")
    z$y[!is.finite(pares) | pares <= 0] <- NA_real_
    disponiveis <- pares[is.finite(z$y)]
    if (length(disponiveis)) {
      nota <- sprintf("Zero = ajuste sem histórico. Ganho positivo indica menor REQM. Pares por ponto: %d a %d.",
                      as.integer(min(disponiveis)), as.integer(max(disponiveis)))
    }
  }
  if (tipo == "intervalos") {
    z$x <- z$largura_media
    xlab <- "Largura média do ICr de 95%"
  }
  if (tipo == "kappa") {
    z$x <- as.numeric(chartr(",", ".", sub("^KL ", "", as.character(z$regra))))
    xlab <- "Concentração da Beta calibrada (escala logarítmica)"
    serie <- "base"
    legenda <- "Priori de base"
  }
  if (tipo == "painel") {
    rotulos_metricas <- c(paste("Viés da", ponto), paste("REQM da", ponto),
                          "Cobertura empírica (%)", "Largura média do ICr de 95%")
    medidas <- list(pegar("vies"), pegar("rmse"), 100 * z$cobertura, z$largura_media)
    ids <- z[c("x", "base", "regra", "parametro")]
    z <- ids[rep(seq_len(nrow(ids)), times = 4L), , drop = FALSE]
    z$metrica <- factor(rep(rotulos_metricas, each = nrow(ids)), levels = rotulos_metricas)
    z$y <- unlist(medidas, use.names = FALSE)
    refs <- data.frame(metrica = factor(rotulos_metricas[c(1L, 3L)], levels = rotulos_metricas),
                       alvo = c(0, 95))
    uma_base <- length(unique(z$base)) == 1L
    if (uma_base) subtitulo <- paste(subtitulo, paste("Base", z$base[1L]), sep = "  |  ")
    nota <- "Linhas tracejadas horizontais: viés zero e cobertura nominal de 95%."
  }
  if (!any(is.finite(z$x) & is.finite(z$y))) stop("Não há estimativas disponíveis para ", tipo, " nesse recorte.")

  # A cor identifica a regra dentro de cada base. Na comparação dos valores de
  # concentração, cada linha é uma base. Uma estimativa ausente interrompe a linha.
  z$serie <- droplevels(z[[serie]])
  p <- ggplot2::ggplot(z, ggplot2::aes(x = x, y = y, colour = serie, group = interaction(base, serie)))
  if (tipo == "painel") {
    p <- p + ggplot2::geom_hline(data = refs, ggplot2::aes(yintercept = alvo),
                                 linetype = "dashed", colour = "grey50")
  }
  if (tipo %in% c("vies", "ganho", "cobertura", "intervalos")) {
    ref <- if (tipo %in% c("cobertura", "intervalos")) 95 else 0
    p <- p + ggplot2::geom_hline(yintercept = ref, linetype = "dashed", colour = "grey50")
  }
  if (tipo != "intervalos" && length(unique(z$x)) > 1L) {
    pontos_x <- if (tipo == "kappa") sort(unique(as.numeric(chartr(",", ".", sub("^KL ", "", regras))))) else tamanhos
    chaves_linha <- c("parametro", "base", "serie")
    if (tipo == "painel") chaves_linha <- c(chaves_linha, "metrica")
    grade <- merge(unique(z[chaves_linha]), data.frame(x = pontos_x), by = NULL)
    linhas <- merge(grade, z[c(chaves_linha, "x", "y")], by = c(chaves_linha, "x"), all.x = TRUE)
    if (tipo == "painel" && !uma_base) {
      p <- p + ggplot2::geom_line(data = linhas, ggplot2::aes(linetype = base), na.rm = TRUE) +
        ggplot2::labs(linetype = "Priori de base")
    } else {
      p <- p + ggplot2::geom_line(data = linhas, na.rm = TRUE)
    }
  }
  p <- p + ggplot2::geom_point(ggplot2::aes(shape = serie), size = 2.2, na.rm = TRUE)
  if (tipo == "painel") {
    p <- p + ggplot2::facet_wrap(~metrica, ncol = 2, scales = "free_y")
  } else if (tipo == "kappa") {
    p <- p + ggplot2::facet_wrap(~parametro, scales = "free_y")
  } else if (length(unique(z$parametro)) == 1L) {
    p <- p + ggplot2::facet_wrap(~base, ncol = 2)
    subtitulo <- paste(subtitulo, as.character(z$parametro[1L]), sep = "  |  ")
  } else if (tipo == "intervalos") {
    p <- p + ggplot2::facet_grid(base ~ parametro, scales = "free_x")
  } else {
    p <- p + ggplot2::facet_grid(parametro ~ base, scales = "free_y")
  }
  marcas <- sort(unique(z$x[is.finite(z$x)]))
  if (tipo == "kappa") {
    p <- p + ggplot2::scale_x_log10(breaks = marcas, labels = format(marcas, trim = TRUE, decimal.mark = ",",
                                                                      drop0trailing = TRUE))
  } else if (tipo != "intervalos") {
    p <- p + ggplot2::scale_x_continuous(breaks = marcas)
  }
  paleta <- c("sem_historico" = "#414141", "Beta(1,1)" = "#0072B2", "Beta(0.5,0.5)" = "#A04D82",
              "Beta(10,1)" = "#D55E00", "Beta(1,10)" = "#008160", "KL 11" = "#7053A0",
              Flat = "#244D79", IJ = "#985010", CJ = "#286F50", Ramos = "#724879")
  cores <- paleta[levels(z$serie)]
  outras <- is.na(cores)
  if (any(outras)) cores[outras] <- grDevices::hcl.colors(sum(outras), "Dark 3")
  names(cores) <- levels(z$serie)
  formas <- setNames(rep_len(c(16, 17, 15, 18, 3, 4, 8), length(cores)), names(cores))
  formas_principais <- c("sem_historico" = 16, "Beta(1,1)" = 17, "KL 11" = 15)
  comuns <- intersect(names(formas), names(formas_principais))
  formas[comuns] <- formas_principais[comuns]
  p <- p + ggplot2::scale_colour_manual(values = cores, labels = function(x) sub("^sem_historico$", "Sem histórico", x)) +
    ggplot2::scale_shape_manual(values = formas,
                                labels = function(x) sub("^sem_historico$", "Sem histórico", x)) +
    ggplot2::labs(title = unname(titulo[tipo]), subtitle = subtitulo, x = xlab, y = ylab,
                  colour = legenda, shape = legenda, caption = nota) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   plot.caption = ggplot2::element_text(hjust = 0))
  id <- paste(c(tipo, paste0("p", perfil), paste0("c", round(q*100)), desenho, estrato,
                parametro, bases, if (fixar_n) paste0("n", n), if (tipo %in% c("reqm","vies","ganho","painel")) estimador,
                regras), collapse = "_")
  id <- tolower(gsub("[^[:alnum:]]+", "_", gsub("+", "mais", id, fixed = TRUE)))
  id <- sub("_$", "", id)
  dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
  for (ext in c("pdf", "png")) {
    caminho <- file.path(pasta, paste0(id, ".", ext))
    ggplot2::ggsave(caminho, plot = p, width = 9, height = if (tipo == "painel") 6.8 else 5.6, units = "in", dpi = 300, bg = "white")
  }
  message("Gráfico salvo em ", file.path(pasta, paste0(id, ".pdf")), " e .png")
  invisible(p)
}

