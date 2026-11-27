salvar_tabela_simulacao <- function(dados, perfil = 1L, censura = 0.90,
                                    base = "Ramos", regra = "KL 11",
                                    desenho = "condicional", estrato = "todas",
                                    estimador = c("mediana", "media"), pasta = "tabelas",
                                    parametros = c("escala", "forma"), tamanhos = NULL) {
  estimador <- match.arg(estimador)
  desenho <- match.arg(desenho, c("condicional", "incondicional"))
  if (any(lengths(list(perfil, censura, estrato)) != 1L)) stop("Escolha um perfil, uma censura e um estrato.")
  base <- unique(as.character(base))
  regra <- unique(as.character(regra))
  parametros <- unique(as.character(parametros))
  if (!length(base) || !length(regra) || anyNA(c(base, regra)) || !all(nzchar(c(base, regra)))) {
    stop("Informe pelo menos uma base e uma regra de desconto.")
  }
  if (!length(parametros) || !all(parametros %in% c("forma", "escala"))) stop("Use forma e/ou escala.")
  if (!is.null(tamanhos) && (!is.numeric(tamanhos) || !length(tamanhos) ||
      any(!is.finite(tamanhos) | tamanhos <= 0 | tamanhos != floor(tamanhos)))) stop("Confira os tamanhos amostrais.")
  if (!is.numeric(censura) || !is.finite(censura) || censura <= 0 || censura >= 100) {
    stop("Informe a censura como proporção (0.90) ou porcentagem (90).")
  }
  q <- if (censura > 1) censura / 100 else censura
  pct <- format(100 * q, trim = TRUE, scientific = FALSE, decimal.mark = ",")

  # No resumo original, os nomes curtos correspondem à mediana posterior.
  metricas <- c(paste0("estimativa_pontual_", estimador),
                paste0("vies_", estimador), paste0("rmse_", estimador))
  if (estimador == "mediana") {
    curtas <- c("estimativa_media", "vies", "rmse")
    ausentes <- !metricas %in% names(dados)
    metricas[ausentes] <- curtas[ausentes]
  }
  chaves <- c("perfil", "censura_alvo_atual", "base", "regra", "desenho",
              "falhas_atuais", "n_atual", "parametro", "metodo", "nivel")
  faltam <- setdiff(c(chaves, metricas, "cobertura", "largura_media"), names(dados))
  if (length(faltam)) {
    stop("Colunas ausentes em dados_grafico: ", paste(faltam, collapse = ", "),
         ". Use ler_metricas(resumo = ..., replicas = ...) com o resumo completo.")
  }
  selecionado <- dados$perfil == perfil & abs(dados$censura_alvo_atual - q) < 1e-8 &
    dados$base %in% base & dados$regra %in% regra & dados$desenho == desenho &
    dados$falhas_atuais == estrato & tolower(dados$metodo) == "quadratura" &
    abs(dados$nivel - 0.95) < 1e-8 & dados$parametro %in% parametros
  z <- as.data.frame(dados[which(selecionado), , drop = FALSE])
  if (!nrow(z)) {
    stop("Nenhuma linha para o recorte escolhido. Bases: ",
         paste(unique(dados$base), collapse = ", "), ". Regras: ",
         paste(unique(dados$regra), collapse = ", "), ".")
  }
  z$n_atual <- as.numeric(as.character(z$n_atual))
  if (any(!is.finite(z$n_atual))) stop("Há tamanhos amostrais ausentes ou inválidos.")
  filtrou_tamanhos <- !is.null(tamanhos)
  if (!filtrou_tamanhos) tamanhos <- unique(z$n_atual)
  tamanhos <- sort(unique(tamanhos))
  z <- z[z$n_atual %in% tamanhos, , drop = FALSE]
  contagens <- table(factor(z$n_atual, levels = tamanhos), factor(z$regra, levels = regra),
                     factor(z$base, levels = base), factor(z$parametro, levels = parametros))
  if (any(contagens != 1L)) {
    pos <- which(contagens != 1L, arr.ind = TRUE)[1L, ]
    stop("Esperava uma linha para n = ", tamanhos[pos[1]], ", regra ", regra[pos[2]],
         ", base ", base[pos[3]], ", parâmetro ", parametros[pos[4]], ". Encontrei ",
         as.integer(contagens[matrix(pos, nrow = 1L)]), ". Confira o recorte.")
  }
  z <- z[order(z$n_atual, match(z$regra, regra), match(z$base, base), match(z$parametro, parametros)), , drop = FALSE]

  fmt <- function(x, casas = 3L) {
    if (!is.numeric(x) && !all(is.na(x))) stop("Uma coluna de resultados não é numérica.")
    out <- rep("--", length(x))
    ok <- is.finite(x)
    if (any(ok)) out[ok] <- formatC(x[ok], format = "f", digits = casas, decimal.mark = ",")
    out
  }
  cobertura <- z$cobertura
  if (any(cobertura < 0 | cobertura > 1, na.rm = TRUE)) {
    stop("A coluna cobertura deve estar em proporção, tal como em resumo_conjunto.csv.")
  }
  z$estimativa_tex <- fmt(z[[metricas[1L]]])
  cab_estimativa <- "Estimativa"
  nota_limites <- ""
  if (all(c("inferior_medio", "superior_medio") %in% names(z))) {
    z$estimativa_tex <- paste0(z$estimativa_tex, " [", fmt(z$inferior_medio), "; ", fmt(z$superior_medio), "]")
    cab_estimativa <- "Estimativa [limites médios]"
    nota_limites <- " Os colchetes apresentam as médias dos limites inferior e superior dos intervalos de credibilidade de 95\\% das réplicas."
  } else {
    message("Tabela sem limites médios. Para incluí-los, carregue resumo_com_limites.csv com inferior_medio e superior_medio.")
  }

  # A legenda descreve o recorte; todos os valores de texto vêm dos filtros.
  escapar_tex <- function(s) {
    mapa <- c("\\" = "\\textbackslash{}", "&" = "\\&", "%" = "\\%", "$" = "\\$",
              "#" = "\\#", "_" = "\\_", "{" = "\\{", "}" = "\\}",
              "~" = "\\textasciitilde{}", "^" = "\\textasciicircum{}")
    letras <- strsplit(as.character(s), "", fixed = TRUE)[[1L]]
    trocar <- letras %in% names(mapa)
    letras[trocar] <- unname(mapa[letras[trocar]])
    paste0(letras, collapse = "")
  }
  rotulo_regra <- function(x) ifelse(x == "sem_historico", "Sem histórico", x)
  nome_estimador <- if (estimador == "mediana") "mediana posterior" else "média posterior"
  varias_bases <- length(base) > 1L
  # Com mais bases ou regras, cada parâmetro recebe sua própria tabela.
  # Ao fixar n, todas as regras cabem na mesma tabela por parâmetro.
  por_parametro <- varias_bases || length(regra) > 1L || length(parametros) == 1L
  por_regra <- length(regra) > 1L && length(tamanhos) > 1L
  blocos <- interaction(if (por_parametro) match(z$parametro, parametros) else rep(1L, nrow(z)),
                        if (por_regra) match(z$regra, regra) else rep(1L, nrow(z)), drop = TRUE)
  if (!dir.exists(pasta)) dir.create(pasta, recursive = TRUE, showWarnings = FALSE)

  escrever <- function(g) {
    regras_bloco <- unique(as.character(g$regra))
    pars_bloco <- unique(as.character(g$parametro))
    desc <- if (length(regras_bloco) > 1L) {
      "regras de desconto indicadas na tabela"
    } else if (regras_bloco == "sem_historico") {
      "ajuste sem histórico"
    } else {
      paste("desconto", rotulo_regra(regras_bloco))
    }
    nome_par <- if (length(pars_bloco) == 1L) paste("Estimação da", pars_bloco) else "Estimação da escala e da forma"
    legenda <- paste0(nome_par, " no perfil ", escapar_tex(perfil), ", censura esperada de ", pct,
      "\\%, desenho ", desenho, ", ", if (varias_bases) "bases " else "base ",
      paste(vapply(base, escapar_tex, character(1)), collapse = ", "), ", ", escapar_tex(desc),
      " e estrato de falhas atuais ", escapar_tex(estrato), ". A estimativa é a média da ", nome_estimador,
      " entre réplicas. O viés e a REQM referem-se à ", nome_estimador,
      ". A largura é a média das larguras dos intervalos de credibilidade de 95\\%. A cobertura é calculada entre os intervalos avaliáveis.",
      nota_limites)
    campos <- c(paste0("p", perfil), paste0("c", pct), base, regras_bloco, desenho, estrato, estimador)
    if (length(pars_bloco) == 1L) campos <- c(campos, pars_bloco)
    if (filtrou_tamanhos) campos <- c(campos, paste0("n", tamanhos))
    id <- gsub("[^a-z0-9]+", "_", gsub("+", "mais", tolower(paste(campos, collapse = "_")), fixed = TRUE))
    arquivo <- file.path(pasta, paste0("tabela_simulacao_", id, ".tex"))

    blocos_n <- rle(g$n_atual)
    fim_n <- cumsum(blocos_n$lengths)
    inicio_n <- fim_n - blocos_n$lengths + 1L
    rotulo_n <- rep("", nrow(g))
    rotulo_n[inicio_n] <- sprintf("\\multirow[c]{%d}{*}{%s}", blocos_n$lengths, blocos_n$values)
    colunas <- list(rotulo_n)
    cabecalho <- "$n_1$"
    alinhamento <- "c"
    if (length(regras_bloco) > 1L) {
      mostrar <- !duplicated(g[c("n_atual", "regra")])
      colunas[["regra"]] <- ifelse(mostrar, vapply(rotulo_regra(as.character(g$regra)), escapar_tex, character(1)), "")
      cabecalho <- c(cabecalho, "Desconto")
      alinhamento <- paste0(alinhamento, "l")
    }
    if (varias_bases) {
      colunas[["base"]] <- vapply(as.character(g$base), escapar_tex, character(1))
      cabecalho <- c(cabecalho, "Base")
      alinhamento <- paste0(alinhamento, "l")
    }
    if (length(pars_bloco) > 1L) {
      colunas[["parametro"]] <- ifelse(g$parametro == "escala", "$\\eta$", "$\\beta$")
      cabecalho <- c(cabecalho, "Parâmetro")
      alinhamento <- paste0(alinhamento, "c")
    }
    colunas <- c(unname(colunas), list(g$estimativa_tex, fmt(g$largura_media), fmt(100 * g$cobertura, 1L),
                                     fmt(g[[metricas[2L]]]), fmt(g[[metricas[3L]]])))
    cab <- paste(c(cabecalho, cab_estimativa, "Largura", "Cobertura (\\%)", "Viés", "REQM"), collapse = " & ")
    linhas <- do.call(paste, c(colunas, list(sep = " & ")))
    separador <- rep("", nrow(g))
    fim_regra <- which(diff(match(g$regra, regra)) != 0L)
    separador[fim_regra] <- sprintf(" \\cline{2-%d}", length(colunas))
    # Entre tamanhos a linha é inteira. Dentro do mesmo n, preserva a célula mesclada.
    separador[fim_n[fim_n < nrow(g)]] <- " \\hline"
    linhas <- paste0(linhas, " \\\\", separador)
    tex <- c("\\begin{table}[htbp]", "\\centering", paste0("\\caption{", legenda, "}"),
             paste0("\\label{tab:sim_", id, "}"), "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}",
             paste0("\\begin{tabular}{", alinhamento, "ccccc}"), "\\hline", paste0(cab, " \\\\"),
             "\\hline", linhas, "\\hline", "\\end{tabular}", "\\end{table}")
    writeLines(enc2utf8(tex), arquivo, useBytes = TRUE)
    message(nrow(g), " linhas em ", arquivo, "\nNo Overleaf: \\input{", chartr("\\", "/", arquivo), "}")
    arquivo
  }
  invisible(unname(vapply(split(z, blocos), escrever, character(1))))
}

