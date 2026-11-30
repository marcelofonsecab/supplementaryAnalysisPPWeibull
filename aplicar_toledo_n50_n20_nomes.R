# Fonte: Toledo (2014), UFMG, Tabela A1
# https://hdl.handle.net/1843/BUOS-9KRG8A
# Execute a partir da raiz do Repositorio_Dissertacao_Weibull.
# setwd("C:/Users/MBF/Desktop/Repositorio_Dissertacao_Weibull")
source("carregar.R", encoding = "UTF-8")

aplicar_toledo <- function(destino = "resultados/toledo_n50_n20_nomes",
                           n_h = 50L, n_a = 20L, semente = 2026L,
                           censura_max = .90) {
  texto_A1 <- "
  1 18315* 32133 50934
  2 16137* 34722* 53990
  3 12666 22143
  4 15012* 18065
  5 10629* 21717* 22663
  6 12303* 28665* 42483 50844
  7 10215* 23355* 38169 44595
  8 9927* 23103* 32323* 47880
  9 11583* 26173
  10 22347* 23783
  11 12647
  12 9288* 13280 18846
  13 12825* 22358 35392
  14 16686* 31230* 48023
  15 7931* 16173
  16 16056* 25776* 42972
  17 15804* 19040
  18 10427
  19 12154 16174
  20 14328* 20808* 28093
  21 13460
  22 8532* 25838 43022
  23 15768* 22718
  24 10548* 13699
  25 12096* 25830* 36641
  26 16546
  27 14291 24375 39107
  28 12510* 26323
  29 13662* 24300 40731
  30 10993
  31 8613* 24229
  32 19789
  33 16348* 27891 32218
  34 7722* 25024
  35 22349
  36 20430* 28731
  37 15616
  38 13824* 33824
  39 7707
  40 10746* 14808 15924* 20998
  41 15025 31479 33268
  42 17262 34668
  43 5283
  44 18363 34042
  45 19115
  46 16335* 35496
  47 17271 31691 31909 32318
  48 14634*
  49 11681 15389 17066
  50 15016 29260
  51 12261 25054
  52 18872 25054
  53 15799 28777
  54 19010 21098
  55 17201 25535
  56 15524 25939 26414
  57 8064* 11729 20419 23684
  58 11631 20110 23759
  59 17217
  60 19195
  61 10552 19702
  62 14665 16731
  63 13936 14739 18731
  64 13812
  65 15233 21004
  66 6157 17380
  67 18975
  68 10882 17496
  69 20811
  70 17876
  71 13638
  72 18274 20533
  73 14467
  74 19018
  75 8984
  76 11350
  77 17074
  78 16234
  79 14595 15653
  80 7790
  81 17375
  82 9369
  83 9725
  84 17602
  85 12545
  86 14572
  87 8601 11370
  88 10023
  89 8430
  90 14934
  91 14337 15587
  92 14876
  93 7723 7971
  94 16598
  95 15547
  96 5447
  97 12037
  98 11594
  99 11114
  100 10962*
  101 13839
  102 13658
  103 13444
  104 12781
  105 12633
  106 11321
  107 9993
  108 15246* 28691 30129
  109 20514* 25947 37332
  110 17532* 21814
  111 19196 36154
  112 12157 19376 27831 33781
  113 18337 35612
  114 11380
  115 10228 23275 31770
  116 8398 18705 21115
  117 9108* 18772 30304
  118 12465 26559
  119 11324 29857
  120 12646* 32589
  121 4581* 9615
  122 14356
  123 11646* 26703 30526
  124 14400* 23719
  125 15872 27746
  126 10839 29533
  127 7957 26200
  128 14111 18723
  129 18762
  130 8463
  131 16879 18966
  132 2750
  133 5076* 9581
  134 14818
  135 5031 7134
  136 7064
  137 9465
  138 11305
  139 9972
  140 5218
  141 4497
  142 3330
  143 2205
  "
  ler_linhas <- function(texto) {
    linhas <- strsplit(trimws(texto), "\n", fixed = TRUE)[[1L]]
    campos <- strsplit(trimws(linhas), "[[:space:]]+")
    lapply(campos, function(x) {
      list(id = as.integer(x[1L]), tempo = as.integer(sub("[*]$", "", x[-1L])),
           preventiva = endsWith(x[-1L], "*"))
    })
  }
  registros <- do.call(rbind, lapply(ler_linhas(texto_A1), function(x) {
    global <- x$tempo
    preventiva <- x$preventiva
    historia <- 1L + cumsum(c(FALSE, head(preventiva, -1L)))
    inicio <- cummax(c(0L, head(ifelse(preventiva, global, 0L), -1L)))
    ordem <- seq_along(global)
    data.frame(motor = x$id, historia = paste(x$id, historia, sep = "_"),
               ordem_historia = historia, ordem = ordem,
               hora_global = global, origem_historia = inicio,
               tempo_horas = global - inicio, falha = as.integer(!preventiva),
               fim_historia = preventiva | ordem == length(global))
  }))
  primeiros <- registros[registros$ordem == 1L, ]
  stopifnot(identical(primeiros$motor, seq_len(143L)),
            nrow(registros) == 260L, sum(registros$falha) == 208L,
            sum(registros$fim_historia) == 193L,
            !anyDuplicated(registros$historia[registros$fim_historia]),
            all(registros$fim_historia[registros$falha == 0L]),
            all(registros$tempo_horas > 0), sum(primeiros$falha) == 102L)

  # Primeiro evento de cada episodio: mesma definicao Weibull do codigo original.
  registros$base <- ifelse(registros$ordem_historia == 1L, "historico", "atual")
  episodios <- registros[!duplicated(registros$historia), ]
  h_completo <- subset(episodios, base == "historico")
  a_completo <- subset(episodios, base == "atual")
  stopifnot(nrow(h_completo) == 143L, sum(h_completo$falha) == 102L,
            nrow(a_completo) == 50L, sum(a_completo$falha) == 40L)

  # Reducao da base original, sem excluir motores compartilhados ou episodios.
  # Historico: amostra aleatoria simples. Atual: maximizar censura observada
  # sem ultrapassar o teto solicitado. Nao se modificam tempos ou indicadores.
  inteiro_positivo <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0 && x == floor(x)
  }
  stopifnot(inteiro_positivo(n_h), inteiro_positivo(n_a),
            n_h <= nrow(h_completo), n_a <= nrow(a_completo),
            is.numeric(censura_max), length(censura_max) == 1L,
            is.finite(censura_max), censura_max >= 0, censura_max <= .90)
  set.seed(semente, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  sortear <- function(tab, n) {
    if (n == 0L) return(tab[FALSE, , drop = FALSE])
    tab[sample.int(nrow(tab), size = n, replace = FALSE), , drop = FALSE]
  }
  censurados <- subset(a_completo, falha == 0L)
  falhas <- subset(a_completo, falha == 1L)
  n_c <- min(nrow(censurados), floor(n_a * censura_max + 1e-10))
  n_f <- n_a - n_c
  if (n_f > nrow(falhas)) stop("Tamanho atual inviavel com o teto de censura.")
  h <- sortear(h_completo, n_h)
  a <- rbind(sortear(censurados, n_c), sortear(falhas, n_f))
  h <- h[order(h$motor, h$ordem_historia), , drop = FALSE]
  a <- a[order(a$motor, a$ordem_historia), , drop = FALSE]
  stopifnot(nrow(h) == n_h, nrow(a) == n_a,
            sum(a$falha == 0L) == n_c, sum(a$falha) == n_f,
            !anyDuplicated(h$historia), !anyDuplicated(a$historia),
            all(h$historia %in% h_completo$historia),
            all(a$historia %in% a_completo$historia))
  if (n_h == 50L && n_a == 20L && censura_max == .90) {
    stopifnot(n_c == 10L, n_f == 10L)
  }

  # Conferencia da amostra publicada para a configuracao de referencia.
  if (n_h == 50L && n_a == 20L && semente == 2026L && censura_max == .90) {
    for (grupo in c("historico", "atual")) {
      arq <- file.path("dados", "toledo", paste0(grupo, "_reduzido.csv"))
      if (file.exists(arq)) {
        ref <- read.csv(arq, stringsAsFactors = FALSE)
        z <- if (grupo == "historico") h else a
        stopifnot(identical(as.character(z$historia), as.character(ref$historia)),
                  identical(as.numeric(z$tempo_horas), as.numeric(ref$tempo_horas)),
                  identical(as.integer(z$falha), as.integer(ref$falha)))
      }
    }
  }

  # Composicao real das amostras e rastreabilidade do sorteio.
  composicao <- function(tab, base, conjunto) {
    data.frame(conjunto = conjunto, base = base, n = nrow(tab),
               motores = length(unique(tab$motor)), falhas = sum(tab$falha),
               censuras = sum(tab$falha == 0L),
               censura_pct = 100 * mean(tab$falha == 0L), semente = semente)
  }
  selecionados <- rbind(h, a)
  totais <- rbind(composicao(h_completo, "historico", "original"),
                  composicao(a_completo, "atual", "original"),
                  composicao(h, "historico", "reduzido"),
                  composicao(a, "atual", "reduzido"),
                  composicao(selecionados, "acervo", "reduzido"))
  print(totais, row.names = FALSE)
  dir.create(destino, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(destino)) stop("Nao foi possivel criar a pasta: ", destino)
  registros$historia_selecionada <- registros$historia %in% selecionados$historia
  registros$evento_usado <- !duplicated(registros$historia) & registros$historia_selecionada
  .vida_csv(totais, file.path(destino, "composicao.csv"))
  .vida_csv(registros, file.path(destino, "eventos_A1.csv"))
  .vida_csv(selecionados, file.path(destino, "amostras_reduzidas.csv"))
  .vida_csv(h, file.path(destino, "historico_reduzido.csv"))
  .vida_csv(a, file.path(destino, "atual_reduzido.csv"))
  .vida_csv(registros[registros$historia_selecionada, , drop = FALSE],
            file.path(destino, "eventos_reduzidos.csv"))

  para_vida <- function(tab, nome) {
    dados_vida(tab$tempo_horas, tab$falha, tipo = "direita", id = tab$historia, nome = nome)
  }
  historico <- para_vida(h, "Histórico")
  atual <- para_vida(a, "Após a preventiva")
  stopifnot(atual$n == n_a, atual$r == sum(a$falha),
            historico$n == n_h, historico$r == sum(h$falha))

  # CJ e IJ excluidas por escopo: nao se assume tempo fixo de censura.
  # As demais configuracoes de inferencia sao preservadas.
  argumentos <- list(prioris = c("Flat", "Ramos"), betas = betas_padrao(),
                     kl = controle_kl("MLE", modo = "beta", concentracao = 4),
                     concentracoes_kl = c(.6, 1, 2, 4, 11),
                     limites = list(forma = c(.05, 20), escala = c(.01, 1e5)),
                     controle = controle_vida("padrao"),
                     tempos = c(5000, 10000), nivel = .95, incluir_pooling = TRUE,
                     calcular_waic = FALSE, integracao_compartilhada = TRUE)

  hipotese_divisao <- c(
    "Historico: primeiro evento do episodio inicial de cada motor selecionado.",
    "Atual: primeiro evento de cada episodio iniciado apos uma preventiva, com seguimento.",
    "Historico sorteado sem reposicao; atual selecionado por estratos de falha/censura.",
    "Tempos e indicadores observados preservados; nao foi criada censura artificial.",
    "A selecao depende do indicador de censura; a inferencia usual tem carater ilustrativo,",
    "condicional ao subconjunto escolhido, e nao corrige a selecao nem representa a frota.",
    "A verossimilhanca original assume independencia condicional entre episodios e",
    "censura nao informativa; essas hipoteses nao sao garantidas pelo desenho da selecao.",
    "CJ e IJ omitidas por escopo metodologico; mantidas Flat e Ramos.",
    paste("Semente:", semente), paste("n historico:", n_h), paste("n atual:", n_a),
    paste("Censura atual (%):", 100 * n_c / n_a),
    paste("Motores representados nos dois grupos:", length(intersect(h$motor, a$motor))))
  writeLines(hipotese_divisao, file.path(destino, "LEIA_ANTES_DE_INTERPRETAR.txt"))

  # Diagnosticos independentes do ajuste Bayesiano: apenas dados reduzidos.
  # KM implementado diretamente (empates: falhas antes da retirada das censuras).
  km <- function(tab) {
    t <- sort(unique(tab$tempo_horas))
    risco <- vapply(t, function(x) sum(tab$tempo_horas >= x), integer(1L))
    d <- vapply(t, function(x) sum(tab$tempo_horas == x & tab$falha == 1L), integer(1L))
    c <- vapply(t, function(x) sum(tab$tempo_horas == x & tab$falha == 0L), integer(1L))
    data.frame(tempo = t, risco = risco, falhas = d, censuras = c,
               S = cumprod(1 - d / risco))
  }
  kh <- km(h); ka <- km(a)
  .vida_csv(kh, file.path(destino, "KM_historico.csv"))
  .vida_csv(ka, file.path(destino, "KM_atual.csv"))
  pasta_diag <- file.path(destino, "diagnosticos")
  dir.create(pasta_diag, showWarnings = FALSE, recursive = TRUE)
  cores <- c(historico = "#2166AC", atual = "#B2182B")
  desenhar_png <- function(nome, f, largura = 1800, altura = 1000) {
    grDevices::png(file.path(pasta_diag, nome), width = largura, height = altura, res = 180)
    on.exit(grDevices::dev.off(), add = TRUE)
    f()
  }
  adicionar_km <- function(k, cor, lty = 1L) {
    lines(c(0, k$tempo), c(1, k$S), type = "s", col = cor, lwd = 2, lty = lty)
    z <- k$censuras > 0L
    points(k$tempo[z], k$S[z], pch = 3, col = cor, cex = .85)
  }
  desenhar_png("01_Kaplan_Meier.png", function() {
    plot(NA, xlim = c(0, max(h$tempo_horas, a$tempo_horas)), ylim = c(0, 1),
         xlab = "Tempo (horas)", ylab = "Confiabilidade", main = "Kaplan-Meier: amostras reduzidas")
    adicionar_km(kh, cores[1]); adicionar_km(ka, cores[2])
    legend("topright", c("Historico", "Atual", "Censura"), col = c(cores, "black"),
           lty = c(1, 1, NA), pch = c(NA, NA, 3), bty = "n", lwd = c(2, 2, 1))
  })
  linearizar <- function(k, nome, cor) {
    z <- subset(k, falhas > 0L & S > 0 & S < 1 & tempo > 0)
    if (nrow(z) < 2L) {
      plot.new(); title(main = nome); text(.5, .5, "Pontos validos insuficientes")
      return(invisible(NULL))
    }
    x <- log(z$tempo); y <- log(-log(z$S))
    plot(x, y, pch = 19, col = cor, xlab = "log(t)",
         ylab = "log[-log(KM(t))]", main = nome)
    if (length(unique(x)) >= 2L) abline(lm(y ~ x), col = "gray35", lty = 2, lwd = 2)
  }
  desenhar_png("02_Linearizacao_Weibull.png", function() {
    par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
    linearizar(kh, "Historico", cores[1]); linearizar(ka, "Atual", cores[2])
  })

  # NOMENCLATURA DA DISSERTACAO: altere somente esta funcao.
  # Nao altera os identificadores utilizados na inferencia.
  renomear_modelos <- function(x) {
    gsub("KL[_. -]+Beta[_. -]+EB[_. -]+kappa[_. -]*",
         "KL_Beta_K_", as.character(x), ignore.case = TRUE)
  }

  # Copia para exportacao nativa: mantem os identificadores consistentes
  # entre tabelas, listas nomeadas e dimensoes. O ajuste original fica intacto.
  renomear_copia <- function(x) {
    if (is.factor(x)) {
      lv <- renomear_modelos(levels(x))
      if (anyDuplicated(lv)) stop("Colisao de niveis apos renomear.")
      levels(x) <- lv
    } else if (is.character(x)) {
      x[] <- renomear_modelos(x)
    } else if (is.list(x) && !isS4(x)) {
      for (i in seq_along(x)) x[i] <- list(renomear_copia(x[[i]]))
    }
    if (!is.null(names(x))) {
      antigo <- names(x)
      novo <- renomear_modelos(antigo)
      if (any(duplicated(novo) & !duplicated(antigo)))
        stop("Colisao de nomes apos renomear.")
      names(x) <- novo
    }
    if (!is.null(dimnames(x))) {
      dimnames(x) <- lapply(dimnames(x), function(v) {
        if (is.null(v)) NULL else renomear_modelos(v)
      })
    }
    x
  }

  exportar <- function(ajuste, subpasta) {
    pasta <- file.path(destino, subpasta)
    dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
    mapa <- unique(data.frame(
      modelo_original = as.character(ajuste$modelos$modelo),
      modelo_dissertacao = renomear_modelos(ajuste$modelos$modelo),
      desconto_original = as.character(ajuste$modelos$desconto),
      stringsAsFactors = FALSE))
    if (anyDuplicated(mapa$modelo_dissertacao))
      stop("Nomes de modelos nao unicos apos renomear; confira a regra.")
    .vida_csv(mapa, file.path(pasta, "mapa_nomes_modelos.csv"))
    print(mapa, row.names = FALSE)
    if (!any(mapa$modelo_original != mapa$modelo_dissertacao, na.rm = TRUE))
      warning("Nenhum nome de modelo correspondeu a regra. Confira mapa_nomes_modelos.csv.")

    # Exporta a copia com rotulos de apresentacao diretamente na pasta
    # usada pelo gerador de tabelas e graficos. O ajuste original fica intacto.
    ajuste_apresentacao <- renomear_copia(ajuste)
    salvar_resultados_vida(ajuste_apresentacao, pasta, graficos = TRUE)
    emvs <- ajuste$grade$mle
    valor_emv <- function(x, campo) if (isTRUE(x$ok)) x[[campo]] else NA_real_
    ordem_emv <- c("atual", "historico", "acervo")
    if (!is.null(names(emvs)) && all(ordem_emv %in% names(emvs))) emvs <- emvs[ordem_emv]
    stopifnot(length(emvs) == 3L)
    emv <- data.frame(base = ordem_emv,
                      forma = vapply(emvs, valor_emv, numeric(1L), campo = "forma"),
                      escala_horas = vapply(emvs, valor_emv, numeric(1L), campo = "escala"),
                      ajustado = vapply(emvs, function(x) isTRUE(x$ok), logical(1L)),
                      na_borda = vapply(emvs, function(x) isTRUE(x$na_borda), logical(1L)))
    .vida_csv(emv, file.path(pasta, "emv.csv"))
    # Curvas KM e Weibull por EMV, com a mesma escala e sem usar os dados excluidos.
    desenhar_png("03_KM_Weibull_EMV.png", function() {
      par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
      xmax <- max(h$tempo_horas, a$tempo_horas)
      for (grupo in c("historico", "atual")) {
        k <- if (grupo == "historico") kh else ka
        nome <- if (grupo == "historico") "Historico" else "Atual"
        plot(NA, xlim = c(0, xmax), ylim = c(0, 1), xlab = "Tempo (horas)",
             ylab = "Confiabilidade", main = nome)
        adicionar_km(k, cores[grupo])
        e <- emv[emv$base == grupo, , drop = FALSE]
        if (nrow(e) == 1L && isTRUE(e$ajustado) && is.finite(e$forma) &&
            is.finite(e$escala) && e$forma > 0 && e$escala > 0) {
          t <- seq(0, xmax, length.out = 400L)
          lines(t, pweibull(t, shape = e$forma, scale = e$escala, lower.tail = FALSE),
                lwd = 2, lty = 2, col = "gray25")
          legend("topright", c("KM", "Weibull (EMV)", "Censura"),
                 col = c(cores[grupo], "gray25", cores[grupo]), lty = c(1, 2, NA),
                 pch = c(NA, NA, 3), bty = "n")
        } else mtext("EMV indisponivel", side = 3, line = 0, cex = .75)
      }
    })

    # Tabela de medianas e ICr por modelo: usa o resumo efetivo do repositorio.
    resumo <- ajuste$resumo
    if (is.data.frame(resumo) && nrow(resumo) > 0L) {
      campos <- c("modelo", "parametro", "mediana", "inferior", "superior")
      stopifnot(all(campos %in% names(resumo)))
      longo <- resumo[, campos, drop = FALSE]
      longo_final <- longo
      longo_final$modelo <- renomear_modelos(longo_final$modelo)
      .vida_csv(longo_final, file.path(pasta, "medianas_posteriori_longas.csv"))
      # Uma linha por modelo; colunas conforme os parametros realmente retornados.
      # Modelos sem ajuste ficam com NA, nao com zero.
      modelos <- unique(as.character(ajuste$modelos$modelo))
      tabela <- data.frame(modelo = modelos, stringsAsFactors = FALSE)
      pos <- match(modelos, ajuste$modelos$modelo)
      for (campo in intersect(c("base", "desconto", "concentracao_kl", "status"), names(ajuste$modelos))) {
        tabela[[campo]] <- ajuste$modelos[[campo]][pos]
      }
      for (param in unique(as.character(longo$parametro))) {
        r <- longo[as.character(longo$parametro) == param, , drop = FALSE]
        if (anyDuplicated(r$modelo)) {
          warning("Mais de um resumo por modelo para ", param, "; consulte a tabela longa.")
          next
        }
        k <- match(modelos, r$modelo)
        tabela[[paste0("mediana_", param)]] <- r$mediana[k]
        tabela[[paste0("ICr95_inf_", param)]] <- r$inferior[k]
        tabela[[paste0("ICr95_sup_", param)]] <- r$superior[k]
      }
      tabela_final <- tabela
      tabela_final$modelo <- renomear_modelos(tabela_final$modelo)
      if ("desconto" %in% names(tabela_final))
        tabela_final$desconto <- renomear_modelos(tabela_final$desconto)
      .vida_csv(tabela_final, file.path(pasta, "medianas_posteriori.csv"))
      somente_medianas <- tabela_final[, !grepl("^ICr95_", names(tabela_final)), drop = FALSE]
      .vida_csv(somente_medianas, file.path(pasta, "tabela_medianas.csv"))
      print(somente_medianas, row.names = FALSE)
      # Complemento aos graficos nativos: curvas plug-in das medianas dos
      # parametros (nao sao medianas pontuais da distribuicao posterior de R).
      # Nomes forma/escala seguem a convencao do codigo original de EMV.
      if (all(c("mediana_forma", "mediana_escala") %in% names(tabela))) {
        ok <- is.finite(tabela$mediana_forma) & tabela$mediana_forma > 0 &
              is.finite(tabela$mediana_escala) & tabela$mediana_escala > 0
        if ("status" %in% names(tabela)) ok <- ok & tabela$status %in% "ok"
        curvas <- tabela[which(ok), , drop = FALSE]
        if (nrow(curvas)) {
          # Paginar modelos para manter as legendas legiveis.
          grupos <- if ("base" %in% names(curvas)) as.character(curvas$base) else rep("todos", nrow(curvas))
          grupos[is.na(grupos)] <- "outros"
          indices <- split(seq_len(nrow(curvas)), grupos)
          pag <- 0L
          for (ind in indices) {
            for (bloco in split(ind, ceiling(seq_along(ind) / 8))) {
              pag <- pag + 1L
              z <- curvas[bloco, , drop = FALSE]
              desenhar_png(sprintf("04_KM_curvas_plugin_%02d.png", pag), function() {
                xmax <- max(h$tempo_horas, a$tempo_horas)
                t <- seq(0, xmax, length.out = 400L)
                pal <- grDevices::hcl.colors(nrow(z), "Dark 3")
                plot(NA, xlim = c(0, xmax), ylim = c(0, 1), xlab = "Tempo (horas)",
                     ylab = "Confiabilidade", main = "Atual: Weibull nas medianas dos parametros")
                adicionar_km(ka, "black")
                for (j in seq_len(nrow(z))) {
                  lines(t, pweibull(t, shape = z$mediana_forma[j], scale = z$mediana_escala[j],
                                    lower.tail = FALSE), col = pal[j], lty = 2, lwd = 2)
                }
                legend("topright", c("KM atual", renomear_modelos(z$modelo)),
                       col = c("black", pal), lty = c(1, rep(2, nrow(z))), lwd = 2,
                       cex = .60, bty = "n")
              })
            }
          }
        }
      }
    } else warning("Nenhum resumo posterior disponivel; confira o status dos modelos.")

    tab <- subset(ajuste$modelos, grepl("^KL_Beta", desconto),
                  select = c(modelo, base, concentracao_kl, status, mensagem))
    names(tab)[3L] <- "kappa"
    tab$rho <- 1 / (1 + tab$kappa)
    tab$centro_beta <- rep(if (isTRUE(ajuste$calibracao_kl$ok)) ajuste$calibracao_kl$media_alpha else NA_real_, nrow(tab))
    tab$mediana_alpha <- tab$icr95_inf <- tab$icr95_sup <- rep(NA_real_, nrow(tab))
    if (nrow(ajuste$resumo)) {
      alpha <- subset(ajuste$resumo, parametro == "alpha")
      pos <- match(tab$modelo, alpha$modelo)
      tab$mediana_alpha <- alpha$mediana[pos]
      tab$icr95_inf <- alpha$inferior[pos]
      tab$icr95_sup <- alpha$superior[pos]
    }
    tab$modelo <- renomear_modelos(tab$modelo)
    .vida_csv(tab, file.path(pasta, "alpha_KL.csv"))
    cat(hipotese_divisao, sep = "\n",
        file = file.path(pasta, "LEIA_ANTES_DE_INTERPRETAR.txt"), append = TRUE)
    message(subpasta, ": ", sum(ajuste$modelos$status == "ok"), "/",
            nrow(ajuste$modelos), " modelos ajustados.")
  }
  ajuste_vida <- do.call(analisar_vida, c(list(atual = atual, historico = historico), argumentos))
  exportar(ajuste_vida, "primeiro")
  message("Resultados em ", normalizePath(destino))
  invisible(ajuste_vida)
}

aplicar_toledo(n_h = 50L, n_a = 20L, semente = 2026L, censura_max = .90)
