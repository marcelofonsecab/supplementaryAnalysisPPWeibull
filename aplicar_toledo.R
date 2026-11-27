# Fonte: Toledo (2014), UFMG, Tabela A1, https://hdl.handle.net/1843/BUOS-9KRG8A
source("carregar.R", encoding = "UTF-8")

aplicar_toledo <- function(destino = "resultados/toledo_pre_pos") {
  # Cada linha da transcricao traz o ID e as horas globais desse motor.
  # O asterisco identifica manutencao preventiva, como na tese.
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
    # O registro da preventiva pertence a historia que ela termina.
    # A historia seguinte comeca com idade zero na mesma hora global.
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

  DIVISAO <- "antes_depois"
  unidade_weibull <- "historia"
  semente_usada <- NA_integer_
  registros$base <- ifelse(registros$ordem_historia == 1L, "historico", "atual")
  amostras <- split(registros, registros$base)

  composicao <- function(tab, base) {
    ini <- tab[!duplicated(tab[[unidade_weibull]]), ]
    fins <- tab[tab$fim_historia, ]
    data.frame(base = base, divisao = DIVISAO,
               motores = length(unique(tab$motor)), primeiros_eventos = nrow(ini),
               primeiras_falhas = sum(ini$falha),
               primeiras_preventivas = sum(ini$falha == 0L),
               censura_primeiro_pct = 100 * mean(ini$falha == 0L),
               historias = nrow(fins), falhas_registradas = sum(tab$falha),
               preventivas = sum(fins$falha == 0L),
               censura_historia_pct = 100 * mean(fins$falha == 0L),
               registros = nrow(tab), semente = semente_usada)
  }
  totais <- rbind(composicao(registros, "acervo"),
                  composicao(amostras$historico, "historico"),
                  composicao(amostras$atual, "atual"))
  print(totais, row.names = FALSE)
  dir.create(destino, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(destino)) stop("Nao foi possivel criar a pasta de saida: ", destino)
  .vida_csv(totais, file.path(destino, "composicao.csv"))
  .vida_csv(registros, file.path(destino, "eventos_A1.csv"))

  para_vida <- function(tab, nome, chave) {
    ini <- tab[!duplicated(tab[[chave]]), ]
    dados_vida(ini$tempo_horas, ini$falha, tipo = "direita", id = ini[[chave]], nome = nome)
  }
  nome_h <- "Histórico"
  nome_a <- "Após a preventiva"
  atual <- para_vida(amostras$atual, nome_a, unidade_weibull)
  historico <- para_vida(amostras$historico, nome_h, unidade_weibull)

  stopifnot(atual$n == 50L, atual$r == 40L,
            historico$n == 143L, historico$r == 102L)
  argumentos <- list(prioris = c("Flat", "Ramos"), betas = betas_padrao(),
                     kl = controle_kl("MLE", modo = "beta", concentracao = 4),
                     concentracoes_kl = c(.6, 1, 2, 4, 11),
                     limites = list(forma = c(.05, 20), escala = c(.01, 1e5)),
                     controle = controle_vida("padrao"),
                     tempos = c(5000, 10000), nivel = .95, incluir_pooling = TRUE,
                     calcular_waic = FALSE, integracao_compartilhada = TRUE)

  hipotese_divisao <- c(
    "Histórico: episódio inicial de cada motor.",
    "Atual: episódios iniciados após uma preventiva, com seguimento observado.",
    "A verossimilhança assume independência condicional entre os episódios.",
    paste("Motores representados nos dois grupos:",
          length(intersect(amostras$historico$motor, amostras$atual$motor))))

  exportar <- function(ajuste, subpasta) {
    pasta <- file.path(destino, subpasta)
    salvar_resultados_vida(ajuste, pasta, graficos = FALSE)
    emvs <- ajuste$grade$mle
    valor_emv <- function(x, campo) if (isTRUE(x$ok)) x[[campo]] else NA_real_
    emv <- data.frame(base = c("atual", "historico", "acervo"),
                      forma = vapply(emvs, valor_emv, numeric(1L), campo = "forma"),
                      escala_horas = vapply(emvs, valor_emv, numeric(1L), campo = "escala"),
                      ajustado = vapply(emvs, function(x) isTRUE(x$ok), logical(1L)),
                      na_borda = vapply(emvs, function(x) isTRUE(x$na_borda), logical(1L)))
    .vida_csv(emv, file.path(pasta, "emv.csv"))
    tab <- subset(ajuste$modelos, grepl("^KL_Beta", desconto),
                  select = c(modelo, base, concentracao_kl, status, mensagem))
    names(tab)[3L] <- "kappa"
    tab$rho <- 1 / (1 + tab$kappa)
    tab$centro_beta <- if (isTRUE(ajuste$calibracao_kl$ok)) ajuste$calibracao_kl$media_alpha else NA_real_
    tab$mediana_alpha <- tab$icr95_inf <- tab$icr95_sup <- NA_real_
    if (nrow(ajuste$resumo)) {
      alpha <- subset(ajuste$resumo, parametro == "alpha")
      pos <- match(tab$modelo, alpha$modelo)
      tab$mediana_alpha <- alpha$mediana[pos]
      tab$icr95_inf <- alpha$inferior[pos]
      tab$icr95_sup <- alpha$superior[pos]
    }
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

aplicar_toledo()
