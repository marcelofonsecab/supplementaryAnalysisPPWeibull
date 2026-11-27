# Simula uma amostra tipo I da lei condicional M >= 2, sem repeticao de sorteios.
.vida_simular_atual_condicionado <- function(cenario) {
  n <- cenario$n_atual
  p_falha <- 1 - cenario$censura_atual
  k <- cenario$forma_atual
  eta <- cenario$escala_atual
  limite <- qweibull(p_falha, shape = k, scale = eta)
  log_prob <- dbinom(2:n, size = n, prob = p_falha, log = TRUE)
  m <- 1L + sample.int(n - 1L, size = 1L, prob = exp(log_prob - max(log_prob)))
  ids_falha <- sample.int(n, m)
  falha <- integer(n)
  falha[ids_falha] <- 1L
  tempo <- rep(limite, n)
  tempo[ids_falha] <- qweibull(runif(m, max = p_falha), shape = k, scale = eta)
  dados_vida(tempo, falha, tipo = "I", limite = rep(limite, n), nome = "atual")
}

# Cada resultado tem uma linha por alvo previamente planejado. Um modelo mal
# sucedido conserva o identificador e o motivo, inclusive em falha geral do motor.
.vida_ajustar_replica <- function(atual, hist, config, modelos, alvos) {
  args <- c(list(atual = atual, historico = hist), config)
  nm <- nrow(modelos)
  colunas <- c("media", "mediana", "variancia", "inferior", "superior", "largura")
  vazio <- matrix(NA_real_, nrow(alvos), length(colunas), dimnames = list(NULL, colunas))
  tryCatch({
    fit <- do.call(analisar_vida, args)
    stopifnot(identical(modelos$modelo, fit$modelos$modelo))
    cal <- fit$calibracao_kl
    if (is.null(cal$motivo) && !isTRUE(cal$ok)) cal$motivo <- "KL nao solicitada."
    status <- ifelse(fit$modelos$status == "ok", 1L, 3L)
    motivos <- as.character(fit$modelos$mensagem)
    status[grepl("^KL", modelos$desconto) & !isTRUE(cal$ok) &
           startsWith(motivos, "KL indisponivel:")] <- 2L
    dg <- fit$diagnosticos
    idx <- if (nrow(dg)) match(modelos$modelo, dg$modelo) else rep(NA_integer_, nm)
    borda <- if (nrow(dg)) as.logical(dg$alerta_borda[idx]) else rep(NA, nm)
    tab <- fit$resumo
    posterior <- vazio
    if (nrow(tab)) {
      chave <- paste(modelos$modelo[alvos$linha_modelo], alvos$parametro)
      pos <- match(paste(tab$modelo, tab$parametro), chave)
      stopifnot(!anyNA(pos), !anyDuplicated(pos))
      posterior[pos, ] <- as.matrix(tab[colunas])
    }
    list(posterior = posterior, status = status, borda = borda, motivos = motivos,
         diagnosticos = dg, diagnosticos_parametros = fit$diagnosticos_parametros,
         calibracao = cal)
  }, error = function(e) list(posterior = vazio, status = rep(3L, nm),
      borda = rep(NA, nm), motivos = rep(conditionMessage(e), nm),
      diagnosticos = data.frame(), diagnosticos_parametros = NULL,
      calibracao = list(ok = FALSE, motivo = conditionMessage(e))))
}

.vida_tarefa_desenhos <- function(cenario, sementes, config, modelos, alvos,
                                  desenhos) {
  # Materializar antes de serializar o fechamento para os workers PSOCK.
  force(cenario); force(sementes); force(config); force(modelos); force(alvos)
  force(desenhos)
  function(i) .vida_seed_local(sementes[i], function() {
    atual <- simular_dados_vida(cenario$n_atual, cenario$forma_atual, cenario$escala_atual,
                               "I", cenario$censura_atual, nome = "atual")
    hist <- simular_dados_vida(cenario$n_hist, cenario$forma_historico, cenario$escala_historico,
                              "I", cenario$censura_hist, nome = "historico")
    amostras <- list(incondicional = atual)
    origem <- setNames(desenhos, desenhos)
    if ("condicional" %in% desenhos) {
      if (atual$r >= 2L) origem["condicional"] <- "incondicional" else
        amostras$condicional <- .vida_simular_atual_condicionado(cenario)
    }
    if ("zero" %in% desenhos) {
      if (atual$r == 0L) origem["zero"] <- "incondicional" else
        amostras$zero <- dados_vida(atual$limite, rep(0L, atual$n), "I", atual$limite,
                                    nome = "atual dado M=0")
    }
    ajustes <- lapply(amostras[unique(unname(origem))], function(d) {
      .vida_ajustar_replica(d, hist, config, modelos, alvos)
    })
    list(ajustes = ajustes, origem = origem, seed = sementes[i],
         falhas_brutas = atual$r, falhas = vapply(amostras, function(d) d$r, numeric(1)),
         falhas_hist = hist$r, limite_atual = atual$limite[1L], limite_hist = hist$limite[1L])
  })
}

.vida_metadados_desenhos <- function(jobs, ajustes, desenho, metodo, cenario) {
  dados <- data.frame(
    cenario = cenario$cenario, replica = seq_along(jobs), desenho = desenho, metodo = metodo,
    seed = vapply(jobs, "[[", integer(1), "seed"),
    n_atual = cenario$n_atual, n_hist = cenario$n_hist,
    censura_alvo_atual = cenario$censura_atual, censura_alvo_hist = cenario$censura_hist,
    falhas_atual = vapply(jobs, function(j) unname(j$falhas[j$origem[[desenho]]]), numeric(1)),
    falhas_hist = vapply(jobs, "[[", numeric(1), "falhas_hist"),
    limite_atual = vapply(jobs, "[[", numeric(1), "limite_atual"),
    limite_hist = vapply(jobs, "[[", numeric(1), "limite_hist"),
    mesmo_par_nos_dois_desenhos = vapply(jobs, function(j)
      if (!all(c("condicional","incondicional") %in% names(j$origem))) NA else j$falhas_brutas >= 2L,
      logical(1)))
  dados$censura_observada_atual <- 1 - dados$falhas_atual/dados$n_atual
  dados$censura_observada_hist <- 1 - dados$falhas_hist/dados$n_hist
  dados$kl_disponivel <- vapply(ajustes, function(x) isTRUE(x$calibracao$ok), logical(1))
  for (nome in c("divergencia", "media_alpha_sem_regularizacao", "media_alpha")) {
    dados[[nome]] <- vapply(ajustes, function(x) {
      valor <- x$calibracao[[nome]]
      if (is.null(valor)) NA_real_ else valor
    }, numeric(1))
  }
  dados$regularizacao_beta_aplicada <- vapply(ajustes, function(x) {
    valor <- x$calibracao$regularizacao_beta_aplicada
    if (is.null(valor)) NA else valor
  }, logical(1))
  dados$motivo_kl <- vapply(ajustes, function(x) {
    if (isTRUE(x$calibracao$ok)) "" else x$calibracao$motivo
  }, character(1))
  dados$erro_ajuste <- vapply(ajustes, function(x)
    paste(unique(x$motivos[x$status == 3L]), collapse = " | "), character(1))
  dados
}
.vida_resumir_censura <- function(dados) {
  n <- dados$n_atual[1L]
  p <- 1 - dados$censura_alvo_atual[1L]
  condicional <- dados$desenho[1L] == "condicional"
  p_aceitar <- pbinom(1, size = n, prob = p, lower.tail = FALSE)
  prob_m <- dbinom(0:2, size = n, prob = p)
  censura_esperada <- 1 - p
  if (condicional) {
    prob_m <- c(0, 0, prob_m[3L]/p_aceitar)
    censura_esperada <- 1 - p*pbinom(0, size = n - 1L, prob = p, lower.tail = FALSE)/p_aceitar
  }
  if (dados$desenho[1L] == "zero") {
    prob_m <- c(1, 0, 0)
    censura_esperada <- 1
  }
  data.frame(cenario = dados$cenario[1L], desenho = dados$desenho[1L], metodo = dados$metodo[1L],
    B = nrow(dados), n_atual = n, n_hist = dados$n_hist[1L],
    censura_alvo_atual = dados$censura_alvo_atual[1L],
    censura_alvo_hist = dados$censura_alvo_hist[1L],
    censura_esperada_atual = censura_esperada,
    censura_media_atual = mean(dados$censura_observada_atual),
    censura_media_hist = mean(dados$censura_observada_hist),
    falhas_medias_atual = mean(dados$falhas_atual),
    falhas_medias_hist = mean(dados$falhas_hist),
    prob_teorica_zero_atual = prob_m[1L], prob_teorica_uma_atual = prob_m[2L],
    prob_teorica_duas_atual = prob_m[3L],
    B_zero_atual = sum(dados$falhas_atual == 0L), B_uma_atual = sum(dados$falhas_atual == 1L),
    B_duas_atual = sum(dados$falhas_atual == 2L), B_zero_hist = sum(dados$falhas_hist == 0L),
    B_uma_hist = sum(dados$falhas_hist == 1L), B_duas_hist = sum(dados$falhas_hist == 2L),
    B_kl_disponivel = sum(dados$kl_disponivel), taxa_kl_disponivel = mean(dados$kl_disponivel),
    B_mesmo_par = sum(dados$mesmo_par_nos_dois_desenhos))
}


.vida_csv_gz <- function(dados, arquivo) {
  con <- gzfile(arquivo, open = "wt", encoding = "UTF-8")
  on.exit(close(con))
  utils::write.csv(dados, con, row.names = FALSE, na = "")
}

.vida_exportar_diagnosticos <- function(ajustes, dados, destino, campo) {
  # Escreve por replica para nao duplicar os diagnosticos de um cenario inteiro.
  existe <- FALSE
  con <- gzfile(destino, "wt", encoding = "UTF-8")
  on.exit(close(con))
  for (i in seq_along(ajustes)) {
    dg <- ajustes[[i]][[campo]]
    if (is.null(dg) || !nrow(dg)) next
    info <- dados[rep(i, nrow(dg)), c("cenario", "desenho", "metodo", "replica", "seed", "falhas_atual")]
    dg <- cbind(info, dg[setdiff(names(dg), names(info))])
    utils::write.table(dg, con, sep = ",", dec = ".", na = "", row.names = FALSE,
                       col.names = !existe, qmethod = "double")
    existe <- TRUE
  }
  if (!existe) writeLines('"cenario","desenho","metodo","replica","seed","falhas_atual","modelo"', con)
}

.vida_unir_csvs <- function(arquivos, destino) {
  # As tabelas do plano completo podem ocupar centenas de MB; copia por blocos.
  saida <- file(destino, open = "wb")
  on.exit(close(saida))
  cabecalho <- NULL
  for (arquivo in arquivos) {
    entrada <- file(arquivo, open = "rb")
    tryCatch({
      primeira <- readLines(entrada, n = 1L, warn = FALSE)
      if (is.null(cabecalho)) {
        cabecalho <- primeira
        writeLines(cabecalho, saida, useBytes = TRUE)
      } else if (!identical(cabecalho, primeira)) stop("Colunas divergentes em ", arquivo)
      repeat {
        linhas <- readLines(entrada, n = 2000L, warn = FALSE)
        if (!length(linhas)) break
        writeLines(linhas, saida, useBytes = TRUE)
      }
    }, finally = close(entrada))
  }
}

simular_desenhos <- function(cenarios, B, seed, config, pasta, n_workers = 1L,
                             salvar_a_cada = 24L,
                             desenhos = c("incondicional", "condicional"),
                             guardar_replicas = TRUE, replicas = B) {
  campos <- c(names(cenarios_padrao()), "cenario", "perfil", "forma_historico", "escala_historico")
  if (!is.data.frame(cenarios) || !nrow(cenarios) || !all(campos %in% names(cenarios)) ||
      !is.numeric(cenarios$cenario) || any(!is.finite(cenarios$cenario) | cenarios$cenario < 1 |
      cenarios$cenario != floor(cenarios$cenario)) || anyDuplicated(cenarios$cenario) ||
      any(!cenarios$tipo %in% "I"))
    stop("Informe cenarios distintos com censura tipo I, criados por montar_cenarios_estudo().")
  if (length(B) != 1L || !is.finite(B) || B < 1L || B != floor(B)) stop("B deve ser inteiro positivo.")
  if (length(replicas) != 1L || !is.finite(replicas) || replicas < 1 ||
      replicas > B || replicas != floor(replicas)) stop("Informe entre 1 e B réplicas.")
  metodo <- "quadratura"
  if (!length(desenhos) || any(!desenhos %in% c("incondicional", "condicional", "zero")))
    stop("desenhos: selecione 'incondicional', 'condicional' e/ou 'zero'.")
  desenhos <- unique(desenhos)
  if ("zero" %in% desenhos && any(cenarios$censura_atual <= 0))
    stop("O desenho dado zero falhas requer probabilidade positiva de censura no cenario.")
  if (!is.logical(guardar_replicas) || length(guardar_replicas) != 1L || is.na(guardar_replicas))
    stop("guardar_replicas deve ser TRUE ou FALSE.")
  .vida_controle_paralelo(n_workers)
  dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(pasta)) stop("Nao foi possivel criar ", pasta)
  padroes <- list(prioris = c("IJ", "CJ", "Ramos", "Flat", names(config$prioris_personalizadas)), betas = betas_padrao(),
    incluir_kl = TRUE, kl = controle_kl(), incluir_pooling = FALSE, concentracoes_kl = numeric(),
    tempos = c(50, 100), nivel = .95, integracao_compartilhada = TRUE)
  for (nome in setdiff(names(padroes), names(config))) config[[nome]] <- padroes[[nome]]
  if (!isTRUE(config$incluir_kl) || config$kl$modo != "beta") config$concentracoes_kl <- numeric()
  config$calcular_waic <- FALSE
  config$graficos <- FALSE
  config$verbose <- FALSE
  config$guardar_ajustes <- FALSE
  if (is.matrix(config$betas)) {
    config$betas <- as.data.frame(config$betas)
    names(config$betas) <- c("a", "b")
  }
  modelos <- .vida_catalogo(.vida_nomes_prioris(config$prioris, config$prioris_personalizadas), unique(config$betas[c("a", "b")]),
    config$incluir_kl, config$kl, config$incluir_pooling, config$concentracoes_kl)
  if (!"concentracao_kl" %in% names(modelos)) {
    modelos$concentracao_kl <- NA_real_
    modelos$concentracao_kl[grepl("^KL_Beta", modelos$desconto)] <- config$kl$concentracao
  }
  alvos <- expand.grid(parametro = c(names(.vida_quantidades(data.frame(forma = 1, escala = 1),
                      config$tempos)), "alpha"), linha_modelo = seq_len(nrow(modelos)),
                      stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  alvos <- alvos[alvos$parametro != "alpha" | modelos$desconto[alvos$linha_modelo] != "sem_historico", ]
  # O índice original do cenário conserva a semente quando se seleciona um
  # subconjunto do plano com o mesmo B. As sementes são as do desenho legado
  # quando os cenários são consecutivos e o plano é executado integralmente.
  sementes <- .vida_seed_local(seed, function()
    matrix(sample.int(.Machine$integer.max, max(cenarios$cenario)*B), nrow = B))
  parametros <- list(B = B, replicas = replicas, seed = seed, config = config,
                    metodo = metodo, desenhos = desenhos)
  # Identifica o plano antes de sobrescrever qualquer tabela de uma execucao anterior.
  manifesto <- file.path(pasta, "plano_execucao.rds")
  assinatura <- .vida_checkpoint_assinatura("estudo_desenhos_v3", c(parametros, list(cenarios = cenarios)))
  if (file.exists(manifesto)) {
    if (!identical(readRDS(manifesto), assinatura))
      stop("Pasta contem outro plano/configuracao/codigo. Use outra PASTA_ESTUDO para a nova execucao.")
  } else {
    if (file.exists(file.path(pasta,"cenarios_planejados.csv")))
      stop("Pasta contem resultados de uma versao anterior. Escolha outra PASTA_ESTUDO.")
    .vida_checkpoint_rds(assinatura, manifesto)
  }
  .vida_csv(cenarios, file.path(pasta, "cenarios_planejados.csv"))
  ks <- if (isTRUE(config$incluir_kl) && config$kl$modo == "beta")
    unique(c(config$kl$concentracao, config$concentracoes_kl)) else numeric()
  .vida_csv(data.frame(concentracao = ks, rho = 1/(1 + ks), referencia = ks == config$kl$concentracao),
    file.path(pasta, "concentracoes_beta.csv"))
  pastas <- file.path(pasta, sprintf("cenario_%03d", cenarios$cenario))
  for (s in seq_len(nrow(cenarios))) {
    cenario <- cenarios[s, , drop = FALSE]
    destino <- pastas[s]
    sem <- sementes[, cenario$cenario]
    tarefa <- .vida_tarefa_desenhos(cenario, sem, config, modelos, alvos, desenhos)
    rotulo <- sprintf("Cenario %d/%d (perfil %s, n=%d, censura=%.0f%%)", s,
                      nrow(cenarios), cenario$perfil, cenario$n_atual, 100*cenario$censura_atual)
    assinatura_cenario <- assinatura
    assinatura_cenario$parametros$cenarios <- cenario
    jobs <- .vida_mapear(seq_len(replicas), tarefa, n_workers = n_workers, rotulo = rotulo,
      checkpoint = file.path(destino, "checkpoints"), assinatura = assinatura_cenario,
      salvar_a_cada = salvar_a_cada, retomar = TRUE)
    saidas <- list()
    for (desenho in desenhos) {
      ajustes <- lapply(jobs, function(j) j$ajustes[[j$origem[[desenho]]]])
      dados <- .vida_metadados_desenhos(jobs, ajustes, desenho, metodo, cenario)
      calibracao <- if (isTRUE(config$incluir_kl)) config$kl$metodo else "desligada"
      dados$metodo_calibracao_kl <- calibracao
      dados$nivel <- config$nivel
      sufixo <- paste0(desenho, "_", metodo, ".csv.gz")
      if (guardar_replicas) {
        tab <- .vida_tabela_replicas(ajustes, dados, cenario, modelos, alvos, config$tempos)
        tab$metodo_calibracao_kl <- calibracao
        .vida_csv_gz(tab, file.path(destino, paste0("parametros_", sufixo)))
        rm(tab)
      }
      .vida_exportar_diagnosticos(ajustes, dados, file.path(destino, paste0("diagnosticos_", sufixo)),
                                  "diagnosticos")
      bloco <- list(replicas_dados = dados, resumo_censura = .vida_resumir_censura(dados),
        resumo_conjunto = .vida_resumir_desenho(ajustes, dados, cenario, modelos, alvos, config$tempos),
        status_ajustes = .vida_resumir_status(ajustes, dados, modelos))
      for (nome in names(bloco)) {
        bloco[[nome]]$metodo_calibracao_kl <- calibracao
        saidas[[nome]] <- c(saidas[[nome]], list(bloco[[nome]]))
      }
    }
    for (nome in names(saidas))
      .vida_csv(do.call(rbind, saidas[[nome]]), file.path(destino, paste0(nome, ".csv")))
    rm(jobs, saidas, bloco, ajustes)
  }
  for (nome in c("replicas_dados.csv","resumo_censura.csv","resumo_conjunto.csv","status_ajustes.csv"))
    .vida_unir_csvs(file.path(pastas, nome), file.path(pasta, nome))
  invisible(normalizePath(pasta))
}
