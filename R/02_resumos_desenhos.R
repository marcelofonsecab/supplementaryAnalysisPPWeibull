# Resumos de simulacao por cenario e por motor. Um item em "ajustes" corresponde
# a uma replica do desenho. Os codigos abaixo sao os de .vida_ajustar_replica().
.vida_nomes_status <- c("ajustado", "kl_indisponivel", "erro_ajuste")

.vida_estratos_falhas <- function(m) {
  list(todas = seq_along(m), "0" = which(m == 0L), "1" = which(m == 1L),
       "2" = which(m == 2L), "3+" = which(m >= 3L))
}

# Mantem as duas dimensoes, inclusive com uma unica replica ou um unico modelo.
.vida_matriz_replicas <- function(ajustes, extrair, prototipo) {
  nr <- length(ajustes)
  x <- vapply(ajustes, extrair, prototipo, USE.NAMES = FALSE)
  t(matrix(x, nrow = length(prototipo), ncol = nr))
}

.vida_colunas_modelo <- function(modelos) {
  out <- modelos[c("modelo", "base", "desconto")]
  out$concentracao_kl <- if ("concentracao_kl" %in% names(modelos)) modelos$concentracao_kl else NA_real_
  out
}

.vida_verdades_simulacao <- function(cenario, alvos, tempos) {
  parametros <- data.frame(forma = cenario$forma_atual, escala = cenario$escala_atual)
  v <- c(unlist(.vida_quantidades(parametros, tempos)), alpha = NA_real_)
  if (!all(alvos$parametro %in% names(v))) stop("Parametro nao reconhecido no resumo da simulacao.")
  unname(v[alvos$parametro])
}

.vida_media_ou_na <- function(x) if (length(x)) mean(x) else NA_real_
.vida_var_ou_na <- function(x) if (length(x) >= 2L) var(x) else NA_real_

.vida_desempenho_pontual <- function(x, verdade) {
  n <- length(x)
  variancia <- .vida_var_ou_na(x)
  tem_verdade <- is.finite(verdade)
  erro <- if (tem_verdade) x - verdade else numeric()
  eqm <- .vida_media_ou_na(erro^2)
  rmse <- sqrt(eqm)
  # Metodo delta para sqrt(E[e^2]); quando todos os erros sao 0, a variacao
  # empirica dos quadrados tambem e 0 e a derivada no zero e indefinida.
  mcse_rmse <- if (length(erro) >= 2L && is.finite(rmse) && rmse > 0)
    sqrt(.vida_var_ou_na(erro^2)/n)/(2*rmse) else NA_real_
  c(n = n, estimativa_pontual = .vida_media_ou_na(x), variancia_entre_replicas = variancia,
    vies = .vida_media_ou_na(erro), mcse_vies = if (tem_verdade && n >= 2L) sqrt(variancia/n) else NA_real_,
    eqm = eqm, rmse = rmse, mcse_rmse = mcse_rmse)
}

.vida_pares_estimador <- function(mat, j, coluna_ref, candidatos, verdade) {
  i <- integer()
  if (is.finite(verdade) && !is.na(coluna_ref) && length(candidatos)) {
    i <- candidatos[is.finite(mat[candidatos, j]) & is.finite(mat[candidatos, coluna_ref])]
  }
  estudo <- if (length(i)) (mat[i, j] - verdade)^2 else numeric()
  base <- if (length(i)) (mat[i, coluna_ref] - verdade)^2 else numeric()
  rmse <- sqrt(.vida_media_ou_na(estudo))
  rmse_base <- sqrt(.vida_media_ou_na(base))
  c(n_pares = length(i), rmse_pareado = rmse, rmse_sem_historico_pareado = rmse_base,
    ganho_rmse_pareado_pct = if (is.finite(rmse_base) && rmse_base > 0) 100*(1 - rmse/rmse_base) else NA_real_,
    diferenca_eqm_pareada = .vida_media_ou_na(estudo - base),
    mcse_diferenca_eqm = if (length(i) >= 2L) sqrt(var(estudo - base)/length(i)) else NA_real_)
}

.vida_resumir_desenho <- function(ajustes, dados, cenario, modelos, alvos, tempos) {
  stopifnot(length(ajustes) == nrow(dados), length(ajustes) > 0L)
  nm <- nrow(modelos)
  nq <- nrow(alvos)
  st <- .vida_matriz_replicas(ajustes, function(z) z$status, integer(nm))
  if (anyNA(st) || !all(st %in% seq_along(.vida_nomes_status))) stop("Codigo de ajuste desconhecido.")
  bd <- .vida_matriz_replicas(ajustes, function(z) z$borda, logical(nm))
  extrair_borda <- function(campo) {
    .vida_matriz_replicas(ajustes, function(z) {
      dg <- z$diagnosticos
      if (!all(c("modelo", campo) %in% names(dg))) return(rep(NA_real_, nm))
      dg[[campo]][match(modelos$modelo, dg$modelo)]
    }, numeric(nm))
  }
  massa_faixa <- extrair_borda("massa_borda")
  massa_linhas <- if (dados$metodo[1L] == "quadratura")
    extrair_borda("massa_borda_linhas_banca") else matrix(NA_real_, nrow(st), nm)
  extrair <- function(nome)
    .vida_matriz_replicas(ajustes, function(z) z$posterior[, nome], numeric(nq))
  media <- extrair("media")
  mediana <- extrair("mediana")
  var_post <- extrair("variancia")
  inf <- extrair("inferior")
  sup <- extrair("superior")
  ref_por_modelo <- match(modelos$base, modelos$base[modelos$desconto == "sem_historico"])
  refs <- which(modelos$desconto == "sem_historico")[ref_por_modelo]
  chave <- paste(alvos$linha_modelo, alvos$parametro)
  ref <- match(paste(refs[alvos$linha_modelo], alvos$parametro), chave)
  verdades <- .vida_verdades_simulacao(cenario, alvos, tempos)
  modelo <- .vida_colunas_modelo(modelos)[alvos$linha_modelo, , drop = FALSE]

  reunir <- function(grupo, estrato) {
    estatisticas <- lapply(seq_len(nq), function(j) {
      m <- alvos$linha_modelo[j]
      v <- verdades[j]
      classes <- st[grupo, m]
      ok <- grupo[classes == 1L]
      faixa <- massa_faixa[ok, m]
      faixa <- faixa[is.finite(faixa)]
      linhas <- massa_linhas[ok, m]
      linhas <- linhas[is.finite(linhas)]
      p_m <- .vida_desempenho_pontual(media[ok[is.finite(media[ok, j])], j], v)
      p_d <- .vida_desempenho_pontual(mediana[ok[is.finite(mediana[ok, j])], j], v)
      iv <- ok[is.finite(inf[ok, j]) & is.finite(sup[ok, j]) & inf[ok, j] <= sup[ok, j]]
      larg <- sup[iv, j] - inf[iv, j]
      vp <- var_post[ok, j]
      vp <- vp[is.finite(vp) & vp >= 0]
      cobriu <- if (is.finite(v)) inf[iv, j] <= v & v <= sup[iv, j] else logical()
      nc <- length(cobriu)
      cobertura <- .vida_media_ou_na(cobriu)
      pares <- if (!is.na(ref[j])) ok[st[ok, alvos$linha_modelo[ref[j]]] == 1L] else integer()
      par_m <- .vida_pares_estimador(media, j, ref[j], pares, v)
      par_d <- .vida_pares_estimador(mediana, j, ref[j], pares, v)
      n <- length(grupo)
      valores <- c(verdade = v, B_total = n, B_ajustado = length(ok), B_nao_ajustado = n - length(ok),
        B_sem_kl = sum(classes == 2L), B_erro_ajuste = sum(classes == 3L),
        B_borda_avaliada = sum(!is.na(bd[ok, m])), B_alerta_borda = sum(bd[ok, m], na.rm = TRUE),
        B_massa_borda = length(faixa), massa_borda_media = .vida_media_ou_na(faixa),
        B_edge_mass = length(linhas), avg_edge_mass = .vida_media_ou_na(linhas),
        taxa_ajustado = if (n) length(ok)/n else NA_real_,
        B_media = unname(p_m["n"]), B_mediana = unname(p_d["n"]),
        B_variancia_posterior = length(vp), variancia_posterior_media = .vida_media_ou_na(vp),
        B_intervalo = length(iv), B_cobertura = nc,
        B_cobriu = if (is.finite(v)) sum(cobriu) else NA_integer_, cobertura = cobertura,
        mcse_cobertura = if (nc >= 2L) sqrt(cobertura*(1 - cobertura)/nc) else NA_real_,
        # Probabilidade conjunta de fornecer um intervalo valido E cobrir.
        fracao_tentativas_com_cobertura = if (is.finite(v) && n) sum(cobriu)/n else NA_real_,
        largura_media = .vida_media_ou_na(larg), largura_mediana = if (length(larg)) median(larg) else NA_real_,
        largura_p90 = if (length(larg)) unname(quantile(larg, .9)) else NA_real_)
      guardar <- function(x, rotulo) setNames(unname(x), paste0(names(x), "_", rotulo))
      # No formato antigo 'estimativa_media' era a media, entre replicas, de medianas.
      legado <- c(estimativa_media = unname(p_d["estimativa_pontual"]), vies = unname(p_d["vies"]),
        rmse = unname(p_d["rmse"]), n_pares_sem_historico = unname(par_d["n_pares"]),
        par_d[c("rmse_pareado", "rmse_sem_historico_pareado", "ganho_rmse_pareado_pct")])
      c(valores, guardar(p_m[-1L], "media"), guardar(p_d[-1L], "mediana"),
        guardar(par_m, "media"), guardar(par_d, "mediana"), legado)
    })
    cbind(data.frame(cenario = cenario$cenario, desenho = dados$desenho[1L],
                     metodo = dados$metodo[1L], falhas_atuais = estrato,
                     nivel = if ("nivel" %in% names(dados)) dados$nivel[1L] else NA_real_),
          modelo, parametro = alvos$parametro, as.data.frame(do.call(rbind, estatisticas)))
  }
  estratos <- .vida_estratos_falhas(dados$falhas_atual)
  res <- do.call(rbind, Map(reunir, estratos, names(estratos)))
  rownames(res) <- NULL
  res
}

.vida_resumir_status <- function(ajustes, dados, modelos) {
  nm <- nrow(modelos)
  st <- .vida_matriz_replicas(ajustes, function(z) z$status, integer(nm))
  motivos <- .vida_matriz_replicas(ajustes, function(z) z$motivos, character(nm))
  mod <- .vida_colunas_modelo(modelos)
  if (anyNA(st) || !all(st %in% seq_along(.vida_nomes_status))) stop("Codigo de ajuste desconhecido.")
  res <- list()
  estratos <- .vida_estratos_falhas(dados$falhas_atual)
  for (estrato in names(estratos)) {
    grupo <- estratos[[estrato]]
    for (m in seq_len(nm)) {
      cod <- st[grupo, m]
      texto <- motivos[grupo, m]
      texto[is.na(texto)] <- ""
      texto[cod == 1L] <- ""
      for (i in seq_along(.vida_nomes_status)) {
        razoes <- texto[cod == i]
        unicos <- unique(razoes)
        if (!length(unicos)) unicos <- ""
        contagem <- tabulate(match(razoes, unicos), nbins = length(unicos))
        res[[length(res) + 1L]] <- data.frame(cenario = dados$cenario[1L],
          desenho = dados$desenho[1L], metodo = dados$metodo[1L], falhas_atuais = estrato,
          mod[m, , drop = FALSE], status_ajuste = .vida_nomes_status[i], motivo = unicos,
          B_total = length(grupo), B_status_motivo = contagem,
          fracao_do_estrato = if (length(grupo)) contagem/length(grupo) else NA_real_,
          row.names = NULL)
      }
    }
  }
  do.call(rbind, res)
}

.vida_tabela_replicas <- function(ajustes, dados, cenario, modelos, alvos, tempos) {
  ind_modelo <- alvos$linha_modelo
  mod <- .vida_colunas_modelo(modelos)[ind_modelo, , drop = FALSE]
  v <- .vida_verdades_simulacao(cenario, alvos, tempos)
  chaves_dados <- c("cenario", "desenho", "metodo", "replica", "seed", "falhas_atual", "falhas_hist")
  linhas <- lapply(seq_along(ajustes), function(i) {
    z <- ajustes[[i]]
    stats <- as.data.frame(z$posterior)
    cod <- z$status[ind_modelo]
    stats[cod != 1L, ] <- NA_real_
    data.frame(dados[rep(i, nrow(alvos)), chaves_dados, drop = FALSE], mod, parametro = alvos$parametro,
               verdade = v, status_ajuste = .vida_nomes_status[cod], motivo = z$motivos[ind_modelo],
               alerta_borda = z$borda[ind_modelo], stats, row.names = NULL)
  })
  do.call(rbind, linhas)
}
