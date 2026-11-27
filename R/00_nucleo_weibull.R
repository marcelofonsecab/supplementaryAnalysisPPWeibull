# AUTOCONTIDO: Weibull, Ramos, KL, sensibilidade, PSOCK e checkpoints.
# source() carrega as funcoes; os exemplos nao sao executados automaticamente.

# FONTE: 01_dados.R
# Parametrizacao UNICA: f(t|k,eta) = k/eta (t/eta)^(k-1) exp(-(t/eta)^k).
# forma = k; escala = eta. falha = 1 para falha, 0 para censura a direita.

dados_vida <- function(tempo, falha = rep(1L, length(tempo)),
                       tipo = c("direita", "I", "II", "completa"),
                       limite = NULL, id = NULL, nome = "dados") {
  tipo <- match.arg(tipo)
  if (!is.numeric(tempo) || !length(tempo) || any(!is.finite(tempo)) || any(tempo <= 0))
    stop("tempo deve conter valores numericos positivos, finitos e nao vazios.")
  if (length(falha) != length(tempo) || anyNA(falha) || any(!falha %in% c(0, 1)))
    stop("falha deve ter o mesmo comprimento de tempo: 1=falha; 0=censura.")
  n <- length(tempo)
  if (is.null(id)) id <- seq_len(n)
  if (length(id) != n || anyNA(id)) stop("id deve ter um identificador por observacao.")
  falha <- as.integer(falha)
  if (tipo == "completa" && any(falha == 0)) stop("Dados completos nao podem conter censura.")
  if (tipo == "I") {
    if (is.null(limite) || !length(limite) || !length(limite) %in% c(1L, n))
      stop("Para tipo I informe limite planejado, escalar ou um valor por unidade, inclusive falhas.")
    limite <- rep(limite, length.out = n)
    if (!is.numeric(limite) || anyNA(limite) || any(limite <= 0))
      stop("Os limites planejados devem ser positivos (Inf e permitido).")
    tol <- 1e-7 * pmax(1, tempo)
    if (any(tempo > limite + tol) || any(falha == 0 & abs(tempo - limite) > tol))
      stop("Tipo I: tempo <= limite e cada tempo censurado deve coincidir com seu limite.")
  }
  if (tipo == "II") {
    r <- sum(falha)
    if (r < 1) stop("Censura tipo II exige pelo menos uma falha.")
    parada <- max(tempo[falha == 1])
    if (any(tempo > parada * (1 + 1e-7)) ||
        any(falha == 0 & abs(tempo - parada) > 1e-7 * max(1, parada)))
      stop("Tipo II: todas as unidades censuradas devem estar no instante da ultima falha.")
    limite <- NULL
  }
  if (tipo == "completa") limite <- NULL
  structure(list(tempo = as.numeric(tempo), falha = falha, tipo = tipo,
                 limite = limite, id = id, nome = nome, n = n, r = sum(falha)),
            class = "dados_vida")
}

print.dados_vida <- function(x, ...) {
  cat(x$nome, ": n=", x$n, ", falhas=", x$r,
      ", censura=", round(100 * (1 - x$r/x$n), 1), "%, tipo=", x$tipo, "\n", sep = "")
  invisible(x)
}

ler_dados_vida <- function(arquivo, coluna_tempo = "tempo", coluna_falha = "falha",
                           tipo = "direita", limite = NULL, coluna_limite = NULL,
                           coluna_id = NULL, sep = ",", dec = ".", nome = basename(arquivo)) {
  d <- read.table(arquivo, header = TRUE, sep = sep, dec = dec,
                  stringsAsFactors = FALSE, check.names = FALSE)
  cols <- c(coluna_tempo, coluna_falha, coluna_limite, coluna_id)
  if (!all(cols %in% names(d))) stop("Coluna ausente no CSV: ", paste(setdiff(cols, names(d)), collapse = ", "))
  if (!is.null(coluna_limite)) limite <- d[[coluna_limite]]
  dados_vida(d[[coluna_tempo]], d[[coluna_falha]], tipo, limite,
             if (is.null(coluna_id)) NULL else d[[coluna_id]], nome)
}

simular_dados_vida <- function(n = 30, forma = 1.5, escala = 100,
                               tipo = c("I", "II", "completa"),
                               prop_censura = 0.3, limite = NULL, r = NULL, nome = "simulados") {
  tipo <- match.arg(tipo)
  if (length(n) != 1 || !is.finite(n) || n < 2 || n != as.integer(n)) stop("n deve ser inteiro >= 2.")
  if (length(forma) != 1 || length(escala) != 1 || !is.finite(forma) || !is.finite(escala) ||
      forma <= 0 || escala <= 0) stop("forma e escala devem ser positivas e finitas.")
  if (length(prop_censura) != 1 || !is.finite(prop_censura) || prop_censura < 0 || prop_censura >= 1)
    stop("prop_censura deve estar em [0,1).")
  t <- rweibull(n, shape = forma, scale = escala)
  if (tipo == "completa") return(dados_vida(t, tipo = "completa", nome = nome))
  if (tipo == "I") {
    if (is.null(limite)) limite <- qweibull(1 - prop_censura, forma, escala)
    if (!length(limite) %in% c(1L, n) || anyNA(limite) || any(limite <= 0)) stop("limite invalido.")
    c <- rep(limite, length.out = n)
    return(dados_vida(pmin(t, c), as.integer(t <= c), "I", c, nome = nome))
  }
  if (is.null(r)) r <- max(1L, ceiling(n * (1 - prop_censura)))
  if (length(r) != 1 || !is.finite(r) || r < 1 || r > n || r != as.integer(r)) stop("r deve ser inteiro entre 1 e n.")
  c <- sort(t)[r]
  dados_vida(pmin(t, c), as.integer(t <= c), "II", nome = nome)
}

.vida_validar_dados <- function(x, nome) {
  if (!inherits(x, "dados_vida")) stop(nome, " deve ser criado com dados_vida() ou ler_dados_vida().")
  invisible(x)
}

.vida_retira <- function(d, i) {
  keep <- seq_len(d$n) != i
  # Na validacao, o desenho usado pela priori continua fixo no objeto original.
  dados_vida(d$tempo[keep], d$falha[keep], tipo = "direita", id = d$id[keep], nome = d$nome)
}


# FONTE: 02_numerica.R
.vida_lse <- function(x) {
  m <- max(x)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}

.vida_normalizar <- function(logpeso) {
  z <- .vida_lse(logpeso)
  if (!is.finite(z)) stop("Integral nao finita; confira os dados, limites e a priori.")
  list(peso = exp(logpeso - z), log_integral = z)
}

# Quadratura Gauss-Jacobi diretamente para Beta(a,b); suporta a,b < 1 sem avaliar extremos.
.vida_quad_beta <- function(n, a = 1, b = 1) {
  if (length(n) != 1 || n < 5 || n != as.integer(n) || !is.finite(a) || !is.finite(b) || a <= 0 || b <= 0)
    stop("Quadratura: n inteiro >=5 e parametros Beta positivos.")
  s <- a + b
  j <- seq_len(n - 1)
  diagv <- c(a/s, (1 + (a - b) * (s - 2)/((2*j + s - 2) * (2*j + s)))/2)
  off <- numeric(n - 1)
  off[1] <- sqrt(a*b/(s*s*(s + 1)))
  if (n > 2) {
    j <- 2:(n - 1)
    off[j] <- sqrt(j * (j + a - 1) * (j + b - 1) * (j + s - 2)/
                     ((2*j + s - 2)^2 * (2*j + s - 1) * (2*j + s - 3)))
  }
  M <- diag(diagv)
  M[cbind(seq_len(n - 1), 2:n)] <- off
  M[cbind(2:n, seq_len(n - 1))] <- off
  ev <- eigen(M, symmetric = TRUE)
  ord <- order(ev$values)
  list(no = ev$values[ord], peso = ev$vectors[1, ord]^2)
}

# Quantis Beta extremos: evita pedir inversao onde o quantil esta alem da
# resolucao numerica util. Nao altera a lei Beta nem seus pesos de quadratura.
.vida_qbeta <- function(p, a, b) {
  baixo <- pbeta(.Machine$double.xmin, a, b)
  alto <- pbeta(1 - .Machine$double.eps/2, a, b)
  out <- numeric(length(p))
  out[p >= alto] <- 1
  dentro <- p > baixo & p < alto
  out[dentro] <- qbeta(p[dentro], a, b)
  out[p <= 0] <- 0; out[p >= 1] <- 1
  out
}

.vida_trapezio <- function(x) {
  dx <- diff(x)
  c(dx[1]/2, (head(dx, -1) + tail(dx, -1))/2, tail(dx, 1)/2)
}

.vida_ordem_quantis <- function(x, indices = NULL) {
  if (is.null(indices)) indices <- order(x, na.last = NA)
  indices <- indices[is.finite(x[indices])]
  xs <- x[indices]
  novos <- !duplicated(xs)
  list(indices = indices, valores = xs[novos],
       grupos = if (all(novos)) NULL else cumsum(novos))
}

.vida_quantile <- function(x, w, probs = c(.025, .5, .975), ordem = NULL) {
  if (!is.list(ordem) || is.null(ordem$indices))
    ordem <- .vida_ordem_quantis(x, ordem)
  pesos <- w[ordem$indices]
  pesos[!is.finite(pesos) | pesos < 0] <- 0
  if (!is.null(ordem$grupos)) pesos <- as.numeric(rowsum(pesos, ordem$grupos, reorder = FALSE))
  ok <- pesos > 0
  xu <- ordem$valores[ok]
  if (!length(xu)) return(rep(NA_real_, length(probs)))
  if (length(xu) == 1) return(rep(xu, length(probs)))
  wu <- pesos[ok] / sum(pesos[ok])
  approx(c(0, cumsum(wu) - wu/2, 1), c(xu[1], xu, tail(xu, 1)),
         xout = probs, rule = 2, ties = "ordered")$y
}

# Inverte a integral de uma densidade linear por trechos em uma malha nao uniforme.
.vida_quantile_continua <- function(x, densidade, probs) {
  d <- pmax(densidade, 0); dx <- diff(x)
  areas <- dx*(head(d, -1) + tail(d, -1))/2
  total <- sum(areas)
  if (!is.finite(total) || total <= 0) stop("Densidade marginal nao integravel na quadratura.")
  cdf <- c(0, cumsum(areas)/total); cdf[length(cdf)] <- 1
  vapply(probs, function(p) {
    if (p <= 0) return(x[1]); if (p >= 1) return(tail(x, 1))
    i <- min(max(findInterval(p, cdf), 1L), length(dx))
    area <- max(0, (p - cdf[i])*total)
    slope <- (d[i + 1] - d[i])/dx[i]
    den <- d[i] + sqrt(max(0, d[i]^2 + 2*slope*area))
    t <- if (den > 0) 2*area/den else 0
    x[i] + min(max(t, 0), dx[i])
  }, numeric(1))
}

controle_vida <- function(perfil = c("rapido", "padrao", "fino"), ...) {
  perfil <- match.arg(perfil)
  out <- switch(perfil,
    rapido = list(n_forma = 51L, n_escala = 61L, n_local = 31L, n_alpha = 31L),
    padrao = list(n_forma = 81L, n_escala = 101L, n_local = 51L, n_alpha = 51L),
    fino = list(n_forma = 141L, n_escala = 181L, n_local = 81L, n_alpha = 101L))
  out <- modifyList(c(out, list(sd_local = 5, faixa_borda = .03, tolerancia_borda = .01)), list(...))
  for (nm in c("n_forma", "n_escala", "n_local", "n_alpha"))
    if (length(out[[nm]]) != 1 || !is.finite(out[[nm]]) || out[[nm]] < 5 || out[[nm]] != as.integer(out[[nm]]))
      stop(nm, " deve ser inteiro >= 5.")
  if (!is.finite(out$sd_local) || out$sd_local <= 0 || out$faixa_borda <= 0 || out$faixa_borda >= .5 ||
      out$tolerancia_borda <= 0 || out$tolerancia_borda >= 1) stop("Controle numerico invalido.")
  out
}

.vida_validar_limites <- function(limites) {
  for (nm in c("forma", "escala")) {
    z <- limites[[nm]]
    if (length(z) != 2 || any(!is.finite(z)) || z[1] <= 0 || z[2] <= z[1])
      stop("limites$", nm, " deve conter minimo e maximo positivos e finitos.")
  }
  limites
}

.vida_loglik <- function(forma, escala, d) {
  # Sem constantes combinatorias: elas cancelam tambem na NPP normalizada.
  logt <- log(d$tempo)
  logescala <- log(escala)
  m <- d$r
  base <- m*log(forma) - m*forma*logescala + (forma - 1)*sum(logt * d$falha)
  # Na censura tipo I muitas unidades contribuem com o mesmo tempo.
  tempos <- unique(logt)
  freq <- tabulate(match(logt, tempos), nbins = length(tempos))
  total <- numeric(length(forma))
  for (j in seq_along(tempos))
    total <- total + freq[j]*exp(pmin(forma * (tempos[j] - logescala), 710))
  z <- base - total
  z[!is.finite(z)] <- -Inf
  z
}

.vida_loglik_um <- function(forma, escala, tempo, falha) {
  z <- forma * (log(tempo) - log(escala))
  falha * (log(forma) - log(escala) + (forma - 1)*(log(tempo) - log(escala))) -
    exp(pmin(z, 710))
}

.vida_mle <- function(d, limites) {
  if (d$r == 0L)
    return(list(ok = FALSE, motivo = "Zero falhas: a verossimilhanca cresce com a escala; sem MLE interior."))
  y <- log(d$tempo)
  ymax <- max(y)
  falhas <- y[d$falha == 1L] - ymax
  if (!any(falhas < 0))
    return(list(ok = FALSE, motivo = "Todas as falhas estao no maior tempo; sem MLE finita da forma."))
  # Perfil em k. A soma centrada no maior log-tempo evita overflow.
  yd <- unique(y - ymax)
  freq <- tabulate(match(y - ymax, yd), nbins = length(yd))
  media_falhas <- mean(falhas)
  score <- function(k) {
    w <- freq * exp(k * yd)
    1 / k + media_falhas - sum(w * yd) / sum(w)
  }
  intervalo <- limites$forma
  borda <- FALSE
  if (score(intervalo[1]) <= 0) {
    k <- intervalo[1]
    borda <- TRUE
  } else if (score(intervalo[2]) >= 0) {
    k <- intervalo[2]
    borda <- TRUE
  } else {
    k <- uniroot(score, intervalo, tol = 1e-11)$root
  }
  w <- freq * exp(k * yd)
  logeta <- ymax + (log(sum(w)) - log(d$r)) / k
  intervalo_eta <- log(limites$escala)
  borda <- borda || logeta <= intervalo_eta[1] || logeta >= intervalo_eta[2]
  # Para refinar a grade, um centro dentro do retangulo e suficiente.
  # Calibracao KL so utiliza solucoes interiores do perfil irrestrito.
  v <- min(max(logeta, intervalo_eta[1]), intervalo_eta[2])
  z <- c(log(k), v)
  wp <- w / sum(w)
  ybarra <- sum(wp * yd)
  se_u <- 1 / sqrt(d$r * (1 + k^2 * sum(wp * (yd - ybarra)^2)))
  se_v <- sqrt(1 / (k^2 * d$r) + ((ybarra + ymax - logeta) * se_u)^2)
  lo <- c(log(intervalo[1]), intervalo_eta[1])
  hi <- c(log(intervalo[2]), intervalo_eta[2])
  list(ok = TRUE, forma = k, escala = exp(v), logpar = z, se = c(se_u, se_v),
       na_borda = borda || any(z - lo < 1e-4 | hi - z < 1e-4),
       loglik = .vida_loglik(k, exp(v), d))
}

# Para cada forma k, log sum_i(t_i^k) depende so dos tempos. A malha
# cartesiana permite reutilizar essa soma em todos os valores da escala.
.vida_loglik_grade <- function(u, v, d) {
  k <- exp(u)
  y <- log(d$tempo)
  ymax <- max(y)
  tempos <- unique(y)
  freq <- tabulate(match(y, tempos), nbins = length(tempos))
  log_soma <- log(drop(exp(outer(k, tempos - ymax)) %*% freq))
  cumulativo <- exp(sweep(outer(k, ymax - v), 1L, log_soma, "+"))
  parte <- outer(k, -d$r * v) + d$r * u + (k - 1) * sum(y[d$falha == 1L])
  ll <- as.vector(parte - cumulativo)
  ll[!is.finite(ll)] <- -Inf
  ll
}

.vida_grade <- function(atual, historico, limites, controle) {
  juntos <- dados_vida(c(atual$tempo, historico$tempo), c(atual$falha, historico$falha))
  fits <- lapply(list(atual, historico, juntos), .vida_mle, limites = limites)
  axis <- function(bounds, n, j) {
    lo <- log(bounds[1]); hi <- log(bounds[2])
    out <- seq(lo, hi, length.out = n)
    for (f in fits) if (isTRUE(f$ok)) {
      sd <- min(max(f$se[j], .015), (hi - lo)/3)
      out <- c(out, seq(max(lo, f$logpar[j] - controle$sd_local*sd),
                        min(hi, f$logpar[j] + controle$sd_local*sd), length.out = controle$n_local))
    }
    sort(unique(out))
  }
  u <- axis(limites$forma, controle$n_forma, 1)
  v <- axis(limites$escala, controle$n_escala, 2)
  z <- expand.grid(u = u, v = v, KEEP.OUT.ATTRS = FALSE)
  z$forma <- exp(z$u); z$escala <- exp(z$v)
  z$log_quad <- log(as.vector(outer(.vida_trapezio(u), .vida_trapezio(v))))
  list(pontos = z, eixos = list(u = u, v = v), mle = fits,
       loglik_atual = .vida_loglik_grade(u, v, atual),
       loglik_hist = .vida_loglik_grade(u, v, historico))
}


# FONTE: 03_prioris.R
# Densidades aqui sao em d(forma) d(escala), nunca em log-parametros.
# TODAS sao restritas ao mesmo retangulo proprio informado em limites.

priori_personalizada <- function(log_densidade, descricao, referencia = "Informada pelo usuario") {
  if (!is.function(log_densidade) || length(descricao) != 1 || !nzchar(descricao))
    stop("Informe uma funcao vetorizada log_densidade(forma, escala, desenho) e sua descricao.")
  list(log_densidade = log_densidade, descricao = descricao, referencia = referencia)
}

.vida_cache <- new.env(parent = emptyenv())

# Momentos de 1+log(Z), Z ~ Exp(1) condicionado a Z <= z.
# Subtracao analitica do termo log(u) remove a singularidade no zero.
.vida_tabela_fisher <- function() {
  if (exists("fisher", .vida_cache, inherits = FALSE)) return(.vida_cache$fisher)
  q <- .vida_quad_beta(256, 1, 1)
  x <- seq(-14, log(32), length.out = 1801)
  p <- -expm1(-exp(x))
  up <- outer(p, q$no)
  delta <- log(-log1p(-up)/up)
  ed <- as.vector(delta %*% q$peso)
  m <- log(p) + ed
  v <- 1 + 2*as.vector(delta %*% ((log(q$no) + 1)*q$peso)) +
    as.vector((delta^2) %*% q$peso) - ed^2
  .vida_cache$fisher <- list(x = x, m = m, v = pmax(v, 1e-10))
  .vida_cache$fisher
}

.vida_fisher_momentos <- function(logz) {
  tb <- .vida_tabela_fisher()
  m <- approx(tb$x, tb$m, xout = pmin(pmax(logz, tb$x[1]), tail(tb$x, 1)))$y
  v <- approx(tb$x, tb$v, xout = pmin(pmax(logz, tb$x[1]), tail(tb$x, 1)))$y
  pequeno <- logz < tb$x[1]; grande <- logz >= tail(tb$x, 1)
  m[pequeno] <- logz[pequeno]; v[pequeno] <- 1
  m[grande] <- 1 - 0.5772156649015329; v[grande] <- pi^2/6
  logp <- logz
  ind <- logz > -14 & logz < log(32)
  logp[ind] <- log(-expm1(-exp(logz[ind])))
  logp[grande] <- 0
  list(logp = logp, media = m, variancia = v)
}

.vida_fisher_desenho <- function(forma, escala, desenho) {
  if (desenho$tipo != "I" || is.null(desenho$limite))
    stop("IJ e CJ censuradas requerem desenho tipo I com limites planejados, tipo II, ou completo.")
  lim <- unique(desenho$limite)
  counts <- vapply(lim, function(z) sum(desenho$limite == z), numeric(1))
  N <- length(forma); L <- rep(-Inf, N); media <- numeric(N); variancia <- numeric(N)
  for (j in seq_along(lim)) {
    z <- if (is.infinite(lim[j])) rep(Inf, N) else forma * (log(lim[j]) - log(escala))
    f <- .vida_fisher_momentos(z)
    Lj <- f$logp + log(counts[j])
    mm <- pmax(L, Lj)
    novo <- mm + log(exp(L - mm) + exp(Lj - mm))
    w0 <- exp(L - novo); w1 <- exp(Lj - novo)
    variancia <- w0*variancia + w1*f$variancia + w0*w1*(media - f$media)^2
    media <- w0*media + w1*f$media
    L <- novo
  }
  list(log_A0 = L, media = media, variancia = pmax(variancia, 1e-300))
}

.vida_log_cj <- function(forma, escala, desenho) {
  if (desenho$tipo %in% c("II", "completa")) return(-log(escala))
  f <- .vida_fisher_desenho(forma, escala, desenho)
  f$log_A0 + .5*log(f$variancia) - log(escala)
}

.vida_log_ij <- function(forma, escala, desenho) {
  # Reproduz main.pdf, secao 2.4: densidade sqrt(f11*f22) em dmu d(log sigma).
  # Para tipo II/completa, o fator de desenho e constante nos parametros.
  if (desenho$tipo %in% c("II", "completa")) return(-log(forma) - log(escala))
  f <- .vida_fisher_desenho(forma, escala, desenho)
  f$log_A0 + .5*log(f$variancia + f$media^2) - log(forma) - log(escala)
}

.vida_log_prior_continua <- function(nome, forma, escala, desenho, ramos = NULL,
                                     prioris_personalizadas = list()) {
  # Interior do suporte comum aos motores. A medida aqui e dforma descala.
  k <- forma; eta <- escala
  out <- switch(nome,
    IJ = .vida_log_ij(k, eta, desenho),
    CJ = .vida_log_cj(k, eta, desenho),
    Flat = -log(k) - log(eta),
    Ramos = {
      if (is.null(ramos)) -log(eta) else ramos$log_densidade(k, eta, desenho)
    }, {
      base <- prioris_personalizadas[[nome]]
      if (is.null(base)) stop("Priori desconhecida: ", nome)
      base$log_densidade(k, eta, desenho)
    })
  if (!is.numeric(out) || !length(out) %in% c(1L, length(k)) || anyNA(out) || any(out == Inf))
    stop("Log-priori deve devolver numeros finitos ou -Inf, um por ponto da grade.")
  rep(out, length.out = length(k))
}

.vida_log_prior <- function(nome, grade, desenho, ramos, prioris_personalizadas = list()) {
  k <- grade$forma; eta <- grade$escala
  out <- .vida_log_prior_continua(nome, k, eta, desenho, ramos, prioris_personalizadas)
  # Jacobiano k*eta e pesos de integracao nos dois log-parametros.
  massa_log <- out + log(k) + log(eta) + grade$log_quad
  normalizada <- .vida_normalizar(massa_log)
  normalizada$log_peso <- massa_log - normalizada$log_integral
  normalizada
}

.vida_nomes_prioris <- function(x, prioris_personalizadas = list()) {
  aliases <- c("Independence Jeffreys" = "IJ", "Censored Jeffreys" = "CJ", "Flat" = "Flat",
               "Ramos" = "Ramos", "IJ" = "IJ", "CJ" = "CJ")
  if (is.null(prioris_personalizadas)) prioris_personalizadas <- list()
  nomes <- names(prioris_personalizadas)
  if (!is.list(prioris_personalizadas) || length(nomes) != length(prioris_personalizadas) ||
      anyNA(nomes) || any(!nzchar(trimws(nomes))) || anyDuplicated(nomes) ||
      any(nomes %in% names(aliases)))
    stop("Use uma lista de prioris personalizadas com nomes distintos das bases existentes.")
  if (length(nomes)) {
    validas <- vapply(prioris_personalizadas, function(p) is.list(p) &&
      is.function(p$log_densidade), logical(1))
    if (!all(validas)) stop("Defina cada base com priori_personalizada(): ",
                            paste(nomes[!validas], collapse = ", "))
    aliases <- c(aliases, setNames(nomes, nomes))
  }
  if (any(!x %in% names(aliases))) stop("Priori desconhecida: ",
                                          paste(setdiff(x, names(aliases)), collapse = ", "))
  unique(unname(aliases[x]))
}


# FONTE: 04_kl.R
betas_padrao <- function() {
  data.frame(a = c(1, 10, 1, .5), b = c(1, 1, 10, .5))
}

controle_kl <- function(metodo = c("MLE", "posterior"), lambda = NULL,
                         concentracao = 4, epsilon = 1e-6,
                         modo = c("beta", "fixo"), n_pares = 1000L, seed = 2701L) {
  metodo <- match.arg(metodo); modo <- match.arg(modo)
  # Argumento antigo reservado para impedir uso silencioso de configuracoes v1.2.
  if (!is.null(lambda))
    stop("A partir da v1.3 a regra KL e a de Reznik; remova lambda da chamada. Recalcule os resultados antigos.")
  if (length(concentracao) != 1 || !is.finite(concentracao) || concentracao <= 0 ||
      length(epsilon) != 1 || !is.finite(epsilon) || epsilon <= 0 || epsilon >= .5)
    stop("KL: concentracao positiva; epsilon entre 0 e 0.5 (somente regularizacao da media Beta).")
  if (length(n_pares) != 1 || !is.finite(n_pares) || n_pares < 20 || n_pares != as.integer(n_pares))
    stop("n_pares deve ser inteiro >=20.")
  if (length(seed) != 1 || !is.finite(seed) || seed < 0 || seed > .Machine$integer.max || seed != floor(seed))
    stop("seed deve ser inteiro entre 0 e .Machine$integer.max.")
  list(metodo = metodo, concentracao = concentracao,
       epsilon = epsilon, modo = modo, n_pares = n_pares, seed = seed)
}

# Reznik (2026), eq. (10): D em nats por observacao, sentido historico -> atual.
# A regra e um benchmark de risco preditivo; seu otimo NAO foi provado sob censura.
desconto_kl_reznik <- function(divergencia, n_historico, dimensao = 2L) {
  if (!is.numeric(divergencia) || !length(divergencia) || anyNA(divergencia) || any(divergencia < 0))
    stop("divergencia deve conter valores nao negativos em nats; +Inf e permitido.")
  if (length(n_historico) != 1 || !is.finite(n_historico) || n_historico < 1 || n_historico != floor(n_historico))
    stop("n_historico deve ser inteiro positivo (total de unidades, incluindo censuradas).")
  if (length(dimensao) != 1 || !is.finite(dimensao) || dimensao < 1 || dimensao != floor(dimensao))
    stop("dimensao deve ser inteiro positivo; na Weibull com forma e escala livres, d=2.")
  1/(1 + (2/dimensao)*n_historico*divergencia)
}

kl_weibull <- function(forma_p, escala_p, forma_q, escala_q) {
  if (any(!is.finite(c(forma_p, escala_p, forma_q, escala_q))) ||
      any(c(forma_p, escala_p, forma_q, escala_q) <= 0)) stop("Parametros Weibull invalidos.")
  gamma_euler <- 0.5772156649015329
  z <- forma_q * (log(escala_p) - log(escala_q)) + lgamma(1 + forma_q/forma_p)
  out <- log(forma_p/forma_q) + forma_q * log(escala_q/escala_p) +
    gamma_euler * (forma_q/forma_p - 1) - 1 + exp(pmin(z, 710))
  out[z > 710] <- Inf
  pmax(out, 0)
}

.vida_seed_local <- function(seed, fun) {
  tinha <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (tinha) antiga <- get(".Random.seed", .GlobalEnv)
  on.exit(if (tinha) assign(".Random.seed", antiga, .GlobalEnv) else
    if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv))
  set.seed(seed)
  fun()
}

.vida_calibrar_kl <- function(atual, historico, grade, limites, kl) {
  g <- grade$pontos
  if (kl$metodo == "MLE") {
    ca <- grade$mle[[1L]]
    hi <- grade$mle[[2L]]
    estimativas <- list(atual = ca, historico = hi)
    motivos <- character()
    for (base in names(estimativas)) {
      est <- estimativas[[base]]
      if (!isTRUE(est$ok)) {
        motivos <- c(motivos, paste(base, est$motivo, sep = ": "))
      } else if (est$na_borda) {
        motivos <- c(motivos, paste(base, "MLE fora ou proxima da fronteira do suporte informado.", sep = ": "))
      }
    }
    if (length(motivos))
      return(list(ok = FALSE, motivo = paste(motivos, collapse = " | "), estimativas = estimativas))
    d <- kl_weibull(hi$forma, hi$escala, ca$forma, ca$escala)
  } else {
    # Ajustes separados com a MESMA Flat da nota: uniforme em mu,log(sigma).
    # Independe do mecanismo de censura. Nao usa a power prior.
    lp <- .vida_normalizar(g$log_quad)$peso
    pa <- .vida_normalizar(log(lp) + grade$loglik_atual)$peso
    ph <- .vida_normalizar(log(lp) + grade$loglik_hist)$peso
    pares <- .vida_seed_local(kl$seed, function() list(
      a = sample.int(nrow(g), kl$n_pares, replace = TRUE, prob = pa),
      h = sample.int(nrow(g), kl$n_pares, replace = TRUE, prob = ph)))
    a <- pares$a; h <- pares$h
    d <- kl_weibull(g$forma[h], g$escala[h], g$forma[a], g$escala[a])
    estimativas <- list(n_pares = kl$n_pares, seed = kl$seed,
                        descricao = "Pares independentes de parametros das posteriores separadas Flat(mu,log sigma) truncadas; nao e KL entre preditivas.")
  }
  # n e o total historico, NAO o numero de falhas. Esta aplicacao a tempos
  # latentes ajustados com censura e uma extensao exploratoria do artigo.
  alpha_regra <- desconto_kl_reznik(d, historico$n, dimensao = 2L)
  mu_bruta <- mean(alpha_regra)
  # No modo fixo preserva exatamente os extremos 0 e 1 da regra.
  # No modo Beta aplica apenas um corte, nao uma transformacao de toda a curva.
  mu <- if (kl$modo == "beta") min(max(mu_bruta, kl$epsilon), 1 - kl$epsilon) else mu_bruta
  aa <- if (kl$modo == "beta") mu*kl$concentracao else NA_real_
  bb <- if (kl$modo == "beta") (1 - mu)*kl$concentracao else NA_real_
  list(ok = TRUE, metodo = kl$metodo, regra = "Reznik_2026_eq10",
       direcao = "historico_para_atual", objeto_KL = "distribuicoes_latentes_dos_tempos_de_vida",
       n_historico = historico$n, dimensao = 2L, divergencia = median(d),
       divergencia_media = mean(d),
       divergencia_q025 = as.numeric(quantile(d, .025)),
       divergencia_q975 = as.numeric(quantile(d, .975)),
       media_alpha_sem_regularizacao = mu_bruta, media_alpha = mu,
       regularizacao_beta_aplicada = kl$modo == "beta" && mu != mu_bruta,
       a = aa, b = bb,
       variancia_escolhida = if (kl$modo == "beta") mu*(1 - mu)/(kl$concentracao + 1) else 0,
       variabilidade_media_calibrada = if (length(d) > 1) sd(alpha_regra) else NA_real_,
       configuracao = kl, estimativas = estimativas,
       referencia = "Reznik (agosto/2026), The Optimal Discounting Parameter of the Power Prior under Predictive Log-Loss, eqs. (4) e (10).",
       escopo = "Plug-in empirico; Beta e aplicacao sob censura sao extensoes, sem garantia de otimalidade do artigo.",
       interpretacao = "Bayes empirico: dados atuais calibram o desconto e entram na verossimilhanca.")
}


# FONTE: 05_ajuste.R
.vida_ajustar_grade <- function(logprior, lc, lh, alpha = NULL, pesos_alpha = NULL) {
  if (is.null(alpha)) {
    p <- .vida_normalizar(logprior + lc)
    return(list(peso = p$peso, alpha = NULL, peso_alpha = NULL))
  }
  # Centrar L0 cancela exatamente entre numerador e C0(alpha).
  offset <- max(lh)
  hc <- lh - offset
  G <- outer(hc, alpha)
  if (any(alpha == 0)) G[, alpha == 0] <- 0
  G <- sweep(G, 1, logprior, "+")
  logc <- apply(G, 2, .vida_lse)
  G <- sweep(G, 2, logc, "-")
  G <- sweep(G, 1, lc, "+")
  log_evidencia <- apply(G, 2, .vida_lse)
  G <- sweep(G, 2, log(pesos_alpha), "+")
  m <- max(G)
  if (!is.finite(m)) stop("Integral posterior da NPP nao finita.")
  P <- exp(G - m); total <- sum(P)
  list(peso = rowSums(P)/total, alpha = alpha, peso_alpha = colSums(P)/total,
       logC0 = logc + alpha*offset, log_evidencia_alpha = log_evidencia,
       log_evidencia_extremos = c(.vida_lse(logprior + lc),
         .vida_lse(logprior + lc + hc) - .vida_lse(logprior + hc)))
}

# Mesmos nos, pesos e integrais da versao em log, compartilhando o calculo
# de L_H^alpha entre prioris-base. Para extremos numericos, usa a versao em log.
.vida_ajustar_grade_lote <- function(prioris, lc, lh, alpha, peso_alpha) {
  offset_atual <- max(lc)
  offset_hist <- max(lh)
  hist <- lh - offset_hist
  potencias <- exp(outer(hist, alpha))
  if (any(alpha == 0)) potencias[, alpha == 0] <- 1
  atual <- exp(lc - offset_atual)*prioris
  c0 <- crossprod(potencias, prioris)
  numerador <- crossprod(potencias, atual)
  if (any(!is.finite(c0) | c0 < 1e-260 | !is.finite(numerador) | numerador < 1e-260))
    return(NULL)
  hist_1 <- exp(hist)
  c1 <- crossprod(hist_1, prioris)
  n1 <- crossprod(hist_1, atual)
  if (any(!is.finite(c1) | c1 < 1e-260 | !is.finite(n1) | n1 < 1e-260))
    return(NULL)
  p_theta <- atual*(potencias %*% (peso_alpha/c0))
  p_alpha <- peso_alpha*numerador/c0
  total_theta <- colSums(p_theta)
  total_alpha <- colSums(p_alpha)
  if (any(!is.finite(total_theta) | total_theta <= 0 | !is.finite(total_alpha) | total_alpha <= 0))
    return(NULL)
  fits <- lapply(seq_len(ncol(prioris)), function(j) list(
    peso = p_theta[, j]/total_theta[j], alpha = alpha, peso_alpha = p_alpha[, j]/total_alpha[j],
    logC0 = log(c0[, j]) + alpha*offset_hist,
    log_evidencia_alpha = log(numerador[, j]) - log(c0[, j]) + offset_atual,
    log_evidencia_extremos = c(log(sum(atual[, j])), log(n1[j]) - log(c1[j])) + offset_atual))
  setNames(fits, colnames(prioris))
}

.vida_resumo_vetor <- function(x, w, nivel, quantis = NULL, ordem = NULL) {
  q <- if (is.null(quantis)) .vida_quantile(x, w, c((1 - nivel)/2, .5, 1 - (1 - nivel)/2), ordem) else quantis
  media <- sum(w*x)
  variancia <- max(0, sum(w * (x - media)^2))
  c(media = media, mediana = q[2], dp = sqrt(variancia), variancia = variancia,
    inferior = q[1], superior = q[3], largura = q[3] - q[1])
}

.vida_quantis_parametros <- function(fit, grade, nivel) {
  probs <- c((1 - nivel)/2, .5, 1 - (1 - nivel)/2)
  u <- grade$eixos$u; v <- grade$eixos$v
  pm <- matrix(fit$peso, nrow = length(u), ncol = length(v))
  list(forma = exp(.vida_quantile_continua(u, rowSums(pm)/.vida_trapezio(u), probs)),
       escala = exp(.vida_quantile_continua(v, colSums(pm)/.vida_trapezio(v), probs)))
}

.vida_malha_alpha <- function(alpha, a, b) {
  # Interpola apenas a evidencia suave, preservando a CDF Beta exata nos extremos.
  # Uniao de malhas: resolve concentracao tanto em alpha como na probabilidade Beta.
  # Uma malha somente uniforme na CDF pode perder posterior em conflito com a priori.
  base <- seq(0, 1, length.out = 4097L)
  u <- sort(unique(c(base, pbeta(base, a, b), pbeta(alpha, a, b),
                     plogis(seq(-40, 40, length.out = 401L)))))
  list(probabilidade = u, alpha = .vida_qbeta(u, a, b))
}

.vida_regra_beta <- function(n, a, b, cachear = FALSE) {
  if (cachear) {
    chave <- paste(n, sprintf("%.17g", c(a, b)), collapse = "_")
    regras <- .vida_cache$regras_beta
    anterior <- regras[[chave]]
    if (!is.null(anterior)) return(anterior)
  }
  regra <- .vida_quad_beta(n, a, b)
  regra$malha <- .vida_malha_alpha(regra$no, a, b)
  if (cachear) {
    if (length(regras) >= 32L) regras <- regras[-1L]
    regras[[chave]] <- regra
    .vida_cache$regras_beta <- regras
  }
  regra
}

.vida_quantis_alpha <- function(fit, nivel, malha = NULL) {
  probs <- c((1 - nivel)/2, .5, 1 - (1 - nivel)/2)
  if (length(fit$alpha) == 1 || !is.finite(fit$a) || !is.finite(fit$b))
    return(.vida_quantile(fit$alpha, fit$peso_alpha, probs))
  if (is.null(malha)) malha <- .vida_malha_alpha(fit$alpha, fit$a, fit$b)
  le <- approx(c(0, fit$alpha, 1),
                c(fit$log_evidencia_extremos[1], fit$log_evidencia_alpha, fit$log_evidencia_extremos[2]),
                xout = malha$alpha, rule = 2, ties = "ordered")$y
  d <- exp(le - max(le))
  uq <- .vida_quantile_continua(malha$probabilidade, d, probs)
  .vida_qbeta(uq, fit$a, fit$b)
}

.vida_quantidades <- function(g, tempos) {
  out <- list(forma = g$forma, escala = g$escala,
              mediana_vida = g$escala * log(2)^(1/g$forma),
              B1 = g$escala * (-log1p(-.01))^(1/g$forma),
              B5 = g$escala * (-log1p(-.05))^(1/g$forma),
              B10 = g$escala * (-log1p(-.10))^(1/g$forma))
  for (t in tempos) out[[paste0("R(", format(t, trim = TRUE, scientific = FALSE), ")")]] <-
    exp(-exp(pmin(g$forma * (log(t) - log(g$escala)), 710)))
  out
}

.vida_waic <- function(p, g, atual) {
  lp <- log(p)
  lppd <- pwaic <- numeric(atual$n)
  for (i in seq_len(atual$n)) {
    l <- .vida_loglik_um(g$forma, g$escala, atual$tempo[i], atual$falha[i])
    lppd[i] <- .vida_lse(lp + l)
    # Peso zero nao pode multiplicar um log-likelihood extremo ao quadrado.
    keep <- p > 0 & is.finite(l)
    pk <- p[keep]/sum(p[keep]); lk <- l[keep]
    ml <- sum(pk*lk)
    pwaic[i] <- sum(pk*(lk - ml)^2)
  }
  c(waic = -2*sum(lppd - pwaic), p_waic = sum(pwaic),
    waic_se = if (atual$n > 1) 2*sqrt(atual$n*var(lppd - pwaic)) else NA_real_)
}

# Indices das duas linhas e das duas colunas extremas da grade cartesiana.
# Um canto aparece uma vez em cada eixo, como na soma da banca.
.vida_indices_borda_banca <- function(g) {
  c(which(g$u == min(g$u) | g$u == max(g$u)),
    which(g$v == min(g$v) | g$v == max(g$v)))
}

.vida_diagnostico <- function(p, g, limites, controle) {
  u <- log(limites$forma); v <- log(limites$escala)
  fu <- controle$faixa_borda*diff(u); fv <- controle$faixa_borda*diff(v)
  edges <- c(forma_inferior = sum(p[g$u <= u[1] + fu]),
             forma_superior = sum(p[g$u >= u[2] - fu]),
             escala_inferior = sum(p[g$v <= v[1] + fv]),
             escala_superior = sum(p[g$v >= v[2] - fv]))
  borda_qualquer <- (g$u <= u[1] + fu) | (g$u >= u[2] - fu) |
                    (g$v <= v[1] + fv) | (g$v >= v[2] - fv)
  fracao_segundo_momento <- function(x) {
    contrib <- p * (x / max(x))^2
    sum(contrib[borda_qualquer]) / sum(contrib)
  }
  m2 <- c(fracao_momento2_borda_forma = fracao_segundo_momento(g$forma),
          fracao_momento2_borda_escala = fracao_segundo_momento(g$escala))
  list(massa_borda = sum(p[borda_qualquer]),
       bordas = edges, alerta = any(edges > controle$tolerancia_borda),
       momento2 = m2, alerta_momento2 = any(m2 > controle$tolerancia_borda),
       soma_pesos = sum(p), pontos_grade = length(p))
}

.vida_catalogo <- function(prioris, betas, incluir_kl, kl, incluir_pooling,
                           concentracoes_kl = numeric()) {
  k_extra <- setdiff(concentracoes_kl, kl$concentracao)
  out <- list(); i <- 0L
  for (p in prioris) {
    i <- i + 1L
    out[[i]] <- data.frame(modelo = paste0(p, "__sem_historico"), base = p,
                            desconto = "sem_historico", a = NA_real_, b = NA_real_)
    for (j in seq_len(nrow(betas))) {
      nome <- paste0("Beta(", betas$a[j], ",", betas$b[j], ")")
      i <- i + 1L
      out[[i]] <- data.frame(modelo = paste0(p, "__", nome), base = p,
                              desconto = nome, a = betas$a[j], b = betas$b[j])
    }
    if (incluir_kl) {
      i <- i + 1L
      nome <- if (kl$modo == "beta") "KL_Beta_EB" else "KL_fixo_EB"
      out[[i]] <- data.frame(modelo = paste0(p, "__", nome), base = p,
                              desconto = nome, a = NA_real_, b = NA_real_)
      for (k in k_extra) {
        nome <- paste0("KL_Beta_EB_kappa_", format(k, digits = 15L, trim = TRUE, decimal.mark = "."))
        i <- i + 1L
        out[[i]] <- data.frame(modelo = paste0(p, "__", nome), base = p,
                               desconto = nome, a = NA_real_, b = NA_real_)
      }
    }
    if (incluir_pooling) {
      i <- i + 1L
      out[[i]] <- data.frame(modelo = paste0(p, "__alpha_1"), base = p,
                              desconto = "alpha_1", a = NA_real_, b = NA_real_)
    }
  }
  catalogo <- do.call(rbind, out)
  if (length(concentracoes_kl)) {
    catalogo$concentracao_kl <- NA_real_
    catalogo$concentracao_kl[grepl("^KL_Beta_EB", catalogo$desconto)] <-
      rep(c(kl$concentracao, k_extra), times = length(prioris))
  }
  catalogo
}

# Funcao principal: mesmos modelos e resumos para dados reais e simulados.
analisar_vida <- function(atual, historico,
                          prioris = c("IJ", "CJ", "Ramos", "Flat", names(prioris_personalizadas)),
                          betas = betas_padrao(), incluir_kl = TRUE,
                          kl = controle_kl(), ramos = NULL,
                          limites = list(forma = c(.05, 20), escala = c(.01, 1e5)),
                          controle = controle_vida("rapido"),
                          tempos = c(50, 100), nivel = .95, incluir_pooling = FALSE,
                          desenho_priori = atual, calcular_waic = TRUE,
                          pasta = NULL, graficos = TRUE, verbose = TRUE,
                          opcoes_graficos = list(ordenar_por = "automatico", ordem = "crescente"),
                          concentracoes_kl = numeric(), integracao_compartilhada = TRUE,
                          guardar_ajustes = TRUE, prioris_personalizadas = list()) {
  .vida_validar_dados(atual, "atual"); .vida_validar_dados(historico, "historico")
  .vida_validar_dados(desenho_priori, "desenho_priori")
  if (incluir_kl) kl <- do.call(controle_kl, kl)
  if (length(concentracoes_kl) &&
      (!incluir_kl || kl$modo != "beta" || !is.numeric(concentracoes_kl) ||
       any(!is.finite(concentracoes_kl) | concentracoes_kl <= 0)))
    stop("concentracoes_kl exige KL Beta e concentracoes positivas e finitas.")
  if (anyDuplicated(atual$id) || anyDuplicated(historico$id))
    stop("IDs repetidos dentro da base: esta versao pressupoe uma vida por unidade independente.")
  prioris <- .vida_nomes_prioris(prioris, prioris_personalizadas)
  if (!length(prioris)) stop("Selecione pelo menos uma priori.")
  limites <- .vida_validar_limites(limites)
  if (length(nivel) != 1 || !is.finite(nivel) || nivel <= 0 || nivel >= 1) stop("nivel invalido.")
  if (any(!is.finite(tempos)) || any(tempos <= 0)) stop("tempos devem ser positivos e finitos.")
  if (is.matrix(betas)) { betas <- as.data.frame(betas); names(betas) <- c("a", "b") }
  if (!is.data.frame(betas) || !all(c("a", "b") %in% names(betas)) ||
      !is.numeric(betas$a) || !is.numeric(betas$b) || any(!is.finite(as.matrix(betas[c("a", "b")])) |
      as.matrix(betas[c("a", "b")]) <= 0)) stop("betas deve ser data.frame(a=...,b=...) com valores positivos.")
  betas <- unique(betas[c("a", "b")])
  if (verbose) message("Weibull; prioris truncadas no suporte informado; quadratura deterministica.")
  grd <- .vida_grade(atual, historico, limites, controle)
  g <- grd$pontos
  borda_banca <- .vida_indices_borda_banca(g)
  cal <- if (incluir_kl) tryCatch(.vida_calibrar_kl(atual, historico, grd, limites, kl),
    error = function(e) list(ok = FALSE, motivo = conditionMessage(e))) else
      list(ok = FALSE, motivo = "KL nao solicitada.")
  catalogo <- .vida_catalogo(prioris, betas, incluir_kl, kl, incluir_pooling, concentracoes_kl)
  pri <- lapply(prioris, function(p) tryCatch(.vida_log_prior(p, g, desenho_priori, ramos, prioris_personalizadas),
                                            error = function(e) list(erro = conditionMessage(e))))
  names(pri) <- prioris
  qs <- .vida_quantidades(g, tempos)
  ordem_qs <- lapply(qs[setdiff(names(qs), c("forma", "escala"))], .vida_ordem_quantis)
  ajustes <- list(); res <- list(); diagnosticos <- list(); rr <- 0L
  grupos <- list()
  if (integracao_compartilhada) {
    validas <- Filter(function(p) is.null(p$erro), pri)
    matriz_prioris <- do.call(cbind, lapply(validas, function(p) p$peso))
    if (length(validas)) colnames(matriz_prioris) <- names(validas)
  }
  catalogo$status <- "pendente"; catalogo$mensagem <- ""
  for (i in seq_len(nrow(catalogo))) {
    m <- catalogo[i, ]; nm <- m$modelo
    fit <- tryCatch({
      if (!is.null(pri[[m$base]]$erro)) stop(pri[[m$base]]$erro)
      logp <- pri[[m$base]]$log_peso
      aa <- bb <- NA_real_
      if (m$desconto == "sem_historico") {
        f <- .vida_ajustar_grade(logp, grd$loglik_atual, grd$loglik_hist)
      } else {
        grupo <- grupos[[m$desconto]]
        if (is.null(grupo)) {
          if (grepl("^KL", m$desconto)) {
            if (!isTRUE(cal$ok)) stop("KL indisponivel: ", cal$motivo)
            k <- if (length(concentracoes_kl)) m$concentracao_kl else kl$concentracao
            if (kl$modo == "fixo") q <- list(no = cal$media_alpha, peso = 1) else {
              aa <- cal$media_alpha*k
              bb <- (1 - cal$media_alpha)*k
              q <- .vida_regra_beta(controle$n_alpha, aa, bb)
            }
          } else if (m$desconto == "alpha_1") q <- list(no = 1, peso = 1) else {
            aa <- m$a; bb <- m$b
            q <- .vida_regra_beta(controle$n_alpha, aa, bb, cachear = TRUE)
          }
          lote <- if (integracao_compartilhada) .vida_ajustar_grade_lote(
            matriz_prioris, grd$loglik_atual, grd$loglik_hist, q$no, q$peso) else NULL
          grupo <- list(no = q$no, peso = q$peso, a = aa, b = bb, lote = lote, malha = q$malha)
          grupos[[m$desconto]] <- grupo
        }
        f <- grupo$lote[[m$base]]
        if (is.null(f)) f <- .vida_ajustar_grade(logp, grd$loglik_atual, grd$loglik_hist,
                                               grupo$no, grupo$peso)
        aa <- grupo$a
        bb <- grupo$b
      }
      f$a <- aa; f$b <- bb
      f
    }, error = function(e) e)
    if (inherits(fit, "error")) {
      catalogo$status[i] <- "nao_ajustado"; catalogo$mensagem[i] <- conditionMessage(fit)
      next
    }
    resumo_modelo <- tryCatch({
      qparam <- .vida_quantis_parametros(fit, grd, nivel)
      estatisticas <- lapply(names(qs), function(p)
        .vida_resumo_vetor(qs[[p]], fit$peso, nivel, qparam[[p]], ordem_qs[[p]]))
      parametros <- names(qs)
      if (!is.null(fit$alpha)) {
        parametros <- c(parametros, "alpha")
        estatisticas[[length(parametros)]] <- .vida_resumo_vetor(fit$alpha, fit$peso_alpha, nivel,
          .vida_quantis_alpha(fit, nivel, grupos[[m$desconto]]$malha))
      }
      tabela <- do.call(rbind, estatisticas)
      if (any(!is.finite(tabela))) stop("Resumo posterior nao finito.")
      data.frame(modelo = nm, base = m$base, desconto = m$desconto,
                 parametro = parametros, tabela, nivel = nivel,
                 suporte = "truncado", stringsAsFactors = FALSE)
    }, error = identity)
    if (inherits(resumo_modelo, "error")) {
      catalogo$status[i] <- "nao_ajustado"
      catalogo$mensagem[i] <- conditionMessage(resumo_modelo)
      next
    }
    catalogo$status[i] <- "ok"
    dg <- .vida_diagnostico(fit$peso, g, limites, controle)
    if (dg$alerta) catalogo$mensagem[i] <- "Massa posterior perto do limite; examine sensibilidade ao suporte."
    if (guardar_ajustes) ajustes[[nm]] <- fit
    rr <- rr + 1L
    res[[rr]] <- resumo_modelo
    waic <- c(waic = NA_real_, p_waic = NA_real_, waic_se = NA_real_)
    status_waic <- "nao_solicitado"
    if (calcular_waic) {
      if (grepl("^KL", m$desconto)) status_waic <- "KL_requer_validacao_com_recalibracao" else
      if (atual$tipo == "II") status_waic <- "tipo_II_requer_validacao_do_experimento" else {
        waic <- .vida_waic(fit$peso, g, atual)
        status_waic <- "aproximacao_WAIC_dados_atuais"
      }
    }
    diagnosticos[[nm]] <- data.frame(modelo = nm, base = m$base, desconto = m$desconto,
                                      massa_borda = dg$massa_borda, alerta_borda = dg$alerta,
                                      massa_borda_linhas_banca = sum(fit$peso[borda_banca]),
                                      soma_pesos = dg$soma_pesos, pontos_grade = dg$pontos_grade,
                                      as.list(dg$bordas), as.list(dg$momento2),
                                      alerta_momento2 = dg$alerta_momento2,
                                      as.list(waic), status_waic = status_waic)
    if (verbose) message("  ", nm)
  }
  falhas <- catalogo[catalogo$status != "ok", ]
  if (nrow(falhas) && verbose) message(nrow(falhas), " modelo(s) nao ajustado(s); consulte $modelos e suas mensagens.")
  out <- structure(list(modelos = catalogo, resumo = if (length(res)) do.call(rbind, res) else data.frame(),
                         diagnosticos = if (length(diagnosticos)) do.call(rbind, diagnosticos) else data.frame(),
                         ajustes = ajustes, grade = grd, calibracao_kl = cal,
                         dados = list(atual = atual, historico = historico),
                         configuracao = list(prioris = prioris, betas = betas, incluir_kl = incluir_kl,
                           kl = kl, ramos = ramos, prioris_personalizadas = prioris_personalizadas,
                           limites = limites, controle = controle,
                           tempos = tempos, nivel = nivel, incluir_pooling = incluir_pooling,
                           desenho_priori = desenho_priori, calcular_waic = calcular_waic,
                           opcoes_graficos = opcoes_graficos, concentracoes_kl = concentracoes_kl,
                           integracao_compartilhada = integracao_compartilhada,
                           guardar_ajustes = guardar_ajustes),
                         metodo = "Quadratura nos log-parametros e Gauss-Jacobi para alpha; bases proprias truncadas.",
                         versao = "1.3.0"), class = "ajuste_vida")
  if (!is.null(pasta)) salvar_resultados_vida(out, pasta, graficos = graficos)
  out
}

print.ajuste_vida <- function(x, ...) {
  cat("Weibull: ", sum(x$modelos$status == "ok"), "/", nrow(x$modelos), " modelos ajustados.\n", sep = "")
  cat(x$metodo, "\n")
  cat("Limites forma:", x$configuracao$limites$forma, "; escala:", x$configuracao$limites$escala, "\n")
  if (nrow(x$resumo)) print(x$resumo[x$resumo$parametro %in% c("forma", "escala", "alpha"),
                                    c("modelo", "parametro", "mediana", "inferior", "superior")], row.names = FALSE)
  if (any(x$modelos$status != "ok")) {
    cat("\nModelos pendentes:\n")
    print(x$modelos[x$modelos$status != "ok", c("modelo", "mensagem")], row.names = FALSE)
  }
  invisible(x)
}

# Predicao de novas unidades: score censurado, sem tratar censura como falha.
avaliar_vida <- function(ajuste, novos_dados) {
  .vida_validar_dados(novos_dados, "novos_dados")
  g <- ajuste$grade$pontos; out <- list()
  for (nm in names(ajuste$ajustes)) {
    lp <- log(ajuste$ajustes[[nm]]$peso)
    vals <- vapply(seq_len(novos_dados$n), function(i) .vida_lse(lp +
       .vida_loglik_um(g$forma, g$escala, novos_dados$tempo[i], novos_dados$falha[i])), numeric(1))
    out[[nm]] <- data.frame(modelo = nm, observacao = seq_along(vals), log_score = vals)
  }
  if (!length(out)) return(list(por_observacao = data.frame(), resumo = data.frame()))
  obs <- do.call(rbind, out)
  agg <- aggregate(log_score ~ modelo, obs, sum)
  names(agg)[2] <- "log_score_total"
  agg$log_score_medio <- agg$log_score_total/novos_dados$n
  list(por_observacao = obs, resumo = agg)
}

# LOO com REAJUSTE e recalibracao KL; custo maior, opcional.
validar_vida <- function(ajuste, max_observacoes = Inf, pasta = NULL, verbose = TRUE) {
  atual <- ajuste$dados$atual; hist <- ajuste$dados$historico
  if (atual$tipo == "II") stop("LOO por unidade nao implementado para o desenho tipo II; valide experimentos completos.")
  if (anyDuplicated(atual$id)) stop("IDs repetidos: defina validacao por equipamento/cluster antes de usar LOO.")
  n <- atual$n
  if (n < 4) stop("LOO requer pelo menos quatro observacoes nesta implementacao.")
  if (length(max_observacoes) != 1 || is.na(max_observacoes) || max_observacoes < 1)
    stop("max_observacoes deve ser positivo.")
  inds <- seq_len(min(n, max_observacoes))
  obs <- list(); statuses <- list(); calibracoes <- list()
  for (i in inds) {
    if (verbose) message("LOO: ", i, "/", n)
    args <- c(list(atual = .vida_retira(atual, i), historico = hist), ajuste$configuracao)
    args$calcular_waic <- FALSE; args$verbose <- FALSE
    f <- do.call(analisar_vida, args)
    calibracoes[[as.character(i)]] <- f$calibracao_kl
    held <- dados_vida(atual$tempo[i], atual$falha[i])
    sc <- avaliar_vida(f, held)$por_observacao
    if (nrow(sc)) { sc$observacao <- i; obs[[length(obs) + 1L]] <- sc }
    sts <- f$modelos[, c("modelo", "status", "mensagem")]; sts$observacao <- i
    statuses[[length(statuses) + 1L]] <- sts
  }
  ob <- if (length(obs)) do.call(rbind, obs) else data.frame()
  todos <- names(ajuste$ajustes)
  summ <- lapply(todos, function(m) {
    z <- if (nrow(ob)) ob$log_score[ob$modelo == m] else numeric()
    completo <- length(z) == n && length(inds) == n
    data.frame(modelo = m, n_validado = length(z), n_esperado = n,
      elpd_loo = if (completo) sum(z) else NA_real_,
      soma_parcial = if (length(z)) sum(z) else NA_real_,
      se = if (completo) sqrt(n*var(z)) else NA_real_,
      status = if (completo) "completo" else "parcial_ou_falha")
  })
  result <- list(resumo = if (length(summ)) do.call(rbind, summ) else data.frame(),
                 por_observacao = ob, status_folds = do.call(rbind, statuses), calibracoes_kl = calibracoes)
  if (!is.null(pasta)) {
    dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
    write.csv(result$resumo, file.path(pasta, "loo_resumo.csv"), row.names = FALSE)
    write.csv(result$por_observacao, file.path(pasta, "loo_observacoes.csv"), row.names = FALSE)
    write.csv(result$status_folds, file.path(pasta, "loo_status.csv"), row.names = FALSE)
    saveRDS(result, file.path(pasta, "loo_completo.rds"), compress = "gzip")
  }
  result
}


# FONTE: 06_simulacao.R
cenarios_padrao <- function() {
  expand.grid(n_atual = 30L, n_hist = 50L, forma_atual = 1.5,
              escala_atual = 100, fator_forma_hist = 1,
              fator_escala_hist = c(1, 1.5), censura_atual = .3,
              censura_hist = .3, tipo = c("I", "II"),
              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}

# B pequeno por padrao. Cada replica gera UM par de bases, usado por TODOS os modelos.
simular_estudo <- function(B = 3L, cenarios = cenarios_padrao(), seed = 20261019L,
                            prioris = c("IJ", "CJ", "Ramos", "Flat", names(prioris_personalizadas)),
                            betas = betas_padrao(), incluir_kl = TRUE, kl = controle_kl(),
                            ramos = NULL,
                            limites = list(forma = c(.05, 20), escala = c(.01, 1e5)),
                            controle = controle_vida("rapido"), tempos = c(50, 100),
                            nivel = .95, incluir_pooling = FALSE,
                            pasta = NULL, graficos = TRUE, guardar_ajustes = FALSE,
                            verbose = TRUE,
                            opcoes_graficos = list(ordenar_por = "automatico", ordem = "crescente"),
                            n_workers = 1L, tamanho_lote = NULL,
                            salvar_a_cada = 10L, retomar = TRUE, checkpoint = NULL,
                            prioris_personalizadas = list()) {
  if (length(B) != 1 || !is.finite(B) || B < 1 || B != as.integer(B)) stop("B deve ser inteiro positivo.")
  necessarias <- names(cenarios_padrao())
  if (!is.data.frame(cenarios) || !nrow(cenarios) || !all(necessarias %in% names(cenarios)))
    stop("cenarios deve ser data.frame com colunas: ", paste(necessarias, collapse = ", "))
  .vida_controle_paralelo(n_workers, tamanho_lote)
  # Resolve argumentos antes de serializar o trabalho: o worker nao tem o
  # ambiente do console do usuario (por exemplo, um objeto chamado cfg).
  invisible(list(prioris, betas, incluir_kl, kl, ramos, prioris_personalizadas, limites, controle,
                 tempos, nivel, incluir_pooling, guardar_ajustes, opcoes_graficos))
  checkpoint <- .vida_checkpoint_controle(checkpoint,pasta,salvar_a_cada,retomar)
  sementes <- .vida_seed_local(seed, function()
    sample.int(.Machine$integer.max, nrow(cenarios)*B, replace = FALSE))
  tarefa <- function(ic) {
    s <- as.integer((ic - 1L) %/% B + 1L); b <- as.integer((ic - 1L) %% B + 1L)
    .vida_seed_local(sementes[ic], function() {
      c <- cenarios[s, ]
      atual <- simular_dados_vida(c$n_atual, c$forma_atual, c$escala_atual,
                                  c$tipo, c$censura_atual, nome = "atual")
      hist <- simular_dados_vida(c$n_hist, c$forma_atual*c$fator_forma_hist,
                                 c$escala_atual*c$fator_escala_hist,
                                 c$tipo, c$censura_hist, nome = "historico")
      base <- list(cenario = s, replica = b, seed = sementes[ic], atual = atual, historico = hist)
      fit <- tryCatch(analisar_vida(atual, hist, prioris, betas, incluir_kl, kl, ramos,
                                     limites, controle, tempos, nivel, incluir_pooling,
                                     calcular_waic = FALSE, verbose = FALSE,
                                     opcoes_graficos = opcoes_graficos,
                                     prioris_personalizadas = prioris_personalizadas), error = function(e) e)
      if (inherits(fit, "error")) {
        st <- .vida_catalogo(.vida_nomes_prioris(prioris, prioris_personalizadas), betas, incluir_kl, kl, incluir_pooling)
        st$status <- "erro_replica"; st$mensagem <- conditionMessage(fit)
        st$cenario <- s; st$replica <- b
        return(list(base = base, status = st))
      }
      st <- fit$modelos; st$cenario <- s; st$replica <- b
      dg <- fit$diagnosticos
      if (nrow(dg)) { dg$cenario <- s; dg$replica <- b }
      z <- fit$resumo
      if (nrow(z)) {
        verdade <- .vida_quantidades(data.frame(forma = c$forma_atual, escala = c$escala_atual), tempos)
        z$verdade <- vapply(z$parametro, function(p) if (p == "alpha") NA_real_ else verdade[[p]], numeric(1))
        z$cenario <- s; z$replica <- b; z$seed_dados <- sementes[ic]
        z$erro <- z$mediana - z$verdade
        z$cobriu <- ifelse(is.na(z$verdade), NA, z$inferior <= z$verdade & z$superior >= z$verdade)
      }
      list(base = base, status = st, diagnosticos = dg, tab = z,
        calibracao = list(cenario = s, replica = b, calibracao = fit$calibracao_kl),
        ajuste = if (guardar_ajustes) fit else NULL)
    })
  }
  assinatura <- if(is.null(checkpoint)) NULL else .vida_checkpoint_assinatura("modelos_originais",list(
    B=as.integer(B),cenarios=cenarios,seed=as.integer(seed),prioris=prioris,betas=betas,
    incluir_kl=incluir_kl,kl=kl,ramos=ramos,prioris_personalizadas=prioris_personalizadas,
    limites=limites,controle=controle,
    tempos=tempos,nivel=nivel,incluir_pooling=incluir_pooling,guardar_ajustes=guardar_ajustes))
  jobs <- .vida_mapear(seq_along(sementes), tarefa, n_workers, tamanho_lote, verbose, "Modelos originais",
    checkpoint=checkpoint,assinatura=assinatura,retomar=retomar,salvar_a_cada=salvar_a_cada)
  retomada <- attr(jobs,"retomada")
  tab <- lapply(jobs, function(x) x$tab)
  status <- lapply(jobs, function(x) x$status)
  bases <- lapply(jobs, function(x) x$base)
  diagnosticos <- lapply(jobs, function(x) x$diagnosticos)
  diagnosticos <- Filter(function(x) is.data.frame(x) && nrow(x), diagnosticos)
  info_kl <- lapply(jobs, function(x) x$calibracao)
  ajustes <- if (guardar_ajustes) setNames(lapply(jobs, function(x) x$ajuste),
    vapply(bases, function(x) paste(x$cenario, x$replica, sep = "_"), character(1))) else list()
  ajustes <- Filter(Negate(is.null), ajustes)
  rm(jobs)
  tab <- Filter(function(x) is.data.frame(x) && nrow(x) > 0, tab)
  reps <- if (length(tab)) do.call(rbind, tab) else data.frame()
  sts <- do.call(rbind, status)
  resumo <- list()
  if (nrow(reps)) {
    keys <- unique(reps[, c("cenario", "modelo", "base", "desconto", "parametro")])
    chave <- paste(reps$cenario, reps$modelo, reps$parametro, sep="\r")
    grupos <- split(seq_len(nrow(reps)), factor(chave, levels=unique(chave)))
    for (i in seq_len(nrow(keys))) {
      k <- keys[i, ]
      z <- reps[grupos[[i]], , drop=FALSE]
      truth <- !is.na(z$verdade)
      nv <- sum(truth); cp <- if (nv) mean(z$cobriu[truth]) else NA_real_
      cp_intervalo <- if (nv) binom.test(sum(z$cobriu[truth]), nv)$conf.int else c(NA_real_, NA_real_)
      resumo[[i]] <- cbind(k, data.frame(B_solicitado = B, B_ajustado = nrow(z),
        estimativa_media = mean(z$mediana), vies = if (nv) mean(z$erro[truth]) else NA_real_,
        rmse = if (nv) sqrt(mean(z$erro[truth]^2)) else NA_real_, cobertura = cp,
        mcse_cobertura = if (nv) sqrt(cp*(1 - cp)/nv) else NA_real_,
        cobertura_ic_binomial_inf = cp_intervalo[1], cobertura_ic_binomial_sup = cp_intervalo[2],
        largura_media = mean(z$largura), dp_posterior_medio = mean(z$dp),
        estimador = "mediana_posterior", resumo_condicional_a_ajustes_validos = nrow(z) < B))
    }
  }
  # Taxas de falha nunca desaparecem do denominador do estudo.
  falhas <- aggregate(I(status != "ok") ~ cenario + modelo + base + desconto, sts, sum)
  names(falhas)[ncol(falhas)] <- "B_nao_ajustado"
  falhas$B_solicitado <- B
  falhas$taxa_nao_ajustado <- falhas$B_nao_ajustado/B
  out <- structure(list(cenarios = cenarios, replicas = reps,
    resumo = if (length(resumo)) do.call(rbind, resumo) else data.frame(),
    modelos_replicas = sts, falhas = falhas,
    diagnosticos = if (length(diagnosticos)) do.call(rbind, diagnosticos) else data.frame(),
    calibracoes_kl = info_kl, bases = bases, ajustes = ajustes, retomada = retomada,
    configuracao = list(B = B, seed = seed, prioris = prioris, betas = betas,
      incluir_kl = incluir_kl, kl = kl, ramos = ramos, prioris_personalizadas = prioris_personalizadas,
      limites = limites,
      controle = controle, tempos = tempos, nivel = nivel, opcoes_graficos = opcoes_graficos,
      n_workers = n_workers, tamanho_lote = tamanho_lote,
      salvar_a_cada = salvar_a_cada, retomar = retomar, checkpoint = checkpoint),
    aviso = "Estudo piloto: poucas replicas nao permitem estimar cobertura com precisao."),
    class = "simulacao_vida")
  if (!is.null(pasta)) salvar_resultados_vida(out, pasta, graficos)
  out
}

print.simulacao_vida <- function(x, ...) {
  cat("Piloto Weibull:", nrow(x$cenarios), "cenarios x", x$configuracao$B, "replicas.\n")
  cat(x$aviso, "\n")
  if (nrow(x$resumo)) print(x$resumo[x$resumo$parametro %in% c("forma", "escala"),
      c("cenario", "modelo", "parametro", "B_ajustado", "vies", "rmse", "cobertura", "largura_media")], row.names = FALSE)
  invisible(x)
}

# Refina apenas a quadratura; NAO muda a priori nem seus limites.
verificar_grade <- function(ajuste, controle_fino = controle_vida("fino"), pasta = NULL) {
  args <- c(list(atual = ajuste$dados$atual, historico = ajuste$dados$historico), ajuste$configuracao)
  args$controle <- controle_fino; args$verbose <- FALSE
  novo <- do.call(analisar_vida, args)
  a <- ajuste$resumo[, c("modelo", "parametro", "mediana", "inferior", "superior")]
  b <- novo$resumo[, c("modelo", "parametro", "mediana", "inferior", "superior")]
  tab <- merge(a, b, by = c("modelo", "parametro"), suffixes = c("_original", "_fina"))
  for (p in c("mediana", "inferior", "superior")) {
    x <- tab[[paste0(p, "_original")]]; y <- tab[[paste0(p, "_fina")]]
    tab[[paste0("dif_rel_", p)]] <- abs(x - y)/pmax(abs(y), 1e-8)
  }
  if (!is.null(pasta)) {
    dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
    write.csv(tab, file.path(pasta, "verificacao_grade.csv"), row.names = FALSE)
  }
  list(comparacao = tab, ajuste_fino = novo)
}

# Altera o SUPORTE da priori: isto e sensibilidade de modelo, nao refinamento numerico.
verificar_suporte <- function(ajuste, novos_limites, pasta = NULL) {
  args <- c(list(atual = ajuste$dados$atual, historico = ajuste$dados$historico), ajuste$configuracao)
  args$limites <- .vida_validar_limites(novos_limites); args$verbose <- FALSE
  novo <- do.call(analisar_vida, args)
  cols <- c("modelo", "parametro", "mediana", "inferior", "superior")
  tab <- merge(ajuste$resumo[, cols], novo$resumo[, cols], by = c("modelo", "parametro"),
               suffixes = c("_original", "_novo_suporte"))
  for (p in c("mediana", "inferior", "superior")) {
    x <- tab[[paste0(p, "_original")]]; y <- tab[[paste0(p, "_novo_suporte")]]
    tab[[paste0("dif_rel_", p)]] <- abs(x - y)/pmax(abs(y), 1e-8)
  }
  if (!is.null(pasta)) {
    dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
    write.csv(tab, file.path(pasta, "sensibilidade_suporte.csv"), row.names = FALSE)
  }
  list(comparacao = tab, ajuste_novo_suporte = novo,
       aviso = "Os limites definem a priori; este procedimento compara dois modelos distintos.")
}


# FONTE: 07_saida.R
.vida_csv <- function(x, path) write.csv(x, path, row.names = FALSE, fileEncoding = "UTF-8", na = "")

salvar_resultados_vida <- function(resultado, pasta, graficos = TRUE, opcoes_graficos = NULL) {
  dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
  if (inherits(resultado, "ajuste_vida")) {
    .vida_csv(resultado$resumo, file.path(pasta, "resumo_estimativas.csv"))
    .vida_csv(resultado$modelos, file.path(pasta, "modelos_status.csv"))
    .vida_csv(resultado$diagnosticos, file.path(pasta, "diagnosticos.csv"))
    for (fonte in c("atual", "historico")) {
      d <- resultado$dados[[fonte]]
      df <- data.frame(id = d$id, tempo = d$tempo, falha = d$falha)
      if (!is.null(d$limite)) df$limite <- d$limite
      .vida_csv(df, file.path(pasta, paste0("dados_", fonte, ".csv")))
    }
    capture.output(str(resultado$calibracao_kl), file = file.path(pasta, "calibracao_KL.txt"))
    saveRDS(resultado, file.path(pasta, "ajuste_completo.rds"), compress = "gzip")
  } else if (inherits(resultado, "simulacao_vida")) {
    .vida_csv(resultado$cenarios, file.path(pasta, "cenarios.csv"))
    .vida_csv(resultado$replicas, file.path(pasta, "resultados_por_replica.csv"))
    .vida_csv(resultado$resumo, file.path(pasta, "resumo_simulacao.csv"))
    .vida_csv(resultado$modelos_replicas, file.path(pasta, "modelos_status.csv"))
    .vida_csv(resultado$falhas, file.path(pasta, "taxas_nao_ajustado.csv"))
    .vida_csv(resultado$diagnosticos, file.path(pasta, "diagnosticos.csv"))
    saveRDS(resultado, file.path(pasta, "simulacao_completa.rds"), compress = "gzip")
  } else stop("Objeto deve ser ajuste_vida ou simulacao_vida.")
  capture.output(resultado$configuracao, file = file.path(pasta, "configuracao.txt"))
  writeLines(c("Modelo: Weibull (forma k, escala eta).",
    "Prioris-base proprias TRUNCADAS no retangulo declarado na configuracao.",
    "KL_Beta_EB e KL_fixo_EB sao procedimentos empirico-Bayesianos.",
    "KL v1.3: historico -> atual; regra de Reznik d/(2*N0*KL+d), com d=2 e N0 total historico.",
    "Beta calibrada e uso sob censura sao extensoes exploratorias; o artigo nao garante otimalidade nesses casos.",
    "Intervalos: credibilidade de caudas iguais, condicionais ao suporte.",
    "NA/linhas ausentes em estimativas: consulte obrigatoriamente modelos_status.csv.",
    "Media e DP existem aqui por causa do suporte limitado; nao sao prova de momentos finitos da priori impropria original.",
    "Reavalie limites e refine a grade antes de usar em conclusoes da dissertacao."),
    file.path(pasta, "LEIA_ANTES_DE_INTERPRETAR.txt"))
  capture.output(sessionInfo(), file = file.path(pasta, "sessionInfo.txt"))
  if (is.null(opcoes_graficos)) opcoes_graficos <- resultado$configuracao$opcoes_graficos
  if (is.null(opcoes_graficos)) opcoes_graficos <- list()
  if (graficos) do.call(graficos_vida, c(list(resultado = resultado, pasta = file.path(pasta, "graficos")),
                                       opcoes_graficos))
  invisible(normalizePath(pasta))
}

.vida_png <- function(path, expr, width = 1500, height = 1100) {
  png(path, width = width, height = height, res = 140)
  on.exit(dev.off(), add = TRUE)
  force(expr)
}

.vida_km <- function(d) {
  ts <- sort(unique(d$tempo[d$falha == 1])); s <- 1; y <- 1
  for (t in ts) {
    s <- s*(1 - sum(d$tempo == t & d$falha == 1)/sum(d$tempo >= t))
    y <- c(y, s)
  }
  list(x = c(0, ts), y = y)
}

.vida_ordenar_grafico <- function(d, ordenar_por = "automatico", ordem = "crescente",
                                  contexto = "real", metrica_padrao = "largura") {
  ordem <- match.arg(ordem, c("crescente", "decrescente", "original"))
  if (length(ordenar_por) != 1 || is.na(ordenar_por) || !nzchar(ordenar_por))
    stop("ordenar_por deve ser uma metrica, 'automatico' ou 'original'.")
  criterio <- ordenar_por
  if (criterio == "automatico") criterio <- metrica_padrao
  aliases <- if (contexto == "simulacao") c(largura = "largura_media", tamanho_ic = "largura_media",
                                            dp = "dp_posterior_medio") else
    c(largura_media = "largura", tamanho_ic = "largura", dp_posterior_medio = "dp")
  if (criterio %in% names(aliases)) criterio <- unname(aliases[criterio])
  if (criterio == "original" || ordem == "original") {
    criterio <- "original"; valores <- rep(NA_real_, nrow(d))
  } else {
    if (!criterio %in% names(d)) stop("Metrica '", criterio, "' indisponivel. Opcoes: ",
                                      paste(names(d)[vapply(d, is.numeric, logical(1))], collapse = ", "), ", modelo, original.")
    valores <- d[[criterio]]
    if (is.numeric(valores)) {
      indice <- order(if (ordem == "decrescente") -valores else valores, d$modelo, na.last = TRUE)
    } else if (criterio == "modelo") indice <- order(as.character(valores), decreasing = ordem == "decrescente") else
      stop("A metrica deve ser numerica, ou 'modelo'.")
    d <- d[indice, , drop = FALSE]; valores <- valores[indice]
  }
  rownames(d) <- NULL
  d$posicao <- seq_len(nrow(d))
  d$criterio_ordenacao <- criterio
  d$direcao_ordenacao <- if (criterio == "original") "original" else ordem
  d$valor_ordenacao <- valores
  d
}

graficos_vida <- function(resultado, pasta = "graficos", ordenar_por = "automatico",
                           ordem = c("crescente", "decrescente", "original"),
                           metricas_simulacao = c("rmse", "largura_media"), parametros = NULL) {
  ordem <- match.arg(ordem)
  dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
  rankings <- list()
  if (inherits(resultado, "simulacao_vida")) {
    tab <- resultado$resumo
    if (!nrow(tab)) return(invisible(NULL))
    if (is.null(parametros)) parametros <- c("forma", "escala")
    tab$vies_absoluto <- abs(tab$vies)
    tab$erro_cobertura <- abs(tab$cobertura - resultado$configuracao$nivel)
    if (!length(metricas_simulacao) || any(!metricas_simulacao %in% names(tab)))
      stop("metricas_simulacao deve conter colunas numericas do resumo, como rmse, largura_media ou cobertura.")
    if (any(!vapply(tab[metricas_simulacao], is.numeric, logical(1)))) stop("Metricas de simulacao devem ser numericas.")
    for (s in sort(unique(tab$cenario))) for (p in parametros) {
      d <- tab[tab$cenario == s & tab$parametro == p, ]
      if (!nrow(d)) next
      paineis <- lapply(metricas_simulacao, function(metrica) {
        z <- .vida_ordenar_grafico(d, ordenar_por, ordem, "simulacao", metrica)
        nome <- paste0("cenario_", s, "_", gsub("[^A-Za-z0-9_]", "_", p), "_", metrica)
        rankings[[nome]] <<- z
        .vida_csv(z, file.path(pasta, paste0("ranking_", nome, ".csv")))
        z
      })
      .vida_png(file.path(pasta, paste0("cenario_", s, "_", p, ".png")), {
        par(mfrow = c(1, length(metricas_simulacao)), mar = c(5, 13, 5, 2))
        cols <- c(IJ = "#2563EB", CJ = "#059669", Ramos = "#9333EA", Flat = "#D97706")
        for (j in seq_along(metricas_simulacao)) {
          metrica <- metricas_simulacao[j]
          z <- paineis[[j]]
          # barplot desenha de baixo para cima; a primeira posicao do ranking deve ficar NO TOPO.
          z <- z[rev(seq_len(nrow(z))), , drop = FALSE]
          valores <- z[[metrica]]; finitos <- valores[is.finite(valores)]
          if (!length(finitos)) {
            plot.new(); title(main = paste(metrica, "-", p)); text(.5, .5, "Sem valores disponiveis")
          } else {
            lim <- range(c(0, finitos)); if (diff(lim) == 0) lim <- c(0, 1)
            lim <- lim + c(if (lim[1] < 0) -.08*diff(lim) else 0, .08*diff(lim))
            titulo <- switch(metrica, rmse = "RMSE da mediana", largura_media = "Largura media do ICr",
                             dp_posterior_medio = "DP posterior medio", cobertura = "Cobertura",
                             vies_absoluto = "Vies absoluto", erro_cobertura = "Distancia da cobertura nominal", metrica)
            barplot(valores, names.arg = z$modelo, horiz = TRUE, las = 1, xlim = lim,
                    col = cols[z$base], main = paste(titulo, "-", p), xlab = metrica, cex.names = .65)
            mtext(paste(z$direcao_ordenacao[1], "por", z$criterio_ordenacao[1], "(de cima para baixo)"),
                  side = 3, line = .3, cex = .65)
          }
        }
        mtext(paste("Cenario", s, "| piloto com B =", resultado$configuracao$B), outer = TRUE, line = -1.5)
      }, width = max(900, 850*length(metricas_simulacao)), height = max(1000, 55*nrow(d)))
    }
    return(invisible(list(pasta = normalizePath(pasta), rankings = rankings)))
  }
  if (!inherits(resultado, "ajuste_vida")) stop("Objeto desconhecido.")
  tab <- resultado$resumo
  if (!nrow(tab)) return(invisible(NULL))
  cols <- c(IJ = "#2563EB", CJ = "#059669", Ramos = "#9333EA", Flat = "#D97706")
  if (is.null(parametros)) parametros <- unique(tab$parametro)
  for (p in parametros) {
    d <- tab[tab$parametro == p, , drop = FALSE]
    if (!nrow(d)) next
    d <- .vida_ordenar_grafico(d, ordenar_por, ordem, "real", "largura")
    y <- rev(seq_len(nrow(d)))
    arq <- gsub("[^A-Za-z0-9_]", "_", p)
    rankings[[paste0("intervalos_", arq)]] <- d
    .vida_csv(d, file.path(pasta, paste0("ranking_intervalos_", arq, ".csv")))
    .vida_png(file.path(pasta, paste0("intervalos_", arq, ".png")), {
      par(mar = c(6, 15, 4, 2))
      plot(d$mediana, y, xlim = range(c(d$inferior, d$superior)), yaxt = "n", pch = 19,
           col = cols[d$base], xlab = p, ylab = "", main = paste("Mediana e ICr", 100*resultado$configuracao$nivel, "%"))
      segments(d$inferior, y, d$superior, y, col = cols[d$base], lwd = 2)
      axis(2, at = y, labels = d$modelo, las = 1, cex.axis = .7)
      mtext(paste(d$direcao_ordenacao[1], "por", d$criterio_ordenacao[1], "(de cima para baixo)"),
            side = 3, line = .3, cex = .75)
      grid(nx = NA, ny = 0)
      mtext("Weibull | prioris truncadas | limites em configuracao.txt", side = 1, line = 4.6, cex = .7)
    }, height = max(850, 45*nrow(d)))
  }
  # Curvas por priori-base para evitar sobrepor 24 modelos em um unico painel.
  g <- resultado$grade$pontos
  ts <- seq(0, max(c(resultado$dados$atual$tempo, resultado$dados$historico$tempo))*1.2, length.out = 101)
  for (base in unique(resultado$modelos$base)) {
    ms <- resultado$modelos$modelo[resultado$modelos$base == base & resultado$modelos$status == "ok"]
    if (!length(ms)) next
    .vida_png(file.path(pasta, paste0("sobrevivencia_", base, ".png")), {
      par(mar = c(5, 5, 4, 2))
      plot(range(ts), c(0, 1), type = "n", xlab = "Tempo", ylab = "S(t)",
           main = paste("Sobrevivencia posterior -", base))
      pal <- grDevices::hcl.colors(length(ms), "Dark 3")
      for (j in seq_along(ms)) {
        w <- resultado$ajustes[[ms[j]]]$peso
        sy <- vapply(ts, function(t) if (t == 0) 1 else sum(w *
          exp(-exp(pmin(g$forma * (log(t) - log(g$escala)), 710)))), numeric(1))
        lines(ts, sy, col = pal[j], lwd = 2)
      }
      km <- .vida_km(resultado$dados$atual); lines(km$x, km$y, type = "s", lwd = 2, lty = 2)
      legend("topright", legend = c(sub(paste0(base, "__"), "", ms, fixed = TRUE), "KM atual"),
             col = c(pal, "black"), lty = c(rep(1, length(ms)), 2), lwd = 2, cex = .75, bty = "n")
      grid()
    })
  }
  .vida_png(file.path(pasta, "historico_vs_atual.png"), {
    plot(c(0, max(ts)), c(0, 1), type = "n", xlab = "Tempo", ylab = "Sobrevivencia",
         main = "Dados observados: historico e atual")
    a <- .vida_km(resultado$dados$atual); h <- .vida_km(resultado$dados$historico)
    lines(a$x, a$y, type = "s", col = "#2563EB", lwd = 2)
    lines(h$x, h$y, type = "s", col = "#D97706", lwd = 2)
    legend("topright", c("Atual", "Historico"), col = c("#2563EB", "#D97706"), lwd = 2, bty = "n")
    grid()
  })
  invisible(list(pasta = normalizePath(pasta), rankings = rankings))
}


# FONTE: 08_sensibilidade_beta.R
# Extensao separada para o projeto v1.3. Nao altera nenhuma priori-base.
# rho = Var(alpha)/[m(1-m)] = 1/(kappa+1); a=m*kappa, b=(1-m)*kappa.

.sens_ligar <- function(xs) {
  xs <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, xs)
  if (length(xs)) do.call(rbind, xs) else data.frame()
}

.sens_plano <- function(media, rhos, variancias, concentracoes, indice_referencia) {
  if (sum(c(!is.null(rhos), !is.null(variancias), !is.null(concentracoes))) != 1L)
    stop("Escolha apenas rhos, variancias OU concentracoes; use rhos=NULL nas duas ultimas opcoes.")
  x <- if (!is.null(rhos)) rhos else if (!is.null(variancias)) variancias else concentracoes
  if (!is.numeric(x) || !length(x) || any(!is.finite(x)) || any(x <= 0) || anyDuplicated(x))
    stop("Dispersoes devem ser numericas, positivas, finitas, distintas e nao vazias.")
  vmax <- media * (1 - media)
  rho <- if (!is.null(rhos)) x else if (!is.null(variancias)) x/vmax else 1/(x + 1)
  if (any(rho <= 0 | rho >= 1))
    stop("Exige 0 < variancia < m*(1-m), ou 0 < rho < 1, ou concentracao > 0.")
  k <- if (!is.null(concentracoes)) x else 1/rho - 1
  if (is.null(indice_referencia)) indice_referencia <- which.min(abs(log(k/4)))
  if (length(indice_referencia) != 1 || !is.finite(indice_referencia) ||
      indice_referencia != floor(indice_referencia) || indice_referencia < 1 || indice_referencia > length(k))
    stop("indice_referencia deve apontar para uma das dispersoes informadas.")
  data.frame(id = sprintf("V%02d", seq_along(k)), rho = rho, concentracao = k,
             media_priori = media, variancia_priori = vmax*rho, dp_priori = sqrt(vmax*rho),
             a = media*k, b = (1 - media)*k,
             referencia = seq_along(k) == indice_referencia)
}

# config aceita os mesmos argumentos de analisar_vida(), exceto dados e saida.
# A calibracao KL e executada uma vez por par de bases, independentemente de rho.
sensibilidade_beta <- function(atual, historico,
    rhos = c(.01, .05, .10, .20, .50), variancias = NULL, concentracoes = NULL,
    indice_referencia = NULL, config = list(),
    pasta = NULL, graficos = TRUE, ordenar_por = "largura", ordem = "crescente",
    guardar_ajuste = TRUE, verbose = TRUE) {
  if (!is.list(config) || (length(config) && (is.null(names(config)) || any(!nzchar(names(config))) || anyDuplicated(names(config)))))
    stop("config deve ser uma lista com nomes unicos.")
  permitidos <- setdiff(names(formals(analisar_vida)), c("atual", "historico", "pasta", "graficos", "verbose"))
  if (length(setdiff(names(config), permitidos))) stop("Argumentos desconhecidos em config: ", paste(setdiff(names(config), permitidos), collapse = ", "))
  ordem <- match.arg(ordem, c("crescente", "decrescente", "original"))
  kl <- if (is.null(config$kl)) controle_kl() else do.call(controle_kl, config$kl)
  kl$modo <- "beta"
  args <- config
  args$atual <- atual; args$historico <- historico
  args$kl <- kl; args$betas <- data.frame(a = numeric(), b = numeric())
  args$incluir_kl <- TRUE; args$incluir_pooling <- FALSE
  args$calcular_waic <- FALSE; args$verbose <- FALSE; args$graficos <- FALSE
  if (verbose) message("Calibrando a media por KL historico -> atual (uma vez).")
  .vida_validar_dados(atual, "atual"); .vida_validar_dados(historico, "historico")
  lim <- .vida_validar_limites(if (is.null(config$limites)) list(forma=c(.05,20), escala=c(.01,1e5)) else config$limites)
  ctl <- if (is.null(config$controle)) controle_vida("rapido") else config$controle
  # A calibracao precisa da grade, nao dos ajustes posteriores auxiliares.
  grd <- .vida_grade(atual, historico, lim, ctl)
  cal <- .vida_calibrar_kl(atual, historico, grd, lim, kl)
  rm(grd)
  if (!isTRUE(cal$ok)) stop("Nao foi possivel calibrar KL: ", cal$motivo)
  plano <- .sens_plano(cal$media_alpha, rhos, variancias, concentracoes, indice_referencia)
  # Usa o mesmo motor NPP e a mesma grade do projeto para todas as Betas.
  # Somente os hiperparametros Beta mudam; nao se reestima a media.
  args$incluir_kl <- FALSE; args$betas <- plano[c("a", "b")]
  if (verbose) message("Ajustando ", nrow(plano), " dispersoes por priori-base; m = ", signif(cal$media_alpha, 5))
  fit <- do.call(analisar_vida, args)
  catalogo <- fit$modelos
  catalogo$id <- NA_character_
  for (i in seq_len(nrow(plano))) {
    j <- which(catalogo$desconto != "sem_historico" &
                 catalogo$a == plano$a[i] & catalogo$b == plano$b[i])
    catalogo$id[j] <- plano$id[i]
  }
  if (anyNA(catalogo$id[catalogo$desconto != "sem_historico"])) stop("Falha ao identificar as Betas no catalogo.")
  mapa <- data.frame(antigo = catalogo$modelo,
                     novo = ifelse(is.na(catalogo$id), catalogo$modelo,
                                   paste0(catalogo$base, "__", catalogo$id)), id = catalogo$id)
  if (anyDuplicated(mapa$antigo) || anyDuplicated(mapa$novo))
    stop("Dispersoes muito proximas geram nomes numericamente indistinguiveis; separe os valores.")
  for (campo in c("modelos", "resumo", "diagnosticos")) {
    z <- fit[[campo]]
    if (nrow(z)) z$modelo <- mapa$novo[match(z$modelo, mapa$antigo)]
    fit[[campo]] <- z
  }
  names(fit$ajustes) <- mapa$novo[match(names(fit$ajustes), mapa$antigo)]
  catalogo$modelo <- mapa$novo
  tab <- fit$resumo
  if (nrow(tab)) {
    tab$id <- mapa$id[match(tab$modelo, mapa$novo)]
    pp <- match(tab$id, plano$id)
    for (nm in setdiff(names(plano), "id")) tab[[nm]] <- plano[[nm]][pp]
    refid <- plano$id[plano$referencia]
    ref <- tab[!is.na(tab$id) & tab$id == refid, ]
    chave <- paste(tab$base, tab$parametro, sep = "::")
    ir <- match(chave, paste(ref$base, ref$parametro, sep = "::"))
    tab$delta_mediana <- tab$mediana - ref$mediana[ir]
    tab$delta_largura <- tab$largura - ref$largura[ir]
    den <- ref$largura[ir]
    tab$mudanca_largura_pct <- ifelse(den > 0, 100*tab$delta_largura/den, NA_real_)
    # Diferenca em unidades do DP posterior de referencia, valida inclusive em escalas diferentes.
    dpref <- ref$dp[ir]
    tab$delta_mediana_em_dp <- ifelse(dpref > 0, tab$delta_mediana/dpref, NA_real_)
    tab$tipo <- ifelse(is.na(tab$id), "sem_historico", "KL_Beta_EB_sensibilidade")
  }
  dg <- fit$diagnosticos
  if (nrow(dg)) dg$id <- mapa$id[match(dg$modelo, mapa$novo)]
  # A configuracao interna usa Betas numericas: NAO usar validar_vida(fit) para EB.
  # Validacao preditiva exigiria recalibrar m e as Betas em cada fold.
  fit$configuracao$opcoes_graficos <- list(ordenar_por = ordenar_por, ordem = ordem)
  out <- structure(list(plano = plano, resumo = tab, modelos = catalogo,
    diagnosticos = dg, calibracao_kl = cal,
    dados = list(atual = atual, historico = historico),
    ajuste = if (guardar_ajuste) fit else NULL,
    configuracao = list(rhos = rhos, variancias = variancias, concentracoes = concentracoes,
      indice_referencia = which(plano$referencia), config = config,
      ordenar_por = ordenar_por, ordem = ordem),
    aviso = "Calibracao empirico-Bayesiana. Variar dispersao nao propaga toda a incerteza da KL; intervalo menor nao garante melhor inferencia."),
    class = "sensibilidade_beta_vida")
  if (!is.null(pasta)) salvar_sensibilidade_beta(out, pasta, graficos)
  out
}

# Estudo pareado: um unico par de bases por replica e cenario, usado por todas as dispersoes.
simular_sensibilidade_beta <- function(B = 3L, cenarios = cenarios_padrao(), seed = 20261019L,
    rhos = c(.01, .05, .10, .20, .50), variancias = NULL, concentracoes = NULL,
    indice_referencia = NULL, config = list(), pasta = NULL, graficos = TRUE,
    ordenar_por = "automatico", ordem = "crescente", verbose = TRUE,
    n_workers = 1L, tamanho_lote = NULL,
    salvar_a_cada = 10L, retomar = TRUE, checkpoint = NULL) {
  if (length(B) != 1 || !is.finite(B) || B < 1 || B != floor(B)) stop("B deve ser inteiro positivo.")
  if (!is.data.frame(cenarios) || !nrow(cenarios) || !all(names(cenarios_padrao()) %in% names(cenarios)))
    stop("Use as colunas de cenarios_padrao().")
  if (sum(c(!is.null(rhos), !is.null(variancias), !is.null(concentracoes))) != 1L)
    stop("Escolha apenas uma parametrizacao da dispersao.")
  # Erros de configuracao sao fatais; falhas de ajuste de uma replica ficam no status.
  if (!is.null(variancias) && (!is.numeric(variancias) || !length(variancias) ||
      any(!is.finite(variancias)) || any(variancias <= 0) || anyDuplicated(variancias)))
    stop("variancias deve conter valores positivos, finitos e distintos.")
  .sens_plano(.5, if (!is.null(variancias)) seq_along(variancias)/(length(variancias) + 1) else rhos,
              NULL, concentracoes, indice_referencia)
  ordem <- match.arg(ordem, c("crescente", "decrescente", "original"))
  sementes <- .vida_seed_local(seed, function() sample.int(.Machine$integer.max, nrow(cenarios)*B))
  .vida_controle_paralelo(n_workers, tamanho_lote)
  invisible(list(config, rhos, variancias, concentracoes, indice_referencia))
  checkpoint <- .vida_checkpoint_controle(checkpoint,pasta,salvar_a_cada,retomar)
  tarefa <- function(ic) {
    s <- as.integer((ic - 1L) %/% B + 1L); b <- as.integer((ic - 1L) %% B + 1L); cs <- cenarios[s, ]
    rp <- plano <- diag <- cal <- NULL
    par <- .vida_seed_local(sementes[ic], function() list(
      atual = simular_dados_vida(cs$n_atual, cs$forma_atual, cs$escala_atual, cs$tipo, cs$censura_atual),
      historico = simular_dados_vida(cs$n_hist, cs$forma_atual*cs$fator_forma_hist,
        cs$escala_atual*cs$fator_escala_hist, cs$tipo, cs$censura_hist)))
    base <- c(list(cenario = s, replica = b, seed = sementes[ic]), par)
    f <- tryCatch(sensibilidade_beta(par$atual, par$historico, rhos, variancias, concentracoes,
      indice_referencia, config, graficos = FALSE, guardar_ajuste = FALSE, verbose = FALSE), error = function(e) e)
    if (inherits(f, "error")) {
      np <- length(if (!is.null(rhos)) rhos else if (!is.null(variancias)) variancias else concentracoes)
      pp <- config$prioris
      if (is.null(pp)) pp <- c("IJ", "CJ", "Ramos", "Flat", names(config$prioris_personalizadas))
      pp <- .vida_nomes_prioris(pp, config$prioris_personalizadas)
      st <- expand.grid(base = pp, id = c(NA_character_, sprintf("V%02d", seq_len(np))), stringsAsFactors = FALSE)
      st$modelo <- ifelse(is.na(st$id), paste0(st$base, "__sem_historico"), paste0(st$base, "__", st$id))
      st$status <- "erro_replica"; st$mensagem <- conditionMessage(f)
    } else {
      st <- f$modelos[c("base", "id", "modelo", "status", "mensagem")]
      z <- f$resumo
      if (nrow(z)) {
        truth <- .vida_quantidades(data.frame(forma = cs$forma_atual, escala = cs$escala_atual),
          if (is.null(config$tempos)) c(50, 100) else config$tempos)
        z$verdade <- vapply(z$parametro, function(p) if (p == "alpha") NA_real_ else truth[[p]], numeric(1))
        z$erro <- z$mediana - z$verdade
        z$cobriu <- ifelse(is.na(z$verdade), NA, z$inferior <= z$verdade & z$superior >= z$verdade)
        z$cenario <- s; z$replica <- b; z$seed_dados <- sementes[ic]; rp <- z
      }
      pl <- f$plano; pl$cenario <- s; pl$replica <- b; plano <- pl
      dg <- f$diagnosticos
      if (nrow(dg)) { dg$cenario <- s; dg$replica <- b; diag <- dg }
      cal <- list(cenario = s, replica = b, calibracao = f$calibracao_kl)
    }
    st$cenario <- s; st$replica <- b
    list(base=base, status=st, replica=rp, plano=plano, diagnostico=diag, calibracao=cal)
  }
  config_assinatura <- config
  config_assinatura[c("opcoes_graficos","betas","incluir_kl","incluir_pooling","calcular_waic")] <- NULL
  assinatura <- if(is.null(checkpoint)) NULL else .vida_checkpoint_assinatura("sensibilidade_rho",list(
    B=as.integer(B),cenarios=cenarios,seed=as.integer(seed),rhos=rhos,variancias=variancias,
    concentracoes=concentracoes,indice_referencia=indice_referencia,config=config_assinatura))
  jobs <- .vida_mapear(seq_along(sementes), tarefa, n_workers, tamanho_lote, verbose, "Sensibilidade rho",
    checkpoint=checkpoint,assinatura=assinatura,retomar=retomar,salvar_a_cada=salvar_a_cada)
  retomada <- attr(jobs,"retomada")
  reps <- lapply(jobs, function(x) x$replica)
  planos <- lapply(jobs, function(x) x$plano)
  statuses <- lapply(jobs, function(x) x$status)
  diags <- lapply(jobs, function(x) x$diagnostico)
  bases <- lapply(jobs, function(x) x$base)
  cals <- lapply(jobs, function(x) x$calibracao)
  rm(jobs)
  rr <- .sens_ligar(reps); sts <- .sens_ligar(statuses); sm <- list()
  if (nrow(rr)) {
    grupos <- split(rr, interaction(rr$cenario, rr$modelo, rr$parametro, drop = TRUE))
    sm <- lapply(grupos, function(z) {
      nv <- sum(!is.na(z$verdade)); cp <- if (nv) mean(z$cobriu) else NA_real_
      ci <- if (nv) binom.test(sum(z$cobriu), nv)$conf.int else c(NA_real_, NA_real_)
      data.frame(cenario = z$cenario[1], modelo = z$modelo[1], base = z$base[1], id = z$id[1],
        parametro = z$parametro[1], B_solicitado = B, B_ajustado = nrow(z),
        estimativa_media = mean(z$mediana), largura_media = mean(z$largura),
        dp_posterior_medio = mean(z$dp), vies = if (nv) mean(z$erro) else NA_real_,
        rmse = if (nv) sqrt(mean(z$erro^2)) else NA_real_, cobertura = cp,
        cobertura_ic_inf = ci[1], cobertura_ic_sup = ci[2],
        delta_mediana_medio = mean(z$delta_mediana), delta_largura_medio = mean(z$delta_largura),
        parcial = nrow(z) < B)
    })
  }
  ff <- aggregate(I(status != "ok") ~ cenario + modelo + base, sts, sum)
  names(ff)[ncol(ff)] <- "B_nao_ajustado"; ff$B_solicitado <- B
  ff$taxa_nao_ajustado <- ff$B_nao_ajustado/B
  out <- structure(list(resumo = .sens_ligar(sm), replicas = rr, modelos = sts,
    plano = .sens_ligar(planos), diagnosticos = .sens_ligar(diags), falhas = ff,
    cenarios = cenarios, bases = bases, calibracoes_kl = cals, retomada = retomada,
    configuracao = list(B = B, seed = seed, rhos = rhos, variancias = variancias,
      concentracoes = concentracoes, config = config, ordenar_por = ordenar_por, ordem = ordem,
      n_workers = n_workers, tamanho_lote = tamanho_lote,
      salvar_a_cada=salvar_a_cada,retomar=retomar,checkpoint=checkpoint),
    aviso = "Piloto pareado: B pequeno nao permite avaliar cobertura com precisao. Alpha nao tem verdade simulada."),
    class = "simulacao_sensibilidade_beta")
  if (!is.null(pasta)) salvar_sensibilidade_beta(out, pasta, graficos)
  out
}

salvar_sensibilidade_beta <- function(resultado, pasta, graficos = TRUE) {
  dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
  for (nm in c("resumo", "plano", "modelos", "diagnosticos", "replicas", "falhas", "cenarios"))
    if (is.data.frame(resultado[[nm]])) .vida_csv(resultado[[nm]], file.path(pasta, paste0(nm, ".csv")))
  saveRDS(resultado, file.path(pasta, "sensibilidade_completa.rds"), compress = "gzip")
  capture.output(resultado$configuracao, file = file.path(pasta, "configuracao.txt"))
  if (!is.null(resultado$calibracao_kl)) capture.output(resultado$calibracao_kl, file = file.path(pasta, "calibracao_KL.txt"))
  capture.output(sessionInfo(), file = file.path(pasta, "sessionInfo.txt"))
  writeLines(c(resultado$aviso,
    "rho=Var(alpha)/[m(1-m)]; concentracao=1/rho-1. rho maior significa maior variancia.",
    "A media e constante entre dispersoes dentro de cada base/replica, mas recalibrada entre replicas.",
    "V01, V02 etc. identificam a ORDEM dos valores informados; veja plano.csv para seus valores.",
    "Sem historico e uma referencia adicional; nao recebe distribuicao para alpha.",
    "Consulte modelos.csv e diagnosticos.csv, inclusive quando houver estimativas ausentes.",
    "Mantem prioris truncadas e limites do projeto; examine massa de borda e refinamento numerico.",
    "Esta analise nao escolhe automaticamente uma variancia otima.",
    "Nao use validar_vida() no ajuste interno: as Betas sao numericas, mas calibradas com os dados.",
    "Validacao EB exige recalibrar todo o procedimento em cada fold."), file.path(pasta, "LEIA_ME.txt"))
  if (graficos) graficos_sensibilidade_beta(resultado, file.path(pasta, "graficos"))
  invisible(normalizePath(pasta))
}

graficos_sensibilidade_beta <- function(resultado, pasta = "graficos_sensibilidade",
    ordenar_por = resultado$configuracao$ordenar_por, ordem = resultado$configuracao$ordem,
    metricas_simulacao = c("rmse", "largura_media", "cobertura")) {
  dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
  tab <- resultado$resumo
  if (!nrow(tab)) return(invisible(NULL))
  sim <- inherits(resultado, "simulacao_sensibilidade_beta")
  if (!sim) {
    # Rank e intervalos; reutiliza a ordenacao e o motor de graficos do projeto.
    tmp <- resultado$ajuste
    if (is.null(tmp)) stop("Para graficos de dados reais use guardar_ajuste=TRUE.")
    tmp$resumo <- tab
    graficos_vida(tmp, pasta, ordenar_por = ordenar_por, ordem = ordem)
    pl <- resultado$plano; pal <- grDevices::hcl.colors(nrow(pl), "Dark 3")
    .vida_png(file.path(pasta, "dispersao_priori_e_posterior_alpha.png"), {
      par(mfrow = c(1, 2), mar = c(5, 5, 4, 1))
      u <- seq(.001, .999, length.out = 501)
      q <- vapply(seq_len(nrow(pl)), function(i) .vida_qbeta(u, pl$a[i], pl$b[i]), numeric(length(u)))
      matplot(u, q, type = "l", lty = 1, col = pal, lwd = 2, ylim = c(0, 1),
        xlab = "Probabilidade acumulada", ylab = "Quantil de alpha", main = "Prioris: media comum, dispersoes diferentes")
      abline(h = pl$media_priori[1], lty = 3, col = "gray50")
      legend("topleft", paste0(pl$id, ": rho=", signif(pl$rho, 3)), col = pal, lty = 1, cex = .8, bty = "n")
      z <- tab[tab$parametro == "alpha", ]; bs <- unique(z$base)
      plot(range(pl$rho), c(0, 1), type = "n", xlab = "rho (variancia relativa a priori)",
        ylab = "Media posterior de alpha", main = "Efeito sobre o emprestimo")
      cb <- c(IJ = "#2563EB", CJ = "#059669", Ramos = "#9333EA", Flat = "#D97706")[bs]
      for (j in seq_along(bs)) {
        d <- z[z$base == bs[j], ]; d <- d[order(d$rho), ]
        lines(d$rho, d$media, type = "b", pch = j, col = cb[j], lwd = 2)
      }
      abline(h = pl$media_priori[1], lty = 3, col = "gray50")
      legend("topright", bs, col = cb, lty = 1, pch = seq_along(bs), bty = "n", cex = .8)
    }, width = 1700, height = 850)
    # Posterior CDF discreta da quadratura: evita densidades falsas nos extremos.
    for (bs in unique(tab$base)) .vida_png(file.path(pasta, paste0("cdf_posterior_alpha_", bs, ".png")), {
      par(mar = c(5, 5, 4, 1))
      plot(c(0, 1), c(0, 1), type = "n", xlab = "alpha", ylab = "Probabilidade acumulada",
        main = paste("CDF posterior de alpha -", bs))
      for (i in seq_len(nrow(pl))) {
        f <- tmp$ajustes[[paste0(bs, "__", pl$id[i])]]
        if (!is.null(f)) lines(c(0, f$alpha, 1), c(0, cumsum(f$peso_alpha), 1), type = "s", col = pal[i], lwd = 2)
      }
      legend("bottomright", paste0(pl$id, ": rho=", signif(pl$rho, 3)), col = pal, lty = 1, cex = .8, bty = "n")
    }, width = 1000, height = 850)
    for (p in unique(tab$parametro)) .vida_png(file.path(pasta,
      paste0("efeito_rho_", gsub("[^A-Za-z0-9_]", "_", p), ".png")), {
      par(mfrow = c(1, 2), mar = c(5, 5, 4, 1))
      z <- tab[tab$parametro == p & !is.na(tab$id), ]; bs <- unique(z$base)
      cb <- c(IJ = "#2563EB", CJ = "#059669", Ramos = "#9333EA", Flat = "#D97706")[bs]
      for (met in c("mediana", "largura")) {
        plot(range(pl$rho), range(z[[met]], finite = TRUE), type = "n",
          xlab = "rho (variancia relativa a priori)", ylab = met,
          main = paste(p, "-", met))
        for (j in seq_along(bs)) {
          d <- z[z$base == bs[j], ]; d <- d[order(d$rho), ]
          lines(d$rho, d[[met]], type = "b", pch = j, col = cb[j], lwd = 2)
        }
        abline(v = pl$rho[pl$referencia], lty = 3, col = "gray50")
        legend("topleft", bs, col = cb, lty = 1, pch = seq_along(bs), bty = "n", cex = .8)
      }
    }, width = 1700, height = 850)
  } else {
    tmp <- structure(list(resumo = tab, configuracao = list(B = resultado$configuracao$B,
      nivel = if (is.null(resultado$configuracao$config$nivel)) .95 else resultado$configuracao$config$nivel)), class = "simulacao_vida")
    graficos_vida(tmp, pasta, ordenar_por, ordem, metricas_simulacao,
      parametros = unique(tab$parametro))
  }
  invisible(normalizePath(pasta))
}


# FONTE: 09_estudo_completo.R
# Organizacao do estudo; nao modifica o nucleo estatistico da versao 1.3.
montar_cenarios_estudo <- function(
    perfis = data.frame(perfil = 1:6,
      fator_escala_hist = c(1, 1.5, .5, 1, 1, 1.5),
      fator_forma_hist = c(1, 1, 1, 1.5, .5, 1.5)),
    n_atual = 30L, n_hist = 50L, forma_atual = 1.5, escala_atual = 100,
    censura_atual = .30, censura_hist = .30, tipo = "I") {
  if (!is.data.frame(perfis) || !nrow(perfis) ||
      !all(c("perfil", "fator_escala_hist", "fator_forma_hist") %in% names(perfis)) ||
      anyNA(perfis$perfil) || anyDuplicated(perfis$perfil)) stop("Informe perfis com identificadores unicos e os dois fatores.")
  positivos <- function(x) is.numeric(x) && length(x) > 0 && all(is.finite(x) & x > 0)
  for (nm in c("fator_escala_hist", "fator_forma_hist"))
    if (!positivos(perfis[[nm]])) stop("Fatores dos perfis devem ser positivos e finitos.")
  for (x in list(n_atual, n_hist))
    if (!positivos(x) || any(x < 2 | x != floor(x))) stop("Tamanhos amostrais devem ser inteiros >=2.")
  if (!positivos(forma_atual) || !positivos(escala_atual)) stop("Forma e escala atuais devem ser positivas.")
  for (x in list(censura_atual, censura_hist))
    if (!is.numeric(x) || !length(x) || any(!is.finite(x)) || any(x < 0 | x >= 1)) stop("Proporcoes de censura devem estar em [0,1).")
  if (!length(tipo) || anyNA(tipo) || any(!tipo %in% c("I", "II", "completa"))) stop("tipo: I, II ou completa.")
  desenho <- expand.grid(n_atual = n_atual, n_hist = n_hist,
    forma_atual = forma_atual, escala_atual = escala_atual,
    censura_atual = censura_atual, censura_hist = censura_hist, tipo = tipo,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  ind <- expand.grid(p = seq_len(nrow(perfis)), d = seq_len(nrow(desenho)))
  out <- cbind(desenho[ind$d, , drop = FALSE], perfis[ind$p, , drop = FALSE])
  rownames(out) <- NULL
  out$cenario <- seq_len(nrow(out))
  # As colunas extras documentam a verdade historica, sem alterar o simulador.
  out$forma_historico <- out$forma_atual*out$fator_forma_hist
  out$escala_historico <- out$escala_atual*out$fator_escala_hist
  out
}

.estudo_unir_colunas <- function(a, b) {
  if (!nrow(a)) return(b)
  if (!nrow(b)) return(a)
  cols <- union(names(a), names(b))
  for (nm in setdiff(cols, names(a))) a[[nm]] <- NA
  for (nm in setdiff(cols, names(b))) b[[nm]] <- NA
  rbind(a[cols], b[cols])
}

.estudo_juntar <- function(original, sensibilidade, campo, config) {
  a <- original[[campo]]; b <- sensibilidade[[campo]]
  # No simulador original, a tabela por replica chama-se replicas nas duas rotas.
  if (is.null(a)) a <- data.frame()
  if (is.null(b)) b <- data.frame()
  if (nrow(a)) a$origem_analise <- "original"
  if (nrow(b)) b$origem_analise <- "sensibilidade_rho"
  kl <- if (is.null(config$kl)) controle_kl() else do.call(controle_kl, config$kl)
  tem_kl <- is.null(config$incluir_kl) || isTRUE(config$incluir_kl)
  if (nrow(b) && tem_kl && kl$modo == "beta" && nrow(sensibilidade$plano)) {
    pl <- sensibilidade$plano
    ids <- unique(pl$id[abs(pl$concentracao - kl$concentracao) < 1e-12*pmax(1, kl$concentracao)])
    if (length(ids)) {
      # O mesmo estimador nao aparece duas vezes: kappa padrao e rho equivalente.
      for (id in ids) b$modelo[endsWith(b$modelo, paste0("__", id))] <-
        sub(paste0("__", id, "$"), "__KL_Beta_EB", b$modelo[endsWith(b$modelo, paste0("__", id))])
    }
  }
  # Prefere a linha de sensibilidade, que inclui os metadados rho/a/b/referencia.
  tab <- .estudo_unir_colunas(b, a)
  keys <- intersect(c("cenario", "replica", "modelo", "parametro"), names(tab))
  if (length(keys) && nrow(tab)) tab <- tab[!duplicated(tab[keys]), , drop = FALSE]
  rownames(tab) <- NULL
  tab
}

.estudo_conferir_pares <- function(original, sensibilidade) {
  aa <- original$bases; bb <- sensibilidade$bases
  if (length(aa) != length(bb)) stop("As duas analises nao geraram o mesmo numero de pares.")
  tab <- lapply(seq_along(aa), function(i) {
    campos <- c("tempo", "falha", "tipo", "limite", "id", "n", "r")
    iguais <- all(vapply(c("atual", "historico"), function(nm)
      identical(aa[[i]][[nm]][campos], bb[[i]][[nm]][campos]), logical(1)))
    data.frame(cenario = aa[[i]]$cenario, replica = aa[[i]]$replica,
      seed_dados = aa[[i]]$seed, dados_identicos = iguais)
  })
  tab <- do.call(rbind, tab)
  if (!all(tab$dados_identicos)) stop("Falha de pareamento: as comparacoes usam dados diferentes.")
  tab
}

# Uma chamada executa as duas frentes, com as mesmas configuracoes estatisticas.
rodar_estudo_completo <- function(cenarios, B = 1000L, seed = 20261019L,
    rhos = c(.01, .05, .10, .20, .50),
    executar = c("dados", "simulacao"), atual = NULL, historico = NULL,
    config = list(), pasta = "resultados/estudo_completo",
    dados_sinteticos = FALSE, graficos = TRUE, ordenar_por = "automatico",
    ordem = "crescente", indice_referencia = NULL, verbose = TRUE,
    n_workers = 1L, tamanho_lote = NULL, salvar_a_cada = 10L, retomar = TRUE) {
  .vida_controle_paralelo(n_workers, tamanho_lote)
  .vida_checkpoint_controle(NULL,NULL,salvar_a_cada,retomar)
  if (!length(executar) || any(!executar %in% c("dados", "simulacao"))) stop("executar: dados e/ou simulacao.")
  if (anyDuplicated(executar)) stop("Nao repita modos em executar.")
  if (length(B) != 1 || !is.finite(B) || B < 1 || B != floor(B)) stop("B deve ser inteiro positivo.")
  .sens_plano(.5, rhos, NULL, NULL, indice_referencia)
  ordem <- match.arg(ordem, c("crescente", "decrescente", "original"))
  if ("dados" %in% executar) {
    .vida_validar_dados(atual, "atual"); .vida_validar_dados(historico, "historico")
  }
  if ("simulacao" %in% executar && (!is.data.frame(cenarios) || !nrow(cenarios) ||
      !all(names(cenarios_padrao()) %in% names(cenarios)))) stop("Informe cenarios validos.")
  if (is.data.frame(cenarios) && nrow(cenarios)) {
    ids <- seq_len(nrow(cenarios))
    if ("cenario" %in% names(cenarios) && !identical(as.integer(cenarios$cenario), ids))
      cenarios$cenario_informado <- cenarios$cenario
    cenarios$cenario <- ids
    rownames(cenarios) <- NULL
  }
  if (!is.list(config)) stop("config deve ser lista.")
  permitidos <- setdiff(names(formals(analisar_vida)), c("atual", "historico", "pasta", "graficos", "verbose"))
  if (length(setdiff(names(config), permitidos))) stop("Argumentos desconhecidos em config.")
  if ("simulacao" %in% executar && !is.null(config$desenho_priori))
    stop("Na simulacao completa, retire config$desenho_priori: as prioris usam o desenho de cada replica.")
  config$opcoes_graficos <- list(ordenar_por = ordenar_por, ordem = ordem)
  dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
  capture.output(list(B = B, seed = seed, rhos = rhos, executar = executar,
    dados_sinteticos = dados_sinteticos, configuracao = config,
    n_workers = n_workers, tamanho_lote = tamanho_lote,
    salvar_a_cada=salvar_a_cada,retomar=retomar), file = file.path(pasta, "configuracao_estudo.txt"))
  if (is.data.frame(cenarios)) .vida_csv(cenarios, file.path(pasta, "cenarios_planejados.csv"))
  final <- list()
  for (modo in executar) {
    dest <- file.path(pasta, if (modo == "dados" && dados_sinteticos) "dados_SINTETICOS" else modo)
    if (verbose) message("Estudo completo: ", modo)
    if (modo == "dados") {
      orig <- do.call(analisar_vida, c(list(atual = atual, historico = historico,
        pasta = file.path(dest, "modelos_originais"), graficos = graficos, verbose = verbose), config))
      sens <- sensibilidade_beta(atual, historico, rhos = rhos,
        indice_referencia = indice_referencia, config = config,
        pasta = file.path(dest, "sensibilidade_rho"), graficos = graficos,
        ordenar_por = ordenar_por, ordem = ordem, verbose = verbose)
    } else {
      simconfig <- config[intersect(names(config), names(formals(simular_estudo)))]
      orig <- do.call(simular_estudo, c(list(B = B, cenarios = cenarios, seed = seed,
        pasta = file.path(dest, "modelos_originais"), graficos = graficos, verbose = verbose,
        n_workers = n_workers, tamanho_lote = tamanho_lote,
        salvar_a_cada=salvar_a_cada,retomar=retomar), simconfig))
      sens <- simular_sensibilidade_beta(B = B, cenarios = cenarios, seed = seed,
        rhos = rhos, indice_referencia = indice_referencia, config = config,
        pasta = file.path(dest, "sensibilidade_rho"), graficos = graficos,
        ordenar_por = ordenar_por, ordem = ordem, verbose = verbose,
        n_workers = n_workers, tamanho_lote = tamanho_lote,
        salvar_a_cada=salvar_a_cada,retomar=retomar)
      pares <- .estudo_conferir_pares(orig, sens)
      .vida_csv(pares, file.path(dest, "pareamento_das_bases.csv"))
      .vida_csv(.estudo_juntar(orig, sens, "replicas", config), file.path(dest, "replicas_conjuntas.csv"))
    }
    resumo <- .estudo_juntar(orig, sens, "resumo", config)
    .vida_csv(resumo, file.path(dest, "resumo_conjunto.csv"))
    dg <- .estudo_juntar(orig, sens, "diagnosticos", config)
    .vida_csv(dg, file.path(dest, "diagnosticos_conjuntos.csv"))
    if (graficos && nrow(resumo)) {
      # Um unico ranking de modelos originais e sensibilidades, sem repetir sem-historico/KL equivalente.
      unido <- orig; unido$resumo <- resumo
      if (modo == "dados") {
        unido$modelos <- .estudo_juntar(orig, sens, "modelos", config)
        mapa <- unique(resumo[c("modelo", "base", "id")])
        mapa <- mapa[!is.na(mapa$id), , drop = FALSE]
        for (i in seq_len(nrow(mapa))) {
          fit <- sens$ajuste$ajustes[[paste0(mapa$base[i], "__", mapa$id[i])]]
          if (!is.null(fit)) unido$ajustes[[mapa$modelo[i]]] <- fit
        }
      }
      graficos_vida(unido, file.path(dest, "graficos_conjuntos"), ordenar_por, ordem)
    }
    writeLines(c("Modelos originais e sensibilidade de rho usam as mesmas configuracoes e bases.",
      "Sem-historico e KL com concentracao igual a padrao aparecem uma vez no resumo conjunto.",
      "O plano rho e os resultados separados preservam todos os rotulos V01, V02 etc.",
      "Consulte os status e as taxas de falha das duas analises, inclusive para linhas ausentes do resumo.",
      if (modo == "dados" && dados_sinteticos) "ATENCAO: os dados desta execucao sao SINTETICOS." else "",
      "Comparacoes preditivas da calibracao EB exigem recalibracao em cada fold; tamanho de intervalo nao basta para escolher o melhor modelo."),
      file.path(dest, "LEIA_ME.txt"))
    final[[modo]] <- list(pasta = normalizePath(dest), n_linhas_resumo = nrow(resumo))
    rm(orig, sens)
    invisible(gc())
  }
  saveRDS(final, file.path(pasta, "indice_resultados.rds"))
  invisible(final)
}


# FONTE: 10_paralelo.R
# PSOCK: processos separados, inclusive no Windows; sem pacotes externos.
.vida_controle_paralelo <- function(n_workers = 1L, tamanho_lote = NULL) {
  if (length(n_workers) != 1 || !is.numeric(n_workers) || !is.finite(n_workers) ||
      n_workers < 1 || n_workers != floor(n_workers)) stop("n_workers deve ser inteiro positivo; 1 usa execucao sequencial.")
  if (is.null(tamanho_lote)) tamanho_lote <- max(8L, 4L*n_workers)
  if (length(tamanho_lote) != 1 || !is.numeric(tamanho_lote) || !is.finite(tamanho_lote) ||
      tamanho_lote < 1 || tamanho_lote != floor(tamanho_lote)) stop("tamanho_lote deve ser inteiro positivo ou NULL.")
  list(n_workers = as.integer(n_workers), tamanho_lote = as.integer(tamanho_lote))
}

.vida_mapear <- function(indices, fun, n_workers = 1L, tamanho_lote = NULL,
                         verbose = TRUE, rotulo = "Simulacao", checkpoint = NULL,
                         assinatura = NULL, retomar = TRUE, salvar_a_cada = 10L) {
  ctl <- .vida_controle_paralelo(n_workers, tamanho_lote)
  if(identical(checkpoint,FALSE)) checkpoint <- NULL
  inicio <- proc.time()[[3]]
  out <- vector("list",length(indices)); presente <- rep(FALSE,length(indices)); cp <- NULL
  if(!is.null(checkpoint)) {
    if(is.null(assinatura)) stop("Checkpoint requer assinatura do estudo.")
    .vida_checkpoint_controle(checkpoint,NULL,salvar_a_cada,retomar)
    cp <- .vida_checkpoint_iniciar(checkpoint,assinatura,indices,retomar)
    salvo <- .vida_checkpoint_ler(cp)
    out <- salvo$resultados; presente <- salvo$presente
  }
  reutilizados <- sum(presente); pendentes <- indices[!presente]
  tam <- if(is.null(cp)) max(ctl$tamanho_lote,min(ctl$n_workers,length(indices))) else
    if(is.null(tamanho_lote)) salvar_a_cada else min(tamanho_lote,salvar_a_cada)
  nw <- min(ctl$n_workers,length(pendentes),tam)
  lotes <- split(pendentes,ceiling(seq_along(pendentes)/tam))
  if(verbose && !is.null(cp)) message(rotulo,": ",reutilizados,"/",length(indices),
    " replicas reconhecidas em disco; ",length(pendentes)," pendentes.")
  cl <- NULL
  if (nw > 1L) {
    # Impede cada processo filho de criar outra equipe de threads BLAS.
    vars <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
    antes <- Sys.getenv(vars, unset = NA_character_)
    restaurar <- function() {
      for (i in seq_along(vars)) if (is.na(antes[i])) Sys.unsetenv(vars[i]) else
        do.call(Sys.setenv, setNames(list(antes[i]), vars[i]))
    }
    do.call(Sys.setenv, setNames(as.list(rep("1", length(vars))), vars))
    cl <- tryCatch(parallel::makePSOCKcluster(nw,
      rscript = getOption("vida.rscript", file.path(R.home("bin"), "Rscript")),
      setup_timeout = 30,
      outfile = getOption("vida.worker_log", file.path(tempdir(), "vida_workers.log"))),
      finally = restaurar())
    on.exit(parallel::stopCluster(cl), add = TRUE)
    raiz <- getOption("vida.raiz")
    if (is.character(raiz) && length(raiz) == 1L && file.exists(file.path(raiz, "carregar.R"))) {
      parallel::clusterCall(cl, function(p) {
        source(file.path(p, "carregar.R"), local = .GlobalEnv, encoding = "UTF-8")
        NULL
      }, normalizePath(raiz, winslash = "/"))
    } else {
      # Permite o uso do arquivo autocontido, sem uma pasta R/ acessivel.
      env <- environment(.vida_mapear)
      privados <- grep("^\\.(vida|sens|estudo)_", ls(env, all.names = TRUE), value = TRUE)
      publicos <- c("dados_vida", "simular_dados_vida", "ler_dados_vida", "priori_personalizada",
        "controle_vida", "controle_kl", "betas_padrao", "kl_weibull", "desconto_kl_reznik",
        "analisar_vida", "simular_estudo", "cenarios_padrao", "sensibilidade_beta",
        "simular_sensibilidade_beta", "salvar_resultados_vida", "salvar_sensibilidade_beta")
      nomes <- unique(c(privados, publicos))
      nomes <- nomes[vapply(nomes, exists, logical(1), envir = env, inherits = FALSE)]
      codigo <- mget(nomes, envir = env, inherits = FALSE)
      codigo <- Filter(is.function, codigo)
      codigo <- lapply(codigo, function(f) { environment(f) <- .GlobalEnv; f })
      parallel::clusterCall(cl, function(fs) {
        list2env(fs, envir = .GlobalEnv)
        assign(".vida_cache", new.env(parent = emptyenv()), envir = .GlobalEnv)
        NULL
      }, codigo)
    }
    parallel::clusterCall(cl,function(kind) {
      do.call(RNGkind,as.list(kind)); NULL
    },RNGkind())
  }
  if (verbose && length(pendentes)) message(rotulo, ": ", length(pendentes), " replicas a executar; ", nw, " processo(s).")
  pos <- reutilizados
  for (ids in lotes) {
    z <- if (nw > 1L) parallel::parLapplyLB(cl, ids, fun) else lapply(ids, fun)
    if(!is.null(cp)) .vida_checkpoint_gravar(cp,ids,z)
    jj <- match(ids,indices); out[jj] <- z; pos <- pos + length(z)
    if (verbose) message(rotulo, ": ", pos, "/", length(indices),
      if(is.null(cp)) " replicas concluidas | " else " replicas confirmadas em disco | ",
      round(proc.time()[[3]] - inicio, 1), " s")
  }
  attr(out,"retomada") <- list(n_reutilizados=reutilizados,n_executados=length(pendentes),
    total=length(indices),checkpoint=if(is.null(cp)) NULL else cp$pasta)
  out
}


# FONTE: 11_checkpoints.R
# Lotes imutaveis: .rds + .ok (MD5). Apenas o processo principal escreve.
.vida_checkpoint_hash <- function(x) {
  f <- tempfile("vida_hash_")
  on.exit(unlink(f), add=TRUE)
  con <- file(f,"wb")
  tryCatch(serialize(x,con,version=2), finally=close(con))
  unname(as.character(tools::md5sum(f)))
}

.vida_checkpoint_normalizar <- function(x) {
  if(is.function(x)) {
    txt <- function(z) paste(deparse(z,width.cutoff=500L,control=c("keepInteger","keepNA")),collapse="\n")
    candidatos <- sort(setdiff(unique(c(all.vars(body(x)),all.vars(formals(x)))),names(formals(x))))
    env <- environment(x); capturados <- list()
    for(nm in candidatos) if(exists(nm,envir=env,inherits=TRUE)) {
      valor <- get(nm,envir=env,inherits=TRUE)
      if(!is.function(valor) && !is.environment(valor)) capturados[[nm]] <- .vida_checkpoint_normalizar(valor)
    }
    return(structure(list(formais=txt(formals(x)),corpo=txt(body(x)),capturados=capturados),
      class="vida_funcao_checkpoint"))
  }
  if(is.list(x)) {
    y <- lapply(x,.vida_checkpoint_normalizar); attributes(y) <- attributes(x); return(y)
  }
  x
}

.vida_checkpoint_assinatura <- function(tipo, parametros) {
  env <- environment(.vida_checkpoint_assinatura)
  ns <- ls(env,all.names=TRUE)
  ns <- ns[grepl("^\\.(vida|sens)_",ns) &
    !grepl("^\\.vida_checkpoint|^\\.vida_mapear$|^\\.vida_controle_paralelo$",ns)]
  ns <- unique(c(ns,"dados_vida","simular_dados_vida","controle_vida","controle_kl",
    "betas_padrao","kl_weibull","desconto_kl_reznik","analisar_vida",
    "simular_estudo","sensibilidade_beta","simular_sensibilidade_beta","priori_personalizada",
    intersect("simular_desenhos", ls(env))))
  fs <- mget(sort(ns),envir=env,inherits=FALSE)
  fs <- Filter(is.function,fs)
  texto <- function(x) paste(deparse(x,width.cutoff=500L,control=c("keepInteger","keepNA")),collapse="\n")
  codigo <- lapply(fs,function(f) list(formais=texto(formals(f)),corpo=texto(body(f))))
  list(formato=1L,tipo=tipo,parametros=.vida_checkpoint_normalizar(parametros),
    codigo=.vida_checkpoint_hash(codigo),
    R=paste(R.version$major,R.version$minor,R.version$platform,sep="/"),
    RNG=RNGkind(),opcoes=list(OutDec=getOption("OutDec"),digits=getOption("digits")))
}

.vida_checkpoint_controle <- function(checkpoint,pasta,salvar_a_cada,retomar) {
  if (length(salvar_a_cada)!=1 || !is.numeric(salvar_a_cada) || !is.finite(salvar_a_cada) ||
      salvar_a_cada<1 || salvar_a_cada!=floor(salvar_a_cada)) stop("salvar_a_cada deve ser inteiro positivo.")
  if (!is.logical(retomar) || length(retomar)!=1 || is.na(retomar)) stop("retomar deve ser TRUE ou FALSE.")
  if (identical(checkpoint,FALSE)) return(NULL)
  if (is.null(checkpoint)) return(if (is.null(pasta)) NULL else file.path(pasta,"checkpoints"))
  if (!is.character(checkpoint) || length(checkpoint)!=1 || is.na(checkpoint) || !nzchar(checkpoint))
    stop("checkpoint deve ser uma pasta, NULL (automatico com pasta) ou FALSE (desativar).")
  checkpoint
}

.vida_checkpoint_renomear <- function(de,para) {
  if (file.exists(para)) stop("Arquivo de checkpoint ja existe; nao sera sobrescrito: ",para)
  if (!file.rename(de,para)) stop("Nao foi possivel confirmar checkpoint em disco: ",para)
}

.vida_checkpoint_rds <- function(obj,para) {
  tmp <- tempfile("gravando_",tmpdir=dirname(para),fileext=".tmp")
  on.exit(if(file.exists(tmp)) unlink(tmp),add=TRUE)
  saveRDS(obj,tmp,compress="gzip",version=2)
  .vida_checkpoint_renomear(tmp,para)
}

.vida_checkpoint_diferencas <- function(a,b) {
  nm <- union(names(a$parametros),names(b$parametros))
  z <- nm[!vapply(nm,function(n) identical(a$parametros[[n]],b$parametros[[n]]),logical(1))]
  for(n in c("tipo","codigo","R","RNG","opcoes","formato"))
    if(!identical(a[[n]],b[[n]])) z <- c(z,n)
  if(length(z)) paste(z,collapse=", ") else "assinatura do estudo"
}

.vida_checkpoint_iniciar <- function(pasta,assinatura,indices,retomar) {
  dir.create(pasta,recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(pasta)) stop("Nao foi possivel criar a pasta de checkpoints: ",pasta)
  pasta <- normalizePath(pasta,winslash="/")
  id <- .vida_checkpoint_hash(assinatura)
  manifests <- list.files(pasta,"^manifesto_[a-f0-9]{32}.*\\.rds$",full.names=TRUE)
  if(!length(manifests)) {
    # Se a falta de energia atingiu apenas o manifesto, nao confunde lotes
    # existentes de outro estudo com a configuracao atual.
    fs <- list.files(pasta,"^lote_.*\\.rds$",full.names=TRUE)
    for(f in fs) if(file.exists(paste0(f,".ok"))) {
      z <- suppressWarnings(tryCatch({
        h <- readLines(paste0(f,".ok"),warn=FALSE)
        if(!identical(h,unname(as.character(tools::md5sum(f))))) stop("checksum")
        readRDS(f)
      },error=function(e)NULL))
      if(is.list(z) && !identical(z$id,id)) stop("Checkpoint incompativel com lotes existentes; use a configuracao anterior ou outra pasta. Arquivos preservados.")
    }
  }
  antigos <- sub("^manifesto_([a-f0-9]{32}).*$","\\1",basename(manifests))
  if(any(antigos!=id)) {
    velho <- tryCatch(readRDS(manifests[which(antigos!=id)[1]]),error=function(e)NULL)
    diff <- if(is.null(velho)) "assinatura do estudo" else .vida_checkpoint_diferencas(velho$assinatura,assinatura)
    stop("Checkpoint incompativel. Mudaram: ",diff,
      ". Restaure a configuracao anterior para retomar, ou use outra PASTA_ESTUDO. Arquivos preservados.")
  }
  if(length(manifests) && !retomar)
    stop("Ja existem checkpoints nesta pasta. Use RETOMAR=TRUE ou outra pasta; nenhum arquivo foi apagado.")
  valido <- FALSE
  for(f in manifests) {
    x <- suppressWarnings(tryCatch(readRDS(f),error=function(e)NULL))
    if(is.list(x) && identical(x$id,id) && !identical(x$indices,indices))
      stop("A lista de replicas difere do checkpoint. Use outra pasta; arquivos preservados.")
    if(is.list(x) && identical(x$id,id) && identical(x$indices,indices) &&
       identical(.vida_checkpoint_hash(x$assinatura),id)) valido <- TRUE
  }
  if(!valido) {
    if(length(manifests)) warning("Manifesto ilegivel: reconstruindo a partir da configuracao; os lotes serao verificados.",call.=FALSE)
    f <- tempfile(paste0("manifesto_",id,"_"),tmpdir=pasta,fileext=".rds")
    .vida_checkpoint_rds(list(formato=1L,id=id,assinatura=assinatura,indices=indices),f)
  }
  list(pasta=pasta,id=id,indices=indices)
}

.vida_checkpoint_isolar <- function(f) {
  dest <- file.path(dirname(f),"invalidos")
  dir.create(dest,showWarnings=FALSE)
  for(p in c(f,paste0(f,".ok"))) if(file.exists(p)) {
    para <- tempfile(paste0(basename(p),"_"),tmpdir=dest)
    suppressWarnings(file.rename(p,para))
  }
}

.vida_checkpoint_ler <- function(cp) {
  out <- vector("list",length(cp$indices)); presente <- rep(FALSE,length(out)); invalidos <- 0L
  fs <- sort(list.files(cp$pasta,"^lote_.*\\.rds$",full.names=TRUE))
  for(f in fs) {
    marcador <- paste0(f,".ok")
    if(!file.exists(marcador)) next # gravacao interrompida antes da confirmacao
    x <- suppressWarnings(tryCatch({
      md5 <- readLines(marcador,warn=FALSE)
      if(length(md5)!=1L || !identical(unname(as.character(tools::md5sum(f))),md5)) stop("checksum")
      z <- readRDS(f)
      if(!is.list(z) || !identical(z$id,cp$id) || !is.numeric(z$indices) ||
         !length(z$indices) || anyNA(z$indices) || anyDuplicated(z$indices) ||
         !all(z$indices %in% cp$indices) || !is.list(z$resultados) ||
         length(z$resultados)!=length(z$indices)) stop("conteudo")
      z
    },error=function(e)NULL))
    if(is.null(x)) {
      invalidos <- invalidos+1L
      warning("Lote de checkpoint invalido; preservado em invalidos/ e sera recalculado: ",basename(f),call.=FALSE)
      .vida_checkpoint_isolar(f)
      next
    }
    jj <- match(x$indices,cp$indices)
    for(k in seq_along(jj)) if(presente[jj[k]] && !identical(out[[jj[k]]],x$resultados[[k]]))
      stop("Checkpoints conflitantes para a replica ",x$indices[k],". Nao execute duas instancias na mesma pasta.")
    out[jj] <- x$resultados; presente[jj] <- TRUE
  }
  list(resultados=out,presente=presente,invalidos=invalidos)
}

.vida_checkpoint_gravar <- function(cp,indices,resultados) {
  f <- tempfile(sprintf("lote_%08d_%08d_",min(indices),max(indices)),tmpdir=cp$pasta,fileext=".rds")
  .vida_checkpoint_rds(list(formato=1L,id=cp$id,indices=indices,resultados=resultados),f)
  # O marcador e publicado SOMENTE depois de fechar e verificar o arquivo de dados.
  md5 <- unname(as.character(tools::md5sum(f)))
  if(length(md5)!=1 || is.na(md5)) stop("Falha ao verificar o lote salvo: ",f)
  tmp <- tempfile("confirmando_",tmpdir=cp$pasta,fileext=".tmp")
  on.exit(if(file.exists(tmp)) unlink(tmp),add=TRUE)
  writeLines(md5,tmp,useBytes=TRUE)
  .vida_checkpoint_renomear(tmp,paste0(f,".ok"))
  invisible(f)
}


# EXEMPLOS: source() apenas carrega; copie os trechos desejados para o console.
if (FALSE) {
  set.seed(123)
  atual <- simular_dados_vida(30,1.5,100,"I",.3)
  historico <- simular_dados_vida(50,1.5,150,"I",.3)
  resultado <- analisar_vida(atual,historico,pasta="resultados/dados")
  sens <- sensibilidade_beta(atual,historico,rhos=c(.01,.05,.1,.2,.5),pasta="resultados/rho_dados")
  cenarios <- montar_cenarios_estudo(tipo="I")
  # Para retomar, repita a MESMA chamada e preserve a pasta de resultados.
  piloto <- simular_estudo(B=3,cenarios=cenarios,n_workers=2,
    salvar_a_cada=10,retomar=TRUE,pasta="resultados/piloto")
  piloto_rho <- simular_sensibilidade_beta(B=3,cenarios=cenarios,n_workers=2,
    rhos=c(.01,.05,.1,.2,.5),salvar_a_cada=10,retomar=TRUE,pasta="resultados/rho_simulacao")
}
