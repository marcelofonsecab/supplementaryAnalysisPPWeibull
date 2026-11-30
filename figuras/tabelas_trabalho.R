# Escreve LaTeX simples e mantém os valores originais em CSV.
salvar_tabela_tex <- function(celulas, titulos, legenda, arquivo) {
  tabela <- as.matrix(celulas)
  cabecalho <- paste(titulos, collapse = " & ")
  linhas <- apply(tabela, 1, paste, collapse = " & ")
  writeLines(enc2utf8(c("\\begin{table}[htbp]", "\\centering", paste0("\\caption{", legenda, "}"),
    "\\small", "\\setlength{\\tabcolsep}{4pt}",
    paste0("\\begin{tabular}{l", paste(rep("c", ncol(tabela) - 1L), collapse = ""), "}"),
    "\\hline", paste0(c(cabecalho, "\\hline", linhas), c(" \\\\", "", rep(" \\\\", length(linhas)))),
    "\\hline", "\\end{tabular}", "\\end{table}")), arquivo, useBytes = TRUE)
  invisible(arquivo)
}

formatar_resultado <- function(x, casas = 2) {
  ifelse(is.finite(x), formatC(x, digits = casas, format = "f", decimal.mark = ","), "--")
}

rotular_desconto <- function(x) {
  x[x == "sem_historico"] <- "Sem histórico"
  x[x == "alpha_1"] <- "$\\alpha=1$"
  x
}

salvar_tabela_estimadores <- function(dados, pasta, perfil, desenho = "condicional",
                                       n = 20L, censura = .90, regras = regras_comparacao) {
  manter <- with(dados, n_atual == n & abs(censura_alvo_atual - censura) < 1e-8 &
                   falhas_atuais == "todas" & metodo == "quadratura" & nivel == .95 & regra %in% regras)
  z <- dados[which(manter & dados$perfil == perfil & dados$desenho == desenho), , drop = FALSE]
  if (!nrow(z)) return(invisible(NULL))
  z <- z[order(z$base, match(z$regra, regras), z$parametro), ]
  z$dp_media <- sqrt(z$variancia_entre_replicas_media)
  z$dp_mediana <- sqrt(z$variancia_entre_replicas_mediana)
  nome <- file.path(pasta, paste0("estimadores_p", perfil, "_", desenho))
  write.csv(z, paste0(nome, ".csv"), row.names = FALSE)
  fmt <- function(x, dp) paste0(formatar_resultado(x), " (", formatar_resultado(dp), ")")
  amplo <- unique(z[c("base", "regra")])
  ch <- paste(z$base, z$regra, z$parametro)
  stopifnot(!anyDuplicated(ch))
  f <- match(paste(amplo$base, amplo$regra, "forma"), ch)
  e <- match(paste(amplo$base, amplo$regra, "escala"), ch)
  cel <- data.frame(amplo$base, rotular_desconto(amplo$regra),
    fmt(z$estimativa_pontual_media[f], z$dp_media[f]),
    fmt(z$estimativa_pontual_mediana[f], z$dp_mediana[f]),
    fmt(z$estimativa_pontual_media[e], z$dp_media[e]),
    fmt(z$estimativa_pontual_mediana[e], z$dp_mediana[e]))
  salvar_tabela_tex(cel, c("Base", "Desconto", "$\\beta$ média", "$\\beta$ mediana",
                        "$\\eta$ média", "$\\eta$ mediana"),
    sprintf("Média das estimativas e desvio padrão entre réplicas. P%d, %s, $n_1=%d$, %.0f\\%% de censura esperada.",
            perfil, desenho, n, 100 * censura), paste0(nome, ".tex"))
}

salvar_disponibilidade_kl <- function(pasta, destino) {
  dados <- read.csv(file.path(pasta, "replicas_dados.csv"))
  stopifnot(!anyDuplicated(dados[c("cenario", "desenho", "replica")]), !anyNA(dados$kl_disponivel))
  dados$estrato <- ifelse(dados$falhas_atual >= 3L, "3+", as.character(dados$falhas_atual))
  tabular <- function(chave) {
    z <- do.call(rbind, lapply(split(dados, chave, drop = TRUE), function(x) {
      data.frame(desenho = x$desenho[1L], falhas_atuais = if (length(unique(x$estrato)) == 1L) x$estrato[1L] else "Todas",
                 replicas = nrow(x),
                 disponivel = sum(x$kl_disponivel), indisponivel = sum(!x$kl_disponivel))
    }))
    z$percentual <- 100 * z$disponivel / z$replicas
    z
  }
  global <- tabular(dados$desenho)
  por_falhas <- tabular(interaction(dados$desenho, dados$estrato, drop = TRUE))
  tab <- rbind(transform(global, falhas_atuais = "Todas"), por_falhas)
  tab <- tab[order(tab$desenho, match(tab$falhas_atuais, c("Todas", "0", "1", "2", "3+"))), ]
  write.csv(tab, file.path(destino, "disponibilidade_kl.csv"), row.names = FALSE)
  salvar_tabela_tex(data.frame(tab$desenho, tab$falhas_atuais, tab$replicas, tab$disponivel,
                              tab$indisponivel, formatar_resultado(tab$percentual)),
    c("Desenho", "Falhas", "Réplicas", "KL disponível", "KL indisponível", "Disponível (\\%)"),
    "Disponibilidade da calibração por KL por desenho e estrato de falhas atuais.",
    file.path(destino, "disponibilidade_kl.tex"))
}

salvar_tabela_toledo <- function(pasta) {
  z <- read.csv(file.path(pasta, "resumo_estimativas.csv"))
  z$regra <- z$desconto
  # O resumo nativo pode nao incluir concentracao_kl. Nesse caso,
  # recupera a concentracao do catalogo de modelos (sem alterar o ajuste).
  k <- if ("concentracao_kl" %in% names(z)) z$concentracao_kl else rep(NA_real_, nrow(z))
  catalogo <- file.path(pasta, "modelos_status.csv")
  if (file.exists(catalogo)) {
    m <- read.csv(catalogo, stringsAsFactors = FALSE)
    if (all(c("modelo", "concentracao_kl") %in% names(m))) {
      i <- is.na(k)
      k[i] <- m$concentracao_kl[match(z$modelo[i], m$modelo)]
    }
  }
  # Compatibilidade com os dois formatos de rotulo exportados.
  i <- is.na(k) & grepl("^KL_Beta_(EB_kappa_|K_)", z$desconto)
  k[i] <- as.numeric(sub("^KL_Beta_(EB_kappa_|K_)", "", z$desconto[i]))
  i <- !is.na(k)
  z$regra[i] <- paste("KL", k[i])
  ordem <- c("sem_historico", "KL 11", "Beta(1,1)", "Beta(10,1)", "alpha_1")
  z <- subset(z, parametro %in% c("forma", "escala") & regra %in% ordem)
  stopifnot(nrow(z) > 0L, !anyDuplicated(z[c("base", "regra", "parametro")]))
  linhas <- unique(z[c("base", "regra")])
  linhas <- linhas[order(linhas$base, match(linhas$regra, ordem)), ]
  intervalo <- function(par, divisor) {
    ch <- paste(z$base, z$regra, z$parametro)
    i <- match(paste(linhas$base, linhas$regra, par), ch)
    paste0(formatar_resultado(z$mediana[i]/divisor), " [",
           formatar_resultado(z$inferior[i]/divisor), "; ",
           formatar_resultado(z$superior[i]/divisor), "]")
  }
  write.csv(z, file.path(pasta, "tabela_toledo.csv"), row.names = FALSE)
  salvar_tabela_tex(data.frame(linhas$base, rotular_desconto(linhas$regra), intervalo("forma", 1), intervalo("escala", 1000)),
    c("Base", "Desconto", "Forma $\\beta$", "Escala $\\eta$ (mil horas)"),
    "Medianas posteriores e intervalos de credibilidade de 95\\% para a aplicação aos motores.",
    file.path(pasta, "tabela_toledo.tex"))
}

salvar_tabela_cobertura_perfis <- function(dados, pasta, desenho = "condicional") {
  regras <- c("Beta(1,1)", "Beta(10,1)")
  manter <- with(dados, falhas_atuais == "todas" & n_atual == 20L &
                   abs(censura_alvo_atual - .90) < 1e-8 & base == "Ramos" &
                   regra %in% regras & metodo == "quadratura" & nivel == .95)
  z <- dados[which(manter & dados$desenho == desenho), , drop = FALSE]
  if (!nrow(z)) return(invisible(NULL))
  perfis <- sort(unique(z$perfil))
  chave <- paste(z$perfil, z$parametro, z$regra)
  stopifnot(!anyDuplicated(chave))
  cel <- data.frame(perfil = paste0("P", perfis))
  for (par in c("forma", "escala")) for (regra in regras) {
    col <- match(paste(perfis, par, regra), chave)
    cel[[paste(par, regra)]] <- formatar_resultado(100 * z$cobertura[col], casas = 1)
  }
  write.csv(z, file.path(pasta, "cobertura_por_perfil.csv"), row.names = FALSE)
  salvar_tabela_tex(cel, c("Perfil", "Forma B(1,1)", "Forma B(10,1)", "Escala B(1,1)", "Escala B(10,1)"),
    paste("Cobertura (\\%) dos intervalos de credibilidade de 95\\%. Base Ramos,",
          "$n_1=20$, 90\\% de censura esperada e desenho", desenho),
    file.path(pasta, "cobertura_por_perfil.tex"))
}
