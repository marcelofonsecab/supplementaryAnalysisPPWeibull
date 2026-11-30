# Execute na raiz do Repositorio_Dissertacao_Weibull.
# Utiliza as amostras ja exportadas, sem sortear novos dados ou ajustar prioris.
# Nao depende de carregar.R nem de pacotes adicionais.
args <- if (any(grepl("^--file=.*linearizacao_km_toledo[.]R$", commandArgs())))
  commandArgs(trailingOnly = TRUE) else character()
pasta <- if (length(args)) args[1L] else Sys.getenv("WEIBULL_TOLEDO", "resultados/toledo_n50_n20_nomes")

ler <- function(nome, colunas) {
  arquivo <- file.path(pasta, nome)
  if (!file.exists(arquivo)) stop("Arquivo nao encontrado: ", arquivo)
  for (sep in c(",", ";")) {
    z <- tryCatch(read.table(arquivo, header = TRUE, sep = sep,
      dec = if (sep == ";") "," else ".", fileEncoding = "UTF-8-BOM",
      stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
    if (!is.null(z) && all(colunas %in% names(z))) return(z)
  }
  stop("Nao foi possivel ler as colunas de ", arquivo)
}

linearizar <- function(d) {
  stopifnot(all(is.finite(d$tempo_horas)), all(d$tempo_horas > 0),
            all(d$falha %in% c(0, 1)), !anyDuplicated(d$historia))
  t <- sort(unique(d$tempo_horas))
  risco <- vapply(t, function(x) sum(d$tempo_horas >= x), integer(1))
  falhas <- vapply(t, function(x) sum(d$tempo_horas == x & d$falha == 1), integer(1))
  S <- cumprod(1 - falhas / risco)
  k <- data.frame(tempo = t, risco = risco, falhas = falhas, KM = S)
  k <- subset(k, falhas > 0 & KM > 0 & KM < 1)
  k$x <- log(k$tempo)
  k$y <- log(-log(k$KM))
  if (nrow(k) < 2L) stop("Pontos validos insuficientes para a linearizacao.")
  k
}

colunas <- c("tempo_horas", "falha", "historia")
h <- ler("historico_reduzido.csv", colunas)
a <- ler("atual_reduzido.csv", colunas)
stopifnot(nrow(h) == 50L, nrow(a) == 20L, sum(a$falha == 0) == 10L)

saida <- file.path(pasta, "diagnosticos")
dir.create(saida, recursive = TRUE, showWarnings = FALSE)

gerar <- function(h, a, sufixo) {
  kh <- linearizar(h)
  ka <- linearizar(a)
  xl <- range(c(kh$x, ka$x)); yl <- range(c(kh$y, ka$y))
  painel <- function(k, d, nome) {
    plot(k$x, k$y, xlim = xl, ylim = yl, pch = 19, cex = .8,
         col = "black", xlab = expression(log(t)),
         ylab = expression(log(-log(hat(R)[KM](t)))), main = nome,
         sub = sprintf("n = %d | Falhas = %d | Censuras = %d",
                       nrow(d), sum(d$falha), sum(d$falha == 0)))
    abline(lm(y ~ x, data = k), col = "gray40", lty = 2, lwd = 1.5)
    legend("topleft", c("Kaplan-Meier transformado", "Reta de referencia (MQ)"),
           pch = c(19, NA), lty = c(NA, 2), col = c("black", "gray40"),
           bty = "n", cex = .72)
  }
  desenhar <- function() {
    par(mfrow = c(1, 2), mar = c(5.3, 4.7, 2.8, 1.0), mgp = c(2.8, .8, 0))
    painel(kh, h, "(a) Historico")
    painel(ka, a, "(b) Atual")
  }
  png(file.path(saida, paste0("linearizacao_KM_", sufixo, ".png")),
      width = 2700, height = 1350, res = 300)
  tryCatch(desenhar(), finally = dev.off())
  pdf(file.path(saida, paste0("linearizacao_KM_", sufixo, ".pdf")),
      width = 9, height = 4.5)
  tryCatch(desenhar(), finally = dev.off())
  write.csv(kh, file.path(saida, paste0("pontos_KM_historico_", sufixo, ".csv")), row.names = FALSE)
  write.csv(ka, file.path(saida, paste0("pontos_KM_atual_", sufixo, ".csv")), row.names = FALSE)
}

gerar(h, a, "reduzida")

# Diagnostico adicional da base completa, sem modificar as amostras reduzidas.
if (file.exists(file.path(pasta, "eventos_A1.csv"))) {
  original <- ler("eventos_A1.csv", c(colunas, "base"))
  original <- original[!duplicated(original$historia), , drop = FALSE]
  ho <- subset(original, base == "historico")
  ao <- subset(original, base == "atual")
  stopifnot(nrow(ho) == 143L, nrow(ao) == 50L)
  gerar(ho, ao, "original")
}
message("Graficos salvos em: ", normalizePath(saida))
