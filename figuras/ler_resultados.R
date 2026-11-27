ler_metricas <- function(pasta, resumo = file.path(pasta, "resumo_conjunto.csv"),
                         plano = file.path(pasta, "cenarios_planejados.csv")) {
  arquivos <- c(resumo, plano)
  if (any(!file.exists(arquivos))) stop("Arquivo ausente: ", paste(arquivos[!file.exists(arquivos)], collapse = ", "))
  dados <- read.csv(resumo, stringsAsFactors = FALSE)
  cenarios <- read.csv(plano, stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(cenarios$cenario))
  i <- match(dados$cenario, cenarios$cenario)
  if (anyNA(i)) stop("O plano não contém todos os cenários do resumo.")
  dados$perfil <- cenarios$perfil[i]
  dados$n_atual <- cenarios$n_atual[i]
  dados$censura_alvo_atual <- cenarios$censura_atual[i]
  dados$regra <- dados$desconto
  kl <- !is.na(dados$concentracao_kl)
  dados$regra[kl] <- paste("KL", chartr(",", ".", sprintf("%g", dados$concentracao_kl[kl])))
  dados[dados$parametro %in% c("forma", "escala"), , drop = FALSE]
}
