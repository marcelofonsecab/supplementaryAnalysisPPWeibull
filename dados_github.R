# Divisao e reconstrucao de arquivos para publicacao no GitHub.
# R base; nao requer pacotes. As partes sao binarias (nao sao CSVs independentes).
# source("dados_github.R") apenas define as funcoes.

.md5_arquivo <- function(arquivo) unname(as.character(tools::md5sum(arquivo)))

# Divide um arquivo em partes de no maximo limite_mib MiB, sem modificar o original.
dividir_arquivo <- function(arquivo, pasta = "dados/simulacao",
                            nome = basename(arquivo), limite_mib = 20) {
  stopifnot(length(arquivo) == 1L, file.exists(arquivo), !dir.exists(arquivo),
            length(nome) == 1L, nzchar(nome), basename(nome) == nome,
            length(limite_mib) == 1L, is.finite(limite_mib),
            limite_mib > 0, limite_mib <= 20)
  limite <- as.integer(floor(limite_mib * 1024^2))
  tamanho <- file.info(arquivo)$size
  if (limite < 1L || is.na(tamanho) || tamanho <= 0) stop("Arquivo vazio ou limite invalido.")
  dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
  destino <- file.path(pasta, tools::file_path_sans_ext(nome))
  # Nao misturar partes de diferentes execucoes.
  if (file.exists(destino)) stop("Pasta ja existe: ", destino,
                                ". Use outra pasta ou remova somente a pasta de partes antiga.")
  if (!dir.create(destino)) stop("Nao foi possivel criar: ", destino)
  sucesso <- FALSE
  on.exit(if (!sucesso) unlink(destino, recursive = TRUE), add = TRUE)
  md5_original <- .md5_arquivo(arquivo)
  entrada <- file(arquivo, "rb")
  on.exit(close(entrada), add = TRUE)
  quantidade <- ceiling(tamanho / limite)
  manifesto <- vector("list", quantidade)
  for (i in seq_len(quantidade)) {
    bloco <- readBin(entrada, what = "raw", n = limite)
    esperado <- min(limite, tamanho - (i - 1) * as.double(limite))
    if (length(bloco) != esperado) stop("Leitura incompleta do original.")
    parte <- sprintf("parte_%04d.part", i)
    caminho <- file.path(destino, parte)
    con <- file(caminho, "wb")
    tryCatch(writeBin(bloco, con), finally = close(con))
    manifesto[[i]] <- data.frame(ordem = i, parte = parte,
       bytes = length(bloco), md5 = .md5_arquivo(caminho),
       arquivo = nome, total_bytes = tamanho, md5_original = md5_original,
       stringsAsFactors = FALSE)
    message(nome, ": parte ", i, "/", quantidade)
  }
  if (length(readBin(entrada, "raw", n = 1L)) != 0L ||
      !identical(.md5_arquivo(arquivo), md5_original)) stop("O arquivo original mudou durante a divisao.")
  tab <- do.call(rbind, manifesto)
  write.csv(tab, file.path(destino, "manifesto.csv"), row.names = FALSE)
  sucesso <- TRUE
  invisible(tab)
}

# Reconstroi o arquivo na ordem do manifesto e verifica sua integridade.
# Nao sobrescreve arquivos existentes por padrao.
juntar_arquivo <- function(pasta_partes, pasta_saida = "resultados/completo",
                           sobrescrever = FALSE) {
  caminho_manifesto <- file.path(pasta_partes, "manifesto.csv")
  if (!file.exists(caminho_manifesto)) stop("Manifesto nao encontrado: ", caminho_manifesto)
  tab <- read.csv(caminho_manifesto, stringsAsFactors = FALSE,
                  colClasses = c("integer", "character", "numeric", "character",
                                 "character", "numeric", "character"))
  colunas <- c("ordem", "parte", "bytes", "md5", "arquivo", "total_bytes", "md5_original")
  if (!identical(names(tab), colunas) || !nrow(tab) || anyNA(tab)) stop("Manifesto invalido.")
  tab <- tab[order(tab$ordem), , drop = FALSE]
  stopifnot(identical(tab$ordem, seq_len(nrow(tab))),
            identical(tab$parte, sprintf("parte_%04d.part", seq_len(nrow(tab)))),
            length(unique(tab$arquivo)) == 1L, basename(tab$arquivo[1L]) == tab$arquivo[1L],
            length(unique(tab$total_bytes)) == 1L, length(unique(tab$md5_original)) == 1L,
            all(tab$bytes > 0), all(tab$bytes <= 20 * 1024^2),
            sum(tab$bytes) == tab$total_bytes[1L])
  dir.create(pasta_saida, recursive = TRUE, showWarnings = FALSE)
  destino <- file.path(pasta_saida, tab$arquivo[1L])
  if (file.exists(destino) && !sobrescrever) {
    if (identical(.md5_arquivo(destino), tab$md5_original[1L])) {
      message("Arquivo ja reconstruido e verificado: ", destino)
      return(invisible(destino))
    }
    stop("Arquivo de saida ja existe e difere do original: ", destino,
         ". Use sobrescrever = TRUE somente se desejar substitui-lo.")
  }
  temporario <- tempfile(pattern = ".reconstrucao_", tmpdir = pasta_saida)
  on.exit(unlink(temporario), add = TRUE)
  saida <- file(temporario, "wb")
  tryCatch({
    for (i in seq_len(nrow(tab))) {
      caminho <- file.path(pasta_partes, tab$parte[i])
      if (!file.exists(caminho)) stop("Parte ausente: ", caminho)
      if (file.info(caminho)$size != tab$bytes[i] ||
          !identical(.md5_arquivo(caminho), tab$md5[i])) stop("Parte corrompida: ", caminho)
      con <- file(caminho, "rb")
      bloco <- tryCatch(readBin(con, "raw", n = as.integer(tab$bytes[i])), finally = close(con))
      if (length(bloco) != tab$bytes[i]) stop("Leitura incompleta: ", caminho)
      writeBin(bloco, saida)
      message(tab$arquivo[1L], ": juntando parte ", i, "/", nrow(tab))
    }
  }, finally = close(saida))
  if (file.info(temporario)$size != tab$total_bytes[1L] ||
      !identical(.md5_arquivo(temporario), tab$md5_original[1L])) stop("Arquivo reconstruido invalido.")
  if (!file.copy(temporario, destino, overwrite = sobrescrever)) stop("Falha ao salvar: ", destino)
  if (!identical(.md5_arquivo(destino), tab$md5_original[1L])) stop("Falha na verificacao da copia final.")
  message("Arquivo reconstruido e verificado: ", destino)
  invisible(destino)
}

# Reconstrucao dos CSVs e copia do planejamento existente na raiz.
juntar_dados <- function(pasta = "dados/simulacao",
                         pasta_saida = "resultados/completo", sobrescrever = FALSE) {
  plano <- "plano_dos_90_cenarios.csv"
  if (!file.exists(plano)) stop("Execute na raiz do repositorio: plano ausente.")
  nomes <- c("resumo_conjunto", "replicas_dados")
  arquivos <- vapply(nomes, function(nome) {
    juntar_arquivo(file.path(pasta, nome), pasta_saida, sobrescrever)
  }, character(1L))
  destino_plano <- file.path(pasta_saida, "cenarios_planejados.csv")
  if (file.exists(destino_plano) && !sobrescrever) {
    if (!identical(.md5_arquivo(plano), .md5_arquivo(destino_plano)))
      stop("Plano existente difere do publicado: ", destino_plano)
  } else if (!file.copy(plano, destino_plano, overwrite = sobrescrever)) {
    stop("Falha ao copiar plano de cenarios.")
  }
  message("Dados e planejamento prontos em: ", normalizePath(pasta_saida))
  invisible(c(arquivos, destino_plano))
}
