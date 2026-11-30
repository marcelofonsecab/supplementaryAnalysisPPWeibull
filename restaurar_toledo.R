# Copia os resultados de referencia sem recalcular ou sobrescrever dados locais.
origem <- "dados/toledo"
destino <- "resultados/toledo_n50_n20_nomes"
if (!dir.exists(origem)) stop("Dados publicados de Toledo ausentes.")
if (file.exists(destino)) stop("Destino ja existe; preserve ou renomeie a pasta antes de restaurar.")
dir.create(destino, recursive = TRUE, showWarnings = FALSE)
arquivos <- list.files(origem, all.files = TRUE, no.. = TRUE, full.names = TRUE)
if (!all(file.copy(arquivos, destino, recursive = TRUE))) stop("Falha ao copiar dados de Toledo.")
stopifnot(file.exists(file.path(destino, "primeiro", "ajuste_completo.rds")))
message("Resultados restaurados em ", normalizePath(destino))
