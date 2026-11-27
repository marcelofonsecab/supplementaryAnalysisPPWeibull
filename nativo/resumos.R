.vida_resumo_vetor <- function(x, w, nivel, quantis = NULL, ordem = NULL) {
    if (is.null(quantis) && (!is.list(ordem) || is.null(ordem$indices)))
      ordem <- .vida_ordem_quantis(x, ordem)
    q <- .Call("vida_fast_stats", x, w, quantis, ordem, c((1-nivel)/2,.5,1-(1-nivel)/2), PACKAGE="weibullmotor")
    names(q) <- c("media","mediana","dp","variancia","inferior","superior","largura")
    q
  }
.vida_diagnostico <- function(p, g, limites, controle) {
    u <- log(limites$forma); v <- log(limites$escala)
    fu <- controle$faixa_borda*diff(u); fv <- controle$faixa_borda*diff(v)
    out <- .Call("vida_fast_diag", p,g$u,g$v,g$forma,g$escala,c(u[1]+fu,u[2]-fu,v[1]+fv,v[2]-fv), PACKAGE="weibullmotor")
    edges <- setNames(out[1:4],c("forma_inferior","forma_superior","escala_inferior","escala_superior"))
    m2 <- setNames(out[6:7],c("fracao_momento2_borda_forma","fracao_momento2_borda_escala"))
    list(massa_borda=out[5], bordas=edges, alerta=any(edges>controle$tolerancia_borda),
         momento2=m2, alerta_momento2=any(m2>controle$tolerancia_borda), soma_pesos=out[8],pontos_grade=length(p))
  }

.vida_ajustar_grade_lote <- function(prioris,lc,lh,alpha,peso_alpha) {
  z <- .Call("kernel_lote", prioris, lc, lh, as.double(alpha), as.double(peso_alpha),
             PACKAGE = "weibullmotor")
  if (is.null(z)) return(NULL)
  fit <- lapply(seq_len(ncol(prioris)),function(j) list(peso=z[[1L]][,j],alpha=alpha,
     peso_alpha=z[[2L]][,j],logC0=z[[3L]][,j],log_evidencia_alpha=z[[4L]][,j],
     log_evidencia_extremos=z[[5L]][,j]))
  setNames(fit,colnames(prioris))
}
