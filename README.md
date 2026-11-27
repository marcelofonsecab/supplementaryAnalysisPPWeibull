# Código da dissertação sobre prioris de potência e confiabilidade Weibull

Material de reprodução da dissertação **Prioris de potência na inferência da distribuição Weibull com poucas falhas observadas**, de Marcelo Barbosa Fonsêca. O repositório reúne a simulação por quadratura, a aplicação aos motores de Toledo e as rotinas para gerar os gráficos e tabelas do trabalho.

## 1. Preparar

Descompacte o ZIP e abra um terminal na pasta que contém `executar.R`. Use o R. A rodada de referência foi feita no R 4.5.0. Instale o pacote abaixo uma vez para gerar os gráficos e tabelas da simulação.

```r
install.packages("ggplot2")
```

## 2. Rodar a simulação

Primeiro, rode o teste curto e gere as saídas correspondentes.

```sh
Rscript executar.R teste
Rscript gerar_resultados_simulacao.R resultados/teste
```

O teste usa quatro réplicas em cada um de dois cenários. Para reproduzir os resultados da dissertação, rode a versão completa, com 90 cenários, 1.000 réplicas por cenário e os desenhos condicional e incondicional.

```sh
Rscript executar.R completo
Rscript gerar_resultados_simulacao.R resultados/completo
```

A rodada completa pode demorar e ocupar espaço em disco. Para retomá-la depois de uma interrupção, repita o mesmo comando na mesma versão do R. O resumo principal é `resultados/completo/resumo_conjunto.csv`. Consulte `status_ajustes.csv` para os ajustes não concluídos e `replicas_dados.csv` para as falhas observadas e a disponibilidade da KL. As figuras e tabelas ficam em `resultados/completo/dissertacao/`. O teste escreve os mesmos tipos de arquivo em `resultados/teste/`.

O desenho incondicional já inclui amostras com zero ou uma falha. Para testar apenas amostras com zero falhas nos dois cenários do teste, execute `Rscript executar.R zero`. A saída fica em `resultados/zero/`.

Para usar menos processos no RStudio, execute `Sys.setenv(WEIBULL_WORKERS = "2")` antes de carregar o script. A aceleração opcional em C/C++ está descrita em [nativo/LEIA_ME.md](nativo/LEIA_ME.md).

## 3. Rodar a aplicação de Toledo

```sh
Rscript aplicar_toledo.R
Rscript gerar_resultados_toledo.R
```

A aplicação usa os tempos da [Tabela A1 de Toledo (2014)](https://hdl.handle.net/1843/BUOS-9KRG8A), transcritos no script. O ajuste usa o tempo até a primeira falha de cada episódio, com censura pela próxima preventiva quando aplicável. Os resultados ficam em `resultados/toledo_pre_pos/`. Na subpasta `primeiro/` estão a tabela em CSV e LaTeX, o esquema dos episódios, o gráfico de Kaplan–Meier, os gráficos de desconto e confiabilidade e a comparação entre KL 11 e Beta(10,1).

## 4. Personalizar uma figura ou tabela

O script `gerar_resultados_simulacao.R` gera os mapas de calor e os gráficos de viés, REQM, cobertura e largura. Também gera as tabelas de disponibilidade da KL, de desempenho e de comparação entre média e mediana posteriores. Os mapas identificam o desenho e o estrato utilizados. Os arquivos LaTeX podem ser inseridos com `\input{arquivo.tex}`. Para as tabelas agrupadas por tamanho amostral, use o pacote LaTeX `multirow`.

Para gerar somente um painel, por exemplo, execute na raiz do projeto:

```r
source("figuras/ler_resultados.R")
source("figuras/graficos_simulacao.R")
dados <- ler_metricas("resultados/completo")
grafico_simulacao(dados, "painel", perfil = 1, censura = 90,
                   parametro = "escala", bases = "Ramos")
```

Para personalizar uma tabela, carregue `figuras/tabela_simulacao.R` e use `salvar_tabela_simulacao(dados, perfil = 1, censura = 90, base = "Ramos", regra = "KL 11")`.

No **RStudio**, com a raiz como diretório de trabalho, o teste também pode ser iniciado com `source("executar.R", encoding = "UTF-8")`. Para a rodada completa, execute antes `Sys.setenv(WEIBULL_RODADA = "completo")`. Para gerar as figuras e tabelas da rodada completa pelo RStudio, execute `Sys.setenv(WEIBULL_RESULTADOS = "resultados/completo")` e depois `source("gerar_resultados_simulacao.R", encoding = "UTF-8")`.

A planilha Excel da rodada completa pode ser exportada opcionalmente com Python 3 e openpyxl.

```sh
python -m pip install openpyxl
python excel/dos_csvs.py resultados/completo resultados/completo/resultados_weibull.xlsx
```
