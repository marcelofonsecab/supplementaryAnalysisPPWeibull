# Atualização para a versão final da dissertação

Pacote incremental: deve ser mesclado ao repositório existente, sem excluir as pastas originais.

## Substituir
- `README.md`: instruções para reconstrução em R, simulação e aplicação final.
- `aplicar_toledo.R`: ponto de entrada para a aplicação reduzida.
- `gerar_resultados_toledo.R`: caminhos da versão reduzida, geração da linearização, comparação KL 11 × Beta(10,1) com identificadores antigos ou novos.
- `figuras/tabelas_trabalho.R`: a alteração funcional está em `salvar_tabela_toledo()`, que recupera a concentração KL do catálogo quando necessário e reconhece ambos os formatos de rótulo. As demais funções são preservadas.

## Adicionar
- `dados_github.R`: `.md5_arquivo()`, `dividir_arquivo()`, `juntar_arquivo()` e `juntar_dados()` em R base; caminhos alinhados com `dados/simulacao/` e cópia do plano de cenários.
- `aplicar_toledo_n50_n20_nomes.R`: versão final reduzida já preparada, com exportação do ajuste em `primeiro/` e verificação das amostras publicadas (IDs, tempos e indicadores) para a configuração de referência. As configurações da inferência não foram modificadas.
- `restaurar_toledo.R`: cópia dos resultados de referência sem recalcular.
- `linearizacao_km_toledo.R`: diagnóstico KM original e reduzido; pasta configurável.
- `dados/toledo/`: arquivos de referência preservados do pacote anterior, incluindo os CSVs e o RDS.
- `figuras/Toledo/`: cópias das seis figuras selecionadas da aplicação.
- `.gitignore`, `.gitattributes`: proteção das saídas locais e dos fragmentos binários.

## Preservar
Não substitua `R/`, `carregar.R`, `executar.R`, `configuracao_estudo_completo.R`, `gerar_resultados_simulacao.R`, `plano_dos_90_cenarios.csv`, `nativo/`, `verificacoes/`, os gráficos anteriores ou `dados/simulacao/`. O comparador `figuras/comparar_curvas_toledo.R` existente aceita os identificadores fornecidos pelo novo roteiro e não precisa ser modificado.

## Verificação
Os dez hashes Git blob SHA-1 das partes já publicadas coincidem com os fragmentos calculados dos dois CSVs originais enviados; os MD5 integrais também coincidem com os manifestos. Os CSVs de Toledo possuem os tamanhos e contagens do Capítulo 5 e a tabela de referência contém os valores da Tabela 5.1. A execução em R não foi realizada neste ambiente (Rscript indisponível). Não houve alteração no GitHub. Nenhuma licença foi escolhida em nome do autor.
