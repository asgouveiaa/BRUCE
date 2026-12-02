# bruce 0.1.0.13 (desenvolvimento)

* Índice de calor. `bruce_heat_index(t, td)` junta duas predições do
  `bruce_predict()` (temperatura e ponto de orvalho, mesma grade, com
  `n_samples > 0` e `keep_samples = TRUE`) e devolve, por pixel e dia: o
  índice de calor médio, sd e quantis, a probabilidade de passar de cada
  corte (padrão 36, 40 e 44 °C, as faixas do protocolo de calor do Rio) e a
  classe mais provável. O ponto de orvalho também pode vir de um raster de
  outro método, com uma incerteza (`td_sd`). As amostras de T e Td são
  pareadas como independentes (os modelos são ajustados separados): o mapa
  médio não muda, o intervalo é aproximado.
* `heat_index()` (fórmula da NWS, °C, com umidade relativa ou ponto de
  orvalho) e `rh_from_dewpoint()` (Magnus) ficam disponíveis para usar em
  estações ou tabelas.
* `bruce_zonal(..., thresholds = )`: probabilidade de a média da zona passar
  de cada valor. Com um índice de calor, usa os cortes dele por padrão.
* `as_tibble()` de um índice de calor traz também as probabilidades e a
  classe (fator), prontas para o ggplot2.

# bruce 0.1.0.12 (desenvolvimento)

* Nova opção `bruce_spec(background_bias = TRUE)`: o modelo estima um viés
  do produto de fundo (ERA5-Land, por exemplo) em relação às redes de
  referência, como já faz com as redes enviesadas, em vez de tratar o fundo
  como sem viés. O padrão continua `FALSE` (o modelo original). No Rio, o
  ERA5-Land é mais frio (temperatura) e mais seco (ponto de orvalho) que as
  estações oficiais e puxava os mapas para o lado dele: na SE 38/2026 o mapa
  de temperatura ficou 0,57 °C frio nas estações oficiais deixadas de fora; no
  ponto de orvalho de jan/2026, −0,30 °C. Somar ao fundo a diferença média
  inteira (+0,70 °C) passou do ponto (+0,34 °C): o deslocamento certo depende
  de quanto o fundo pesa contra as estações em cada janela, e é isso que a
  estimativa resolve. O viés entra só na verossimilhança do fundo: os mapas
  (`bruce_predict`) ficam na escala das redes de referência. Não muda os
  hiperparâmetros, então θ emprestado com ou sem ele continua valendo.

# bruce 0.1.0.11 (desenvolvimento)

* Correção: com `fix_theta = TRUE`, algumas versões do INLA não devolvem o
  modo dos hiperparâmetros, e o `bruce_fit()` parava com "`theta_init` has 8
  values but this model has 0 hyperparameters". Agora o ajuste guarda os
  valores fixados (com os nomes), e `bruce_update()`, `bruce_cv(fix_theta =
  TRUE)` e o desvio da estação na escala da leitura voltam a funcionar.

# bruce 0.1.0.10 (desenvolvimento)

Ferramentas para o uso no dia a dia, a partir dos testes de ponto de orvalho e
de otimização no Rio (`analises/rio/10` e `12` a `19`). Nada muda no modelo.

* `bruce_qc()`: controle de qualidade das estações. Compara cada estação com
  o fundo (célula mais próxima, mesmo dia), ou com a média diária das
  estações de referência quando não há fundo, e aponta as que fogem da
  própria rede (diferença média longe da mediana da rede, oscilação grande
  de um dia para o outro) ou têm poucos dias. Estações de redes de
  referência são apontadas, mas nunca retiradas. Com `drop = TRUE`, devolve
  os dados sem as estações apontadas e o relatório em `d$qc`. No Rio, teria
  pego sozinho um sensor de umidade quebrado que inflava o efeito da
  elevação em 2,5 vezes.
* `bruce_update()`: mapa de um dia novo em cerca de um minuto, com os
  hiperparâmetros de um ajuste completo anterior (aprender uma vez, mapear
  todo dia). Reajusta só uma janela curta terminando no dia, com θ fixo;
  campo, vieses, efeitos e nível do dia continuam estimados. Se o dia não
  tem dados, o mapa é uma previsão de um dia. Avisa quando o ajuste
  completo está velho (`max_age`, 45 dias por padrão): reajuste o modelo
  completo regularmente.
* Gráficos prontos: `plot()` de uma predição (um mapa por dia, média ou
  incerteza; `scale = "common"` para todos os dias na mesma escala, `"free"`
  para cada dia na sua própria escala e `"anomaly"` para cada dia menos a
  média da cidade naquele dia), `plot()` de uma validação cruzada (medido × previsto
  com intervalos e erro por estação ou região) e `bruce_plot_series()` (a
  cidade no mapa contra a média das estações de referência, dia a dia).

# bruce 0.1.0.9 (desenvolvimento)

Facilidade de uso e rigor, a partir dos testes de custo no Rio
(`analises/rio/07` a `10`):

* `bruce_cv(fit)`: a validação cruzada aceita o ajuste pronto e reaproveita
  dados, malha, especificação e janela. Cada dobra começa a busca do θ pelo
  modo do ajuste (mesmo resultado que começar do zero, mais rápido). Se o
  ajuste terminou com o GroupRho fixado após colapso, as dobras mantêm o
  mesmo valor.
* **Mudança de comportamento:** `bruce_cv()` avalia, por padrão, a leitura
  de uma nova estação (`scale = "observation"`): campo + viés da rede +
  efeito de uma estação nova + erro de medida. É a distribuição de onde vêm
  as leituras deixadas de fora, então a cobertura perto do nível nominal
  indica intervalos calibrados. A cobertura e o CRPS só do campo continuam
  no resumo (`coverage_field`, `crps_field`), e `scale = "field"` reproduz a
  avaliação do artigo. No Rio (jan/2025), a cobertura de 90% foi de ~0,51 no
  campo e ~0,85 na leitura.
* `theta_init` aceita um `bruce_fit` (em `bruce_fit()` e `bruce_cv()`): a
  estrutura dos dois modelos é conferida (redes com ruído estimado, termos,
  GroupRho fixo) e uma mensagem explica o que não bate. Com um vetor, um erro
  do INLA ou um tamanho diferente vira uma mensagem clara.
* `bruce_check()` mostra como o ajuste foi feito: `int_strategy`, tempo,
  hiperparâmetros estimados, com partida quente (e de onde) ou fixos (e de
  onde), e por que o GroupRho foi fixado.
* Numeração de desenvolvimento (0.1.0.x) para distinguir versões
  instaladas.

# bruce 0.1.0 (em desenvolvimento, repositório privado)

Primeira versão. Funções:

* Contrato de dados: `bruce_data()` (observações, estações, redes de
  referência e enviesadas, background opcional) e `bruce_covariates()`
  (cada covariável lida no próprio raster, na sua projeção e resolução;
  `na_value` para áreas sem dado).
* Modelo: `bruce_mesh()` (contorno com o mesmo algoritmo do INLA),
  `bruce_spec()` (priors, termos, tratamento de colapso), `bruce_fit()`
  (detecção do colapso do campo e aviso quando a malha é grossa demais para
  o range estimado) e `bruce_check()`.
* Uso do ajuste: `bruce_predict()`, `bruce_decompose()` com `plot()`,
  `bruce_zonal()`.
* Saídas em tabela são tibbles (`bruce_cv()`, `bruce_zonal()`,
  `bruce_decompose()$variance`); `as_tibble()` converte predição e
  decomposição em tabela longa (célula × dia) para `dplyr`/`ggplot2`.
* Opções para baratear o ajuste, todas desligadas por padrão:
  `bruce_spec(int_strategy = "eb", strategy = "gaussian")`,
  `bruce_fit(theta_init, fix_theta = TRUE)` (hiperparâmetros fixos) e, em
  `bruce_cv()`, `fix_theta` e `fold_ids` (rodar só algumas dobras). O tempo
  do ajuste fica em `fit$minutes`.
* A janela do ajuste pode terminar (ou ter dias) sem nenhum dado: o campo
  espacial agora cobre todos os dias da janela (antes, um último dia vazio
  ficava de fora). Permite prever o dia seguinte.
* `bruce_grid()`: grade de predição na resolução escolhida.
* Desvio e quantis das amostras com `matrixStats` quando instalado (mesmo
  resultado, bem mais rápido em grades finas).
* Validação: `bruce_cv()` (LSO e LRO, CRPS, cobertura, checkpoints) e
  `bruce_simulate()` (cidade sintética).

Registro da validação com o Rio de Janeiro (mediana, janeiro de 2025) em
`analises/rio/README.md`.
