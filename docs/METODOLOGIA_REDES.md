# Metodologia das redes: estruturação, cálculo e visualização dos nós

Este documento reúne, num lugar só, como as redes do projeto são construídas, medidas e desenhadas. Ele não repete os resultados, que estão no [artigo](../ARTIGO.md) e nos relatórios das [etapas](../etapas/). O foco aqui é o **método**: como um conjunto de séries de retornos vira um grafo de nós e arestas, quais números descrevem cada nó e a rede inteira, e quais escolhas de desenho foram feitas.

## Sumário

1. [Onde está cada parte no código](#1-onde-está-cada-parte-no-código)
2. [Da série de preços ao símbolo](#2-da-série-de-preços-ao-símbolo)
3. [Cálculo da TE entre cada par](#3-cálculo-da-te-entre-cada-par)
4. [Da TE à aresta: significância e matriz de adjacência](#4-da-te-à-aresta-significância-e-matriz-de-adjacência)
5. [Métricas dos nós](#5-métricas-dos-nós)
6. [Métricas da rede](#6-métricas-da-rede)
7. [Outras redes usadas para comparação](#7-outras-redes-usadas-para-comparação)
8. [Visualização](#8-visualização)
9. [O que mudou em relação ao TCC](#9-o-que-mudou-em-relação-ao-tcc)
10. [Como reproduzir](#10-como-reproduzir)
11. [Cuidados de interpretação](#11-cuidados-de-interpretação)

---

## 1. Onde está cada parte no código

| Etapa do método | Função | Arquivo |
|---|---|---|
| Discretização em classes (tercis) | `simbolizar_quantis` | `codigo/te_rapida.py` |
| Discretização do TCC (passo fixo) | `simbolizar_passo` | `codigo/te_rapida.py` |
| TE de todos os pares de uma vez | `matriz_te_blas` (e `matriz_te`, versão de referência) | `codigo/te_rapida.py` |
| TE efetiva e p-valor por permutação | `matriz_ete` | `codigo/te_rapida.py` |
| Rede de TE causal e métricas dos nós | `rede_te_causal` | `codigo/metodos.py` |
| Carteira de periferia | `calcular_janela` (bloco "Periferia") | `codigo/backtest.py` |
| Medidas alternativas (volatilidade, ordinal, Rényi, Kraskov) | `medida`, `significancia_simbolica` | `codigo/te_medidas.py` |
| Permutação condicional ao passado do alvo | `significancia_condicional` | `codigo/te_medidas.py` |
| TE alinhada aos fusos (índices globais) | `te_alinhada`, `significancia` | `codigo/etapa5_indices.py` |
| Redes condicionadas (Granger, TE multivariada, PCMCI) e Diebold-Yilmaz | `rede`, `conectividade_dy` | `codigo/redes_condicionadas.py` |
| Densidade mensal da rede | `calcular` | `codigo/etapa3_sinais.py` |
| Persistência das arestas | `avaliar` | `codigo/etapa2_h1.py`, `codigo/etapa4.py` |
| Desenho das redes com nós e arestas | `fig_rede_indices`, `fig_redes_acoes` | `codigo/fig_redes.py` |
| Gráficos-resumo das redes | `fig_rede` (fig3), `fig_etapa4`, `fig_etapa5` | `codigo/figuras.py`, `codigo/fig_etapa*.py` |

**Convenção usada em todo o código.** A matriz de adjacência $A$ é indexada como $A[i, j]$ = peso da aresta da **fonte $j$** para o **alvo $i$**. Cada linha diz o que um ativo **recebe**, e cada coluna o que ele **envia**.

## 2. Da série de preços ao símbolo

1. **Retornos.** Retorno simples diário a partir do fechamento ajustado: $r_{i,t} = P_{i,t}/P_{i,t-1} - 1$.
2. **Janela.** Cada rede usa os **252 pregões anteriores** à data de decisão, sem nenhuma informação posterior. Ela tem uma data e representa "o último ano".
3. **Universo da janela.** Ativos com a janela completa, menos as séries paradas ou corrompidas:
   - mais de 20% de dias com retorno zero;
   - volatilidade abaixo de 5% ao ano;
   - na B3, também algum retorno diário com |r| > 50%.
4. **Discretização.** A TE por contagens precisa de símbolos. Cada série vira classes pelos **quantis do próprio ativo na janela**. Com $k = 3$ (tercis): dia de queda forte (0), dia intermediário (1) e dia de alta forte (2).

$$
s_{i,t} = \min\!\left(\left\lfloor \frac{k \cdot \mathrm{posto}(r_{i,t})}{T} \right\rfloor,\, k-1\right)
$$

O posto é calculado com ordenação estável. Usar quantis por ativo deixa as classes com o mesmo número de dias em todos os ativos, quaisquer que sejam a volatilidade e a escala.

> **No TCC**, a discretização usava um passo fixo de 0,5 sobre retornos decimais (`simbolizar_passo`). Com retornos diários, isso separa só r ≤ 0 de r > 0: a TE via apenas o **sinal** do retorno. Isso está confirmado em `test_discretizacao_original_vira_sinal`. A sensibilidade a 2 e 5 classes está no artigo, Seção 6.3.

## 3. Cálculo da TE entre cada par

Para uma fonte $Y$ e um alvo $X$ (símbolos), com histórico de 1 dia:

$$
TE_{Y \to X} = I(X_{t+1};\, Y_t \mid X_t) = \sum_{a,b,c} p(a,b,c)\,\log_2 \frac{p(a,b,c)\; p(b)}{p(b,c)\; p(a,b)}, \qquad a = x_{t+1},\; b = x_t,\; c = y_t .
$$

**Contagem de uma vez para todos os pares.** `matriz_te_blas` monta dois conjuntos de indicadores:

- um para os pares $(a, b)$ de cada alvo;
- um para os símbolos $c$ de cada fonte.

Um único produto de matrizes dá todas as contagens $n[i, a, b, j, c]$. Uma matriz de TE de 500 × 500 pares sai em cerca de 0,2 s.

**Validação:**

- três implementações (laço direto, vetorizada e BLAS) coincidem;
- o valor teórico de um canal binário conhecido é recuperado;
- o resultado coincide com o JIDT (Lizier, 2014) até $10^{-12}$ bits (`test_te_igual_jidt`).

**Três alinhamentos da fonte:**

| Modo | Fonte usada | Mede | Onde |
|---|---|---|---|
| `defasado` | $Y_t$ | influência do dia anterior (TE de Schreiber) | rede de TE causal; Etapas 2–4 |
| `contemporaneo` | $Y_{t+1}$ | dependência no **mesmo dia**, dado o passado do alvo; é o que a LETE do TCC mede de fato | LETE corrigida |
| alinhado aos fusos | $Y_{t+1}$ se $Y$ fecha antes de $X$ no mesmo dia, senão $Y_t$ | último retorno de $Y$ **já conhecido** quando $X$ fecha | Etapa 5 (índices) |

No alinhamento aos fusos, a ordem de fechamento num mesmo dia é Ásia → Europa → Américas. Por exemplo, a Europa recebe a Ásia do mesmo dia e as Américas do dia anterior.

## 4. Da TE à aresta: significância e matriz de adjacência

**TE efetiva (ETE).** Com 251 observações, a TE por contagens é sempre positiva, mesmo entre séries independentes. A correção (Marschinski e Kantz, 2002) subtrai a média da TE com a **fonte embaralhada** no tempo, mantendo o alvo intacto:

$$
ETE_{Y\to X} = TE_{Y\to X} - \frac{1}{N_R}\sum_{r=1}^{N_R} TE_{Y^{(r)}\to X}.
$$

**p-valor de permutação** (proporção de embaralhamentos com TE pelo menos tão alta quanto a observada; $\mathbf{1}[\cdot]$ vale 1 quando a condição é verdadeira):

$$
p = \frac{1 + \sum_{r=1}^{N_R} \mathbf{1}\left[TE_{Y^{(r)}\to X} \ge TE_{Y\to X}\right]}{N_R + 1},
$$

**Regra da aresta:**

| Onde | Permutações | Regra |
|---|---|---|
| `rede_te_causal` (carteira de periferia e rede da fig3) | $N_R = 100$ | aresta $j \to i$ se $p < 0{,}05$ **e** $ETE > 0$; peso $A[i,j] = ETE_{j\to i}$ |
| Etapas 2 e 4 (amostras de 30 ações) | $N_R = 39$ | aresta se $p \le 0{,}05$, sem peso |
| Etapa 3 e Etapa 5 (universo completo, índices) | $N_R = 100$ | aresta se $p \le 0{,}05$, sem peso |

A diagonal é sempre zero: a TE de um ativo para ele mesmo não entra.

**Quantas arestas esperar por acaso.** Cada par é testado a 5%. Sem nenhuma dependência, cerca de **5% dos pares** viram arestas, e essa é a linha de base de toda densidade do projeto. As redes não corrigem para múltiplos testes, porque o interesse está na densidade e na persistência comparadas a essa linha de base, não em arestas individuais.

**Cuidado com medidas que não são informação mútua condicional.** O embaralhamento da fonte destrói também a correlação **no mesmo dia** entre fonte e alvo.

- A TE de Shannon não é afetada, porque mede só a dependência condicional.
- A TE de Rényi é afetada: em simulações com correlação de 0,6 e sem transferência, acusa 29% de arestas falsas (Etapa 2).

A correção é a **permutação condicional**: embaralhar a fonte só entre os dias em que o alvo estava no mesmo estado passado (`significancia_condicional`).

## 5. Métricas dos nós

Calculadas em `rede_te_causal` a partir da matriz ponderada $A$ (pesos = ETE):

| Métrica | Fórmula | Leitura |
|---|---|---|
| **Força de entrada** | $s^{in}_i = \sum_j A_{ij}$ | quanta informação o ativo **recebe** dos outros |
| **Força de saída** | $s^{out}_j = \sum_i A_{ij}$ | quanta informação o ativo **envia** |
| **Força total** | $s_i = s^{in}_i + s^{out}_i$ | conectividade do nó; base da carteira de periferia |
| **Centralidade de autovetor** | autovetor principal de $A + A^\top$ (iteração de potência, 200 passos) | nó importante = ligado a outros nós importantes |
| **Grau** (nas figuras) | número de arestas que entram e saem, sem peso | usado para o tamanho dos nós nos desenhos |

As forças de entrada e de saída correspondem às definições de força da monografia (equações 13 e 14 do TCC), escritas na convenção $A[i,j]$ = fonte $j$ → alvo $i$.

**Periferia** (Pozzi, Di Matteo e Aste, 2013; Peralta e Zareei, 2016):

1. Os ativos são ordenados pela força total.
2. A carteira usa os **20% com menor força**, com no mínimo 10 ativos.
3. Entre eles, monta a carteira de variância mínima com covariância de Ledoit-Wolf.

A ideia é que nós pouco conectados transmitem e recebem menos choques. Nos testes do projeto, essa carteira **não** reduziu o risco (Etapa 1).

## 6. Métricas da rede

| Métrica | Definição | Uso |
|---|---|---|
| **Densidade** | $D = \dfrac{\text{número de arestas}}{N(N-1)}$ | quanto a rede está interligada; linha de base de 5% (fig3, Etapa 3) |
| **Densidade em excesso** | $D - 0{,}05$ | quanto acima do acaso |
| **Persistência** | $\dfrac{P(\text{aresta em } w+1 \mid \text{aresta em } w)}{D_{w+1}}$ | se as **mesmas** arestas reaparecem no ano seguinte além do acaso; vale cerca de 1 para arestas aleatórias |
| **Frequência da aresta** | fração dos anos em que a aresta $j \to i$ aparece | estabilidade de cada ligação ao longo de 26 anos (Etapa 5, fig8 e fig9) |
| **Densidade por tipo de par** | densidade só entre pares de um tipo (ex.: Ásia → Europa) | se a rede segue a ordem dos fusos |

**Por que a persistência é a métrica central.** A densidade sozinha engana:

- uma rede com 9% de arestas pode ser só ruído mais um pouco de correlação comum;
- a persistência pergunta se a **estrutura** se repete.

Para que ela não seja inflada por dados repetidos, as janelas comparadas **não se sobrepõem**: um ano contra o ano seguinte.

**Valor esperado por acaso.** Com $E_w$ arestas no ano $w$, $E_{w+1}$ no ano seguinte e $N(N-1)$ pares possíveis, o número esperado de arestas repetidas é $E_w E_{w+1} / [N(N-1)]$. Esse é o "acaso" indicado na fig10.

## 7. Outras redes usadas para comparação

| Rede | Arestas | Onde |
|---|---|---|
| **Correlação (estilo do TCC)** | par não direcionado com correlação de Pearson ≥ limiar | `Nodes.docx` do TCC (limiar 0,8); fig10, painel A (limiar 0,5) |
| **Granger bivariado** | teste F de $Y_{t-1}$ em $X_t \sim X_{t-1} + Y_{t-1}$, a 5% | Billio et al. (2012); Etapa 4 |
| **Granger condicionado ao mercado** | o mesmo, com $M_{t-1}$ (S&P 500) no modelo | Etapa 4 |
| **TE multivariada** | seleção gulosa de fontes com testes de máxima e mínima estatística e teste omnibus (algoritmo do IDTxl; Novelli et al., 2019), estimador gaussiano | Etapa 4 |
| **PCMCI** | independência condicional (ParCorr), defasagens de 1 a 5 (Runge et al., 2019) | Etapa 4 |
| **Diebold-Yilmaz** | não é grafo binário: decomposição da variância de um VAR(1) dá um índice total de conectividade | Etapa 4 |

**A rede de correlação do TCC.** O código original (`Nodes.docx`) fazia quatro coisas:

1. calculava a matriz de correlação;
2. transformava a matriz numa lista de pares;
3. mantinha os pares com correlação ≥ 0,8;
4. desenhava com o `networkx`: aresta preta para correlação positiva e vermelha para negativa, nós de tamanho fixo e uma função preparada, mas desligada, para tamanho proporcional ao grau.

Ela mede **co-movimento no mesmo dia**, sem direção. É informativa sobre a estrutura setorial, mas não diz nada sobre fluxo de informação.

## 8. Visualização

O projeto tem dois tipos de figura de rede.

### 8.1 Gráficos-resumo (a rede ao longo do tempo)

| Figura | O que mostra | Escolhas |
|---|---|---|
| `fig3_rede_te.png` | densidade da rede de TE causal a cada rebalanceamento, com a correlação média abaixo | linha de base de 5% tracejada; crises sombreadas |
| `fig5_etapa3_densidade.png` | densidade mensal e meses em que a regra de proteção ficou em T-bill | faixas azuis = fora do mercado |
| `fig6_etapa2_medidas.png`, `fig7_etapa4_persistencia.png` | densidade em excesso e persistência por medida e método | linha vertical em 1 = acaso; intervalos de 95% |
| `fig8_etapa5_rede_indices.png` | matriz fonte × alvo com a frequência de cada aresta em 26 anos | escala sequencial de uma cor; índices agrupados por região, separados por linhas brancas |

### 8.2 Grafos (nós e arestas): `codigo/fig_redes.py`

**Figura 9: rede de TE alinhada entre os 19 índices.**

![Figura 9](../figuras/fig9_rede_indices_grafo.png)

| Elemento | Escolha | Por quê |
|---|---|---|
| Arestas desenhadas | só as que aparecem em **≥ 80% dos 26 anos** (39 arestas) | mostrar a estrutura estável, não o ruído de cada ano |
| Posição dos nós | círculo em três arcos, na ordem do relógio (Ásia → Europa → Américas) | a direção do fluxo fica visível: as setas atravessam de um arco ao seguinte |
| Cor | região do nó; a aresta tem a cor da região da **fonte** | ver de onde a informação sai |
| Espessura da aresta | cresce com a frequência (de 80% a 100% dos anos) | ligações mais constantes, mais grossas |
| Tamanho do nó | número de arestas estáveis que **saem** dele | destaca os transmissores (S&P 500, Europa) |
| Setas curvas | `arc3, rad = 0,12` | separar ida e volta entre o mesmo par |
| Rótulos | nome de todos os índices | duas das três cores têm contraste baixo com o fundo branco; o rótulo garante a leitura |

**Leitura da Figura 9.** Nenhuma das 39 arestas estáveis liga mercados da mesma região. A Europa transmite para as Américas no mesmo dia e para a Ásia no dia seguinte. O S&P 500 e o TSX transmitem para a Ásia no dia seguinte. Parte dos elos do mesmo dia (Europa → Américas) inclui as horas em que as duas bolsas funcionam ao mesmo tempo.

**Figura 10: 30 ações do S&P 500, correlação × TE.**

![Figura 10](../figuras/fig10_redes_acoes_grafo.png)

| Elemento | Escolha | Por quê |
|---|---|---|
| Amostra | as 30 ações sorteadas da Etapa 2, par nº 16 (anos de jan/2016–jan/2017 e jan/2017–jan/2018) | anos calmos, sem crise; com 30 nós o desenho é legível |
| Posição dos nós | layout de mola (`spring_layout`, semente 7) pela correlação² do primeiro ano, **fixo nos três painéis** | ações parecidas ficam perto; mesma posição permite comparar os painéis |
| Painel A | correlação ≥ 0,5, sem direção, espessura pela correlação | estilo do TCC. Com o limiar original de 0,8 sobraria **1 aresta** nesta amostra |
| Painel B | TE defasada significativa ($p \le 0{,}05$), com setas | mesma janela do painel A |
| Painel C | TE no ano seguinte; **laranja** = arestas que já estavam no painel B | visualiza a persistência: 4 repetidas, quando o acaso daria 3,4 |
| Tamanho do nó | grau (arestas que entram e saem) | como previsto no código do TCC |

**Leitura da Figura 10:**

- **Painel A:** a correlação tem estrutura clara. Há um núcleo de ações que andam juntas e um grupo de concessionárias de energia (ED, CMS, NI) separado.
- **Painel B:** a rede de TE espalha arestas por toda a amostra, sem respeitar esses grupos.
- **Painel C:** no ano seguinte, quase nenhuma se repete.

É a versão visual do resultado das Etapas 2 e 4: entre ações do mesmo mercado, não há rede defasada estável.

### 8.3 Paleta e acessibilidade

- **Uma cor (azul `#257de0`)** para destaque e cinzas para o contexto, nos gráficos-resumo.
- **Três cores categóricas** para as regiões: azul `#257de0`, laranja `#f47230` e verde-água `#00b894`.
  - A paleta passou na checagem de daltonismo (diferença mínima de 12,6 em deuteranopia).
  - Laranja e verde-água têm contraste abaixo de 3:1 com o fundo branco. Por isso todo nó tem rótulo e há legenda: a cor nunca é a única pista.
- **Sem eixo duplo** e sem arco-íris.
- **Escala sequencial de uma única cor** no mapa de calor.

## 9. O que mudou em relação ao TCC

| Aspecto | TCC (2021) | Esta revisão |
|---|---|---|
| Tipo de rede | correlação, sem direção, com limiar 0,8 | TE direcionada; correlação só como comparação |
| Símbolos | sinal do retorno (passo 0,5) | tercis por ativo |
| Significância das arestas | não havia (ETE com 1 permutação, sem semente) | 39 a 100 permutações, p-valor, semente fixa |
| Linha de base | não havia | 5% de falsos positivos esperados por acaso |
| Estabilidade | não avaliada | persistência entre anos que não se sobrepõem |
| Força dos nós | definida (eq. 13 e 14), sem teste | calculada sobre a rede significativa e testada como carteira (periferia) |
| Mercados em fusos diferentes | motivação da LETE (Sandoval, 2014b), não testada | TE alinhada pelo horário de fechamento (Etapa 5) |
| Desenho | `networkx`, nós de tamanho fixo, cor pelo sinal | posição fixa entre painéis, tamanho pelo grau, arestas repetidas destacadas |

## 10. Como reproduzir

As figuras 9 e 10 vêm de `codigo/fig_redes.py`:

```bash
cd codigo
python fig_redes.py          # gera figuras/fig9_rede_indices_grafo.png e fig10_redes_acoes_grafo.png
```

**Dependências:**

- A **fig9** só precisa de `resultados/etapa5/h1/frequencia_arestas_alvo_x_fonte.csv`, que já está no repositório.
- A **fig10** precisa da base do S&P 500 (`python codigo/baixar_dados.py`) e da amostra e das redes da Etapa 2 em `saidas/etapa2/h1/`, geradas por `python etapa2_h1.py calcular`.

**Parâmetros no topo do script:**

| Parâmetro | Valor | O que controla |
|---|---|---|
| `LIMIAR_ESTAVEL` | 0,80 | frequência mínima para a aresta entrar na fig9 |
| `PAR_EXEMPLO` | 16 | par de anos usado na fig10 (0 a 24) |
| `LIMIAR_CORR` | 0,50 | limiar da rede de correlação na fig10 |

Os outros gráficos de rede são gerados por `figuras.py` (fig3) e pelos `fig_etapa*.py`.

## 11. Cuidados de interpretação

- **Uma aresta isolada não prova transmissão.** Com centenas de pares testados a 5%, muitas arestas são falsos positivos. O que tem sentido é a densidade contra a linha de base e a persistência ao longo dos anos.
- **TE não é causalidade no sentido forte.** Ela mede previsibilidade adicional. Um fator comum que lidera os dois ativos cria arestas sem ligação direta entre eles. A Etapa 4 mostrou que cerca de metade das arestas de Granger entre ações desaparece ao condicionar no mercado.
- **Elos do mesmo dia entre mercados com horário sobreposto** misturam transmissão e co-movimento. Os elos sem sobreposição de horário (Américas ontem → Ásia hoje) são a evidência mais limpa.
- **O desenho é uma escolha.** Limiares, layout e quais arestas mostrar mudam a impressão visual. Todas as escolhas estão nas tabelas acima e são parâmetros do script.

## Referências

- Lizier, J. T. (2014). JIDT: an information-theoretic toolkit for studying the dynamics of complex systems. *Frontiers in Robotics and AI*, 1, 11.
- Marschinski, R.; Kantz, H. (2002). Analysing the information flow between financial time series. *European Physical Journal B*, 30, 275–281.
- Novelli, L.; Wollstadt, P.; Mediano, P.; Wibral, M.; Lizier, J. T. (2019). Large-scale directed network inference with multivariate transfer entropy and hierarchical statistical testing. *Network Neuroscience*, 3(3), 827–847.
- Peralta, G.; Zareei, A. (2016). A network approach to portfolio selection. *Journal of Empirical Finance*, 38, 157–180.
- Pozzi, F.; Di Matteo, T.; Aste, T. (2013). Spread of risk across financial markets: better to invest in the peripheries. *Scientific Reports*, 3, 1665.
- Runge, J. et al. (2019). Detecting and quantifying causal associations in large nonlinear time series datasets. *Science Advances*, 5(11), eaau4996.
- Sandoval, L. (2014b). To lag or not to lag? How to compare indices of stock markets that operate on different times. *Physica A*, 403, 227–243.
- Schreiber, T. (2000). Measuring information transfer. *Physical Review Letters*, 85(2), 461–464.
- Billio, M.; Getmansky, M.; Lo, A. W.; Pelizzon, L. (2012). Econometric measures of connectedness and systemic risk in the finance and insurance sectors. *Journal of Financial Economics*, 104(3), 535–559.

As demais referências estão no [artigo](../ARTIGO.md#referências).
