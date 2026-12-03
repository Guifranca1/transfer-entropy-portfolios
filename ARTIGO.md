---
title: "Transferência de Entropia na construção de carteiras: revisão metodológica e cinco testes pré-registrados (S&P 500, B3 e índices globais, 2000–2026)"
author: "Guilherme França de Castro"
date: "Dezembro de 2026"
lang: pt-BR
---

# Transferência de Entropia na construção de carteiras: revisão metodológica e cinco testes pré-registrados (S&P 500, B3 e índices globais, 2000–2026)

**Guilherme França de Castro** · dezembro de 2026

> Revisão do Trabalho de Conclusão de Curso *Construção de Redes Complexas via Transferência de Entropia para Construção de Portfólios* (Insper, 2021; orientador: Leonidas Sandoval Jr.). O texto tem duas partes:
>
> - **Parte I:** audita o procedimento original e refaz o *backtest* sem informação futura.
> - **Parte II:** testa a Transferência de Entropia em cinco etapas, cada uma com hipóteses, critérios de sucesso e previsões registrados **antes** de qualquer cálculo.
>
> Os resultados que não confirmam a conclusão de 2021 e as previsões que erraram estão reportados no mesmo nível de destaque que os acertos.

## Resumo

O trabalho original propôs substituir a matriz de covariância da otimização de Markowitz por uma matriz derivada da Transferência de Entropia (TE), a "LETE". A conclusão era que essa construção gerava carteiras com retornos maiores e mais estáveis.

**Auditoria (Parte I).** Uma auditoria do código, confirmada com a base original da Bloomberg recuperada, mostra que a vantagem vinha de dois problemas:

- *look-ahead bias*: o retorno-alvo usava a média do ano seguinte;
- avaliação das carteiras no próprio período de estimação.

**Backtest corrigido.** Refeito *walk-forward* com o universo *point-in-time* do S&P 500 (2001–2026), as carteiras baseadas em TE não diferem das de Markowitz. Isso vale em quatro frequências de rebalanceamento e também na base original.

**Cinco etapas pré-registradas (Parte II).**

1. **Risco com testes de maior poder.** Com perda diária e Model Confidence Set, nenhuma versão da TE reduz o risco da carteira de variância mínima. A LETE do TCC o **aumenta**.
2. **Outras formas de medir a TE** (volatilidade, padrões ordinais, Rényi, Kraskov). Nenhuma encontra dependência defasada estável entre ações. A TE de Rényi parece encontrar, mas isso é um **artefato do teste de permutação** quando as séries são correlacionadas no mesmo dia, como as ações sempre são.
3. **A densidade da rede como termômetro de crise.** Ela não prevê volatilidade nem quedas além da volatilidade passada e da correlação média. A regra de proteção derivada dela só acertou 2008.
4. **Redes condicionadas** (Granger condicionado, TE multivariada no estilo IDTxl, PCMCI). Nenhuma produz uma rede que se repita de um ano para o outro. O índice de conectividade de Diebold-Yilmaz reproduz a correlação média.
5. **Onde a LETE foi pensada para funcionar.** Entre 19 índices de bolsas em fusos diferentes, a TE alinhada ao horário de fechamento encontra uma rede densa e **estável**: 34% de arestas contra 5% do acaso, persistência de 1,84. É o único resultado positivo do projeto, e ele confirma a intuição da LETE como medida de fluxo de informação. Mesmo assim, essa rede não melhora a carteira de índices. Na B3, o quadro dos EUA se repete.

**Conclusão.** A Transferência de Entropia mede bem fluxos de informação com atraso, mas não melhorou nenhuma das carteiras testadas.

**Palavras-chave:** transferência de entropia; otimização de carteiras; redes complexas; *backtest*; *look-ahead bias*; pré-registro; Model Confidence Set.

**Abstract.** We revisit an undergraduate thesis that replaced the covariance matrix in mean-variance optimization with a transfer-entropy (TE) matrix and reported superior returns. A code audit, confirmed with the recovered Bloomberg data set, shows the advantage came from look-ahead bias and in-sample evaluation. A walk-forward backtest on point-in-time S&P 500 constituents (2001–2026) finds no difference between TE and sample-covariance portfolios. Five pre-registered follow-up studies then test TE under higher-power risk tests, alternative estimators (volatility, ordinal, Rényi, Kraskov), as a crisis indicator, in conditioned networks (multivariate TE, PCMCI, Granger, Diebold-Yilmaz), and across stock indices in different time zones and Brazilian equities. TE finds a dense and stable information-flow network only among indices in different time zones, the setting that motivated the lagged TE. No TE-based portfolio reduced risk or beat its benchmarks. We also show that Rényi TE with source-shuffling surrogates produces false links when series are contemporaneously correlated.

---

# Parte I — Auditoria e *backtest* corrigido

## 1. Introdução

A otimização de média-variância (Markowitz, 1952) depende de estimativas de covariância que são ruidosas quando o número de ativos se aproxima do número de observações. Com 176 a 500 ações e janelas de 252 pregões, a razão N/T fica entre 0,7 e 2, e o otimizador tende a amplificar erros de estimação (Michaud, 1989).

Há duas linhas de resposta conhecidas:

- regularizar a covariância, com *shrinkage* (Ledoit e Wolf, 2004, 2020) ou restrições de venda a descoberto (Jagannathan e Ma, 2003);
- trocar a medida de dependência por uma que capte relações não lineares.

A Transferência de Entropia (Schreiber, 2000) pertence à segunda linha. Ela mede quanto o passado de uma série reduz a incerteza sobre o futuro de outra, além do que o próprio passado já explica, e não supõe linearidade. Sandoval (2014a, 2014b, 2017) usou TE com séries defasadas para estudar redes de empresas financeiras e de índices de bolsas em fusos horários diferentes. O trabalho de 2021 levou essa ideia para a construção de carteiras de ações do S&P 500.

Este texto tem quatro objetivos:

1. explicar, com uma réplica do código original, de onde vieram os resultados de 2021;
2. refazer a análise sem informação futura;
3. testar, com hipóteses registradas antes dos cálculos, se alguma forma de TE agrega valor;
4. identificar em que situação a TE de fato funciona.

## 2. O trabalho original e o que foi corrigido

**Tabela 1 — Problemas do procedimento original e correções**

| Problema no original | Evidência | Correção nesta revisão |
|---|---|---|
| Retorno-alvo calculado com a média da janela **seguinte** (`Medinew`) | Linhas `Aeq(2,j)=Medinew(1,j)` e `Intervalo` nos três scripts | Médias apenas da janela de estimação |
| Carteira avaliada na própria janela de estimação | Com a base original, os 24 retornos de ativos das Tabelas 2–7 de 2021 são os retornos da janela de estimação (Seção 6.1) | Estimar com os 252 pregões anteriores e manter nos pregões seguintes |
| Universo com sobreviventes e composição futura | Só ações com preço de 2000 a 2021; ações que entraram no índice depois de 2000 aparecem nas carteiras de 2000 | Membros do índice na data de cada decisão |
| Colunas duplicadas na base | 11 empresas aparecem duas vezes (listagens UQ e UW): 177 colunas, 166 empresas | Um identificador por ativo |
| LETE interpretada como causal | O bloco [defasada ← original] da série aumentada equivale à TE com a fonte no mesmo dia do alvo (teste automatizado) | LETE tratada como dependência contemporânea; rede causal estimada à parte |
| Discretização pelo sinal do retorno | `passo = 0.5` com retornos decimais gera duas classes, r ≤ 0 e r > 0 | Quantis por ativo (tercis), com sensibilidade para 2 e 5 classes |
| TE sem sinal usada como covariância | Correlações +0,6 e −0,6 recebem a mesma LETE | Escala de correlação de Linfoot com o sinal de Pearson e projeção semidefinida positiva |
| ETE com uma única permutação, sem semente | `NR = 1`, `randperm` sem `rng` | 100 permutações da fonte, semente fixa, p-valor de permutação |
| Script LETE não executa na versão final | Dimensões incompatíveis após `Rets = AF` | Corrigido |
| Simulação e níveis de risco sem código | Corte nos 5 maiores pesos e níveis "avessa/moderada/tomadora" não documentados | Regras explícitas, com e sem o corte |
| Avaliação por riqueza final de um único caminho | Sem volatilidade, Sharpe, custos, *benchmark* ou teste | Métricas completas, custos, S&P 500 e 1/N, testes estatísticos |

## 3. Fundamentos

### 3.1 Transferência de Entropia

Para séries discretizadas $X$ (alvo) e $Y$ (fonte), com histórico de um passo, a TE de $Y$ para $X$ é a informação mútua condicional, em bits (Schreiber, 2000):

$$
TE_{Y \to X} = I(X_{t+1}; Y_t \mid X_t) = \sum p(x_{t+1}, x_t, y_t)\,\log_2 \frac{p(x_{t+1}, x_t, y_t)\,p(x_t)}{p(x_t, y_t)\,p(x_{t+1}, x_t)} .
$$

Para variáveis gaussianas, ela é proporcional à estatística de causalidade de Granger (Barnett, Barrett e Seth, 2009).

**TE efetiva (ETE).** O estimador por contagens tem viés positivo em amostras curtas. Seguindo Marschinski e Kantz (2002), subtrai-se a média da TE calculada com a fonte embaralhada. A fração de permutações com TE maior ou igual à observada dá um p-valor para cada par.

**LETE.** O trabalho original seguiu Sandoval (2014a, 2017): concatenou cada série com sua cópia defasada e usou o bloco em que a cópia defasada é o alvo. Com a indexação do código, a fonte fica no mesmo dia do alvo, e a grandeza calculada é $I(X_{t+1}; Y_{t+1} \mid X_t)$: dependência **contemporânea** condicionada ao passado do alvo.

A construção vem de Sandoval (2014b), proposta para índices de bolsas que funcionam em horários diferentes. Nesse caso, o pregão de um mercado pode afetar o pregão do mesmo dia em outro. Para ações que negociam no mesmo horário, ela capta dependência simultânea, não influência de um dia sobre o seguinte. A Etapa 5 testa a LETE justamente no contexto para o qual foi pensada.

### 3.2 Da informação à covariância

A informação mútua é não negativa e não tem sinal. O original multiplicava a LETE por $\sigma_i\sigma_j$ e simetrizava.

A versão corrigida faz três coisas:

- converte a informação para a escala de correlação pelo coeficiente de Linfoot (1957);
- recupera o sinal pela correlação de Pearson;
- projeta o resultado na matriz semidefinida positiva mais próxima.

$$
r^{I}_{ij} = \operatorname{sinal}(\rho_{ij})\,\sqrt{1 - e^{-2 I_{ij}}}, \qquad I_{ij} = \ln 2 \cdot \max\!\left(\tfrac{ETE_{ij} + ETE_{ji}}{2},\,0\right), \qquad \Sigma^{I} = D\,\mathcal{P}_{\succeq 0}(R^{I})\,D .
$$

Para normais bivariadas, $r^{I} = \rho$.

### 3.3 Carteiras

Todas as carteiras são *long-only*. A carteira de variância mínima global (GMV) resolve $\min_w w^\top \Sigma w$ com $\mathbf{1}^\top w = 1$ e $0 \le w_i \le 1$.

As carteiras "moderada" e "tomadora" exigem um retorno esperado mínimo, $\hat\mu^\top w \ge r_{GMV} + q\,(\max_i \hat\mu_i - r_{GMV})$, com $q = 0{,}25$ e $q = 0{,}5$. O trabalho original não documentou esses níveis; esta é uma definição da revisão.

Também entram na comparação:

- a carteira de periferia da rede de TE causal (Pozzi, Di Matteo e Aste, 2013; Peralta e Zareei, 2016);
- a carteira de pesos iguais (1/N; DeMiguel, Garlappi e Uppal, 2009).

## 4. Dados

### 4.1 S&P 500 (base principal)

- **Preços:** fechamento ajustado (Yahoo Finance), de 03/01/2000 a 02/12/2026.
- **Composição histórica do índice:** repositório público fja05680/sp500, licença MIT. 1.096 tickers passaram pelo índice desde 2000, e 719 têm preço no Yahoo.
- ***Benchmark* e taxa livre de risco:** S&P 500 Total Return e T-bill de 13 semanas.
- **Universo em cada decisão:** membros do índice na data, com a janela completa, excluídas as séries paradas ou emendadas. Vai de 235 ativos em 2001 (48% dos membros) a 494 em 2026 (98%).

### 4.2 Base original do TCC

A planilha da Bloomberg de 2021 foi recuperada: 177 colunas, 166 empresas, de 06/01/2000 a 20/09/2021.

- Ela usa preços **sem dividendos**. Os retornos acumulados diferem em mediana 42% dos do Yahoo, embora a correlação diária seja de 0,9987.
- Os dados da Bloomberg não são redistribuídos.

### 4.3 Índices globais e B3 (Etapa 5)

**Índices.** 19 índices de bolsas em moeda local, no calendário do S&P 500:

- Ásia e Oceania: 9 índices;
- Europa: 6 índices;
- Américas: S&P 500, TSX, Ibovespa e IPC México.

**B3.** 94 ações com dados no Yahoo. Os retornos diários com |r| > 50% (75 eventos, quase todos grupamentos não ajustados antes de 2008) são tratados como erro de dado.

### 4.4 Viés de sobrevivência e a ausência do CRSP

O Yahoo não guarda o histórico da maior parte das empresas que deixaram a bolsa:

- no S&P 500, antes de 2010, só 48% a 70% dos membros do índice têm dados;
- na B3, as 40 ações que saíram da bolsa não têm dados.

A correção completa exigiria o CRSP (via WRDS), com retornos de deslistagem. Esse acesso não estava disponível, e **esta revisão não o usa** (Seção 9). Como o viés afeta todos os métodos comparados, as comparações **entre** métodos são mais confiáveis que os níveis absolutos de retorno.

## 5. Protocolo

1. **Walk-forward.** Em cada decisão $h$, todas as estimativas usam os pregões $[h-252, h)$. Os pesos ficam parados até a decisão seguinte, apenas variando com os preços.
2. **Rebalanceamento.** O cenário principal é **trimestral** (63 pregões, 104 rebalanceamentos), escolhido antes de ver os resultados. Anual, semestral e mensal entram como robustez.
3. **TE.** Tercis por ativo, 100 permutações e semente fixa.
4. **Custos.** 10 pontos-base por lado sobre o giro.
5. **Inferência na Parte I.** Diferença de Sharpe contra a GMV de Markowitz, por *bootstrap* circular em blocos de 21 dias (Politis e Romano, 1992; Ledoit e Wolf, 2008).
6. **Pré-registro na Parte II.** Antes de cada etapa, um arquivo `etapas/HIPOTESES_ETAPA<n>.md` datado fixou hipóteses, critérios de sucesso, previsões, parâmetros e testes. Mudanças posteriores foram registradas como adendos datados, com a indicação de se vieram antes ou depois de algum resultado. Análises fora do registro estão marcadas como exploratórias.

## 6. Resultados da Parte I

### 6.1 Réplica do procedimento original

Com a base original, duas evidências foram verificadas (`codigo/verifica_tcc.py`):

1. **As carteiras foram avaliadas no próprio período de estimação.** Os 24 retornos de ativos das Tabelas 2 a 7 da monografia são, sem exceção, os retornos desses ativos na janela de 06/01/2000 a 04/01/2001, a mesma usada para estimar a covariância.
2. **O retorno-alvo vinha do ano seguinte.** A carteira de Markowitz moderada do primeiro período é reproduzida exatamente pelo código original, com a covariância de 2000 e o retorno-alvo pela média de 2001.

**Tabela 2 — Riqueza final a partir de R$ 100 mil: trabalho original e réplica com a base original**

| Método e nível | TCC (2021) | H1: mantida na janela seguinte | H2: mantida na janela de estimação |
|---|---|---|---|
| Markowitz, avessa | R$ 179.758 | R$ 88.396 | R$ 918.752 |
| Markowitz, moderada | R$ 116.708 | R$ 1,8 bilhão | R$ 866.893 |
| Markowitz, tomadora | R$ 8.036 | R$ 3,9 trilhões | R$ 58.714 |
| LETE, avessa | R$ 311.830 | R$ 49.012 | R$ 699.017 |
| LETE, moderada | R$ 159.330 | R$ 5,1 bilhões | R$ 434.669 |
| LETE, tomadora | R$ 28.572 | R$ 3,7 trilhões | R$ 55.226 |

**H1** mede o tamanho do *look-ahead*. Com o retorno-alvo vindo do ano em que a carteira é mantida, a "tomadora" compra todo ano a ação que mais vai subir. Os trilhões vêm de multiplicar o capital por cerca de 2,4 vezes ao ano durante 20 anos.

**H2** é o que a monografia fez. Os valores finais da Tabela 8 da monografia não foram reproduzidos em nenhum alinhamento: a etapa que transformou pesos em riqueza não está nos arquivos. A conclusão não depende deles.

### 6.2 *Backtest* corrigido (S&P 500, trimestral, 2001–2026)

**Tabela 3 — Carteiras de variância mínima, custos incluídos**

| Carteira | CAGR | Vol. anual | Sharpe | Dif. Sharpe vs. Markowitz (p) | Pior queda | Giro anual | Nº efetivo |
|---|---|---|---|---|---|---|---|
| Markowitz amostral | 8,4% | 13,2% | 0,54 | — | −37,5% | 156% | 15 |
| Ledoit-Wolf | 8,6% | 13,1% | 0,56 | +0,018 (0,13) | −37,4% | 145% | 20 |
| LETE original sem *look-ahead* | 9,4% | 13,8% | 0,59 | +0,051 (0,36) | −36,6% | 104% | 75 |
| LETE corrigida | 8,7% | 13,3% | 0,56 | +0,016 (0,68) | −38,9% | 167% | 20 |
| Periferia da rede de TE causal | 9,7% | 14,0% | 0,60 | +0,061 (0,41) | −36,0% | 281% | 14 |
| 1/N (pesos iguais) | 11,3% | 20,1% | 0,54 | +0,004 (1,00) | −57,9% | 22% | 358 |
| S&P 500 Total Return | 9,0% | 19,1% | 0,45 | — | −55,3% | — | — |

![Figura 1](figuras/fig1_riqueza_trimestral.png)

*Figura 1 — Riqueza acumulada das carteiras de variância mínima, 1/N e S&P 500 (escala logarítmica).*

**Leitura da Tabela 3:**

- Nenhuma diferença de Sharpe contra Markowitz é significativa.
- Toda carteira de variância mínima reduz o risco em relação ao índice: cerca de 13% de volatilidade contra 19%.
- A LETE original funciona como um regularizador forte. Gera carteiras com 75 ativos efetivos (contra 15) e um terço menos giro, com Sharpe equivalente.

### 6.3 Robustez: frequência, discretização, crises e base original

![Figura 2](figuras/fig2_diferenca_sharpe.png)

*Figura 2 — Diferença de Sharpe contra a GMV de Markowitz, por método e frequência de rebalanceamento (IC de 95%).*

- **Frequência.** Nenhum dos 20 intervalos de confiança (5 métodos × 4 frequências) exclui zero. A variação de cerca de 0,1 no Sharpe causada só pelo calendário de rebalanceamento é do tamanho das diferenças entre métodos.
- **Discretização.** Com 2, 3 e 5 classes, a LETE corrigida teve Sharpe de 0,65, 0,59 e 0,57 (rebalanceamento anual). Mais classes significam mais ruído com 251 observações.
- **Crises.** Em 2008, as carteiras de variância mínima perderam entre 19% e 23%, contra 37% do índice, com ou sem TE. Na Covid, caíram tanto quanto o índice. Não há vantagem específica da TE em alta volatilidade.
- **Base original.** Com o mesmo protocolo aplicado às 166 empresas da base de 2021 (2001–2021), nenhuma carteira difere de Markowitz. A LETE original fica à frente em Sharpe (+0,067), mas com p = 0,32.

### 6.4 A rede de TE causal

![Figura 3](figuras/fig3_rede_te.png)

*Figura 3 — Fração de arestas significativas na rede de TE defasada (acima) e correlação média entre os ativos (abaixo).*

A rede de TE defasada tem mediana de 5,6% de arestas significativas, perto dos 5% esperados como falsos positivos. Ela se adensa em 2008–2009 e na Covid, com correlação de 0,58 com a correlação média. Na maior parte do tempo, o fluxo de informação diário entre ações é pequeno, o que é coerente com mercados eficientes no horizonte de um dia.

---

# Parte II — Cinco etapas pré-registradas

As etapas foram executadas na ordem 1, 3, 2, 4, 5 e são apresentadas pela numeração. Cada uma tem registro, resultados e código próprios em `etapas/`, `resultados/etapa<n>/` e `codigo/`.

**Tabela 4 — Hipóteses principais, previsões registradas e resultados**

| Etapa | Pergunta | Previsão | Resultado |
|---|---|---|---|
| 1 | Alguma TE reduz o risco da GMV (MCS a 10%)? | não | **não** (previsão certa) |
| 1 | O melhor Sharpe sobrevive à deflação por tentativas? | não | **sim** (DSR 0,965): previsão errada; mas não sobrevive contra o índice |
| 2 | Alguma medida alternativa acha dependência defasada estável? | volatilidade, sim | **só Rényi**, por artefato do teste (previsão errada nas duas pontas) |
| 3 | A densidade da rede prevê volatilidade, quedas ou serve para proteção? | não | **não** (previsão certa) |
| 4 | Redes condicionadas são estáveis? | Granger bivariado, sim | **nenhuma** (previsão errada para o Granger) |
| 5 | Rede de TE alinhada entre índices em fusos diferentes é estável? | sim | **sim** (previsão certa) |
| 5 | A LETE alinhada melhora a carteira de índices? | não | **não** (previsão certa) |
| 5 | B3: rede estável ou carteira melhor? | não | **não** (previsão certa) |

## 7. Resultados da Parte II

### 7.1 Etapa 1 — Risco com testes de maior poder

O Sharpe é uma estatística ruidosa. Para comparar o **risco**, a Etapa 1 usa a perda diária $L_t = r_t^2$ e os seguintes testes:

- Model Confidence Set a 10% (Hansen, Lunde e Nason, 2011), com *bootstrap* estacionário (Politis e Romano, 1994);
- SPA de Hansen (2005);
- diferenças pareadas com erro-padrão HAC (Newey e West, 1987) e correção de Holm (1979).

Entraram três estimadores de referência:

- encolhimento não linear (Ledoit e Wolf, 2020);
- limpeza por matrizes aleatórias (Laloux et al., 1999);
- HRP (López de Prado, 2016).

**Tabela 5 — Volatilidade e pertença ao MCS a 10% (GMV, trimestral)**

| Carteira | Yahoo 2001–2026 | No MCS? | Base original 2001–2021 | No MCS? |
|---|---:|:---:|---:|:---:|
| Markowitz amostral | 13,16% | sim | 13,89% | sim |
| Ledoit-Wolf | 13,09% | sim | 13,86% | sim |
| Ledoit-Wolf não linear | 14,08% | não | 13,91% | sim |
| Limpeza RMT | 13,23% | sim | 13,97% | sim |
| HRP | 16,46% | não | 17,09% | não |
| LETE original (sem *look-ahead*) | 13,79% | **não** | 14,62% | **não** |
| LETE corrigida | 13,29% | sim | 13,88% | sim |
| Periferia da rede TE | 14,03% | não | 15,66% | não |
| 1/N | 20,15% | não | 21,36% | não |

![Figura 4](figuras/fig4_etapa1_mcs.png)

*Figura 4 — Volatilidade fora da amostra e pertença ao MCS a 10% nas duas bases.*

**Risco.** O critério registrado "a TE ajuda no risco" (LETE no conjunto **e** Markowitz fora) não foi atendido em nenhuma das bases.

- A LETE corrigida empata com Markowitz.
- A LETE original tem risco **significativamente maior** (Holm < 0,01 nas duas bases).
- Nenhum método supera Markowitz no SPA (p = 0,24 e 0,51).

**Sharpe deflacionado.** Pelo critério de Bailey e López de Prado (2014), o melhor Sharpe entre 185 configurações, 0,687, tem DSR de 0,965. Ele passa no critério registrado (> 0,95), e a previsão errou. Com as 217 tentativas de todo o projeto, o DSR é de 0,963.

Esse teste, porém, só mostra que o Sharpe é positivo além do acaso. Contra o S&P 500, a análise exploratória dá outro quadro:

- o melhor *information ratio* entre 159 configurações tem DSR de 0,74;
- a carteira vencedora tem só 5 ações e vem de uma configuração de sensibilidade.

### 7.2 Etapa 2 — Outras formas de medir a TE

**Medidas comparadas** (TE defasada com histórico de 1 dia):

- retornos em tercis (referência);
- volatilidade $|r|$;
- padrões ordinais (Staniek e Lehnertz, 2008);
- TE de Rényi com $\alpha = 0{,}5$ (Jizba, Kleinert e Shefaat, 2012);
- Kraskov (KSG) pelo JIDT (Kraskov, Stögbauer e Grassberger, 2004; Lizier, 2014).

**Desenho:** 25 pares de anos sem sobreposição, 30 ações sorteadas por par.

**Estatística principal:** persistência das arestas, $P(\text{aresta em } w+1 \mid \text{aresta em } w)/D_{w+1}$. Ela vale cerca de 1 quando as arestas não se repetem além do acaso.

**Tabela 6 — Densidade em excesso e persistência por medida**

| Medida | Excesso sobre 5% | Persistência | Passa? |
|---|---:|---:|:---:|
| Retornos em tercis | 0,9 p.p. | 0,99 | — |
| Volatilidade | 1,8 p.p. | 0,95 | não |
| Ordinal | 0,0 p.p. | 0,77 | não |
| Rényi | 7,9 p.p. | 1,33 | **sim** (artefato) |
| Kraskov | 0,3 p.p. | 1,02 | não |

**O artefato do Rényi.** Em simulações sem nenhuma transferência defasada, só com um fator comum, o teste por embaralhamento da fonte acusa arestas falsas:

| Correlação entre as séries | Arestas falsas (Rényi) | Arestas falsas (Shannon) |
|---|---:|---:|
| 0,3 | 6,7% | cerca de 5% |
| 0,6 | **29%** | cerca de 5% |

**Por que acontece:**

- A TE de Shannon é uma informação mútua condicional: ela é zero quando $X_{t+1}$ independe de $Y_t$ dado $X_t$.
- A de Rényi não tem essa propriedade, e reage à correlação entre $Y_t$ e $X_t$.
- Embaralhar a fonte destrói essa correlação contemporânea. Por isso o valor real fica acima dos embaralhados mesmo sem nenhuma transferência.

**Correção e confirmação.** Embaralhando a fonte só entre dias com o mesmo estado passado do alvo:

- o excesso do Rényi cai de 7,9 para 0,3 ponto;
- a persistência cai para 0,91;
- no universo completo, a densidade da rede de Rényi tem correlação de 0,92 com a correlação média.

Pelo registro, o Rényi seguiu para os testes de uso e fracassou:

- ele não prevê a volatilidade (Clark-West p = 0,81);
- a carteira de periferia com Rényi tem risco maior que Markowitz.

![Figura 5](figuras/fig6_etapa2_medidas.png)

*Figura 5 — Densidade em excesso e persistência por medida; em cinza-claro, a correção exploratória por permutação condicional.*

### 7.3 Etapa 3 — A densidade da rede como termômetro de crise

**Inspiração:** Billio, Getmansky, Lo e Pelizzon (2012).

**Desenho:**

- densidade mensal da rede de TE (311 meses);
- controles: modelo HAR de volatilidade realizada (Corsi, 2009), correlação média e *absorption ratio* (Kritzman et al., 2011);
- previsão fora da amostra a partir de 2006, com o teste de Clark e West (2007).

**Tabela 7 — Etapa 3 (janela de 252 pregões)**

| Hipótese | Medida | Resultado |
|---|---|---|
| Volatilidade do mês seguinte | $R^2$ fora da amostra com a densidade | −1,5% (Clark-West p = 0,44) |
| Queda ≥ 10% em 3 meses | AUC com e sem a densidade | 0,614 contra 0,617 (p = 0,56) |
| Regra: T-bill quando a densidade passa do percentil 80 | Sharpe contra comprar e manter | 0,558 contra 0,540 (p = 0,91); pior queda −35% contra −55% |

![Figura 6](figuras/fig5_etapa3_densidade.png)

*Figura 6 — Densidade da rede de TE e meses em T-bill pela regra; abaixo, quedas do S&P 500.*

**O que explica o resultado da regra (exploratório).** Todo o ganho vem de ter saído do mercado entre setembro de 2007 e junho de 2009. De 2010 em diante, a regra perde para comprar e manter (Sharpe 0,58 contra 0,76). Em 2020, ela saiu **depois** do crash.

**Robustez:** com janela de 126 pregões ou usando a variação da densidade, o resultado não muda.

### 7.4 Etapa 4 — Redes condicionadas

Na mesma amostra da Etapa 2, foram comparados quatro métodos:

- **Granger bivariado;**
- **Granger condicionado ao mercado;**
- **TE multivariada gulosa** (algoritmo de Novelli et al., 2019, o do IDTxl de Wollstadt et al., 2019). O IDTxl não é instalável como pacote, e o projeto não executa código de terceiros baixado, por isso o algoritmo foi reimplementado com estimador gaussiano;
- **PCMCI** (Runge et al., 2019).

**Tabela 8 — Persistência das redes condicionadas**

| Método | Densidade | Persistência | p de Holm |
|---|---:|---:|---:|
| Granger bivariado | 9,1% | 1,07 | 0,69 |
| Granger condicionado ao mercado | 8,7% | 1,10 | 0,65 |
| TE multivariada | 0,6% | 0,00 | 1,00 |
| PCMCI | 28,5% | 1,00 | 0,87 |

**Leitura da Tabela 8:**

- **Efeito do mercado.** Liderança do mercado (Lo e MacKinlay, 1990) explica cerca de metade das arestas de Granger: só 53% delas sobrevivem ao condicionar no mercado. Mesmo assim, nem as arestas bivariadas nem as condicionadas se repetem de um ano para o outro. Eu previa que o Granger bivariado seria estável, e errei.
- **Calibração do PCMCI.** A densidade alta do PCMCI (28,5%) é de calibração: a aresta conta se qualquer uma das 5 defasagens for significativa.
- **Termômetros de crise clássicos.** Nenhum melhora a previsão de volatilidade. A conectividade total de Diebold e Yilmaz (2012), calculada pela decomposição generalizada de Pesaran e Shin (1998), tem correlação de 0,96 com a correlação média. A densidade de Granger de Billio et al. dá $R^2$ fora da amostra de −2,5% e p de Holm de 0,079.

![Figura 7](figuras/fig7_etapa4_persistencia.png)

*Figura 7 — Persistência das arestas (média e IC 95%) das medidas das Etapas 2 e 4, na mesma amostra.*

### 7.5 Etapa 5 — Onde a LETE faz sentido: fusos diferentes e B3

**Alinhamento pelos fusos.** A ordem de fechamento num mesmo dia é Ásia → Europa → Américas. Para cada alvo, a fonte entra com o **último retorno já fechado antes do fechamento do alvo**:

- o do mesmo dia, se a fonte fecha antes (Ásia → Europa, por exemplo);
- o do dia anterior, caso contrário.

A TE "ingênua", como no TCC, usa sempre o dia anterior.

**Tabela 9 — Rede de TE alinhada entre 19 índices (26 janelas anuais)**

| Medida | Valor |
|---|---:|
| Densidade, TE alinhada | 33,7% |
| Persistência | **1,84** (t = 17,6) |
| Densidade, TE ingênua | 18,0% |
| Américas (dia anterior) → Ásia | 57% |
| Ásia → Europa (mesmo dia) | 52% |
| Europa → Américas (mesmo dia) | 88% |
| Pares do mesmo bloco | 4% a 7% (nível do acaso) |

![Figura 8](figuras/fig8_etapa5_rede_indices.png)

*Figura 8 — Frequência de cada aresta da rede de TE alinhada entre índices, 2001–2026.*

**Uma rede real, que segue o relógio do mundo.**

- Os elos sem sobreposição de horário são o fluxo de informação mais limpo. Américas ontem → Ásia hoje aparece em 57% dos anos, e o S&P 500 → ASX 200, em todos os 26 anos.
- Parte dos elos do mesmo dia é co-movimento durante as horas em que as bolsas funcionam ao mesmo tempo.
- É o contexto em que Sandoval (2014b) propôs a LETE, e o resultado confirma essa motivação.

**Mas ela não melhora a carteira.** Na GMV dos 19 índices, avaliada pelo retorno semanal, o critério registrado não foi atendido.

- A LETE alinhada (13,1% de volatilidade) fica no MCS junto com Markowitz (13,1%), Ledoit-Wolf e a LETE corrigida.
- A correção por assincronia de Burns, Engle e Mezrich (1998) **piorou** o risco (p = 0,023, exploratório).
- Errei a previsão de que a LETE alinhada teria menos risco que a corrigida: elas empatam.

**B3.** Na B3 (Etapa 5, parte B), o quadro dos EUA se repete.

- Nenhuma rede de ações se repete de um ano para o outro (persistência de 0,81 a 1,06).
- Na GMV, a LETE corrigida empata com Markowitz e com os dois Ledoit-Wolf (17,6% a 17,7% de volatilidade). A LETE original tem risco maior (19,0%, fora do MCS).

A primeira execução da carteira na B3 foi inválida: erros de preço do Yahoo no período em que a carteira é mantida geraram volatilidades de até 450% ao ano. A correção foi registrada num adendo escrito **depois** de ver esse resultado. O resultado se mantém com outro limiar de limpeza.

## 8. Discussão

**O que não se sustenta.** A conclusão de 2021 ("a construção via LETE gera melhores retornos") era produto do *look-ahead* e da avaliação dentro da amostra. Sem eles, nenhuma das formas de TE testadas melhora a carteira:

- não reduz o risco da GMV;
- não melhora o Sharpe contra o índice;
- não serve como regra de proteção.

Isso vale para quatro frequências, duas bases do S&P 500, a B3 e uma carteira de índices globais.

**O que se sustenta, e por quê.** A TE é uma boa medida de **fluxo de informação com atraso**. Entre bolsas que fecham em horários diferentes, ela encontra uma rede densa, estável e coerente com o relógio do mundo. A TE ingênua do TCC encontra metade dela. Entre ações do mesmo mercado, no horizonte diário, não há fluxo defasado estável para medir. Isso é coerente com mercados eficientes: o que se repete é a correlação contemporânea, que a covariância já captura.

**Por que a rede real não vira carteira.** A carteira de variância mínima precisa saber **quanto** os ativos variam juntos, não **de onde** vem a informação. Com 19 índices e 252 dias, a covariância amostral é bem estimada. A informação direcional da TE não tem onde entrar nesse problema.

Um uso natural do resultado positivo, que este trabalho não testou, é prever o retorno de abertura da Ásia a partir do fechamento das Américas com ativos negociáveis (ETFs, futuros). Isso exige aberturas confiáveis, que a base gratuita não tem.

**Lições de método:**

1. **Avaliar no período de estimação** gera resultados implausíveis que passam despercebidos quando não há comparação com um *benchmark*.
2. **A significância da TE de Rényi** por embaralhamento da fonte não é válida para séries correlacionadas. A permutação condicional ao passado do alvo corrige o problema. Este alerta vale para trabalhos que usam entropias generalizadas em redes financeiras.
3. **O pré-registro mudou conclusões.** Três previsões registradas erraram, e o DSR "positivo" só foi corretamente lido porque o critério e a comparação com o índice estavam definidos antes.

## 9. Limitações

- **Viés de sobrevivência e ausência do CRSP.** As bases do Yahoo não têm a maior parte das empresas que deixaram a bolsa: no S&P 500 antes de 2010, e na B3 em todo o período. A correção completa exigiria o CRSP, com retornos de deslistagem, ou a Bloomberg com membros históricos. **Esse acesso não estava disponível, e a revisão não o usa.**
  - Como o viés afeta igualmente todos os métodos comparados, as comparações entre eles (o objeto das conclusões) são mais confiáveis que os níveis absolutos de retorno.
  - A Etapa 6 do roteiro (refazer tudo com o CRSP) fica como trabalho futuro.
- **Qualidade dos dados gratuitos.**
  - Preços da B3 com grupamentos não ajustados, tratados por regra explícita.
  - Aberturas de índices não confiáveis, por isso não usadas.
  - Índices em moeda local, sem câmbio.
  - Ausência do CDI, por isso só comparações de risco na B3.
- **Base original** com preços sem dividendos, o que subestima os retornos das carteiras em relação ao S&P 500 Total Return.
- **Composição do S&P 500** a partir de fonte pública mantida por voluntários.
- **Poder estatístico.** "Não significativo" quer dizer ausência de evidência, não igualdade. Os testes de risco da Parte II têm muito mais poder que o teste de Sharpe da Parte I.
- **Desvios do pré-registro:**
  - **Etapa 5.** Dois adendos de limpeza de dados; o segundo foi escrito depois de uma execução inválida.
  - **Etapa 4.** Uma tentativa anterior foi interrompida, e o registro dela se perdeu. Os resultados dela não foram lidos nem usados, e os arquivos estão em `arquivo/`.
  - **Etapa 1.** A primeira conta do DSR usou a série de juros errada (corrigida e documentada).
- **A Tabela 8 da monografia** não pôde ser reproduzida, porque a etapa que converteu pesos em riqueza não foi encontrada.

## 10. Conclusão

Refeita sem informação futura e testada em cinco etapas pré-registradas, a Transferência de Entropia não melhora a construção de carteiras:

- no S&P 500, de 2001 a 2026;
- na base original do TCC;
- na B3;
- numa carteira de índices globais.

Ela funciona como **medida**: encontra o fluxo de informação entre bolsas em fusos diferentes, o contexto para o qual a LETE foi criada, e mostra quando o mercado fica mais interligado. Medir bem um fluxo de informação, porém, não garante uma carteira melhor.

A revisão também deixa ferramentas reutilizáveis:

- um *backtest* *walk-forward* auditável;
- estimadores de TE validados contra o JIDT;
- um alerta sobre a TE de Rényi;
- um protocolo de pré-registro aplicado a um projeto individual.

## Reprodutibilidade

- **Código:** todo em `codigo/`, com testes automatizados em `testes/` (13 testes; um adicional compara a TE com o JIDT quando a biblioteca está disponível).
- **Pré-registros e relatórios:** em `etapas/`.
- **Execução:** os passos estão no `README.md`.
- **Dados:** não são redistribuídos. Os scripts `codigo/baixar_dados.py` e `codigo/baixar_etapa5.py` baixam as bases públicas. A base da Bloomberg não é redistribuída.

## Referências

- Bailey, D. H.; López de Prado, M. (2014). The deflated Sharpe ratio: correcting for selection bias, backtest overfitting and non-normality. *Journal of Portfolio Management*, 40(5), 94–107.
- Barnett, L.; Barrett, A. B.; Seth, A. K. (2009). Granger causality and transfer entropy are equivalent for Gaussian variables. *Physical Review Letters*, 103, 238701.
- Billio, M.; Getmansky, M.; Lo, A. W.; Pelizzon, L. (2012). Econometric measures of connectedness and systemic risk in the finance and insurance sectors. *Journal of Financial Economics*, 104(3), 535–559.
- Burns, P.; Engle, R.; Mezrich, J. (1998). Correlations and volatilities of asynchronous data. *Journal of Derivatives*, 5(4), 7–18.
- Castro, G. F. (2021). *Construção de Redes Complexas via Transferência de Entropia para Construção de Portfólios*. Trabalho de Conclusão de Curso, Insper.
- Clark, T. E.; West, K. D. (2007). Approximately normal tests for equal predictive accuracy in nested models. *Journal of Econometrics*, 138(1), 291–311.
- Corsi, F. (2009). A simple approximate long-memory model of realized volatility. *Journal of Financial Econometrics*, 7(2), 174–196.
- DeMiguel, V.; Garlappi, L.; Uppal, R. (2009). Optimal versus naive diversification: how inefficient is the 1/N portfolio strategy? *Review of Financial Studies*, 22(5), 1915–1953.
- Diebold, F. X.; Yilmaz, K. (2012). Better to give than to receive: predictive directional measurement of volatility spillovers. *International Journal of Forecasting*, 28(1), 57–66.
- Hansen, P. R. (2005). A test for superior predictive ability. *Journal of Business & Economic Statistics*, 23(4), 365–380.
- Hansen, P. R.; Lunde, A.; Nason, J. M. (2011). The model confidence set. *Econometrica*, 79(2), 453–497.
- Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6(2), 65–70.
- Jagannathan, R.; Ma, T. (2003). Risk reduction in large portfolios: why imposing the wrong constraints helps. *Journal of Finance*, 58(4), 1651–1683.
- Jizba, P.; Kleinert, H.; Shefaat, M. (2012). Rényi's information transfer between financial time series. *Physica A*, 391(10), 2971–2989.
- Kraskov, A.; Stögbauer, H.; Grassberger, P. (2004). Estimating mutual information. *Physical Review E*, 69, 066138.
- Kritzman, M.; Li, Y.; Page, S.; Rigobon, R. (2011). Principal components as a measure of systemic risk. *Journal of Portfolio Management*, 37(4), 112–126.
- Laloux, L.; Cizeau, P.; Bouchaud, J.-P.; Potters, M. (1999). Noise dressing of financial correlation matrices. *Physical Review Letters*, 83(7), 1467–1470.
- Ledoit, O.; Wolf, M. (2004). A well-conditioned estimator for large-dimensional covariance matrices. *Journal of Multivariate Analysis*, 88(2), 365–411.
- Ledoit, O.; Wolf, M. (2008). Robust performance hypothesis testing with the Sharpe ratio. *Journal of Empirical Finance*, 15(5), 850–859.
- Ledoit, O.; Wolf, M. (2020). Analytical nonlinear shrinkage of large-dimensional covariance matrices. *Annals of Statistics*, 48(5), 3043–3065.
- Linfoot, E. H. (1957). An informational measure of correlation. *Information and Control*, 1(1), 85–89.
- Lizier, J. T. (2014). JIDT: an information-theoretic toolkit for studying the dynamics of complex systems. *Frontiers in Robotics and AI*, 1, 11.
- Lo, A. W.; MacKinlay, A. C. (1990). When are contrarian profits due to stock market overreaction? *Review of Financial Studies*, 3(2), 175–205.
- López de Prado, M. (2016). Building diversified portfolios that outperform out of sample. *Journal of Portfolio Management*, 42(4), 59–69.
- Markowitz, H. (1952). Portfolio selection. *Journal of Finance*, 7(1), 77–91.
- Marschinski, R.; Kantz, H. (2002). Analysing the information flow between financial time series. *European Physical Journal B*, 30, 275–281.
- Michaud, R. O. (1989). The Markowitz optimization enigma: is "optimized" optimal? *Financial Analysts Journal*, 45(1), 31–42.
- Newey, W. K.; West, K. D. (1987). A simple, positive semi-definite, heteroskedasticity and autocorrelation consistent covariance matrix. *Econometrica*, 55(3), 703–708.
- Novelli, L.; Wollstadt, P.; Mediano, P.; Wibral, M.; Lizier, J. T. (2019). Large-scale directed network inference with multivariate transfer entropy and hierarchical statistical testing. *Network Neuroscience*, 3(3), 827–847.
- Peralta, G.; Zareei, A. (2016). A network approach to portfolio selection. *Journal of Empirical Finance*, 38, 157–180.
- Pesaran, H. H.; Shin, Y. (1998). Generalized impulse response analysis in linear multivariate models. *Economics Letters*, 58(1), 17–29.
- Politis, D. N.; Romano, J. P. (1992). A circular block-resampling procedure for stationary data. In: LePage, R.; Billard, L. (eds.). *Exploring the Limits of Bootstrap*. New York: Wiley, 263–270.
- Politis, D. N.; Romano, J. P. (1994). The stationary bootstrap. *Journal of the American Statistical Association*, 89(428), 1303–1313.
- Pozzi, F.; Di Matteo, T.; Aste, T. (2013). Spread of risk across financial markets: better to invest in the peripheries. *Scientific Reports*, 3, 1665.
- Runge, J.; Nowack, P.; Kretschmer, M.; Flaxman, S.; Sejdinovic, D. (2019). Detecting and quantifying causal associations in large nonlinear time series datasets. *Science Advances*, 5(11), eaau4996.
- Sandoval, L. (2014a). Structure of a global network of financial companies based on transfer entropy. *Entropy*, 16(8), 4443–4482.
- Sandoval, L. (2014b). To lag or not to lag? How to compare indices of stock markets that operate on different times. *Physica A*, 403, 227–243.
- Sandoval, L. (2017). Networks of log returns and volatilities of international stock market indexes. *Journal of Network Theory in Finance*, 3(3), 1–42.
- Schreiber, T. (2000). Measuring information transfer. *Physical Review Letters*, 85(2), 461–464.
- Staniek, M.; Lehnertz, K. (2008). Symbolic transfer entropy. *Physical Review Letters*, 100, 158101.
- Wollstadt, P.; Lizier, J. T.; Vicente, R.; Finn, C.; Martínez-Zarzuela, M.; Mediano, P.; Novelli, L.; Wibral, M. (2019). IDTxl: the Information Dynamics Toolkit xl. *Journal of Open Source Software*, 4(34), 1081.

**Fontes de dados:**

- Bloomberg (base original do TCC, 2021, não redistribuída);
- Yahoo Finance (preços de ações do S&P 500 e da B3, índices e T-bill), acesso em dezembro de 2026;
- Aultman, F. J., *sp500: S&P 500 historical components* (GitHub, licença MIT).
