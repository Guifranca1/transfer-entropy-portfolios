# Metodologia da TE, da LETE e das carteiras

Este documento explica, passo a passo, como o projeto mede a Transferência de Entropia (TE), como constrói as três versões da LETE e as demais matrizes de risco, como monta e mantém as carteiras e como compara os resultados.

As redes (arestas, métricas dos nós, densidade, persistência e desenho) estão no documento irmão, [`METODOLOGIA_REDES.md`](METODOLOGIA_REDES.md). Os resultados estão no [artigo](../ARTIGO.md) e nos relatórios das [etapas](../etapas/).

## Sumário

1. [Mapa: onde está cada coisa no código](#1-mapa-onde-está-cada-coisa-no-código)
2. [Dados de entrada e notação](#2-dados-de-entrada-e-notação)
3. [Transferência de Entropia](#3-transferência-de-entropia)
4. [As três versões da LETE](#4-as-três-versões-da-lete)
5. [Outras formas de medir a TE (Etapa 2)](#5-outras-formas-de-medir-a-te-etapa-2)
6. [Matrizes de risco comparadas](#6-matrizes-de-risco-comparadas)
7. [Otimização das carteiras](#7-otimização-das-carteiras)
8. [Protocolo do *backtest*](#8-protocolo-do-backtest)
9. [Avaliação estatística](#9-avaliação-estatística)
10. [Validação do código](#10-validação-do-código)
11. [Referências](#11-referências)

---

## 1. Mapa: onde está cada coisa no código

| Tema | Função | Arquivo |
|---|---|---|
| Discretização (tercis; passo fixo do TCC) | `simbolizar_quantis`, `simbolizar_passo` | `codigo/te_rapida.py` |
| TE de todos os pares | `matriz_te_blas` (rápida), `matriz_te` (referência) | `codigo/te_rapida.py` |
| TE efetiva e p-valor | `matriz_ete` | `codigo/te_rapida.py` |
| LETE original do TCC (sem *look-ahead*) | `cov_lete_original` | `codigo/metodos.py` |
| LETE corrigida | `cov_lete_corrigida` | `codigo/metodos.py` |
| LETE alinhada aos fusos | `cov_lete_alinhada`, `te_alinhada` | `codigo/etapa5_indices.py` |
| Volatilidade, ordinal, Rényi, Kraskov | `medida`, `matriz_te_renyi`, `simbolizar_ordinal`, `kraskov` | `codigo/te_medidas.py` |
| Covariâncias amostral, Ledoit-Wolf, não linear, RMT | `cov_amostral`, `cov_ledoit_wolf`, `cov_ledoit_wolf_nao_linear`, `cov_rmt_corte` | `codigo/metodos.py` |
| Covariância sincronizada | `cov_sincronizada` | `codigo/etapa5_indices.py` |
| HRP | `pesos_hrp` | `codigo/metodos.py` |
| Projeção PSD e normalização | `projetar_psd`, `para_correlacao` | `codigo/metodos.py` |
| Otimização (GMV e alvos) e corte top-5 | `carteiras_fronteira`, `top5` | `codigo/metodos.py` |
| *Backtest* (janelas, universo, pesos) | `calcular_janela`, `universo_em` | `codigo/backtest.py` |
| Simulação, custos e métricas | `simular`, `metricas` | `codigo/avaliar.py` |
| *Bootstrap* do Sharpe | `bootstrap_dif_sharpe` | `codigo/avaliar.py` |
| MCS, SPA, HAC + Holm, DSR | `avaliar_etapa`, `teste_hac`, `holm`, `sharpe_deflacionado` | `codigo/etapa1.py` |
| HAR, Clark-West, AUC, regra de proteção | `h1_volatilidade`, `h2_quedas`, `h3_regra` | `codigo/etapa3_testes.py` |

## 2. Dados de entrada e notação

| Símbolo | Significado | No código |
|---|---|---|
| $r_{i,t}$ | retorno simples diário do ativo $i$: $P_{i,t}/P_{i,t-1} - 1$, com preço ajustado | `ret` |
| $T = 252$ | tamanho da janela de estimação (pregões anteriores à decisão) | `JANELA` |
| $N$ | número de ativos elegíveis na janela | `len(univ)` |
| $s_{i,t}$ | símbolo (classe) do retorno, de 0 a $k-1$ | `S` |
| $k = 3$ | número de classes (tercis); sensibilidade com 2 e 5 | `K` |
| $N_R$ | número de embaralhamentos para ETE e p-valor | `NR` |
| $\hat\mu_i$, $\hat\sigma_i$ | média e desvio-padrão do ativo $i$ na janela | `mu`, `R.std` |
| $w_i$ | peso do ativo $i$ na carteira | `W` |
| $r^f_t$ | taxa livre de risco diária: T-bill de 13 semanas (^IRX) / 100 / 252 | `rf` |

**Discretização.** Cada série vira tercis pelos quantis do próprio ativo na janela: dias de queda forte (0), intermediários (1) e de alta forte (2). Os detalhes e a comparação com o passo fixo do TCC estão em [`METODOLOGIA_REDES.md`, Seção 2](METODOLOGIA_REDES.md#2-da-série-de-preços-ao-símbolo).

## 3. Transferência de Entropia

### 3.1 Definição

A TE de uma fonte $Y$ para um alvo $X$ (Schreiber, 2000) mede quanto o passado de $Y$ reduz a incerteza sobre o próximo valor de $X$, **além** do que o passado do próprio $X$ já explica. Com histórico de um passo, ela é a informação mútua condicional, em bits:

$$
TE_{Y\to X} = I(X_{t+1};\, Y_t \mid X_t) = \sum_{a,b,c} p(a,b,c)\,\log_2\frac{p(a,b,c)\,p(b)}{p(a,b)\,p(b,c)},
\qquad a = x_{t+1},\ b = x_t,\ c = y_t .
$$

**Propriedades usadas no projeto:**

- é zero quando $X_{t+1}$ independe de $Y_t$ dado $X_t$;
- não supõe linearidade;
- é direcional: $TE_{Y\to X} \neq TE_{X\to Y}$;
- para variáveis gaussianas, equivale à causalidade de Granger (Barnett, Barrett e Seth, 2009).

### 3.2 Estimação por contagens

As probabilidades são frequências na janela. Para os $N^2$ pares de uma vez, `matriz_te_blas` faz um único produto de matrizes de indicadores e obtém todas as contagens $n(i, a, b, j, c)$. Uma matriz de 500 × 500 pares sai em cerca de 0,2 s.

### 3.3 TE efetiva (ETE) e significância

Com 251 observações, a TE por contagens é positiva mesmo sem dependência. O viés é removido (Marschinski e Kantz, 2002) subtraindo a TE média com a **fonte embaralhada**, mantendo intactos o alvo e o passado dele:

$$
ETE_{Y\to X} = TE_{Y\to X} - \frac{1}{N_R}\sum_{r=1}^{N_R} TE_{Y^{(r)}\to X}.
$$

Os mesmos embaralhamentos dão o p-valor de permutação, usado nas redes:

$$
p = \frac{1 + \sum_{r=1}^{N_R}\mathbf{1}\left[TE_{Y^{(r)}\to X} \ge TE_{Y\to X}\right]}{N_R + 1}.
$$

### 3.4 Três alinhamentos da fonte

| Modo | Fonte | O que mede |
|---|---|---|
| defasado | $Y_t$ | influência do dia anterior (a TE de Schreiber) |
| contemporâneo | $Y_{t+1}$ | dependência no mesmo dia, dado o passado do alvo |
| alinhado aos fusos | $Y_{t+1}$ se $Y$ fecha antes de $X$ no mesmo dia; senão $Y_t$ | último retorno de $Y$ já conhecido quando $X$ fecha |

## 4. As três versões da LETE

A LETE é a ideia central do TCC: usar a TE para montar a matriz de risco da otimização no lugar da covariância. O projeto compara três versões.

### 4.1 LETE original do TCC (`cov_lete_original`)

Réplica fiel do script MATLAB `CovarLETE`. A única mudança é usar só dados da janela de estimação, sem *look-ahead*.

1. **Série aumentada.** Para cada dia, junta o retorno de amanhã e o de hoje: $AF_t = [\,r_{t+1},\ r_t\,]$, com $2N$ colunas.
2. **Discretização** com passo fixo de 0,5 sobre retornos decimais. Na prática, isso gera duas classes: $r \le 0$ e $r > 0$.
3. **TE defasada** entre todas as $2N$ colunas.
4. **Correção de viés** com **uma única** permutação de todas as colunas ($N_R = 1$, no código original sem semente).
5. **Bloco [defasada ← original]** da matriz: alvo $r_{i,t}$ (cópia defasada), fonte $r_{j,t+1}$. Com a indexação do código, isso equivale a

$$
LETE_{j\to i} = I(r_{i,t+1};\ r_{j,t+1} \mid r_{i,t}),
$$

   isto é, dependência **no mesmo dia**, não influência de um dia para o outro.

6. **Matriz de risco.** $C_{ij} = LETE_{ij}\,\hat\sigma_i\hat\sigma_j$, simetrizada como $(C + C^\top)/2$.

**O que essa construção faz na prática:**

- **Diagonal.** Perto de 1 bit (a entropia condicional do sinal), enquanto fora da diagonal os valores são de centésimos. A otimização se aproxima de uma ponderação pelo inverso da variância, com carteiras muito diversificadas (75 ativos efetivos, contra 15 de Markowitz).
- **Sem sinal.** Correlações de +0,6 e −0,6 recebem o mesmo valor. A matriz não distingue proteção (*hedge*) de risco.
- **Unidade.** Bits × retorno², sem interpretação como covariância.
- **Matriz não semidefinida positiva.** O otimizador do projeto projeta a matriz antes de resolver.

### 4.2 LETE corrigida (`cov_lete_corrigida`)

Mantém a ideia (usar informação em vez de correlação linear), mas corrige a construção:

1. **Tercis por ativo**, no lugar do sinal.
2. **ETE contemporânea** (a grandeza que a LETE de fato mede), com $N_R = 100$ embaralhamentos da fonte e semente fixa.
3. **Simetrização e conversão para nats:** $I_{ij} = \ln 2 \cdot \max\left(\tfrac{ETE_{ij} + ETE_{ji}}{2},\ 0\right)$.
4. **Escala de correlação pelo coeficiente de Linfoot (1957)**, com o sinal da correlação de Pearson:

$$
r^{I}_{ij} = \mathrm{sinal}(\rho_{ij})\,\sqrt{1 - e^{-2 I_{ij}}}.
$$

   Para normais bivariadas, $I = -\tfrac12\ln(1-\rho^2)$, e então $r^I = \rho$: a medida coincide com a correlação no caso linear.

5. **Projeção na matriz semidefinida positiva mais próxima.** Autovalores negativos viram $10^{-10}$, e a matriz é renormalizada para ter diagonal 1.
6. **Covariância:** $\Sigma^I = D\,R^I\,D$, com $D = \mathrm{diag}(\hat\sigma_1, \ldots, \hat\sigma_N)$.

### 4.3 LETE alinhada aos fusos (`cov_lete_alinhada`, Etapa 5)

É a versão para o caso que motivou a LETE (Sandoval, 2014b): mercados que fecham em horários diferentes. Para um par em que $i$ fecha **antes** de $j$ (por exemplo, Tóquio e Nova York), há dois canais de informação:

- no mesmo dia: $ETE(i_t, j_t)$, a parte contemporânea;
- o fechamento de $j$ ontem chega a $i$ hoje: $ETE(j_{t-1} \to i_t \mid i_{t-1})$.

$$
I_{ij} = \tfrac12\left[ETE^{\,\text{mesmo dia}}_{ij} + ETE^{\,\text{mesmo dia}}_{ji}\right] + ETE(j_{t-1}\to i_t \mid i_{t-1}).
$$

Para pares da mesma região, só a parte do mesmo dia entra. Depois, os passos 4 a 6 da LETE corrigida se repetem, mas o sinal vem da **correlação sincronizada** (Seção 6), não da correlação de Pearson.

### 4.4 Comparação

| | LETE original | LETE corrigida | LETE alinhada |
|---|---|---|---|
| Símbolos | sinal do retorno | tercis | tercis |
| Grandeza | TE contemporânea (sem saber) | ETE contemporânea | ETE do mesmo dia + defasada pelo relógio |
| Correção de viés | 1 permutação, sem semente | 100 permutações, semente fixa | 100 permutações, semente fixa |
| Sinal | não tem | Pearson | correlação sincronizada |
| Escala | bits × σᵢσⱼ | correlação de Linfoot | correlação de Linfoot |
| PSD | não | projeção | projeção |
| Onde foi testada | S&P 500, base original, B3 | S&P 500, base original, B3, índices | 19 índices globais |
| Resultado | risco **maior** que Markowitz | empata com Markowitz | empata com Markowitz |

## 5. Outras formas de medir a TE (Etapa 2)

Todas são TE defasada com histórico de 1 dia e o mesmo teste de permutação, para comparar com a referência (M0, retornos em tercis).

| Código | Medida | Como é calculada | Referência |
|---|---|---|---|
| M1 | TE da volatilidade | tercis de $\lvert r\rvert$ em vez de $r$ | — |
| M2 | TE ordinal | cada dia vira o padrão de ordem dos últimos 3 retornos (6 símbolos possíveis) | Staniek e Lehnertz (2008) |
| M3 | TE de Rényi, $\alpha = 0{,}5$ | distribuições de escolta; dá mais peso aos estados raros | Jizba, Kleinert e Shefaat (2012) |
| M4 | Kraskov (KSG) | retornos contínuos padronizados, 4 vizinhos, pelo JIDT | Kraskov et al. (2004); Lizier (2014) |

**TE de Rényi**, com $\rho_\alpha$ = distribuição de escolta ($p^\alpha$ normalizada):

$$
TE^{(\alpha)}_{Y\to X} = \frac{1}{1-\alpha}\,\log_2 \frac{\sum_b \rho_\alpha(b) \sum_a p(a\mid b)^\alpha}{\sum_{b,c} \rho_\alpha(b,c) \sum_a p(a\mid b,c)^\alpha}.
$$

Quando $\alpha \to 1$, converge para a TE de Shannon (teste `test_medidas_etapa2`).

**Cuidado descoberto na Etapa 2.** A TE de Rényi **não** é uma informação mútua condicional. Embaralhar a fonte destrói a correlação do mesmo dia entre fonte e alvo, e isso basta para o Rényi apontar arestas falsas: 29% em simulações com correlação de 0,6.

A correção é embaralhar a fonte só entre dias em que o alvo estava no mesmo estado passado (`significancia_condicional`), o que preserva a correlação contemporânea.

## 6. Matrizes de risco comparadas

Todas são estimadas só com os 252 pregões anteriores à decisão.

| Estimador | Construção | Referência | Etapas |
|---|---|---|---|
| **Markowitz amostral** | covariância amostral dos retornos diários | Markowitz (1952) | todas |
| **Ledoit-Wolf** | combinação da covariância amostral com um múltiplo da identidade (variâncias iguais, covariâncias zero), com intensidade ótima estimada (`sklearn`) | Ledoit e Wolf (2004) | todas |
| **Ledoit-Wolf não linear** | encolhe cada autovalor separadamente pela fórmula analítica (porte do código dos autores) | Ledoit e Wolf (2020) | 1, 5 |
| **Limpeza RMT** | autovalores da correlação abaixo do limite de Marchenko-Pastur, $\lambda_+ = (1 + \sqrt{N/T})^2$, viram a média deles (o traço se mantém) | Laloux et al. (1999) | 1 |
| **Sincronizada** | $\Sigma_0 + \Gamma_1 + \Gamma_1^\top$, com $\Gamma_1$ = covariância entre $r_t$ e $r_{t-1}$; corrige a assincronia entre mercados; projeção PSD | Burns, Engle e Mezrich (1998) | 5 |
| **LETE original, corrigida e alinhada** | Seção 4 | Sandoval (2014b, 2017) | 1, 5 |
| **HRP** | não usa otimização: agrupamento hierárquico pela distância $\sqrt{(1-\rho)/2}$ e divisão do risco por bissecção | López de Prado (2016) | 1 |
| **Periferia da rede de TE** | variância mínima com Ledoit-Wolf entre os 20% de ativos menos conectados na rede de TE | Pozzi et al. (2013) | Parte I, 1, 2 |
| **1/N** | pesos iguais | DeMiguel et al. (2009) | todas |

## 7. Otimização das carteiras

**Variância mínima global (GMV).** É a carteira principal de todas as etapas.

$$
\min_w\ w^\top \Sigma\, w \quad \text{sujeito a} \quad \mathbf{1}^\top w = 1,\quad 0 \le w_i \le 1 .
$$

**Níveis "moderada" e "tomadora"** (Parte I). Exigem um retorno esperado mínimo, com restrição de **desigualdade**:

$$
\hat\mu^\top w \ \ge\ r_{GMV} + q\,(\max_i \hat\mu_i - r_{GMV}), \qquad q = 0{,}25 \text{ e } 0{,}5 .
$$

A desigualdade evita o ramo ineficiente da fronteira. O TCC não documentou esses níveis; esta é uma definição da revisão.

**Detalhes numéricos:**

- toda matriz é projetada para PSD e dividida pela média da diagonal antes de resolver;
- o problema é quadrático convexo, resolvido com CVXPY + Clarabel;
- pesos residuais negativos são zerados e os pesos, renormalizados.

**Corte top-5** (procedimento do TCC). A carteira fica só com os 5 maiores pesos, renormalizados. Foi reportado como sensibilidade: não melhora nenhuma carteira e piora as moderadas e tomadoras.

## 8. Protocolo do *backtest*

1. **Datas de decisão.** A cada 63 pregões (trimestral, cenário principal), a partir do pregão 252. Na robustez, também 252, 126 e 21.
2. **Universo** (só informação disponível na data):
   - membros do S&P 500 no dia;
   - com a janela completa;
   - excluídos os tickers reaproveitados por outra empresa;
   - excluídas as séries paradas (mais de 20% de dias sem variação ou volatilidade abaixo de 5% ao ano);
   - excluída a série emendada (EP).
3. **Estimação.** Todas as matrizes e médias usam só $[h-252,\ h)$.
4. **Manutenção.** Os pesos variam com os preços até a próxima decisão (*buy-and-hold*). Ações que saem da bolsa no meio do período viram caixa a retorno zero.
5. **Custos.** 10 pontos-base por lado sobre o giro. No dia do rebalanceamento: $r \leftarrow (1+r)(1 - 0{,}001 \cdot 2 \cdot \text{giro}) - 1$, com $\text{giro} = \tfrac12\sum_i \lvert w_i^{novo} - w_i^{antigo}\rvert$.
6. **Métricas:**
   - CAGR e volatilidade anualizada ($\sqrt{252}$);
   - Sharpe sobre o T-bill;
   - pior queda (*drawdown*);
   - giro anual;
   - número efetivo de ativos, $1/\sum_i w_i^2$.
7. **Benchmarks.** S&P 500 Total Return e 1/N.

## 9. Avaliação estatística

| Teste | Pergunta | Parâmetros | Onde |
|---|---|---|---|
| ***Bootstrap* da diferença de Sharpe** | o Sharpe de uma carteira difere do de Markowitz? | blocos circulares de 21 dias, 2.000 reamostragens, IC por percentis, p bilateral (Politis e Romano, 1992; Ledoit e Wolf, 2008) | Parte I; Etapa 3 (5.000) |
| **Model Confidence Set** | quais carteiras têm o menor risco, estatisticamente empatadas? | perda $L_t = r_t^2$; estatística $T_{max}$; *bootstrap* estacionário, bloco médio de 21 dias (4 semanas na carteira de índices da Etapa 5, que usa perda semanal); 5.000 reamostragens; 10% (Hansen, Lunde e Nason, 2011) | Etapas 1, 5 |
| **SPA de Hansen** | alguma carteira tem risco menor que a referência? | mesma perda e *bootstrap* (Hansen, 2005) | Etapa 1 |
| **Diferenças pareadas com HAC + Holm** | a carteira A tem perda média diferente da B? | erro-padrão de Newey-West (21 defasagens; 4 na perda semanal da Etapa 5), correção de Holm para comparações múltiplas | Etapas 1, 2, 5 |
| **Deflated Sharpe Ratio** | o melhor Sharpe sobrevive ao número de tentativas? | todas as configurações do projeto; corrige assimetria e curtose (Bailey e López de Prado, 2014) | Etapa 1 |
| **HAR + Clark-West** | um sinal melhora a previsão da volatilidade do mês seguinte? | HAR com volatilidade de 5, 21 e 63 dias (Corsi, 2009) + controles; fora da amostra com janela expansiva; Clark e West (2007), unilateral | Etapas 2, 3, 4 |
| **AUC com *bootstrap*** | um sinal melhora a previsão de quedas ≥ 10% em 3 meses? | logit; *bootstrap* pareado em blocos de 3 meses | Etapa 3 |
| **Persistência das arestas** | a rede se repete de um ano para o outro? | ver [`METODOLOGIA_REDES.md`, Seção 6](METODOLOGIA_REDES.md#6-métricas-da-rede) | Etapas 2, 4, 5 |

**Deflated Sharpe Ratio em detalhe.** Com $V$ = variância dos Sharpes das $N$ tentativas e $\gamma$ = constante de Euler-Mascheroni, o Sharpe máximo esperado só por acaso é

$$
SR_0 = \sqrt{V}\left[(1-\gamma)\,\Phi^{-1}\!\left(1 - \tfrac{1}{N}\right) + \gamma\,\Phi^{-1}\!\left(1 - \tfrac{1}{N e}\right)\right].
$$

O DSR é a probabilidade de o Sharpe observado superar $SR_0$, ajustada pela assimetria ($g_3$) e pela curtose ($g_4$) dos retornos:

$$
DSR = \Phi\!\left(\frac{(\widehat{SR} - SR_0)\sqrt{T-1}}{\sqrt{1 - g_3\,\widehat{SR} + \tfrac{g_4 - 1}{4}\,\widehat{SR}^2}}\right).
$$

**Pré-registro.** Em cada etapa, as hipóteses, os critérios de sucesso, os parâmetros e os testes acima foram escritos **antes** dos cálculos, em `etapas/HIPOTESES_ETAPA<n>.md`. Mudanças posteriores entraram como adendos datados.

## 10. Validação do código

| Verificação | Resultado |
|---|---|
| TE contra o valor teórico de um canal binário | coincide (`test_te_valor_analitico`) |
| Três implementações da TE (laço, vetorizada, BLAS) | coincidem (`test_vetorizada_igual_referencia_e_blas`) |
| TE contra o JIDT (Lizier, 2014) | diferença ≤ $10^{-12}$ bits (`test_te_igual_jidt`) |
| LETE original = TE contemporânea | confirmado (`test_lete_original_e_te_contemporanea`) |
| LETE original sem sinal; LETE corrigida recupera o sinal e é PSD | confirmado (`test_cegueira_ao_sinal_da_lete_original`, `test_lete_corrigida_recupera_sinal_e_e_psd`) |
| Passo de 0,5 do TCC = sinal do retorno | confirmado (`test_discretizacao_original_vira_sinal`) |
| Rényi → Shannon com $\alpha \to 1$; permutação condicional detecta acoplamento real | confirmado (`test_medidas_etapa2`) |
| Ledoit-Wolf não linear contra um estimador oráculo | erro de Frobenius próximo ao do oráculo e menor que o do Ledoit-Wolf linear (N = 100 e 400) |
| Réplica do TCC com a base original | primeira carteira moderada reproduzida exatamente; 24 retornos das tabelas = janela de estimação (`verifica_tcc.py`) |

## 11. Referências

- Bailey, D. H.; López de Prado, M. (2014). The deflated Sharpe ratio. *Journal of Portfolio Management*, 40(5), 94–107.
- Barnett, L.; Barrett, A. B.; Seth, A. K. (2009). Granger causality and transfer entropy are equivalent for Gaussian variables. *Physical Review Letters*, 103, 238701.
- Burns, P.; Engle, R.; Mezrich, J. (1998). Correlations and volatilities of asynchronous data. *Journal of Derivatives*, 5(4), 7–18.
- Clark, T. E.; West, K. D. (2007). Approximately normal tests for equal predictive accuracy in nested models. *Journal of Econometrics*, 138(1), 291–311.
- Corsi, F. (2009). A simple approximate long-memory model of realized volatility. *Journal of Financial Econometrics*, 7(2), 174–196.
- DeMiguel, V.; Garlappi, L.; Uppal, R. (2009). Optimal versus naive diversification. *Review of Financial Studies*, 22(5), 1915–1953.
- Hansen, P. R. (2005). A test for superior predictive ability. *Journal of Business & Economic Statistics*, 23(4), 365–380.
- Hansen, P. R.; Lunde, A.; Nason, J. M. (2011). The model confidence set. *Econometrica*, 79(2), 453–497.
- Jizba, P.; Kleinert, H.; Shefaat, M. (2012). Rényi's information transfer between financial time series. *Physica A*, 391(10), 2971–2989.
- Kraskov, A.; Stögbauer, H.; Grassberger, P. (2004). Estimating mutual information. *Physical Review E*, 69, 066138.
- Laloux, L.; Cizeau, P.; Bouchaud, J.-P.; Potters, M. (1999). Noise dressing of financial correlation matrices. *Physical Review Letters*, 83(7), 1467–1470.
- Ledoit, O.; Wolf, M. (2004). A well-conditioned estimator for large-dimensional covariance matrices. *Journal of Multivariate Analysis*, 88(2), 365–411.
- Ledoit, O.; Wolf, M. (2008). Robust performance hypothesis testing with the Sharpe ratio. *Journal of Empirical Finance*, 15(5), 850–859.
- Ledoit, O.; Wolf, M. (2020). Analytical nonlinear shrinkage of large-dimensional covariance matrices. *Annals of Statistics*, 48(5), 3043–3065.
- Linfoot, E. H. (1957). An informational measure of correlation. *Information and Control*, 1(1), 85–89.
- Lizier, J. T. (2014). JIDT. *Frontiers in Robotics and AI*, 1, 11.
- López de Prado, M. (2016). Building diversified portfolios that outperform out of sample. *Journal of Portfolio Management*, 42(4), 59–69.
- Markowitz, H. (1952). Portfolio selection. *Journal of Finance*, 7(1), 77–91.
- Marschinski, R.; Kantz, H. (2002). Analysing the information flow between financial time series. *European Physical Journal B*, 30, 275–281.
- Newey, W. K.; West, K. D. (1987). A simple, positive semi-definite, heteroskedasticity and autocorrelation consistent covariance matrix. *Econometrica*, 55(3), 703–708.
- Politis, D. N.; Romano, J. P. (1992). A circular block-resampling procedure for stationary data. In: *Exploring the Limits of Bootstrap*. Wiley, 263–270.
- Pozzi, F.; Di Matteo, T.; Aste, T. (2013). Spread of risk across financial markets: better to invest in the peripheries. *Scientific Reports*, 3, 1665.
- Sandoval, L. (2014b). To lag or not to lag? How to compare indices of stock markets that operate on different times. *Physica A*, 403, 227–243.
- Sandoval, L. (2017). Networks of log returns and volatilities of international stock market indexes. *Journal of Network Theory in Finance*, 3(3), 1–42.
- Schreiber, T. (2000). Measuring information transfer. *Physical Review Letters*, 85(2), 461–464.
- Staniek, M.; Lehnertz, K. (2008). Symbolic transfer entropy. *Physical Review Letters*, 100, 158101.
