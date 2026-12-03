# Etapa 3 — Hipóteses registradas antes da execução

**Data do registro:** 02/12/2026, antes de qualquer cálculo desta etapa.
**Projeto:** revisão do TCC "Construção de Redes Complexas via Transferência de Entropia para Construção de Portfólios".

## Objetivo

A Etapa 1 mostrou que a TE não melhora a escolha das ações dentro da carteira. Esta etapa testa outro uso: a TE no nível do mercado inteiro, como **termômetro de crise**.

A ideia vem de Billio, Getmansky, Lo e Pelizzon (2012). Nos dados deles, a densidade de uma rede de causalidade entre instituições financeiras sobe antes das crises.

A pergunta é se a densidade da rede de TE entre as ações do S&P 500 ajuda a prever duas coisas:

- a volatilidade do mês seguinte;
- quedas fortes nos meses seguintes.

E, em caso positivo, se isso rende uma regra útil de alternar entre ações e T-bill.

O ponto central é o **controle**: a TE só agrega se prever **além** do que a própria volatilidade passada e a correlação média já preveem.

## Desenho (fixado antes de rodar)

**Base:** universo *point-in-time* do S&P 500 (Yahoo). Os filtros de elegibilidade são os do backtest (regra de *spell*, séries paradas, lista negra).

**Datas de decisão:** a cada 21 pregões, a partir do pregão 252 (início de 2001) até o fim da base. Em cada data $t$ só entram dados até $t$.

**Sinal de TE ($D_t$):**

- Rede de TE defasada ($Y_t \rightarrow X_{t+1}$) nos 252 pregões anteriores a $t$, com 3 classes de símbolos.
- Cada aresta passa por um teste de permutação da fonte, com 100 embaralhamentos, a 5%.
- $D_t$ é a fração de pares com aresta significativa. É o mesmo procedimento da carteira "Periferia" já usada.
- Sob independência, $D_t \approx 0{,}05$ por construção.

**Controles**, todos conhecidos em $t$:

- **HAR:** log da volatilidade realizada do S&P 500 TR nos últimos 5, 21 e 63 pregões.
- **Correlação média ($\bar\rho_t$):** média das correlações entre pares de ações, na mesma janela e no mesmo universo de $D_t$.
- **Absorption ratio ($AR_t$):** fração da variância explicada pelos $\lceil N/5 \rceil$ maiores autovetores da covariância, na mesma janela (Kritzman et al., 2011).

**Fora da amostra:**

- Janela expansiva.
- A primeira previsão usa 60 meses de histórico do sinal (cerca de 2006), de modo que 2008 e 2020 ficam fora da amostra.

## Hipóteses e critérios de sucesso

### H1 (principal) — volatilidade do mês seguinte

**Alvo:** $\log RV_{t \rightarrow t+21}$, a volatilidade realizada do S&P 500 TR nos 21 pregões após $t$. As observações mensais não se sobrepõem.

**Modelos:**

- **A:** HAR + $\bar\rho_t$ + $AR_t$.
- **B:** modelo A + $D_t$.

**Testes:**

- **Dentro da amostra:** coeficiente de $D_t$ com erro-padrão HAC (Newey-West, 3 defasagens).
- **Fora da amostra:** teste de Clark e West (2007), unilateral, do erro quadrático de B contra A, e o $R^2$ fora da amostra de B em relação a A.

**Sucesso:** p de Clark-West < 5% **e** $R^2$ fora da amostra de B sobre A > 0.

**Previsão registrada:** fracasso. A densidade de 252 dias se move devagar e deve carregar a mesma informação que a correlação média.

### H2 — quedas fortes nos 3 meses seguintes

**Evento:** queda de 10% ou mais do S&P 500 TR em algum momento dos 63 pregões após $t$, medida em relação ao nível em $t$.

**Modelos (logit):**

- **A:** $\log RV_{21}$ + $\bar\rho_t$ + $AR_t$.
- **B:** modelo A + $D_t$.

**Teste:** AUC fora da amostra de B menos a de A. O p-valor vem de *bootstrap* pareado das previsões, em blocos de 3 meses, com 5.000 reamostragens.

**Sucesso:** diferença de AUC > 0 com p unilateral < 5%.

**Previsão registrada:** fracasso. Há poucos episódios independentes (da ordem de 10 a 15), então o teste tem pouco poder.

### H3 — regra de proteção (ações ou T-bill)

**Regra:** em cada data $t$, se o sinal estiver acima do percentil 80 do seu próprio histórico até $t$ (janela expansiva, mínimo de 36 meses), a carteira fica em T-bill nos 21 pregões seguintes. Caso contrário, fica no S&P 500 TR.

- Custo de 10 bps por troca.
- Mesmo período fora da amostra da H1.

**Sinais comparados, com a mesma regra:**

- $D_t$ (TE);
- $RV_{21}$ (volatilidade);
- $\bar\rho_t$ (correlação média);
- $AR_t$ (*absorption ratio*).

Referência: comprar e manter o S&P 500 TR.

**Teste:** diferença de Sharpe por *bootstrap* circular em blocos de 21 dias, com 5.000 reamostragens, bilateral.

**Sucesso:** Sharpe da regra com TE significativamente maior que o de comprar e manter (p < 5%) **e** não menor que o da regra com volatilidade.

**Previsão registrada:** fracasso. A regra por volatilidade deve ser pelo menos tão boa quanto a da TE.

## Robustez (não muda o veredito)

1. Mesmas análises com $D_t$ calculado em janelas de 126 pregões, um termômetro mais rápido.
2. Variação $\Delta D_t = D_t - D_{t-1}$ no lugar do nível, como em Billio et al.

## O que não muda depois de ver os resultados

Alvos, horizonte (21 e 63 pregões), limiar de queda (10%), regra do percentil 80, início fora da amostra (60 meses), controles, parâmetros da TE (3 classes, 100 embaralhamentos, 5%), custos e testes.

Qualquer análise além destas será marcada como **exploratória** no relatório.

Todas as tentativas desta etapa entram na contagem de tentativas do projeto (DSR).
