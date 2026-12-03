# Etapa 5 — Hipóteses registradas antes da execução

**Data do registro:** 03/12/2026, depois de conferir a cobertura e a qualidade dos dados baixados e antes de qualquer cálculo de TE, rede ou carteira.
**Projeto:** revisão do TCC "Construção de Redes Complexas via Transferência de Entropia para Construção de Portfólios".

## Objetivo

Testar a TE onde ela tem motivo teórico para funcionar:

- **(A) Índices de bolsas em fusos diferentes.** Quando Tóquio fecha, Nova York ainda não abriu. A informação flui de um mercado para o outro com atraso de horas, e uma medida direcional deveria captar isso. É o caso que motivou a LETE de Sandoval.
- **(B) Mercado brasileiro.** O desenho das Etapas 1 e 2 é repetido num mercado emergente, menos líquido, para ver se o resultado negativo do S&P 500 se generaliza.

## Dados (baixados em 03/12/2026, `baixar_etapa5.py`)

**Índices.** 19 índices de fechamento, em moeda local, de 2000 a 2026:

| Bloco | Índices |
|---|---|
| Ásia e Oceania (A) | Nikkei, Hang Seng, Xangai, ASX 200, KOSPI, Taiwan, Sensex, STI, Jacarta |
| Europa (E) | FTSE 100, DAX, CAC 40, IBEX, SMI, AEX |
| Américas (M) | S&P 500, TSX, Ibovespa, IPC México |

Ficam de fora:

- o Euro Stoxx 50, que só começa em 2007;
- o Merval, que veio com um único dia;
- o Dow Jones e o Nasdaq, quase iguais ao S&P 500 e no mesmo horário;
- o VIX, que não é um índice de preço.

**Limitações dos índices:**

- As aberturas não são confiáveis para vários índices (no FTSE, 95% das "aberturas" repetem o fechamento anterior), por isso só os fechamentos são usados.
- **Calendário:** dias de pregão do S&P 500. Cada índice entra com seu último fechamento até a data, e os feriados viram retorno zero.
- Os retornos estão em moeda local, o que equivale aproximadamente a um investidor com proteção cambial.

**B3.** 94 ações com dados no Yahoo: 30 desde 2000 e cerca de 60 a partir de 2010. O Ibovespa entra como mercado.

**Limitação da B3:** não há composição histórica gratuita. As 40 ações que saíram da bolsa ou mudaram de código não têm dados. **Há viés de sobrevivência.** Ele afeta pouco as comparações de risco entre estimadores no mesmo universo, mas os retornos absolutos não devem ser interpretados. O CDI não baixou; por isso, nesta etapa, as comparações são só de risco.

## Alinhamento pelos fusos

A ordem de fechamento num mesmo dia é Ásia → Europa → Américas.

Para um alvo $X$ no dia $t$, a fonte $Y$ entra com o **último retorno de $Y$ já fechado antes do fechamento de $X$**:

- $Y_t$, se o bloco de $Y$ fecha antes do bloco de $X$ no mesmo dia (A→E, A→M, E→M);
- $Y_{t-1}$, caso contrário (M→A, M→E, E→A e pares do mesmo bloco).

A TE "ingênua" (como no TCC) usa sempre $Y_{t-1}$.

## Hipóteses e critérios de sucesso

### H1 (A) — a TE alinhada encontra uma rede forte e estável entre os índices?

**Medida:** TE de Shannon em tercis com histórico de 1 dia ($X_{t-1}$) e a fonte alinhada. Fonte embaralhada 100 vezes, aresta se $p \leq 0{,}05$.

**Janelas:** anuais e sem sobreposição (252 pregões), 2001–2026. São 342 pares direcionados por janela.

**Sucesso:**

- densidade em excesso média > 0 (t HAC, p < 5%);
- persistência média > 1 (t HAC, p < 5%), com a mesma definição das Etapas 2 e 4.

**Previsão registrada:** **sucesso.** Também prevejo, de forma descritiva, que as arestas entre blocos seguindo o relógio (A→E, E→M, M→A) sejam mais densas que as do mesmo bloco, e que a TE ingênua tenha densidade menor que a alinhada.

### H2 (A) — a LETE alinhada melhora a carteira de índices?

**Carteira:** variância mínima *long-only* dos 19 índices, rebalanceamento trimestral, janela de 252 pregões, 10 bps por lado, 2001–2026.

**Estimadores:**

| Estimador | Descrição |
|---|---|
| Markowitz amostral | covariância dos retornos diários |
| Sincronizado | $\Sigma_0 + \Gamma_1 + \Gamma_1'$ (correção por assincronia com 1 defasagem, como em Burns, Engle e Mezrich, 1998), projetado para PSD |
| Ledoit-Wolf | encolhimento linear |
| LETE corrigida | a da Etapa 1, só contemporânea; ignora os fusos |
| **LETE alinhada** | informação $I_{ij} = \mathrm{ETE}(i_t, j_t) + \mathrm{ETE}(j_{t-1} \rightarrow i_t \mid i_{t-1})$, onde $j$ fecha depois de $i$, convertida em correlação de Linfoot com o sinal da correlação sincronizada. Projeção PSD; volatilidades diárias |
| 1/N | pesos iguais |

**Perda:** quadrado do retorno **semanal** da carteira (5 pregões, sem sobreposição). O retorno semanal reduz o efeito da assincronia na própria medida de risco.

**Testes:** MCS a 10% (T_max, *bootstrap* em blocos de 4 semanas, 5.000 reamostragens). Também HAC para LETE alinhada contra LETE corrigida e contra o sincronizado.

**Sucesso ("a LETE faz sentido aqui"):** LETE alinhada no MCS **e** Markowitz amostral fora.

**Previsões registradas:**

- **Fracasso** no critério principal: com 19 ativos e 252 dias, a covariância amostral é boa.
- A LETE alinhada terá risco **menor** que a LETE corrigida, porque o alinhamento importa.
- Ela **não** será melhor que o estimador sincronizado.

### H3 (B) — rede estável entre ações da B3?

Desenho da Etapa 2: pares de anos consecutivos sem sobreposição, **20** ações elegíveis nas duas janelas (sorteio com semente fixa), sem séries paradas.

**Métodos** (com Holm entre os três):

- M0: TE em tercis;
- G1: Granger bivariado;
- G2: Granger condicionado ao Ibovespa.

**Sucesso:** persistência > 1 com p de Holm < 5%.

**Previsão registrada:** fracasso, como nos EUA.

### H4 (B) — a TE melhora a carteira de baixo risco na B3?

Desenho da Etapa 1:

- **Universo:** ações com a janela de 252 pregões completa e menos de 20% de retornos zero.
- **Carteira:** rebalanceamento trimestral, 10 bps.
- **Carteiras:** Markowitz amostral, Ledoit-Wolf, Ledoit-Wolf não linear, LETE original (sem *look-ahead*), LETE corrigida, 1/N.
- **Perda:** $r_t^2$ diário.
- **Teste:** MCS a 10%, *bootstrap* em blocos de 21 dias, 5.000 reamostragens.

**Sucesso:** LETE (original ou corrigida) no MCS **e** Markowitz amostral fora.

**Previsão registrada:** fracasso.

## O que não muda depois de ver os resultados

Lista de índices, blocos e regra de alinhamento, calendário, parâmetros da TE (tercis, 100 embaralhamentos na H1; os da Etapa 1 na H2 e na H4), perda semanal na H2, tamanho da amostra na H3 (20 ações), critérios e testes.

Qualquer análise além destas será marcada como **exploratória**. Todas as carteiras entram na contagem do projeto (DSR).

## Adendo (03/12/2026, antes de qualquer cálculo da parte B)

Os resultados de H1 e H2 já tinham sido calculados quando este adendo foi escrito. Ele trata **só** da limpeza dos dados da B3 e não muda nada em H1 e H2.

Ao conferir os preços da B3, encontrei retornos diários impossíveis, como +102.000% (OIBR3) e +69.000% (GFSA3). São grupamentos de ações não ajustados pelo Yahoo.

**Regra acrescentada, válida para H3 e H4:** uma ação fica fora de uma janela se tiver **algum retorno diário com |r| > 50%** nos 252 pregões dela, além dos filtros já registrados:

- janela completa;
- no máximo 20% de retornos zero;
- volatilidade anual de pelo menos 5%.

Quedas ou altas reais acima de 50% num dia são raras entre as ações do Ibovespa. A regra é conservadora e foi fixada antes de ver qualquer resultado da parte B.

## Adendo 2 (03/12/2026, escrito DEPOIS de uma primeira execução da H4)

**O que aconteceu.** A primeira execução da H4 deu volatilidade anual de 120% a 450%. Os retornos absurdos foram filtrados na janela de estimação, mas não no período em que a carteira é mantida. Um único erro de preço lá dentro, como +102.000% em OIBR3 no dia 15/05/2007, domina a perda.

Esses números não medem risco e foram descartados. **Esta regra foi escrita depois de ver aquele resultado inválido**, e o relatório diz isso.

**Regra:** na **simulação** das carteiras da H4, todo retorno diário com |r| > 50% (75 eventos em 26 ações, a maioria antes de 2008) é tratado como erro de dado e vale zero.

- A seleção do universo em cada janela continua usando os retornos brutos, com a regra do primeiro adendo.
- A H3 não muda.
- Algumas variações reais acima de 50% (raras, em ações de centavos) também são zeradas. É o custo de não ter preços auditados.

**Robustez reportada:** a mesma H4 com o limiar de 30% no lugar de 50%.
