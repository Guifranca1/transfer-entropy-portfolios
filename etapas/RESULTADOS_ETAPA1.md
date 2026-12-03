# Etapa 1 — Resultados contra as hipóteses registradas

**Data:** 02/12/2026.
**Registro prévio:** `HIPOTESES_ETAPA1.md` (mesma data, antes de qualquer cálculo).
**Código:** `codigo/etapa1.py`, `codigo/fig_etapa1.py`.
**Saídas:** `resultados/etapa1/yahoo_trimestral/` e `resultados/etapa1/base_original_trimestral/`.

Tudo o que não estava no registro prévio está marcado como **exploratório**.

## Resumo em quatro linhas

1. **H1:** nenhum método de Transferência de Entropia passa no critério "a TE ajuda no risco", nas duas bases. A covariância amostral continua entre as melhores em risco. A previsão registrada errou nesse ponto: o que saiu do conjunto foi o Ledoit-Wolf não linear (só na base Yahoo).
2. **H2:** nenhum método tem risco significativamente menor que o Markowitz amostral. O Ledoit-Wolf linear chega perto (Holm 5,9%), mas não passa.
3. **H3:** confirmada nas duas bases a 5%. Nenhum método de TE tem risco significativamente menor que o Ledoit-Wolf não linear. A LETE corrigida fica na fronteira na base Yahoo (Holm 5,98%).
4. **H4:** a previsão registrada errou. O melhor Sharpe passa no DSR (0,965 > 0,95). Mas o DSR só diz que o Sharpe é positivo além do acaso. Na análise exploratória contra o S&P 500, nenhuma configuração bate o índice depois da deflação (DSR 0,74).

![Etapa 1](../figuras/fig4_etapa1_mcs.png)

## Desenho (sem mudanças em relação ao registro)

- Perda: $L_t = r_t^2$.
- Teste de conjunto: MCS a 10%, estatística T_max, *bootstrap* estacionário com bloco médio de 21 dias, 5.000 reamostragens, semente 20261202.
- Testes de superioridade: SPA de Hansen. Diferenças pareadas de perda com HAC (Newey-West, 21 defasagens) e correção de Holm.
- Base principal: universo *point-in-time* do S&P 500 (Yahoo), 2001 a 2026, 104 janelas trimestrais, 10 bps por lado.
- Robustez: base original do TCC (Bloomberg, 166 empresas), 2001 a 2021, 83 janelas trimestrais.

## H1 — Model Confidence Set a 10%

| Carteira | Vol. Yahoo | p MCS Yahoo | No MCS? | Vol. original | p MCS original | No MCS? |
|---|---:|---:|:---:|---:|---:|:---:|
| Markowitz amostral | 13,16% | 0,623 | sim | 13,89% | 0,951 | sim |
| Ledoit-Wolf | 13,09% | 1,000 | sim | 13,86% | 1,000 | sim |
| Ledoit-Wolf não linear | 14,08% | 0,043 | **não** | 13,91% | 0,677 | sim |
| Limpeza RMT | 13,23% | 0,623 | sim | 13,97% | 0,676 | sim |
| HRP | 16,46% | 0,000 | não | 17,09% | 0,000 | não |
| LETE original (sem *look-ahead*) | 13,79% | 0,018 | não | 14,62% | 0,001 | não |
| LETE corrigida | 13,29% | 0,623 | sim | 13,88% | 0,951 | sim |
| Periferia da rede TE causal | 14,03% | 0,000 | não | 15,66% | 0,000 | não |
| 1/N | 20,15% | 0,000 | não | 21,36% | 0,000 | não |

**Critério "a TE ajuda no risco"** (LETE no conjunto **e** covariância amostral fora): **não atendido** nas duas bases. A LETE corrigida fica no conjunto, mas a covariância amostral também fica. Logo a LETE corrigida empata com Markowitz; não o supera.

**Previsão registrada** (regularizados dentro; amostral e 1/N fora):

- O 1/N saiu, como previsto.
- A covariância amostral ficou, ao contrário do previsto.
- O Ledoit-Wolf não linear saiu na base Yahoo, também ao contrário do previsto.

**Leitura (exploratória).** Com a restrição *long-only*, a carteira de variância mínima já se regulariza sozinha: os pesos negativos que a covariância amostral pediria são cortados (Jagannathan e Ma, 2003). Por isso o ganho dos estimadores regularizados some.

O Ledoit-Wolf não linear espalha mais os pesos:

| Estimador | Ativos efetivos (Yahoo) |
|---|---:|
| Ledoit-Wolf não linear | 41 |
| Markowitz amostral | 15 |

Ao espalhar, ele perde as poucas ações de baixa volatilidade persistente. Na base original, com 166 empresas e sem entradas e saídas do índice, essa diferença desaparece.

## H2 — Algum método supera Markowitz em risco?

**SPA (referência Markowitz amostral), p consistente:**

| Base | p consistente |
|---|---:|
| Yahoo | 0,238 |
| Original | 0,514 |

**Hipótese nula não rejeitada nas duas bases.**

**Diferença de perda média contra Markowitz** (× 10⁻⁶; negativo = menos risco):

| Carteira | Yahoo: dif. | Yahoo: Holm | Original: dif. | Original: Holm |
|---|---:|---:|---:|---:|
| Ledoit-Wolf | −0,76 | 0,059 | −0,30 | 1,000 |
| Ledoit-Wolf não linear | +9,95 | 0,007 | +0,25 | 1,000 |
| Limpeza RMT | +0,69 | 0,548 | +0,91 | 1,000 |
| LETE original | +6,77 | <0,001 | +8,23 | 0,007 |
| LETE corrigida | +1,36 | 0,548 | −0,09 | 1,000 |
| Periferia rede TE | +9,42 | <0,001 | +20,78 | <0,001 |

Nenhum método tem p de Holm < 5% com perda menor. **H2: nenhum sucesso.**

A LETE original (a versão do TCC, já sem *look-ahead*) tem risco **significativamente maior** que Markowitz nas duas bases.

## H3 — A TE contra o Ledoit-Wolf não linear

**SPA (referência Ledoit-Wolf não linear), p consistente:**

| Base | p consistente | Resultado |
|---|---:|---|
| Yahoo | 0,005 | algum método tem risco menor |
| Original | 0,345 | nada rejeitado |

Na base Yahoo, os métodos com risco menor que o Ledoit-Wolf não linear são todos sem TE:

| Método | p de Holm |
|---|---:|
| Markowitz | 0,008 |
| Ledoit-Wolf linear | 0,003 |
| Limpeza RMT | 0,018 |

Entre os métodos de TE:

- A LETE corrigida tem perda menor, com Holm 0,0598, ou seja, fora do limite de 5%.
- A LETE original não tem diferença significativa.

**Previsão registrada confirmada:** nenhum método de TE é significativamente melhor que o Ledoit-Wolf não linear a 5%.

## H4 — Deflated Sharpe Ratio

O DSR foi calculado sobre **185 tentativas**: todas as configurações avaliadas no projeto (métodos × níveis × corte top-5 × frequências × classes × duas bases, mais os três estimadores novos).

| Medida | Valor |
|---|---|
| Melhor carteira | LETE original, nível "avessa" (variância mínima), corte top-5. Configuração de sensibilidade: 2 classes de símbolos, 30 embaralhamentos, rebalanceamento anual |
| Sharpe anual da melhor | 0,687 |
| Sharpe máximo esperado sob H0 (com 185 tentativas) | 0,330 |
| **DSR** | **0,965** |
| DSR com N = 10 / 50 / 100 | 0,994 / 0,982 / 0,974 |

**Critério registrado (DSR > 0,95): atendido. A previsão registrada (DSR < 0,95) errou.**

**O que isso quer dizer e o que não quer.** O DSR testa se o Sharpe é maior que zero depois de descontar a busca. Ele não testa se a carteira bate o mercado. O S&P 500 *Total Return* teve Sharpe de 0,454 no mesmo período. O próprio índice teria passado num teste de "Sharpe > 0".

A carteira vencedora também tem dois problemas:

- Tem só 5 ações.
- Vem de uma configuração de sensibilidade. Na configuração principal (3 classes, 100 embaralhamentos, rebalanceamento trimestral), a mesma regra rende Sharpe de 0,545.

**Correção feita durante a execução.** A primeira rodada da H4 usou, por engano, a série de juros da base original. Essa série acaba em 2021, então depois disso a taxa livre de risco entrava como zero nas séries Yahoo. O resultado foi DSR 0,973, superestimado. O valor acima (0,965) usa a série de juros da base Yahoo, que cobre 2001 a 2026.

### Exploratório: Sharpe contra o S&P 500

Repeti o DSR com o retorno **ativo** (carteira menos S&P 500 TR) nas 159 tentativas da base Yahoo. Ficou de fora a base original, que tem viés de sobrevivência e retornos sem dividendos.

| Medida | Valor |
|---|---|
| Configurações com retorno ativo médio positivo | 80 de 159 |
| Melhor *information ratio* | 0,44 |
| Carteira do melhor IR | 1/N, rebalanceamento mensal (não é um método de TE) |
| PSR sem deflação | 0,988 |
| IR máximo esperado sob H0 | 0,31 |
| **DSR** | **0,744** |

**Leitura:** depois de descontar o número de tentativas, nenhuma configuração do projeto bate o S&P 500 de forma convincente.

Arquivo: `resultados/etapa1/yahoo_trimestral/h4_exploratorio_ativo_vs_sp500.json`.

## Conclusão da Etapa 1

Com um teste que tem poder estatístico (perda de risco diária e MCS), o resultado se mantém nas duas bases:

- **A Transferência de Entropia não reduz o risco da carteira de variância mínima.**
- A versão do TCC (LETE original) **aumenta** o risco.
- A versão corrigida empata com Markowitz e com o Ledoit-Wolf linear.

O único resultado "positivo" é o Sharpe absoluto do DSR. Ele não sobrevive à comparação com o índice.

Isso reforça a ordem do roteiro. A próxima etapa é a **Etapa 3**: deixar de usar a TE para estimar a covariância entre ações e passar a usá-la no nível do mercado, como indicador de crise. A pergunta é se a densidade da rede de TE prevê volatilidade e quedas, e se isso serve para alternar entre ações e T-bill.

## Arquivos

| Arquivo | Conteúdo |
|---|---|
| `resultados/etapa1/*/risco_metricas.csv` | volatilidade, perda média, Sharpe, CAGR, *drawdown*, giro, ativos efetivos, p-valor e pertença ao MCS |
| `resultados/etapa1/*/spa.csv` | SPA contra Markowitz e contra o Ledoit-Wolf não linear |
| `resultados/etapa1/*/comparacoes_pareadas.csv` | diferenças de perda com HAC e Holm |
| `resultados/etapa1/*/retornos_gmv.csv.gz` | retornos diários das 9 carteiras |
| `resultados/etapa1/yahoo_trimestral/h4_sharpe_deflacionado.json` | H4 registrada |
| `resultados/etapa1/yahoo_trimestral/h4_exploratorio_ativo_vs_sp500.json` | H4 exploratória |
| `figuras/fig4_etapa1_mcs.png` | figura acima |
