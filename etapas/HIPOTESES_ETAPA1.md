# Etapa 1 — Hipóteses registradas antes da execução

**Data do registro:** 02/12/2026, antes de qualquer cálculo desta etapa.
**Projeto:** revisão do TCC "Construção de Redes Complexas via Transferência de Entropia para Construção de Portfólios".

## Objetivo

Dar ao estudo atual poder estatístico para afirmar algo além de "não há evidência". O foco muda do retorno (Sharpe, com pouco poder) para o **risco fora da amostra**, que é o objetivo de uma carteira de variância mínima, e passa a comparar os métodos de Transferência de Entropia com os melhores estimadores de covariância conhecidos.

## Desenho (fixado antes de rodar)

- **Base principal:** universo *point-in-time* do S&P 500 reconstruído (Yahoo Finance), jan/2001 a dez/2026, rebalanceamento trimestral (63 pregões), janela de estimação de 252 pregões, custos de 10 bps por lado. Mesmos pesos já calculados para os métodos existentes.
- **Robustez:** a mesma análise na base original do TCC (Bloomberg, 166 empresas, 2001 a 2021).
- **Carteiras comparadas (todas de variância mínima, *long-only*):**
  1. Markowitz com covariância amostral (referência)
  2. Ledoit-Wolf linear (2004)
  3. Ledoit-Wolf não linear analítico (2020) — **novo**
  4. Limpeza da correlação por matrizes aleatórias (corte de autovalores de Marchenko-Pastur) — **novo**
  5. Hierarchical Risk Parity (López de Prado, 2016) — **novo**
  6. LETE original sem *look-ahead*
  7. LETE corrigida
  8. Periferia da rede de TE causal
  9. 1/N (pesos iguais), como referência ingênua
- **Perda de risco:** quadrado do retorno diário da carteira, $L_t = r_t^2$ (proxy da variância realizada).

## Hipóteses e critérios de sucesso

**H1 (principal) — conjunto dos melhores em risco.** Aplicar o *Model Confidence Set* (Hansen, Lunde e Nason, 2011), estatística T_max, *bootstrap* estacionário com blocos médios de 21 dias, 5.000 reamostragens, nível de 10%.
- *Previsão registrada:* os estimadores regularizados (Ledoit-Wolf linear e não linear, limpeza RMT) ficam no conjunto; a covariância amostral e o 1/N saem.
- *A TE "ajuda no risco" se:* LETE original ou LETE corrigida ficar no conjunto **e** a covariância amostral sair.

**H2 — algum método supera Markowitz em risco?** Teste SPA de Hansen (2005), referência = Markowitz amostral, mesmo *bootstrap*. Complemento: diferença de perda média contra Markowitz para cada método, erro-padrão HAC (Newey-West, 21 defasagens) e correção de Holm para comparações múltiplas.
- *Sucesso de um método:* p-valor de Holm < 5% com perda média menor que a de Markowitz.

**H3 — a TE contra o melhor regularizador.** Mesmo teste da H2, mas com referência = Ledoit-Wolf não linear.
- *Previsão registrada:* nenhum método de TE tem variância significativamente menor que Ledoit-Wolf não linear.

**H4 — o melhor Sharpe sobrevive ao número de tentativas?** *Deflated Sharpe Ratio* (Bailey e López de Prado, 2014) da carteira de maior Sharpe, considerando como número de tentativas todas as configurações avaliadas no projeto até aqui (métodos × níveis × corte top-5 × frequências × classes).
- *Sucesso:* DSR > 0,95.
- *Previsão registrada:* DSR < 0,95.

## O que não muda depois de ver os resultados

Perda, nível do MCS (10%), tamanho de bloco (21), número de reamostragens (5.000), referência dos testes, lista de carteiras e período. Qualquer análise adicional feita depois será marcada como **exploratória** no relatório.
