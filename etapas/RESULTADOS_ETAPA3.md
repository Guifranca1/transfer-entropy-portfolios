# Etapa 3 — Resultados contra as hipóteses registradas

**Data:** 02/12/2026.
**Registro prévio:** `HIPOTESES_ETAPA3.md` (mesma data, antes de qualquer cálculo).
**Código:** `codigo/etapa3_sinais.py` (sinais), `codigo/etapa3_testes.py` (testes), `codigo/fig_etapa3.py` (figura).
**Saídas:** `resultados/etapa3/j252_nivel/` (principal), `j126_nivel/` e `j252_delta/` (robustez).

Tudo o que não estava no registro prévio está marcado como **exploratório**.

## Resumo

As três previsões registradas se confirmaram: **as três hipóteses fracassaram**.

- **H1:** a densidade da rede de TE não acrescenta nada à previsão da volatilidade do mês seguinte, depois de controlar pela volatilidade passada e pela correlação média.
- **H2:** também não melhora a previsão de quedas de 10% ou mais.
- **H3:** a regra de sair para o T-bill quando a densidade está alta teve Sharpe um pouco maior que comprar e manter (0,558 contra 0,540) e *drawdown* bem menor (−35% contra −55%). A diferença de Sharpe não é significativa (p = 0,91).

A análise exploratória mostra de onde vem todo o ganho da H3: **um único episódio**. A regra saiu do mercado em setembro de 2007 e voltou em junho de 2009. De 2010 em diante, ela perde para comprar e manter (Sharpe 0,58 contra 0,76).

![Etapa 3](../figuras/fig5_etapa3_densidade.png)

## O sinal

- Datas de decisão: 311, uma a cada 21 pregões, de janeiro de 2001 a novembro de 2026.
- Universo: de 235 a 494 ações, conforme a cobertura de cada data.
- A densidade fica perto de 5% (o nível esperado sem dependência) na maior parte do tempo.
- Ela sobe em três momentos: 2008–2009 (até 8,4%), 2020–2021 (até 15%) e 2022–2023 (7%).

Como a janela é de 252 pregões, o sinal reage com atraso. O pico de 2020 aparece **depois** da queda de março, não antes.

**Correlação com os controles** (janela de 252):

| Controle | Correlação com a densidade |
|---|---:|
| Correlação média entre ações | 0,57 |
| *Absorption ratio* | 0,42 |
| Volatilidade passada de 63 dias | 0,42 |

Boa parte do que a densidade mede já está nesses controles.

## H1 — Volatilidade do mês seguinte

| Medida | Janela 252 (principal) | Janela 126 | Variação ΔD |
|---|---:|---:|---:|
| Coeficiente de $D_t$ (em desvios-padrão) | 0,012 | −0,010 | 0,009 |
| t HAC (p) | 0,50 (0,62) | −0,57 (0,57) | 0,43 (0,67) |
| $R^2$ fora da amostra de B sobre A | −1,5% | −1,9% | −1,3% |
| p de Clark-West (unilateral) | 0,435 | 0,669 | 0,933 |
| **Sucesso?** | **não** | não | não |

- Período fora da amostra: 250 meses, de janeiro de 2006 em diante.
- O modelo com a densidade prevê **pior** que o modelo sem ela.
- Quem prevê a volatilidade são as volatilidades passadas de 5, 21 e 63 dias (HAR), com t entre 2,1 e 3,4. O $R^2$ dentro da amostra fica em torno de 45%.
- A correlação média e o *absorption ratio* também não acrescentam nada depois do HAR.

## H2 — Quedas de 10% ou mais nos 3 meses seguintes

| Medida | Janela 252 (principal) | Janela 126 | Variação ΔD |
|---|---:|---:|---:|
| Meses com evento / episódios fora da amostra | 37 / 12 | 37 / 12 | 37 / 12 |
| AUC do modelo A (sem TE) | 0,617 | 0,563 | 0,619 |
| AUC do modelo B (com TE) | 0,614 | 0,579 | 0,611 |
| Diferença (IC 95%) | −0,003 (−0,060; 0,054) | +0,016 (−0,015; 0,054) | −0,008 (−0,022; 0,004) |
| p unilateral | 0,557 | 0,173 | 0,904 |
| **Sucesso?** | **não** | não | não |

Na janela de 126, os controles também foram calculados em 126 pregões. Por isso o AUC do modelo A muda entre as colunas.

Com 12 episódios, o teste tem pouco poder. Mesmo assim, a estimativa principal é praticamente zero.

## H3 — Regra de proteção (ações ou T-bill)

**Período fora da amostra (2006–2026), janela de 252 pregões:**

| Estratégia | Sharpe | Retorno anual | Volatilidade | Pior queda | Trocas | Tempo em T-bill |
|---|---:|---:|---:|---:|---:|---:|
| Regra com TE (densidade) | 0,558 | 9,2% | 14,7% | −35,0% | 10 | 18% |
| Regra com volatilidade 21d | 0,424 | 7,1% | 14,7% | −40,8% | 37 | 16% |
| Regra com correlação média | 0,463 | 7,3% | 13,6% | −31,1% | 8 | 27% |
| Regra com *absorption ratio* | 0,293 | 4,5% | 11,5% | −29,4% | 14 | 48% |
| Comprar e manter S&P 500 TR | 0,540 | 10,8% | 19,3% | −55,3% | 0 | 0% |

**Diferenças de Sharpe** (*bootstrap* em blocos, 5.000 reamostragens):

| Comparação | Diferença | IC 95% | p |
|---|---:|---|---:|
| TE contra comprar e manter | +0,018 | (−0,23; 0,29) | 0,914 |
| TE contra a regra com volatilidade | +0,134 | (−0,13; 0,43) | 0,361 |

**Critério:** Sharpe significativamente maior que comprar e manter **e** não menor que a regra com volatilidade. A segunda parte foi atendida; a primeira, não. **H3: fracasso.**

**Robustez:**

| Variante | Sharpe da regra com TE | p contra comprar e manter | Sharpe da regra com volatilidade |
|---|---:|---:|---:|
| Janela 126 | 0,609 | 0,465 | 0,424 (diferença +0,19, p = 0,066) |
| Variação ΔD | 0,381 | 0,151 | 0,424 |

## Exploratório: de onde vem o resultado da H3

A regra principal ficou em T-bill em cinco períodos:

| Período em T-bill | O que aconteceu |
|---|---|
| set/2007 a jun/2009 | evitou a crise de 2008 |
| ago/2009 a dez/2009 | perdeu parte da recuperação |
| jul/2016 a nov/2016 | mercado sem queda relevante |
| mar/2020 a mar/2021 | saiu **depois** do crash e perdeu a recuperação |
| out/2022 a fev/2023 | perto do fundo de 2022 |

**Sharpe por subperíodo:**

| Período | Regra TE 252 | Regra TE 126 | Regra ΔD | Comprar e manter |
|---|---:|---:|---:|---:|
| 2006–2009 | 0,47 | 0,47 | −0,04 | −0,02 |
| 2010–2026 | 0,58 | 0,65 | 0,53 | 0,76 |

Todo o ganho sobre comprar e manter vem de ter saído antes de 2008. Uma saída certa em 16 anos de teste não é evidência de que o sinal funciona.

Uma ressalva: a janela de 252 dias que gerou o sinal de setembro de 2007 inclui o choque dos fundos quantitativos de agosto de 2007. É uma explicação plausível para o acerto, mas não algo que se repita de forma regular.

## Conclusão da Etapa 3

A densidade da rede de TE é um termômetro de crise **atrasado e redundante**:

- sobe junto com a correlação média e com a volatilidade passada;
- não acrescenta nada à previsão de volatilidade ou de quedas;
- o bom resultado da regra de proteção depende de um único acerto, em 2008.

Somando as Etapas 1 e 3, a TE em retornos diários simbolizados não mostrou valor nem para escolher ações nem para cronometrar o mercado.

Para o DSR, a Etapa 3 acrescenta 12 regras às tentativas do projeto (4 sinais × 3 variantes).

## Arquivos (em `resultados/etapa3/<variante>/`)

| Arquivo | Conteúdo |
|---|---|
| `sinais_e_alvos.csv` | sinais mensais, controles e alvos |
| `correlacoes_sinais.csv` | correlações entre os sinais |
| `h1_coeficientes_dentro_amostra.csv` | regressão da H1 com HAC |
| `h3_estrategias.csv` | métricas das regras de proteção |
| `h3_testes_sharpe.csv` | testes de diferença de Sharpe |
| `h3_retornos_diarios.csv.gz` | retornos diários das regras |
| `resumo.json` | H1, H2 e veredito da H3 |
