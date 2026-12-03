# Etapa 5 — Resultados contra as hipóteses registradas

**Data:** 03/12/2026.
**Registro prévio:** `HIPOTESES_ETAPA5.md`, com dois adendos, todos datados.

- O **adendo 1** (limpeza da B3 na seleção das janelas) foi escrito antes de qualquer cálculo da parte B.
- O **adendo 2** (limpeza dos erros de preço na simulação da H4) foi escrito **depois** de uma primeira execução inválida da H4. Os detalhes estão abaixo.

**Dados:** `baixar_etapa5.py`, Yahoo Finance, baixados em 03/12/2026.
**Código:** `codigo/etapa5_indices.py` (H1, H2), `codigo/etapa5_b3.py` (H3, H4), `codigo/fig_etapa5.py`.
**Saídas:** `resultados/etapa5/`.

## Resumo

| Hipótese | Previsão registrada | Resultado |
|---|---|---|
| **H1** Rede de TE alinhada pelos fusos entre 19 índices é densa e estável | sucesso | **Sucesso.** Densidade de 34% (contra 5% do acaso) e persistência de 1,84 (t = 17,6) |
| **H2** A LETE alinhada melhora a carteira de índices | fracasso | **Fracasso.** A covariância amostral fica entre as melhores |
| **H3** Rede estável entre ações da B3 | fracasso | **Fracasso.** Persistência de 0,81 a 1,06, nenhuma significativa |
| **H4** A TE melhora a carteira de baixo risco na B3 | fracasso | **Fracasso.** Mesmo quadro dos EUA: a LETE corrigida empata, a original piora |

**A mensagem central da etapa:** a TE **funciona como medida**, ou seja, encontra uma estrutura real e estável, quando existe um fluxo de informação com atraso, como entre bolsas em fusos diferentes. Esse é o caso que justificou a LETE.

Mesmo assim, essa estrutura **não melhora a carteira de variância mínima**. E entre ações do mesmo mercado, no Brasil como nos EUA, não há estrutura defasada estável para a TE encontrar.

![Etapa 5](../figuras/fig8_etapa5_rede_indices.png)

## Parte A — Índices em fusos diferentes

**Dados:** 19 índices em moeda local, no calendário do S&P 500, 2000–2026.

- **Ásia e Oceania:** Nikkei, Hang Seng, Xangai, ASX 200, KOSPI, Taiwan, Sensex, STI, Jacarta.
- **Europa:** FTSE 100, DAX, CAC 40, IBEX, SMI, AEX.
- **Américas:** S&P 500, TSX, Ibovespa, IPC México.

A abertura não foi usada: no FTSE, 95% das "aberturas" repetem o fechamento anterior.

### H1 — Rede de TE alinhada

26 janelas anuais, 342 pares direcionados, 100 embaralhamentos da fonte.

| Medida | Valor |
|---|---:|
| Densidade média, TE alinhada | 33,7% |
| Excesso sobre 5% | 28,7 p.p. (t = 15,2) |
| Persistência média | **1,84** (t = 17,6) |
| Densidade média, TE ingênua (como no TCC: sempre $Y_{t-1}$) | 18,0% |
| Alinhada menos ingênua | +15,7 p.p. (t = 14,9) |

**Densidade por tipo de par** (fonte → alvo; A = Ásia, E = Europa, M = Américas):

| Fonte \ Alvo | A | E | M |
|---|---:|---:|---:|
| **A** | 7% | 52% (mesmo dia) | 27% (mesmo dia) |
| **E** | 43% (dia anterior) | 4% | 88% (mesmo dia) |
| **M** | 57% (dia anterior) | 23% (dia anterior) | 7% |

**Previsões descritivas confirmadas:**

- Os pares do mesmo bloco ficam perto de 5%, o nível do acaso.
- Os pares que seguem o relógio (A→E, E→M, M→A) concentram as arestas.
- A TE ingênua acha muito menos arestas.

**Cuidado de interpretação (exploratório).** Os elos "do mesmo dia" (A→E e E→M) incluem horas em que as duas bolsas funcionam ao mesmo tempo. A Europa abre antes de parte da Ásia fechar, e a sessão americana começa com a Europa ainda aberta. Parte desses elos é co-movimento, não transmissão.

Os elos **puramente defasados**, sem sobreposição de horário, são a evidência mais limpa de fluxo de informação:

- Américas ontem → Ásia hoje: 57% dos anos;
- Europa ontem → Ásia hoje: 43%.

O S&P 500 é a fonte mais constante (Nikkei, ASX, Taiwan e STI em mais de 80% dos anos). O Ibovespa, como alvo, recebe da Europa no mesmo dia em 46% a 81% dos anos. Como fonte, transmite para a Ásia no dia seguinte em cerca de metade dos anos (46% a 58%) e pouco para a Europa.

### H2 — Carteira de variância mínima dos 19 índices

- Rebalanceamento trimestral, 104 janelas, 10 bps por lado.
- Perda: quadrado do retorno semanal (1.303 semanas, 2001–2026).
- MCS a 10%, *bootstrap* em blocos de 4 semanas.

| Carteira | Vol. semanal anualizada | Perda semanal (×10⁻⁴) | Ativos efetivos | p MCS | No MCS? |
|---|---:|---:|---:|---:|:---:|
| Markowitz amostral | 13,08% | 3,30 | 5,2 | 0,78 | sim |
| Sincronizado ($\Sigma_0 + \Gamma_1 + \Gamma_1'$) | 13,55% | 3,54 | 3,6 | 0,03 | **não** |
| Ledoit-Wolf | 13,03% | 3,27 | 5,8 | 0,78 | sim |
| LETE corrigida (só contemporânea) | 12,97% | 3,24 | 6,3 | 1,00 | sim |
| **LETE alinhada** | 13,11% | 3,32 | 5,6 | 0,78 | sim |
| 1/N | 15,01% | 4,35 | 19,0 | 0,00 | não |

**Critério** (LETE alinhada no MCS **e** Markowitz fora): **não atendido.** Markowitz fica no conjunto.

**Previsões auxiliares:**

| Comparação (HAC, perda semanal) | Diferença (×10⁻⁴) | t | p | Previsão | Resultado |
|---|---:|---:|---:|---|---|
| LETE alinhada − LETE corrigida | +0,07 | 1,07 | 0,29 | alinhada menor | **errada** (empate) |
| LETE alinhada − Sincronizado | −0,22 | −1,95 | 0,051 | alinhada não melhor | errada no sinal, mas n.s. |
| LETE alinhada − Markowitz | +0,01 | 0,17 | 0,87 | — | empate |

**Exploratório.** A correção por assincronia ($\Sigma_0 + \Gamma_1 + \Gamma_1'$) **piorou** o risco em relação a Markowitz (+0,24 × 10⁻⁴, p = 0,023). O termo $\Gamma_1$ é estimado com ruído e concentra a carteira, com 3,6 ativos efetivos contra 5,2.

**Leitura.** A rede de TE é real, mas descreve **de onde vem** a informação, não **quanto** os mercados variam juntos. Para a carteira de variância mínima, o que importa é a covariância, e com 19 ativos e 252 dias a covariância amostral já é bem estimada. A informação extra da TE sobre a direção do fluxo não tem onde entrar nesse problema.

## Parte B — Ações da B3

**Dados:** 94 ações com dados no Yahoo (30 desde 2000, cerca de 60 a partir de 2010).

**Viés de sobrevivência:** as 40 ações que saíram da bolsa ou mudaram de código não têm dados. Por isso os retornos absolutos não devem ser interpretados. O CDI não baixou, então as comparações são só de risco.

**Erros de preço** (adendos 1 e 2): 75 retornos diários com |r| > 50% em 26 ações, a maioria antes de 2008. Por exemplo, OIBR3 +102.000% em 15/05/2007 e BRKM5 +24.000% em 04/09/2002: grupamentos não ajustados pelo Yahoo.

### H3 — Rede estável entre ações da B3

21 pares de anos (de novembro de 2003 em diante, quando há pelo menos 20 ações elegíveis nas duas janelas), 20 ações por par.

| Método | Densidade | Persistência | p de Holm | Arestas repetidas / total | Passa? |
|---|---:|---:|---:|---:|:---:|
| M0 TE em tercis | 5,9% | 0,81 | 1,00 | 25 / 477 | não |
| G1 Granger bivariado | 10,4% | 1,06 | 1,00 | 87 / 809 | não |
| G2 Granger + Ibovespa | 7,2% | 1,05 | 1,00 | 44 / 561 | não |

**Previsão registrada (fracasso): certa.** O quadro é o mesmo do S&P 500 (Etapas 2 e 4):

- a TE em tercis fica no nível do acaso;
- o Granger acha um pouco mais de arestas, cerca de metade explicadas pelo índice;
- nenhuma rede se repete de um ano para o outro.

### H4 — Carteiras de variância mínima na B3

- Desenho da Etapa 1: rebalanceamento trimestral, 10 bps.
- Universo: de 17 a 91 ações por janela (mediana 68).
- Perda: $r_t^2$ diário.
- MCS a 10%.

**O que aconteceu na primeira execução.** Volatilidade de 120% a 450% ao ano, porque os erros de preço do período em que a carteira é mantida entravam na simulação. O resultado foi descartado, e o adendo 2 foi escrito depois de vê-lo. A tabela abaixo é a execução válida.

| Carteira | Volatilidade | Perda (×10⁻⁶) | Ativos efetivos | p MCS | No MCS? |
|---|---:|---:|---:|---:|:---:|
| Markowitz amostral | 17,64% | 123,9 | 9,2 | 0,67 | sim |
| Ledoit-Wolf | 17,59% | 123,2 | 11,0 | 0,67 | sim |
| Ledoit-Wolf não linear | 17,57% | 122,9 | 11,8 | 1,00 | sim |
| LETE original (sem *look-ahead*) | 19,03% | 144,2 | 26,8 | 0,00 | **não** |
| LETE corrigida | 17,69% | 124,6 | 10,2 | 0,67 | sim |
| 1/N | 24,19% | 232,6 | 58,8 | 0,00 | não |

**Critério** (LETE no MCS **e** Markowitz fora): **não atendido.** A LETE corrigida empata com Markowitz e com os dois Ledoit-Wolf. A LETE original do TCC tem risco significativamente maior, como nos EUA.

**Robustez registrada** (limiar de erro de 30% em vez de 50%): mesmo resultado. As mesmas carteiras ficam dentro e fora do MCS, e as volatilidades mudam menos de 0,3 ponto.

## Conclusão da Etapa 5

1. **Onde a LETE faz sentido como medida:** entre mercados em fusos diferentes. A TE alinhada encontra uma rede forte, estável e coerente com o relógio do mundo. Ela é quase o dobro da que a TE "ingênua" do TCC encontra. É o primeiro resultado positivo do projeto e confirma a intuição original da LETE.
2. **Onde ela não ajuda:** na carteira de variância mínima, tanto de índices quanto de ações. A direção do fluxo de informação não reduz o risco.
3. **O resultado negativo dos EUA se repete no Brasil.** Entre ações do mesmo mercado não há rede defasada estável, e a LETE corrigida só empata com Markowitz.

**Para o artigo final:**

- **O que fica de positivo:** a TE mede bem fluxos de informação com atraso.
- **O que fica de negativo:** esses fluxos não viram carteiras de menor risco.

Um uso natural do resultado positivo, **fora do que foi registrado aqui**, seria prever o retorno de abertura da Ásia a partir do fechamento das Américas. Isso exige aberturas confiáveis e preços negociáveis, como ETFs ou futuros, que esta base não tem.

**Contagem para o DSR:** 12 carteiras novas (6 de índices e 6 da B3) e mais 6 na robustez de 30%.

## Arquivos (em `resultados/etapa5/`)

| Arquivo | Conteúdo |
|---|---|
| `h1/resumo.json`, `h1/por_janela.csv` | H1: densidade, persistência, densidade por tipo de par, TE ingênua |
| `h1/frequencia_arestas_alvo_x_fonte.csv` | frequência de cada aresta nos 26 anos (figura) |
| `h2/metricas_mcs.csv`, `h2/comparacoes_hac.csv` | H2 |
| `h3/resumo.csv`, `h3/por_par_de_janelas.csv` | H3 |
| `h4/metricas_mcs.csv`, `h4_limiar30/` | H4 e robustez |
