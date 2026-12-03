# Etapa 2 — Resultados contra as hipóteses registradas

**Data:** 03/12/2026.
**Registro prévio:** `HIPOTESES_ETAPA2.md` (02/12/2026, antes de qualquer cálculo).
**Código:**

- `codigo/te_medidas.py`: as cinco medidas e os testes de permutação;
- `codigo/etapa2_h1.py`: H1 e a análise exploratória de permutação condicional;
- `codigo/etapa2_h23.py`: H2 e H3;
- `codigo/fig_etapa2.py`: figura.

**Saídas:** `resultados/etapa2/`.

Tudo o que não estava no registro prévio está marcado como **exploratório**.

## Resumo

1. **H1:** pelo critério registrado, só a TE de Rényi (M3) passou. A TE da volatilidade (M1), que eu previa que passaria, não passou: encontra mais arestas que a referência, mas a diferença não é significativa depois da correção de Holm (p = 0,16), e as arestas não se repetem de um ano para o outro. O ordinal (M2) e o Kraskov (M4) ficaram **abaixo** da referência.
2. **Diagnóstico (exploratório):** o "sinal" do Rényi é um **defeito do teste**, não dependência defasada. Embaralhar a fonte também destrói a correlação contemporânea entre as duas ações. Ao contrário da TE de Shannon, a TE de Rényi reage a essa correlação. Com permutação condicional ao passado do alvo, o excesso cai de 7,9 para 0,3 ponto e a persistência some.
3. **H2 e H3** foram rodadas para o Rényi, como o registro manda, e fracassaram. A densidade não prevê a volatilidade (Clark-West p = 0,81). A carteira Periferia com o Rényi tem risco significativamente **maior** que Markowitz.

**Conclusão:** trocar a forma de medir a TE não encontra dependência defasada relevante e estável entre as ações do S&P 500 em dados diários. O problema das Etapas 1 e 3 não era a medida.

![Etapa 2](../figuras/fig6_etapa2_medidas.png)

## Validação das medidas antes do teste

Testei as medidas em dados simulados com 252 dias:

- **Séries independentes:** todas dão cerca de 5% de arestas, como deve ser.
- **Acoplamento linear** ($X_{t+1} = 0{,}5\,Y_t + \varepsilon$): detectado por M0, M3 e M4.
- **Acoplamento de volatilidade** (ARCH cruzado): detectado só por M1.
- **Rényi contra Shannon:** com $\alpha \to 1$, a TE de Rényi converge para a de Shannon (diferença máxima de $7 \times 10^{-5}$ bits).

## H1 — A medida encontra dependência real?

25 pares de anos consecutivos (2001–2026), 30 ações por par, 870 pares direcionados por janela, 39 embaralhamentos da fonte.

| Medida | Excesso sobre 5% (p.p.) | Diferença contra M0 (p.p.) | p de Holm | Persistência | p (persistência > 1) | Passa? |
|---|---:|---:|---:|---:|---:|:---:|
| M0 Retornos em tercis (referência) | 0,90 | — | — | 0,99 | 0,54 | — |
| M1 Volatilidade $\lvert r \rvert$ | 1,81 | +0,92 | 0,16 | 0,95 | 0,71 | não |
| M2 Ordinal ($m = 3$) | 0,03 | −0,87 | 1,00 | 0,77 | 0,99 | não |
| M3 Rényi ($\alpha = 0{,}5$) | 7,93 | +7,03 | <0,001 | 1,33 | <0,001 | **sim** |
| M4 Kraskov (JIDT) | 0,28 | −0,61 | 1,00 | 1,02 | 0,44 | não |

**Previsão registrada:** errei nas duas pontas.

- A volatilidade (M1) não passou. Ela acha mais arestas que a referência, mas elas mudam de um ano para o outro: são transmissões que existem, mas não são estáveis.
- O Rényi (M3) passou, ao contrário do que eu previa.

A referência (M0) encontra um excesso pequeno, de 0,9 ponto, mas as arestas não se repetem: persistência de 0,99, igual ao acaso.

## Diagnóstico do Rényi (exploratório)

**Simulação.** Gerei ações só com correlação contemporânea (um fator comum), **sem nenhuma transferência defasada**. Pelo teste da H1, as arestas significativas foram:

| Correlação entre as ações | M0 (Shannon) | M1 (Shannon) | M3 (Rényi) |
|---|---:|---:|---:|
| 0 | 4,9% | 5,1% | 4,8% |
| 0,3 | 4,9% | 4,4% | 6,7% |
| 0,6 | 5,7% | 4,9% | **29,1%** |

**O mecanismo.**

- A TE de Shannon é uma informação mútua condicional. Ela é zero quando $X_{t+1}$ independe de $Y_t$ dado $X_t$, mesmo que $Y_t$ e $X_t$ sejam correlacionados.
- A TE de Rényi não tem essa propriedade. A correlação entre $Y_t$ e $X_t$ muda o valor dela.
- Ao embaralhar a fonte, o teste destrói essa correlação contemporânea. Por isso o valor real fica acima dos embaralhados, e o teste acusa uma "transferência" que não existe.

Como a correlação entre as ações é estável, as arestas falsas também se repetem. Isso explica a persistência de 1,33.

**Correção.** Embaralhei a fonte só entre os dias em que o alvo estava no mesmo estado passado. Isso preserva a correlação contemporânea e testa apenas a parte defasada. Nos dados simulados com correlação de 0,6, os falsos positivos do Rényi voltam a 4,3%, e o acoplamento verdadeiro continua sendo detectado.

**Correção aplicada aos dados reais** (mesma amostra da H1):

| Medida com permutação condicional | Excesso (p.p.) | Persistência | p (persistência > 1) |
|---|---:|---:|---:|
| M0 Retornos | 0,60 | 1,15 | 0,11 |
| M1 Volatilidade | 1,79 | 1,03 | 0,34 |
| M3 Rényi | 0,30 | 0,91 | 0,81 |

Sem o defeito do teste, o Rényi fica abaixo da referência.

**Confirmação no universo completo:** a densidade mensal da rede de Rényi tem correlação de **0,92** com a correlação média entre as ações. Ela é, essencialmente, uma medida de correlação contemporânea.

**Consequência para o projeto.** O teste por embaralhamento da fonte só é válido para medidas que são informações mútuas condicionais, como a TE de Shannon e o KSG. As medidas de Shannon usadas nas Etapas 1 e 3 (M0) não são afetadas.

## H2 — A densidade de Rényi como termômetro de crise

Mesmo desenho da Etapa 3: universo completo, janelas de 252 pregões, 311 meses, 100 embaralhamentos.

- **Densidade:** média de 12,5%, variando de 6,5% a 29,6%.
- **Coeficiente da densidade dentro da amostra:** 0,002 desvio-padrão (t = 0,05).
- **Fora da amostra (250 meses):** $R^2$ de B sobre A de −0,9%. Clark-West t = −0,89, **p = 0,81**.
- **H2: fracasso**, como previsto.

**Exploratório:** a regra de proteção da Etapa 3 com essa densidade teve Sharpe de 0,425, menor que comprar e manter (0,540).

## H3 — Carteira Periferia com a rede de Rényi

Mesmas janelas trimestrais, universo, período e custos da Etapa 1.

| Carteira | Volatilidade | Perda média (×10⁻⁶) | Sharpe |
|---|---:|---:|---:|
| Markowitz amostral | 13,16% | 68,8 | 0,540 |
| Periferia da rede TE (Etapa 1) | 14,03% | 78,2 | 0,601 |
| Periferia da rede Rényi | 13,64% | 74,0 | 0,548 |

A Periferia com Rényi tem giro anual de 214% e cerca de 19 ativos efetivos.

**Diferença de perda** (Rényi menos a referência, HAC com 21 defasagens, Holm):

| Referência | Diferença (×10⁻⁶) | t | p de Holm |
|---|---:|---:|---:|
| Markowitz amostral | +5,14 | 4,02 | <0,001 |
| Periferia original | −4,28 | −4,22 | <0,001 |

**H3: fracasso.** O risco é significativamente maior que o de Markowitz.

A carteira de Rényi tem risco menor que a Periferia original. Uma explicação plausível, que não testei: como a rede de Rényi reflete a correlação contemporânea, a "periferia" dela é formada pelas ações menos correlacionadas com as outras.

## Conclusão da Etapa 2

Três resultados para levar ao artigo:

1. **Nenhuma medida alternativa encontra dependência defasada estável** entre ações do S&P 500 em dados diários. A volatilidade tem um pouco mais de transmissão que os retornos, mas ela muda de ano para ano. Kraskov e ordinal não acham nada além da referência.
2. **A TE de Rényi com teste por embaralhamento da fonte gera arestas falsas** quando as séries são correlacionadas no mesmo dia, como as ações sempre são. Esse cuidado vale para qualquer trabalho que use Rényi ou outras entropias generalizadas em redes financeiras.
3. **O problema das Etapas 1 e 3 não era a medida.** Somando as três etapas, a TE não agrega valor à construção de carteiras nem ao *timing* de mercado nestes dados.

**Contagem para o DSR:** a Etapa 2 acrescenta duas tentativas, a Periferia de Rényi e a regra de proteção de Rényi.

## Arquivos (em `resultados/etapa2/`)

| Arquivo | Conteúdo |
|---|---|
| `h1/h1_resumo.csv` | H1 registrada, por medida |
| `h1/por_par_de_janelas.csv` | densidade e persistência por par de anos |
| `h1/exploratorio_permutacao_condicional*.csv` | correção exploratória |
| `h2_renyi/` | sinais, coeficientes, Clark-West e regra de proteção exploratória |
| `h3_periferia_renyi_*.csv` | métricas, testes e retornos diários da carteira |
