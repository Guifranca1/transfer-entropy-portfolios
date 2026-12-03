# Transferência de Entropia na construção de carteiras: revisão de um TCC com cinco testes pré-registrados

Revisão do meu Trabalho de Conclusão de Curso (Insper, 2021), que usou Transferência de Entropia (TE) para construir carteiras de ações do S&P 500.

O projeto foi feito em quatro passos:

1. Auditei o código original e encontrei *look-ahead bias*, confirmado com a base original da Bloomberg.
2. Reconstruí a base com dados públicos.
3. Refiz o *backtest* de 2000 a 2026, sem informação futura.
4. Testei a TE em **cinco etapas com hipóteses registradas antes dos cálculos**, no S&P 500, na B3 e em 19 índices de bolsas.

## Documentação

| | Documento | O que você encontra |
|---|---|---|
| 📄 | **[Artigo](ARTIGO.md)** · [PDF](artigo.pdf) | O texto completo: auditoria do TCC, *backtest* corrigido, as cinco etapas, discussão e limitações |
| 🧮 | **[Metodologia da TE, da LETE e das carteiras](docs/METODOLOGIA_TE_LETE.md)** | Como a TE e as três versões da LETE são calculadas, as matrizes de risco, a otimização, o protocolo do *backtest* e os testes estatísticos |
| 🕸️ | **[Metodologia das redes](docs/METODOLOGIA_REDES.md)** | Como as redes são construídas, as métricas dos nós e da rede e as escolhas de visualização |
| 🗂️ | **[Pré-registros e relatórios](etapas/)** | As hipóteses escritas antes de cada etapa e os relatórios que as confrontam com os resultados |
| 🧾 | **[Código original do TCC](codigo_original/)** | Os scripts MATLAB de 2021, como foram entregues |

**Por onde começar:** a [tabela de resultados](#resultado-em-uma-tabela) logo abaixo dá a visão geral em um minuto. O artigo conta a história completa, e os dois documentos de metodologia explicam cada cálculo.

> **English summary.** An audit of my undergraduate thesis shows that its "transfer-entropy portfolios beat Markowitz" result came from look-ahead bias and in-sample evaluation. A walk-forward rebuild on point-in-time S&P 500 data (2001–2026) and five pre-registered follow-up studies find that transfer entropy (bivariate, volatility, ordinal, Rényi, Kraskov and multivariate) and related network methods (Granger, PCMCI, Diebold-Yilmaz) never improve minimum-variance portfolios, crisis timing or Sharpe ratios versus the index. It does detect a strong, stable information-flow network among stock indices in different time zones, the setting the lagged TE was designed for. Side finding: Rényi TE with source-shuffling surrogates creates false links when series are contemporaneously correlated.

---

## Sumário

1. [Resultado em uma tabela](#resultado-em-uma-tabela)
2. [Parte I — Auditoria e *backtest* corrigido](#parte-i--auditoria-e-backtest-corrigido)
3. [Parte II — Cinco etapas pré-registradas](#parte-ii--cinco-etapas-pré-registradas)
4. [Metodologia](#metodologia)
5. [Dados](#dados)
6. [Estrutura do repositório](#estrutura-do-repositório)
7. [Como executar](#como-executar)
8. [Testes](#testes)
9. [Limitações](#limitações)
10. [Competências demonstradas](#competências-demonstradas)
11. [Como citar, licença e contato](#como-citar-licença-e-contato)

---

## Resultado em uma tabela

| Pergunta | Resposta |
|---|---|
| A conclusão do TCC (a TE gera carteiras melhores) se sustenta? | **Não.** Vinha de *look-ahead*: o retorno-alvo usava a média do ano seguinte e as carteiras eram avaliadas no próprio período de estimação. A base original confirma isso. |
| Sem informação futura, a TE melhora o Sharpe? | **Não.** Nenhuma diferença significativa contra Markowitz, em 4 frequências e 2 bases. |
| A TE reduz o risco (teste de maior poder, MCS)? | **Não.** A LETE corrigida empata com Markowitz; a LETE do TCC **aumenta** o risco. |
| Outra forma de medir a TE resolve? | **Não.** Volatilidade, ordinal, Kraskov: nada estável. Rényi parece achar, mas é **artefato do teste**. |
| A densidade da rede prevê crises? | **Não** além da volatilidade passada. A regra de proteção só acertou 2008. |
| Redes condicionadas (TE multivariada, PCMCI, Granger)? | **Nenhuma** se repete de um ano para o outro. |
| Onde a TE funciona? | **Entre bolsas em fusos diferentes:** rede densa e estável (persistência de 1,84, t = 17,6), que segue o relógio do mundo. |
| E essa rede melhora a carteira? | **Não.** A carteira de índices com LETE alinhada empata com Markowitz. Na B3, o quadro dos EUA se repete. |

**Em uma frase:** a TE mede bem fluxos de informação com atraso, mas não melhorou nenhuma das carteiras testadas.

## Parte I — Auditoria e *backtest* corrigido

**Por que o TCC achou outra coisa.**

- Com a base original da Bloomberg, os 24 retornos de ativos das tabelas da monografia batem exatamente com os retornos da janela de estimação. Ou seja, as carteiras foram avaliadas no próprio período que as gerou.
- O código original reproduz exatamente a primeira carteira moderada usando o retorno-alvo do ano seguinte.
- Se a carteira "tomadora" fosse mantida no ano seguinte, chegaria a R$ 3,9 trilhões, porque compraria todo ano a ação que mais vai subir ([artigo, Seção 6.1](ARTIGO.md#61-réplica-do-procedimento-original)).

**Backtest corrigido** (S&P 500 *point-in-time*, jan/2001–dez/2026, rebalanceamento trimestral, custos de 10 bps):

| Carteira (variância mínima) | CAGR | Vol. anual | Sharpe | Dif. vs. Markowitz (p) | Pior queda | Nº efetivo |
|---|---|---|---|---|---|---|
| Markowitz amostral | 8,4% | 13,2% | 0,54 | — | −37,5% | 15 |
| Ledoit-Wolf | 8,6% | 13,1% | 0,56 | +0,018 (0,13) | −37,4% | 20 |
| LETE original sem *look-ahead* | 9,4% | 13,8% | 0,59 | +0,051 (0,36) | −36,6% | 75 |
| LETE corrigida | 8,7% | 13,3% | 0,56 | +0,016 (0,68) | −38,9% | 20 |
| Periferia da rede de TE | 9,7% | 14,0% | 0,60 | +0,061 (0,41) | −36,0% | 14 |
| 1/N | 11,3% | 20,1% | 0,54 | +0,004 (1,00) | −57,9% | 358 |
| S&P 500 Total Return | 9,0% | 19,1% | 0,45 | — | −55,3% | — |

![Riqueza acumulada](figuras/fig1_riqueza_trimestral.png)

## Parte II — Cinco etapas pré-registradas

Antes de cada etapa, escrevi um arquivo datado com hipóteses, critérios de sucesso, previsões e testes (`etapas/HIPOTESES_ETAPA<n>.md`). Depois, um relatório confronta os resultados com o registro (`etapas/RESULTADOS_ETAPA<n>.md`). Mudanças posteriores entraram como adendos datados, e análises fora do registro estão marcadas como exploratórias.

| Etapa | Pergunta | Previsão | Resultado | Registro / relatório |
|---|---|---|---|---|
| 1 | Alguma TE reduz o risco (MCS, SPA, HAC)? O melhor Sharpe sobrevive ao DSR? | não / não | não / **sim, mas não contra o índice** | [H](etapas/HIPOTESES_ETAPA1.md) · [R](etapas/RESULTADOS_ETAPA1.md) |
| 2 | Volatilidade, ordinal, Rényi ou Kraskov acham dependência defasada estável? | só volatilidade | **só Rényi, por artefato do teste** | [H](etapas/HIPOTESES_ETAPA2.md) · [R](etapas/RESULTADOS_ETAPA2.md) |
| 3 | A densidade da rede prevê volatilidade, quedas ou serve para proteção? | não | não | [H](etapas/HIPOTESES_ETAPA3.md) · [R](etapas/RESULTADOS_ETAPA3.md) |
| 4 | TE multivariada, PCMCI e Granger condicionado dão redes estáveis? Diebold-Yilmaz prevê crises? | só Granger bivariado | **nenhum** | [H](etapas/HIPOTESES_ETAPA4.md) · [R](etapas/RESULTADOS_ETAPA4.md) |
| 5 | Índices em fusos diferentes: rede estável? Carteira melhor? E na B3? | sim / não / não | **sim** / não / não | [H](etapas/HIPOTESES_ETAPA5.md) · [R](etapas/RESULTADOS_ETAPA5.md) |

Três previsões registradas erraram, e isso está nos relatórios.

**Etapa 1 — nenhuma TE reduz o risco da carteira de variância mínima** (MCS a 10%; marcador vazio = fora do conjunto):

![Etapa 1](figuras/fig4_etapa1_mcs.png)

**Etapas 2 e 4 — nenhuma rede defasada entre ações se repete de um ano para o outro** (o Rényi é artefato):

![Etapas 2 e 4](figuras/fig7_etapa4_persistencia.png)

O mesmo resultado, desenhado com nós e arestas: 30 ações em anos calmos. A correlação tem grupos claros; a rede de TE espalha arestas que quase não se repetem no ano seguinte (4 repetidas, quando o acaso daria 3,4).

![Redes de 30 ações](figuras/fig10_redes_acoes_grafo.png)

**Etapa 5 — entre bolsas de fusos diferentes, a TE alinhada encontra uma rede forte e estável:**

![Etapa 5](figuras/fig8_etapa5_rede_indices.png)

As 39 arestas que aparecem em pelo menos 80% dos anos. Nenhuma liga mercados da mesma região:

![Rede de índices](figuras/fig9_rede_indices_grafo.png)

**Achado de método (Etapa 2).** A TE de Rényi testada por embaralhamento da fonte acusa **29% de arestas falsas** quando as séries têm correlação de 0,6 no mesmo dia, sem nenhuma transferência defasada.

- **Causa:** ao contrário da TE de Shannon, a de Rényi não é uma informação mútua condicional, e o embaralhamento destrói a correlação contemporânea.
- **Correção:** uma permutação condicional ao passado do alvo resolve (`te_medidas.significancia_condicional`).

## Metodologia

```mermaid
flowchart LR
    A[Composição histórica<br/>do S&P 500] --> C[Universo point-in-time<br/>em cada decisão]
    B[Preços ajustados] --> C
    C --> D[Janela de estimação<br/>252 pregões anteriores]
    D --> E1[Covariâncias:<br/>amostral, Ledoit-Wolf linear e não linear,<br/>RMT, sincronizada]
    D --> E2[TE: LETE original, LETE corrigida,<br/>LETE alinhada aos fusos]
    D --> E3[Redes: TE bivariada e multivariada,<br/>Granger, PCMCI, Diebold-Yilmaz]
    E1 & E2 --> F[Carteiras long-only<br/>variância mínima e alvos]
    E3 --> G[Periferia da rede;<br/>densidade como sinal]
    F & G --> H[Mantida até o próximo<br/>rebalanceamento, custos]
    H --> I[MCS, SPA, HAC+Holm,<br/>bootstrap, DSR, Clark-West]
```

**Princípios em todas as etapas:**

- *walk-forward*: só os 252 pregões anteriores à decisão;
- universo *point-in-time* com filtros de qualidade;
- custos de 10 bps por lado;
- sementes fixas;
- testes estatísticos definidos antes dos resultados.

**Fórmulas e escolhas** (detalhes em [Metodologia da TE, da LETE e das carteiras](docs/METODOLOGIA_TE_LETE.md) e [Metodologia das redes](docs/METODOLOGIA_REDES.md)):

- **TE:** $I(X_{t+1}; Y_t \mid X_t)$, em tercis por ativo.
- **ETE:** TE menos a média de 100 permutações da fonte (Marschinski e Kantz, 2002).
- **LETE corrigida:** coeficiente de Linfoot $\mathrm{sinal}(\rho)\sqrt{1-e^{-2I}}$ e projeção na matriz semidefinida positiva mais próxima.
- **Alinhamento pelos fusos (Etapa 5):** a fonte entra com o último fechamento anterior ao do alvo.
- **Persistência de uma rede:** $P(\text{aresta no ano } w+1 \mid \text{aresta no ano } w)/D_{w+1}$. Vale cerca de 1 quando as arestas são ruído.

## Dados

Nada em `dados/` é versionado: os termos do Yahoo Finance e da Bloomberg não permitem redistribuir preços. Os scripts de download montam a pasta.

| Base | Script | Conteúdo |
|---|---|---|
| S&P 500 | `codigo/baixar_dados.py` | Composição histórica ([fja05680/sp500](https://github.com/fja05680/sp500), MIT); preços ajustados de 1.096 tickers (719 com dados); ^GSPC, ^SP500TR, ^IRX |
| Índices globais e B3 | `codigo/baixar_etapa5.py` | 24 índices (abertura e fechamento), 134 tickers da B3 (94 com dados), CDI do Banco Central |
| Base original do TCC (opcional) | — | `S&P 500 - Retornos.xlsx` (Bloomberg, 177 colunas, 2000–2021), em `dados/`. Não redistribuída |

> O Yahoo atualiza preços ajustados retroativamente. Uma base baixada em outra data pode dar números ligeiramente diferentes dos de `resultados/` (bases usadas: 02/12/2026 e 03/12/2026).

## Estrutura do repositório

```
.
├── README.md
├── ARTIGO.md / artigo.pdf          # artigo consolidado
├── etapas/                         # pré-registros (HIPOTESES_*) e relatórios (RESULTADOS_*) das etapas 1–5
├── docs/
│   ├── METODOLOGIA_TE_LETE.md      # TE, LETE, matrizes de risco, otimização, backtest e testes
│   └── METODOLOGIA_REDES.md        # redes: construção, métricas dos nós e visualização
├── codigo/
│   ├── baixar_dados.py, baixar_etapa5.py      # montagem das bases (dados/ não é versionado)
│   ├── dados_base.py, base_original.py        # leitura das bases
│   ├── te_rapida.py                           # TE, LETE, ETE vetorizadas (validadas contra o JIDT)
│   ├── te_medidas.py                          # Etapa 2: volatilidade, ordinal, Rényi, Kraskov, permutação condicional
│   ├── redes_condicionadas.py                 # Etapa 4: Granger, TE multivariada (algoritmo IDTxl), PCMCI, Diebold-Yilmaz
│   ├── metodos.py                             # covariâncias, rede de TE, otimização
│   ├── replica.py, verifica_tcc.py            # Parte I: réplica do TCC e checagem contra a base original
│   ├── backtest.py, backtest_base_original.py, avaliar.py, comparar_frequencias.py
│   ├── etapa1.py, etapa2_h1.py, etapa2_h23.py, etapa3_sinais.py, etapa3_testes.py,
│   │   etapa4.py, etapa5_indices.py, etapa5_b3.py
│   ├── fig_redes.py                           # grafos com nós e arestas (fig9, fig10)
│   └── figuras.py, fig_etapa1.py … fig_etapa5.py
├── testes/test_metodos.py          # 14 testes (pytest)
├── resultados/                     # CSV/JSON de cada análise (parte I por frequência; etapa1 … etapa5)
├── figuras/                        # PNGs do artigo e do README
├── codigo_original/                # scripts MATLAB do TCC, como entregues
├── arquivo/                        # tentativa interrompida da Etapa 4 (não usada; ver nota)
├── requirements.txt, environment.yml, CITATION.cff, LICENSE
```

## Como executar

**Instalação.** Recomendo um ambiente conda próprio. No Windows, misturar pandas do pip com o Anaconda pode ser bloqueado pelo controle de aplicativos.

```bash
git clone https://github.com/Guifranca1/transfer-entropy-portfolios.git
cd transfer-entropy-portfolios
conda env create -f environment.yml && conda activate te-carteiras    # ou: pip install -r requirements.txt
pytest -q testes                                                        # ~2 s
```

**Dados:**

```bash
python codigo/baixar_dados.py      # S&P 500, ~15 min, pode ser retomado
python codigo/baixar_etapa5.py     # índices globais e B3, ~3 min
```

**Parte I** (rode de dentro de `codigo/`):

```bash
cd codigo
python replica.py                              # réplica do TCC
python backtest.py 3 100 2 63                  # cenário principal: classes, permutações, processos, passo (~20 min)
python avaliar.py ../saidas/janelas_k3_nr100_passo63 10
python backtest.py 3 100 2 252                 # robustez: 252, 126, 21 (mensal com 30 permutações), 2 e 5 classes
python comparar_frequencias.py && python figuras.py
# com a base original em dados/: verifica_tcc.py, replica.py original, backtest_base_original.py 3 100 1 63
```

**Parte II** (de dentro de `codigo/`, nesta ordem):

```bash
# Etapa 1 — risco (MCS/SPA/HAC) e Sharpe deflacionado
python etapa1.py pesos ../saidas/janelas_k3_nr100_passo63
python etapa1.py avaliar ../saidas/janelas_k3_nr100_passo63 ../resultados/etapa1/yahoo_trimestral h4
python fig_etapa1.py

# Etapa 3 — sinais mensais (~30 min cada) e testes
python etapa3_sinais.py 252 2 && python etapa3_sinais.py 126 2
python etapa3_testes.py 252 nivel && python etapa3_testes.py 252 delta && python etapa3_testes.py 126 nivel
python fig_etapa3.py

# Etapa 2 — medidas alternativas (M4 precisa do JIDT: JIDT_JAR=/caminho/infodynamics.jar)
python etapa2_h1.py calcular 2 && python etapa2_h1.py avaliar && python etapa2_h1.py condicional
python etapa2_h23.py carteira && python etapa2_h23.py sinais && python etapa2_h23.py avaliar
python fig_etapa2.py

# Etapa 4 — redes condicionadas e índices de conectividade
python etapa4.py h1_calcular && python etapa4.py h1_avaliar
python etapa4.py h2_sinais && python etapa4.py h2_avaliar
python fig_etapa4.py

# Etapa 5 — índices globais e B3
python etapa5_indices.py h1 && python etapa5_indices.py h2
python etapa5_b3.py h3 && python etapa5_b3.py h4 && LIMIAR_ERRO=0.30 python etapa5_b3.py h4
python fig_etapa5.py

# Grafos das redes (fig9 e fig10; ver docs/METODOLOGIA_REDES.md)
python fig_redes.py
```

**Detalhes de execução:**

- Cálculos pesados ficam em `saidas/`, que não é versionada, e são reaproveitados se a execução for interrompida.
- A Etapa 2 usa a amostra sorteada que ela mesma grava em `saidas/etapa2/h1/planos.json`, e a Etapa 4 reutiliza essa amostra.
- As Etapas 2 e 4 usam os controles calculados na Etapa 3.

## Testes

`pytest -q testes`: **13 aprovados e 1 pulado** (o teste contra o JIDT roda quando `JIDT_JAR` está definido). Executados em 03/12/2026 com Python 3.13.

| Teste | O que garante |
|---|---|
| `test_te_valor_analitico` | A TE bate com o valor teórico num canal binário conhecido |
| `test_vetorizada_igual_referencia_e_blas` | As implementações vetorizadas coincidem com a contagem direta da fórmula |
| `test_discretizacao_original_vira_sinal` | O `passo = 0.5` do TCC só separa r ≤ 0 de r > 0 |
| `test_lete_original_e_te_contemporanea` | O bloco LETE da série aumentada é a TE com a fonte no mesmo dia |
| `test_lete_capta_contemporaneo_e_nao_defasado` | A LETE capta dependência contemporânea; a TE defasada, a defasada |
| `test_ete_com_fonte_embaralhada_perto_de_zero_sem_dependencia` | Sem dependência, ETE perto de zero e falsos positivos controlados |
| `test_lete_corrigida_recupera_sinal_e_e_psd` | A LETE corrigida recupera correlações negativas e é PSD |
| `test_cegueira_ao_sinal_da_lete_original` | A LETE original trata ρ = +0,6 e −0,6 igual |
| `test_projecao_psd`, `test_carteiras_fronteira` | Projeção PSD e otimização válidas |
| `test_estimadores_etapa1` | Ledoit-Wolf não linear, RMT e HRP geram matrizes e pesos válidos |
| `test_medidas_etapa2` | Rényi converge para Shannon com α → 1; padrões ordinais; permutação condicional detecta acoplamento |
| `test_redes_etapa4` | Granger, Granger + mercado e TE multivariada detectam acoplamento; Diebold-Yilmaz cresce com o fator comum |
| `test_te_igual_jidt` | A TE coincide com a do [JIDT](https://github.com/jlizier/jidt) até 10⁻¹² bits |

## Limitações

- **Sem CRSP.** As bases do Yahoo não têm a maior parte das empresas que deixaram a bolsa: no S&P 500 antes de 2010 (48% a 70% dos membros cobertos), e na B3 em todo o período (40 de 134 tickers).
  - A correção completa exige o CRSP (WRDS), com retornos de deslistagem, acesso que não estava disponível.
  - Como o viés atinge igualmente todos os métodos, as **comparações entre métodos** são mais confiáveis que os níveis absolutos de retorno.
- **Dados gratuitos:**
  - grupamentos não ajustados na B3 (tratados por regra explícita);
  - aberturas de índices não confiáveis (não usadas);
  - índices em moeda local;
  - sem CDI (só comparações de risco na B3).
- **Desvios do pré-registro, todos documentados:**
  - dois adendos de limpeza de dados na Etapa 5, o segundo depois de uma execução inválida;
  - uma tentativa interrompida da Etapa 4, guardada em `arquivo/` e não usada;
  - uma correção na série de juros da Etapa 1.
- **"Não significativo" quer dizer ausência de evidência, não igualdade.**

## Competências demonstradas

- Auditoria de código científico: identificação de *look-ahead bias*, avaliação dentro da amostra e viés de sobrevivência, com prova a partir dos dados originais.
- Teoria da informação aplicada: TE de Shannon, Rényi, simbólica e Kraskov; TE multivariada; testes de permutação. Inclui a identificação e a correção de um artefato do teste.
- Inferência causal em séries temporais: Granger, PCMCI, Diebold-Yilmaz.
- Otimização de carteiras: QP convexo, *shrinkage* linear e não linear, RMT, HRP, projeção PSD.
- Avaliação estatística de estratégias: Model Confidence Set, SPA, HAC com Holm, *bootstrap* em blocos, Deflated Sharpe Ratio, Clark-West, AUC.
- Ciência aberta: pré-registro, relatório de previsões erradas, adendos datados e testes automatizados.
- Engenharia de dados com fontes públicas imperfeitas e vetorização (uma matriz de TE de 500 × 500 pares em cerca de 0,2 s).

## Como citar, licença e contato

```
Castro, G. F. (2026). Transferência de Entropia na construção de carteiras: revisão metodológica
e cinco testes pré-registrados (S&P 500, B3 e índices globais, 2000–2026).
GitHub: Guifranca1/transfer-entropy-portfolios.
```

Veja também [`CITATION.cff`](CITATION.cff).

O código está sob licença MIT ([`LICENSE`](LICENSE)). Os dados de preço pertencem aos respectivos provedores e não são redistribuídos. O trabalho original de 2021 teve orientação de Leonidas Sandoval Jr. (Insper).

**Guilherme França de Castro** · 
