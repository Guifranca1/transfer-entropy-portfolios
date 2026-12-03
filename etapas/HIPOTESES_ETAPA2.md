# Etapa 2 — Hipóteses registradas antes da execução

**Data do registro:** 02/12/2026, antes de qualquer cálculo desta etapa.
**Projeto:** revisão do TCC "Construção de Redes Complexas via Transferência de Entropia para Construção de Portfólios".

## Objetivo

As Etapas 1 e 3 usaram uma única forma de medir a TE: retornos diários em tercis, histórico de 1 dia. Nas duas, a TE não teve valor.

Esta etapa pergunta se o problema está **na medida**. Talvez outra forma de medir a TE encontre dependência defasada real entre as ações e, aí sim, seja útil.

## Medidas comparadas

Todas são TE defasada ($Y_t \rightarrow X_{t+1}$), com histórico de 1 passo:

| Código | Medida | Detalhe |
|---|---|---|
| M0 | Referência | Retornos em tercis (a medida das Etapas 1 e 3) |
| M1 | TE da volatilidade | $\lvert r \rvert$ em tercis: transmissão de volatilidade entre ações |
| M2 | TE simbólica ordinal | Padrões ordinais de 3 retornos seguidos (6 símbolos), como em Staniek e Lehnertz (2008) |
| M3 | TE de Rényi | Mesmos tercis de M0, com $\alpha = 0{,}5$ (Jizba, Kleinert e Shefaat, 2012), que dá mais peso aos eventos raros |
| M4 | Kraskov (KSG) | Retornos contínuos, sem discretizar. Estimador do JIDT (Lizier, 2014), com 4 vizinhos |

**Teste de significância:** o mesmo para todas as medidas. A fonte é embaralhada 39 vezes; a aresta é significativa se $p = \left(1 + \sum_{r=1}^{39} \mathbf{1}[TE_{emb,r} \geq TE]\right)/40 \leq 0{,}05$. Sob independência, cerca de 5% dos pares passam.

## Desenho (fixado antes de rodar)

**Amostra comum (H1):**

- Base: universo *point-in-time* do S&P 500 (Yahoo).
- Janelas anuais **sem sobreposição**: 252 pregões cada, uma a cada 252 pregões, de 2001 a 2026 (cerca de 25 janelas).
- Para cada par de janelas consecutivas ($w$, $w+1$), 30 ações sorteadas entre as elegíveis nas duas janelas (semente fixa), as mesmas para todas as medidas. São 870 pares direcionados por janela, calculados nas duas janelas do par.

O tamanho da amostra vem do custo do Kraskov (cerca de 0,14 s por par com 39 embaralhamentos). As janelas não se sobrepõem para que a persistência das arestas não seja inflada por dados repetidos.

**Universo completo (H2 e H3):** só para as medidas que passarem na H1, exceto M4, cujo custo é inviável no universo inteiro. Essa é uma limitação registrada.

## Hipóteses e critérios de sucesso

### H1 (principal) — a medida encontra dependência real?

Duas estatísticas por medida e por janela:

1. **Densidade em excesso:** $D - 0{,}05$, a fração de pares significativos acima do esperado sem dependência.
2. **Razão de persistência:** $P(\text{aresta em } w+1 \mid \text{aresta em } w) / D_{w+1}$. Se as arestas fossem ruído, a razão seria cerca de 1. Acima de 1, a mesma ligação reaparece no ano seguinte mais do que o acaso explica.

A densidade de cada par de janelas é a média das duas. A persistência usa as mesmas 30 ações nas duas janelas do par. Exigir elegibilidade nas duas janelas olha um ano à frente, o que não afeta este teste, porque ele não envolve nenhuma decisão de carteira.

**Sucesso de uma medida alternativa (M1 a M4):**

- (a) densidade em excesso média maior que a de M0, com teste t pareado entre janelas, p de Holm < 5% (4 comparações);
- (b) razão de persistência média maior que 1, com teste t, p < 5%.

**Previsão registrada:** M1 (volatilidade) passa, porque a transmissão de volatilidade entre ações é um fato bem documentado. M2, M3 e M4 não ficam muito acima de M0, porque os retornos diários quase não têm dependência defasada linear nem não linear.

### H2 (condicional) — a medida vira termômetro de crise?

Só para as medidas que passarem na H1 (sem M4). Repete exatamente a H1 da Etapa 3 trocando o sinal:

- densidade mensal no universo completo, janela de 252 pregões, 100 embaralhamentos;
- modelos HAR + correlação média + *absorption ratio*, com e sem a densidade;
- teste de Clark-West fora da amostra a partir de 2006.

**Sucesso:** p de Clark-West < 5% e $R^2$ fora da amostra > 0.

**Previsão registrada:** fracasso. A TE da volatilidade deve andar junto com a volatilidade realizada, que já está no modelo.

### H3 (condicional) — a medida melhora a carteira de baixo risco?

Só para as medidas que passarem na H1 (sem M4). Refaz a carteira "Periferia" da Etapa 1 com a nova medida:

- rede com 100 embaralhamentos;
- os 20% de ações menos conectadas (entrada mais saída);
- variância mínima com Ledoit-Wolf;
- rebalanceamento trimestral, mesmo universo, período e custos da Etapa 1.

**Teste:** diferença de perda $r_t^2$ contra Markowitz amostral e contra a Periferia original, com HAC (21 defasagens) e Holm.

**Sucesso:** perda significativamente menor que a de Markowitz (Holm < 5%).

**Previsão registrada:** fracasso.

## O que não muda depois de ver os resultados

Lista de medidas, parâmetros (tercis, $m = 3$, $\alpha = 0{,}5$, $k = 4$ vizinhos), 39 embaralhamentos na H1, tamanho (30 ações) e semente da amostra, janelas anuais, critérios e a regra de que H2 e H3 só rodam para quem passar na H1.

Qualquer análise além destas será marcada como **exploratória**. Todas as tentativas entram na contagem do projeto (DSR).
