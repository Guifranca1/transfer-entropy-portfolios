# Etapa 4 — Hipóteses registradas antes da execução

**Data do registro:** 03/12/2026, antes de qualquer cálculo desta etapa.
**Projeto:** revisão do TCC "Construção de Redes Complexas via Transferência de Entropia para Construção de Portfólios".

## Objetivo

As Etapas 1 a 3 usaram redes **bivariadas**: cada par de ações foi testado isoladamente. Uma rede bivariada pode errar de dois jeitos:

- **Arestas falsas**, quando um terceiro ativo move os dois. O principal candidato é o próprio mercado: ações grandes reagem antes e ações pequenas reagem com atraso (Lo e MacKinlay, 1990).
- **Arestas perdidas**, quando o efeito só aparece depois de descontar os outros ativos.

Esta etapa testa métodos que **condicionam** em outros ativos e compara a TE com os métodos de rede mais usados em finanças.

## Métodos

| Código | Método | Detalhe |
|---|---|---|
| G1 | Granger bivariado | $X_t \sim X_{t-1} + Y_{t-1}$; teste F a 5%. É a rede de Billio, Getmansky, Lo e Pelizzon (2012) |
| G2 | Granger condicionado ao mercado | $X_t \sim X_{t-1} + Y_{t-1} + M_{t-1}$, com $M$ = S&P 500 TR; teste F a 5% |
| G3 | TE multivariada (algoritmo do IDTxl) | Ver abaixo |
| G4 | PCMCI | Runge et al. (2019), pacote `tigramite`: ParCorr, defasagem máxima 5, `pc_alpha` = 0,05, nível 0,05 |

**G3 em detalhe.** Seleção gulosa de Novelli, Wollstadt, Mediano, Wibral e Lizier (2019):

- histórico do próprio alvo com defasagens de 1 a 5;
- fontes candidatas: as outras ações e o mercado, com defasagens de 1 a 5;
- teste de máxima estatística na inclusão, de mínima estatística na poda e teste omnibus, cada um com 100 embaralhamentos, a 5%;
- estimador gaussiano (informação mútua condicional linear).

O IDTxl não está disponível como pacote instalável, e o projeto não executa código de terceiros baixado. Por isso o algoritmo foi reimplementado.

Em G3 e G4 o mercado entra como **mais um nó** da rede. Nas métricas, porém, só contam as arestas de ação para ação.

## Desenho (fixado antes de rodar)

**Amostra:** exatamente a da Etapa 2 (`saidas/etapa2/h1/planos.json`):

- 25 pares de janelas anuais consecutivas, sem sobreposição, 2001–2026;
- 30 ações elegíveis nas duas janelas do par;
- 870 pares direcionados de ações por janela.

**Calibração (antes dos dados reais):** taxa de arestas falsas de cada método em dados simulados com 30 ações sem nenhuma transferência defasada, em três cenários:

- independentes;
- um fator comum com correlação de 0,6;
- um fator comum que **lidera** as ações em um dia.

O último cenário imita o efeito do mercado.

## Hipóteses e critérios de sucesso

### H1 (principal) — o método encontra estrutura defasada estável?

**Critério principal:** razão de persistência (mesma definição da Etapa 2), $P(\text{aresta em } w+1 \mid \text{aresta em } w) / D_{w+1}$. Ela vale cerca de 1 quando as arestas não se repetem além do acaso, seja qual for a calibração do teste.

**Sucesso de um método:** persistência média > 1 com teste t (HAC, 1 defasagem) e p unilateral de Holm < 5%, entre os 4 métodos.

Também são reportados a densidade e a fração de arestas que aparecem nas duas janelas.

**Previsões registradas:**

1. G1 passa, porque a liderança do mercado gera arestas ação→ação que se repetem: as mesmas ações lentas recebem arestas todo ano.
2. G2, G3 e G4, que condicionam no mercado, perdem a maior parte dessa persistência e **não** passam.

Se essa previsão se confirmar, a estrutura "estável" das redes bivariadas é o efeito do mercado, não transmissão entre empresas.

### H2 — índices de conectividade como termômetro de crise

Mesmo desenho da H1 da Etapa 3: 311 datas mensais, janela de 252 pregões, controles HAR + correlação média + *absorption ratio*, teste de Clark-West fora da amostra a partir de 2006.

Dois índices, com correção de Holm entre eles:

- **(a) Conectividade total de Diebold e Yilmaz (2012):**
  - VAR(1) dos retornos;
  - decomposição generalizada da variância a 10 dias;
  - média de 5 sorteios de 40 ações elegíveis por data, com semente fixa, porque um VAR com 490 ações e 252 dias não é estimável.
- **(b) Grau de causalidade de Granger (Billio et al., 2012):** densidade da rede G1 no universo completo.

**Sucesso:** p de Clark-West de Holm < 5% e $R^2$ fora da amostra > 0.

**Previsão registrada:** os dois fracassam.

- A conectividade de Diebold e Yilmaz é dominada pela correlação contemporânea, que já está nos controles.
- A densidade de Granger tende a seguir a volatilidade.

## O que fica de fora

A carteira (uso de risco) não é testada nesta etapa. As Etapas 1 e 2 mostraram que a carteira de periferia piora o risco. Além disso, os métodos condicionados (G3 e G4) não escalam para o universo completo.

## O que não muda depois de ver os resultados

Métodos e parâmetros (defasagens, testes, 100 embaralhamentos, 5%), amostra da Etapa 2, critérios, desenho da H2 (5 sorteios de 40 ações, horizonte de 10 dias).

Qualquer análise além destas será marcada como **exploratória**. Todas as tentativas entram na contagem do projeto (DSR).
