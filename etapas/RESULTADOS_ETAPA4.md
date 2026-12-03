# Etapa 4 — Resultados contra as hipóteses registradas

**Data:** 03/12/2026.
**Registro prévio:** `HIPOTESES_ETAPA4.md` (03/12/2026, 11:01, antes de qualquer cálculo desta rodada).
**Código:**

- `codigo/redes_condicionadas.py`: os quatro métodos e o índice de Diebold-Yilmaz;
- `codigo/etapa4.py`: H1 e H2;
- `codigo/fig_etapa4.py`: figura.

**Saídas:** `resultados/etapa4/`.

Tudo o que não estava no registro prévio está marcado como **exploratório**.

> **Nota de transparência.** Ao começar esta etapa, encontrei no ambiente de trabalho arquivos de uma tentativa anterior da Etapa 4, feita na manhã de 03/12 e interrompida: H1 com seis métodos, Diebold-Yilmaz em retornos e em volatilidade, e uma carteira com TE multivariada com 93 de 104 janelas.
>
> O registro de hipóteses daquela tentativa foi sobrescrito por este, e não há cópia dele. Por isso, os números daquela tentativa **não foram lidos nem usados**. Os arquivos estão guardados em `arquivo/etapa4_tentativa_interrompida/` e contam como tentativas do projeto para o DSR.

## Resumo

1. **H1:** nenhum dos quatro métodos encontra arestas que se repitam de um ano para o outro além do acaso.
   - Previ que o Granger bivariado passaria, por efeito da liderança do mercado. **Errei:** a persistência dele é de 1,07, com p de Holm de 0,69.
   - Condicionar no mercado (Granger condicionado, TE multivariada, PCMCI) também não produz estrutura estável, como eu previa.
2. **H2:** nem a conectividade de Diebold-Yilmaz nem a densidade de Granger melhoram a previsão de volatilidade. A de Granger chega perto, mas não passa: p de Clark-West de Holm 0,079 e $R^2$ fora da amostra de −2,5%.

**Conclusão:** o resultado das Etapas 2 e 3 vale também para os métodos condicionados e para os índices clássicos de conectividade. **Nas ações do S&P 500, com dados diários, a rede defasada muda de um ano para o outro e não ajuda a prever o mercado.**

![Etapa 4](../figuras/fig7_etapa4_persistencia.png)

## Calibração (dados simulados, 30 ações, 252 dias, sem transferência defasada)

Fração de arestas falsas:

| Cenário | G1 Granger | G2 Granger + mercado | G3 TE multivariada | G4 PCMCI |
|---|---:|---:|---:|---:|
| Independentes | 5,2% | 5,1% | 0,2% | 23,3% |
| Fator comum (correlação de 0,6) | 7,0% | 8,4% | 0,2% | 27,5% |
| Fator que lidera as ações em 1 dia | **22,9%** | 4,3% | 0,6% | 33,2% |

- **G1:** a liderança do mercado gera muitas arestas falsas.
- **G2:** condicionar no mercado resolve.
- **G3:** controla o erro na rede inteira, por isso é bem conservador.
- **G4:** conta a aresta se **qualquer** uma das 5 defasagens for significativa a 5%. Daí a taxa de cerca de 23% ($1 - 0{,}95^5$), mantida como registrada. A persistência, critério da H1, não depende dessa calibração.

Os quatro detectam um acoplamento verdadeiro ($X_{t+1} = 0{,}4\,Y_t + \varepsilon$).

## H1 — Estrutura defasada estável?

Mesma amostra da Etapa 2: 25 pares de anos, 30 ações, 870 pares direcionados por janela.

| Método | Densidade | Persistência | p de Holm | Arestas repetidas / total | Passa? |
|---|---:|---:|---:|---:|:---:|
| G1 Granger bivariado | 9,1% | 1,07 | 0,69 | 200 / 1.964 | não |
| G2 Granger condicionado ao mercado | 8,7% | 1,10 | 0,65 | 181 / 1.853 | não |
| G3 TE multivariada (algoritmo IDTxl) | 0,6% | 0,00 | 1,00 | 0 / 123 | não |
| G4 PCMCI | 28,5% | 1,00 | 0,87 | 1.767 / 6.103 | não |

**Leitura de G3.** A TE multivariada encontra, em média, 5 arestas ação→ação por janela. Mesmo que fossem todas reais, o número esperado de repetições seria muito pequeno. O zero de G3 é **pouco informativo**: o método quase não encontra arestas, e isso por si só já diz que há pouca dependência defasada condicional.

**Previsões registradas:**

- G1 passaria: **errada**.
- G2, G3 e G4 não passariam: **certa**.

### Exploratório: o que muda ao condicionar no mercado

- **Densidade:** o Granger bivariado encontra 9,1% de arestas, acima dos 5% nominais e dos 7% da calibração com fator comum. Há alguma dependência defasada linear entre ações, mais do que a TE em tercis (Etapa 2) detecta.
- **Arestas mantidas:** ao condicionar no mercado (G2), só **53%** das arestas de G1 continuam. Surgem outras em número parecido, e a densidade quase não muda (8,7%).
- **Persistência:** nem as arestas de G1 nem as de G2 se repetem de um ano para o outro além do acaso.

**Conclusão:** a liderança do mercado explica cerca de metade das arestas bivariadas, mas não cria uma estrutura estável. O mesmo vale para o que sobra depois de descontá-la.

## H2 — Índices de conectividade como termômetro de crise

311 datas mensais, controles HAR + correlação média + *absorption ratio*, fora da amostra a partir de 2006 (250 meses).

| Índice | Coef. dentro da amostra (dp) | t HAC | $R^2$ fora (B sobre A) | Clark-West t | p de Holm | Sucesso? |
|---|---:|---:|---:|---:|---:|:---:|
| (a) Diebold-Yilmaz total | −0,031 | −0,40 | −0,9% | −1,85 | 0,97 | não |
| (b) Densidade de Granger (Billio) | +0,033 | 1,41 | −2,5% | 1,76 | 0,079 | não |

**Por que os dois fracassam:**

- **Diebold-Yilmaz:** tem correlação de **0,96** com a correlação média entre as ações. Com retornos diários, o índice mede essencialmente a correlação contemporânea, que já está nos controles.
- **Densidade de Granger:** tem correlação de 0,48 com a correlação média e de 0,50 com a volatilidade passada.
  - O Clark-West sem correção chega a p = 0,039, mas não passa depois de Holm.
  - O $R^2$ fora da amostra é negativo, ou seja, o modelo com Granger erra mais que o modelo sem ele.
  - O Clark-West corrige o ruído de estimar um modelo maior. Por isso pode apontar ganho mesmo quando o erro observado piora.

**Previsão registrada:** fracasso dos dois. **Certa.**

## Conclusão da Etapa 4

| Pergunta | Resposta |
|---|---|
| Condicionar em outros ativos revela uma rede defasada estável? | Não. Granger condicionado, TE multivariada e PCMCI mudam de ano para ano tanto quanto as redes bivariadas. |
| A liderança do mercado cria arestas falsas? | Cria, em cerca de metade das arestas de Granger. Mas mesmo essas não se repetem de um ano para o outro, ao contrário do que eu previa. |
| Os índices clássicos de conectividade ajudam a prever a volatilidade? | Não. Diebold-Yilmaz repete a correlação média. A densidade de Granger chega perto, mas não passa. |

Para o artigo final, as Etapas 1 a 4 formam um resultado negativo consistente e bem testado. A TE, em qualquer forma testada aqui, não encontra estrutura útil em retornos diários do S&P 500: bivariada ou condicionada, discreta ou contínua, de retornos ou de volatilidade.

**Contagem para o DSR:** a Etapa 4 não acrescenta estratégias de investimento, só testes de previsão. A tentativa interrompida tinha uma carteira incompleta, que não foi avaliada.

## Arquivos (em `resultados/etapa4/`)

| Arquivo | Conteúdo |
|---|---|
| `h1/h1_resumo.csv` | H1 por método |
| `h1/por_par_de_janelas.csv` | densidade, persistência e concentração por par de anos |
| `h2/resumo.json` | H2 para os dois índices |
| `h2/DY/` e `h2/Granger/` | sinais mensais, alvos e coeficientes |
