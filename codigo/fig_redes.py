"""Desenho das redes com nós e arestas (complementa docs/METODOLOGIA_REDES.md).

Uso: python codigo/fig_redes.py

Gera:
  figuras/fig9_rede_indices_grafo.png   rede de TE alinhada entre os 19 índices (Etapa 5): arestas estáveis em 26 anos
  figuras/fig10_redes_acoes_grafo.png   30 ações do S&P 500: rede de correlação (estilo do TCC) x rede de TE,
                                        no mesmo ano, e a rede de TE no ano seguinte com as arestas que se repetiram

Fontes: resultados/etapa5/h1/frequencia_arestas_alvo_x_fonte.csv (fig9);
        dados/ + saidas/etapa2/h1/ (fig10; exige ter rodado baixar_dados.py e etapa2_h1.py).
A versão anterior deste desenho é o código do TCC (Nodes.docx): rede de correlação com limiar, networkx,
cor da aresta pelo sinal e tamanho do nó pelo grau. As escolhas estão documentadas em docs/METODOLOGIA_REDES.md.
"""
import json
import numpy as np
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from figuras import RES, FIG, RAIZ, TXT1, TXT2, CINZA, CINZA_ESC, titulo

# paleta categórica de referência (validada: 3 cores, CVD ok; contraste baixo -> rótulos em todos os nós)
COR_BLOCO = {"A": "#257de0", "E": "#f47230", "M": "#00b894"}
NOME_BLOCO = {"A": "Ásia e Oceania", "E": "Europa", "M": "Américas"}
NOMES = {"^N225": "Nikkei", "^HSI": "Hang Seng", "000001.SS": "Xangai", "^AXJO": "ASX 200", "^KS11": "KOSPI",
         "^TWII": "Taiwan", "^BSESN": "Sensex", "^STI": "STI", "^JKSE": "Jacarta", "^FTSE": "FTSE 100",
         "^GDAXI": "DAX", "^FCHI": "CAC 40", "^IBEX": "IBEX", "^SSMI": "SMI", "^AEX": "AEX", "^GSPC": "S&P 500",
         "^GSPTSE": "TSX", "^BVSP": "Ibovespa", "^MXX": "IPC México"}
LIMIAR_ESTAVEL, LIMIAR_FREQUENTE = 0.80, 0.50


def fig_rede_indices():
    from etapa5_indices import BLOCOS, BLOCO_DE
    F = pd.read_csv(RES / "etapa5" / "h1" / "frequencia_arestas_alvo_x_fonte.csv", index_col=0)  # linha = alvo
    G = nx.DiGraph()
    for t in F.index:
        G.add_node(t)
    for alvo in F.index:
        for fonte in F.columns:
            f = F.loc[alvo, fonte]
            if fonte != alvo and f >= LIMIAR_FREQUENTE:
                G.add_edge(fonte, alvo, freq=f)
    # posição: círculo dividido em três arcos, na ordem do relógio (Ásia -> Europa -> Américas -> Ásia)
    pos = {}
    arcos = {"A": (100, 220), "E": (-20, 80), "M": (240, 320)}
    for b, (a0, a1) in arcos.items():
        ts = BLOCOS[b]
        angs = np.linspace(a0, a1, len(ts)) if len(ts) > 1 else [0.5 * (a0 + a1)]
        for t, a in zip(ts, angs[::-1]):
            pos[t] = (np.cos(np.radians(a)), np.sin(np.radians(a)))
    saida_estavel = {n: sum(1 for _, _, d in G.out_edges(n, data=True) if d["freq"] >= LIMIAR_ESTAVEL) for n in G}
    fig, ax = plt.subplots(figsize=(10, 8.4))
    fig.subplots_adjust(top=0.97, bottom=0.03, left=0.02, right=0.98)
    for b in "AEM":
        fortes = [(u, v) for u, v, d in G.edges(data=True) if d["freq"] >= LIMIAR_ESTAVEL and BLOCO_DE[u] == b]
        larg = [1.2 + 3 * (G[u][v]["freq"] - LIMIAR_ESTAVEL) / (1 - LIMIAR_ESTAVEL) for u, v in fortes]
        nx.draw_networkx_edges(G, pos, edgelist=fortes, ax=ax, edge_color=COR_BLOCO[b], width=larg, alpha=0.75,
                               arrows=True, arrowsize=13, connectionstyle="arc3,rad=0.12", node_size=900)
    for b in "AEM":
        ns = [n for n in G if BLOCO_DE[n] == b]
        nx.draw_networkx_nodes(G, pos, nodelist=ns, ax=ax, node_color=COR_BLOCO[b],
                               node_size=[350 + 160 * saida_estavel[n] for n in ns], edgecolors="white", linewidths=2)
    for n, (x, y) in pos.items():
        ax.text(1.16 * x, 1.16 * y, NOMES[n], ha="center", va="center", fontsize=9.5, color=TXT1)
    for b, (a0, a1) in arcos.items():
        a = np.radians(0.5 * (a0 + a1))
        raio = 1.36 if b == "M" else 1.55
        ax.text(raio * np.cos(a), raio * np.sin(a), NOME_BLOCO[b], ha="center", va="center", fontsize=12,
                fontweight="bold", color=TXT1)
    ax.set_xlim(-1.95, 1.95)
    ax.set_ylim(-1.5, 1.3)
    ax.set_aspect("equal")
    ax.axis("off")
    leg = [Line2D([0], [0], marker="o", color="w", markerfacecolor=COR_BLOCO[b], markersize=11, label=NOME_BLOCO[b])
           for b in "AEM"]
    leg += [Line2D([0], [0], color=CINZA_ESC, lw=3, label=f"aresta em ≥ {int(100 * LIMIAR_ESTAVEL)}% dos anos (cor = região da fonte)"),
           Line2D([0], [0], marker="o", color="w", markerfacecolor=CINZA, markersize=11,
                  label="tamanho do nó = nº de arestas estáveis que saem dele")]
    ax.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.5, 0.03), frameon=False, fontsize=9, ncol=2)
    n_est = sum(1 for *_, d in G.edges(data=True) if d["freq"] >= LIMIAR_ESTAVEL)
    titulo(fig, "Rede de TE alinhada entre 19 índices: a informação segue o relógio do mundo",
           f"As {n_est} arestas fonte → alvo significativas em pelo menos {int(100 * LIMIAR_ESTAVEL)}% dos 26 anos (2001–2026).\n"
           "Nenhuma liga mercados da mesma região.")
    fig.savefig(FIG / "fig9_rede_indices_grafo.png")
    plt.close(fig)
    return n_est


PAR_EXEMPLO, LIMIAR_CORR = 16, 0.50


def fig_redes_acoes():
    from dados_base import carregar
    _, ret, _, _ = carregar()
    pl = json.load(open(RAIZ / "saidas" / "etapa2" / "h1" / "planos.json"))[PAR_EXEMPLO]
    acoes = [a for a in pl["acoes"]]
    h0 = pl["h"][0]
    R = ret.iloc[h0 - 252:h0][acoes]
    ano0 = f"{R.index[0]:%m/%Y}–{R.index[-1]:%m/%Y}"
    R1 = ret.iloc[pl["h"][1] - 252:pl["h"][1]][acoes]
    ano1 = f"{R1.index[0]:%m/%Y}–{R1.index[-1]:%m/%Y}"
    C = R.corr().values
    E0 = np.load(RAIZ / "saidas" / "etapa2" / "h1" / f"par{PAR_EXEMPLO:02d}_0.npz")["M0_p"] <= 0.05   # E[alvo, fonte]
    E1 = np.load(RAIZ / "saidas" / "etapa2" / "h1" / f"par{PAR_EXEMPLO:02d}_1.npz")["M0_p"] <= 0.05
    N = len(acoes)
    np.fill_diagonal(E0, False)
    np.fill_diagonal(E1, False)
    # posições fixas nos três painéis: layout de mola pela correlação do primeiro ano (ações parecidas ficam perto)
    Gpos = nx.Graph()
    for i in range(N):
        for j in range(i + 1, N):
            Gpos.add_edge(acoes[i], acoes[j], weight=max(C[i, j], 0.0) ** 2)
    pos = nx.spring_layout(Gpos, weight="weight", seed=7, k=0.55, iterations=300)

    Gc = nx.Graph()
    Gc.add_nodes_from(acoes)
    for i in range(N):
        for j in range(i + 1, N):
            if C[i, j] >= LIMIAR_CORR:
                Gc.add_edge(acoes[i], acoes[j], corr=C[i, j])

    def grafo_te(E):
        G = nx.DiGraph()
        G.add_nodes_from(acoes)
        for i in range(N):
            for j in range(N):
                if E[i, j]:
                    G.add_edge(acoes[j], acoes[i])
        return G
    G0, G1 = grafo_te(E0), grafo_te(E1)
    rep = {(u, v) for u, v in G1.edges() if G0.has_edge(u, v)}
    esperado = E0.sum() * E1.sum() / (N * (N - 1))

    fig, axs = plt.subplots(1, 3, figsize=(16, 6.2))
    fig.subplots_adjust(top=0.90, bottom=0.02, left=0.01, right=0.99, wspace=0.05)
    tam = lambda G: [120 + 45 * G.degree(n) for n in G]
    # A: correlação
    ax = axs[0]
    nx.draw_networkx_edges(Gc, pos, ax=ax, edge_color=CINZA_ESC,
                           width=[1 + 6 * (Gc[u][v]["corr"] - LIMIAR_CORR) for u, v in Gc.edges()], alpha=0.7)
    nx.draw_networkx_nodes(Gc, pos, ax=ax, node_color=CINZA, node_size=tam(Gc), edgecolors="white", linewidths=1.5)
    ax.set_title(f"A. Correlação ≥ {str(LIMIAR_CORR).replace(".", ",")} (estilo do TCC)\n{ano0} · {Gc.number_of_edges()} arestas, sem direção",
                 fontsize=10.5, color=TXT1, loc="left")
    # B: TE no mesmo ano
    ax = axs[1]
    nx.draw_networkx_edges(G0, pos, ax=ax, edge_color="#257de0", width=0.9, alpha=0.6, arrows=True, arrowsize=8,
                           connectionstyle="arc3,rad=0.1", node_size=200)
    nx.draw_networkx_nodes(G0, pos, ax=ax, node_color="#257de0", node_size=tam(G0), edgecolors="white", linewidths=1.5)
    ax.set_title(f"B. TE defasada significativa (p ≤ 0,05)\n{ano0} · {G0.number_of_edges()} arestas fonte → alvo",
                 fontsize=10.5, color=TXT1, loc="left")
    # C: TE no ano seguinte, destacando as que se repetiram
    ax = axs[2]
    novas = [e for e in G1.edges() if e not in rep]
    nx.draw_networkx_edges(G1, pos, edgelist=novas, ax=ax, edge_color="#c9c9c9", width=0.8, arrows=True,
                           arrowsize=7, connectionstyle="arc3,rad=0.1", node_size=200)
    nx.draw_networkx_edges(G1, pos, edgelist=list(rep), ax=ax, edge_color="#f47230", width=2.6, arrows=True,
                           arrowsize=14, connectionstyle="arc3,rad=0.1", node_size=200)
    nx.draw_networkx_nodes(G1, pos, ax=ax, node_color=CINZA, node_size=tam(G1), edgecolors="white", linewidths=1.5)
    ax.set_title(f"C. TE no ano seguinte ({ano1})\n{G1.number_of_edges()} arestas; laranja = repetidas do painel B: "
                 f"{len(rep)} (acaso: {f'{esperado:.1f}'.replace('.', ',')})", fontsize=10.5, color=TXT1, loc="left")
    for ax in axs:
        for n, (x, y) in pos.items():
            ax.text(x, y - 0.075, n, ha="center", va="top", fontsize=7.5, color=TXT2)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.margins(0.08)
    titulo(fig, "As mesmas 30 ações do S&P 500: a correlação tem estrutura; a rede de TE muda de um ano para o outro",
           "Posição dos nós fixa nos três painéis (ações mais correlacionadas ficam perto). Tamanho do nó = número de "
           "arestas. Amostra sorteada da Etapa 2 (par de anos nº 16).")
    fig.savefig(FIG / "fig10_redes_acoes_grafo.png")
    plt.close(fig)
    return {"corr_arestas": Gc.number_of_edges(), "te_w": G0.number_of_edges(), "te_w1": G1.number_of_edges(),
            "repetidas": len(rep), "esperado": round(esperado, 1), "anos": [ano0, ano1]}


if __name__ == "__main__":
    print("fig9: arestas estáveis =", fig_rede_indices())
    print("fig10:", fig_redes_acoes())
