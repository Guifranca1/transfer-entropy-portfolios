"""Figura da Etapa 5: frequência das arestas da rede de TE alinhada entre índices (fonte -> alvo), 26 anos."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from figuras import RES, FIG, AZUL, TXT1, TXT2, CINZA_ESC, titulo
from etapa5_indices import BLOCOS

NOMES = {"^N225": "Nikkei", "^HSI": "Hang Seng", "000001.SS": "Xangai", "^AXJO": "ASX 200", "^KS11": "KOSPI",
         "^TWII": "Taiwan", "^BSESN": "Sensex", "^STI": "STI", "^JKSE": "Jacarta", "^FTSE": "FTSE 100",
         "^GDAXI": "DAX", "^FCHI": "CAC 40", "^IBEX": "IBEX", "^SSMI": "SMI", "^AEX": "AEX", "^GSPC": "S&P 500",
         "^GSPTSE": "TSX", "^BVSP": "Ibovespa", "^MXX": "IPC México"}
F = pd.read_csv(RES / "etapa5" / "h1" / "frequencia_arestas_alvo_x_fonte.csv", index_col=0)
M = F.values.T                                   # linhas = fonte, colunas = alvo
np.fill_diagonal(M, np.nan)
cmap = LinearSegmentedColormap.from_list("seq", ["#f4f6fb", "#9dbcf0", AZUL, "#0b3a7a"])
fig, ax = plt.subplots(figsize=(8.6, 7.6))
im = ax.imshow(100 * M, cmap=cmap, vmin=0, vmax=100)
rot = [NOMES[t] for t in F.index]
ax.set_xticks(range(len(rot)), rot, rotation=60, ha="right", fontsize=8.5, color=TXT1)
ax.set_yticks(range(len(rot)), rot, fontsize=8.5, color=TXT1)
ax.set_xlabel("Alvo (mercado que recebe a informação)")
ax.set_ylabel("Fonte (último fechamento antes do alvo)")
ax.grid(False)
lim = np.cumsum([len(v) for v in BLOCOS.values()])[:-1] - 0.5
for x in lim:
    ax.axhline(x, color="white", lw=2.5)
    ax.axvline(x, color="white", lw=2.5)
cb = fig.colorbar(im, ax=ax, shrink=0.75, pad=0.02)
cb.set_label("% dos anos com aresta significativa", color=TXT2)
cb.outline.set_visible(False)
titulo(fig, "Etapa 5: entre bolsas de fusos diferentes, a TE acha uma rede forte e estável",
       "TE alinhada pelos fusos, janelas anuais 2001–2026. Blocos: Ásia e Oceania, Europa, Américas. "
       "O mesmo bloco quase não tem arestas.")
fig.savefig(FIG / "fig8_etapa5_rede_indices.png")
