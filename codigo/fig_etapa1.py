"""Figura da Etapa 1: volatilidade fora da amostra e pertença ao MCS 10%, nas duas bases."""
import pandas as pd
import matplotlib.pyplot as plt
from figuras import RES, FIG, AZUL, CINZA_ESC, TXT1, TXT2, GRADE, titulo

bases = [("Yahoo, universo point-in-time (2001–2026)", "yahoo_trimestral", AZUL, "o"),
         ("Base original Bloomberg, 166 ações (2001–2021)", "base_original_trimestral", CINZA_ESC, "s")]
tabs = {k: pd.read_csv(RES / "etapa1" / k / "risco_metricas.csv").set_index("carteira") for _, k, _, _ in bases}
ordem = tabs["yahoo_trimestral"]["vol_anual_%"].sort_values(ascending=False).index
rot = {"LETE original (sem look-ahead)": "LETE original", "Periferia da rede TE causal": "Periferia rede TE"}
fig, ax = plt.subplots(figsize=(9, 5))
for j, (nome, k, cor, mk) in enumerate(bases):
    t = tabs[k].loc[ordem]
    y = [i + (0.17 if j == 0 else -0.17) for i in range(len(t))]
    dentro = t["no_MCS_10%"].astype(bool).values
    ax.scatter(t["vol_anual_%"][dentro], [v for v, d in zip(y, dentro) if d], s=70, color=cor, marker=mk,
               edgecolor="white", linewidth=1.5, zorder=3, label=f"{nome}: no MCS")
    ax.scatter(t["vol_anual_%"][~dentro], [v for v, d in zip(y, dentro) if not d], s=70, facecolor="white",
               edgecolor=cor, marker=mk, linewidth=2, zorder=3, label=f"{nome}: fora do MCS")
ax.set_yticks(range(len(ordem)), [rot.get(c, c) for c in ordem], color=TXT1)
ax.set_xlabel("Volatilidade anualizada fora da amostra (%)")
ax.grid(axis="y", visible=False)
ax.legend(loc="upper center", bbox_to_anchor=(0.42, -0.12), ncol=2, frameon=False, fontsize=8.5)
titulo(fig, "Etapa 1: nenhum estimador com TE fica abaixo do risco da covariância amostral",
       "Carteiras de variância mínima, rebalanceamento trimestral. Marcador cheio: dentro do Model Confidence Set a 10%.")
fig.savefig(FIG / "fig4_etapa1_mcs.png")
