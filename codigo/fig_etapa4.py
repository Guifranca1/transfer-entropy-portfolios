"""Figura da Etapa 4: persistência das arestas (média e IC 95%) das medidas das Etapas 2 e 4, na mesma amostra."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from figuras import RES, FIG, AZUL, CINZA, CINZA_ESC, TXT1, TXT2, titulo

e2 = pd.read_csv(RES / "etapa2" / "h1" / "por_par_de_janelas.csv").rename(columns={"medida": "m"})
e4 = pd.read_csv(RES / "etapa4" / "h1" / "por_par_de_janelas.csv").rename(columns={"metodo": "m"})
rot = {"M0": "TE retornos (referência)", "M1": "TE volatilidade", "M2": "TE ordinal", "M3": "TE Rényi*",
       "M4": "TE Kraskov", "G1": "Granger bivariado", "G2": "Granger cond. ao mercado",
       "G3": "TE multivariada (IDTxl)", "G4": "PCMCI"}
linhas = []
for df, ms, cor in ((e2, ["M0", "M1", "M2", "M3", "M4"], CINZA_ESC), (e4, ["G1", "G2", "G3", "G4"], AZUL)):
    for m in ms:
        x = df[df.m == m]["persistencia"].dropna()
        ic = 1.96 * x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else 0
        linhas.append((rot[m], x.mean(), ic, cor))
linhas = linhas[::-1]
fig, ax = plt.subplots(figsize=(8.5, 4.8))
for k, (n, mu, ic, cor) in enumerate(linhas):
    ax.plot([mu - ic, mu + ic], [k, k], color=cor, lw=2, solid_capstyle="round")
    ax.scatter(mu, k, color=cor, s=60, zorder=3, edgecolor="white", linewidth=1.5)
ax.axvline(1, color=CINZA_ESC, lw=1, ls=(0, (3, 2)))
ax.text(1.02, len(linhas) - 0.4, "1 = a aresta não se repete além do acaso", color=TXT2, fontsize=8.5, va="top")
ax.set_yticks(range(len(linhas)), [l[0] for l in linhas], color=TXT1)
ax.set_xlabel("Persistência das arestas de um ano para o outro (média e IC 95%)")
ax.grid(axis="y", visible=False)
ax.set_axisbelow(True)
titulo(fig, "Etapas 2 e 4: nenhuma rede defasada entre ações se repete de um ano para o outro",
       "Mesmas 25 amostras de 30 ações. Cinza: medidas da Etapa 2. Azul: métodos condicionados da Etapa 4. "
       "*Rényi: artefato do teste (ver Etapa 2).")
fig.savefig(FIG / "fig7_etapa4_persistencia.png")
