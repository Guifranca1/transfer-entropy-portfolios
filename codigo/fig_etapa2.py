"""Figura da Etapa 2: densidade em excesso e persistência das arestas por medida."""
import pandas as pd
import matplotlib.pyplot as plt
from figuras import RES, FIG, AZUL, CINZA, CINZA_ESC, TXT1, TXT2, titulo

t = pd.read_csv(RES / "etapa2" / "h1" / "h1_resumo.csv")
c = pd.read_csv(RES / "etapa2" / "h1" / "exploratorio_permutacao_condicional.csv")
rot = {"M0": "M0 Retornos (referência)", "M1": "M1 Volatilidade |r|", "M2": "M2 Ordinal", "M3": "M3 Rényi",
       "M4": "M4 Kraskov", "M0c": "M0 com perm. condicional", "M1c": "M1 com perm. condicional",
       "M3c": "M3 com perm. condicional"}
linhas = [(rot[m], e, p, AZUL if m == "M3" else CINZA_ESC) for m, e, p in
          zip(t.medida, t.excesso_medio_pp, t.persistencia_media)]
linhas += [(rot[m], e, p, CINZA) for m, e, p in zip(c.medida, c.excesso_medio_pp, c.persistencia_media)]
linhas = linhas[::-1]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
y = range(len(linhas))
a1.barh(y, [l[1] for l in linhas], color=[l[3] for l in linhas], height=0.6)
a1.axvline(0, color=CINZA_ESC, lw=1)
a1.set_xlabel("Arestas significativas acima de 5% (p.p.)")
a2.scatter([l[2] for l in linhas], y, color=[l[3] for l in linhas], s=60, zorder=3)
a2.axvline(1, color=CINZA_ESC, lw=1, ls=(0, (3, 2)))
a2.text(1.01, len(linhas) - 0.6, "1 = arestas não se repetem\nalém do acaso", color=TXT2, fontsize=8.5, va="top")
a2.set_xlabel("Persistência de um ano para o outro (razão)")
a1.set_yticks(list(y), [l[0] for l in linhas], color=TXT1)
for ax in (a1, a2):
    ax.grid(axis="y", visible=False)
    ax.set_axisbelow(True)
titulo(fig, "Etapa 2: só o Rényi passou, e por um defeito do teste",
       "30 ações sorteadas por par de anos, 2001–2026. Barras cinza-claras: correção exploratória (permutação condicional ao passado do alvo).")
fig.savefig(FIG / "fig6_etapa2_medidas.png")
