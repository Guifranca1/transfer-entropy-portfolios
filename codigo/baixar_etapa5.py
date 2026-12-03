"""
Baixa os dados da Etapa 5 (índices globais em fusos diferentes e ações da B3), de 2000 até hoje.

Uso (de qualquer pasta):
    python codigo/baixar_etapa5.py

Os arquivos vão para dados/etapa5/ dentro do repositório.

Gera:
    indices_globais.csv.gz   -> abertura e fechamento de 24 índices (Ásia, Europa, Américas), colunas "TICKER|Open" e "TICKER|Close"
    precos_b3.csv.gz         -> fechamento AJUSTADO (dividendos e desdobramentos) das ações da B3, uma coluna por ticker
    cdi.csv.gz               -> CDI diário (% ao dia), série 12 do Banco Central (taxa livre de risco no Brasil)
    cobertura_etapa5.csv     -> para cada ticker: baixou ou não, primeira/última data, nº de dias

Pode ser interrompido e rodado de novo: os lotes já baixados ficam em ./_lotes_etapa5 e são reaproveitados.
"""
import os
import sys
import time
import pandas as pd
from pathlib import Path

try:
    import yfinance as yf
except ImportError:
    sys.exit("Falta o yfinance. Rode antes:  pip install yfinance pandas requests")

INICIO = "1999-12-01"
FIM = None
LOTE = 40
PAUSA = 2
DESTINO = Path(__file__).resolve().parents[1] / "dados" / "etapa5"
PASTA_LOTES = str(DESTINO / "_lotes")

# Índices por região (fuso). A ordem de fechamento num mesmo dia é: Ásia/Oceania -> Europa -> Américas.
INDICES = {
    "Asia/Oceania": ["^N225", "^HSI", "000001.SS", "^AXJO", "^KS11", "^TWII", "^BSESN", "^STI", "^JKSE"],
    "Europa": ["^FTSE", "^GDAXI", "^FCHI", "^STOXX50E", "^IBEX", "^SSMI", "^AEX"],
    "Americas": ["^GSPC", "^DJI", "^IXIC", "^GSPTSE", "^BVSP", "^MXX", "^MERV", "^VIX"],
}

# Ações da B3: composições recentes do Ibovespa, mais nomes antigos e tickers que mudaram de código.
# Tickers que o Yahoo não tiver aparecem como "sem dados" em cobertura_etapa5.csv; isso é esperado.
B3 = """
ABEV3 ALOS3 ASAI3 AURE3 AZUL4 AZZA3 B3SA3 BBAS3 BBDC3 BBDC4 BBSE3 BEEF3 BPAC11 BRAP4 BRAV3 BRFS3 BRKM5
CCRO3 CIEL3 CMIG4 CMIN3 COGN3 CPFE3 CPLE3 CPLE6 CRFB3 CSAN3 CSMG3 CSNA3 CVCB3 CXSE3 CYRE3 DIRR3 DXCO3
ECOR3 EGIE3 ELET3 ELET6 EMBR3 EMBJ3 ENEV3 ENGI11 EQTL3 EZTC3 FLRY3 GGBR4 GOAU4 GOLL4 HAPV3 HYPE3 IGTI11
IRBR3 ISAE4 ITSA4 ITUB4 JBSS3 KLBN11 LREN3 LWSA3 MBRF3 MGLU3 MOTV3 MRFG3 MRVE3 MULT3 NTCO3 NATU3 PCAR3
PETR3 PETR4 PETZ3 POMO4 PRIO3 PSSA3 RADL3 RAIL3 RAIZ4 RDOR3 RECV3 RENT3 RRRP3 SANB11 SBSP3 SLCE3 SMFT3
SMTO3 SOMA3 STBP3 SUZB3 TAEE11 TIMS3 TOTS3 TRPL4 UGPA3 USIM5 VALE3 VAMO3 VBBR3 VIIA3 VIVA3 VIVT3 WEGE3
YDUQ3 AXIA3 AXIA6 BRML3 ARZZ3 ENBR3 ALPA4 BRDT3 KROT3 ESTC3 SMLS3 QUAL3 TIET11 CESP6 ELPL3 OIBR3 GFSA3
MMXM3 OGXP3 LAME4 BTOW3 HGTX3 VVAR3 PDGR3 RSID3 TCSA3 CTIP3 FIBR3 SULA11 LIGT3 DTEX3 TOTS3 CPLE6 SAPR11
""".split()
B3 = sorted(set(t + ".SA" for t in B3))


def baixar(tickers, campos=("Close",), ajustar=True, tentativas=3):
    for t in range(tentativas):
        try:
            d = yf.download(tickers, start=INICIO, end=FIM, auto_adjust=ajustar,
                            progress=False, threads=True, group_by="column")
            if d is None or d.empty:
                return pd.DataFrame()
            partes = []
            for c in campos:
                x = d[c]
                if isinstance(x, pd.Series):
                    x = x.to_frame(tickers[0])
                partes.append(x.add_suffix(f"|{c}") if len(campos) > 1 else x)
            return pd.concat(partes, axis=1)
        except Exception as e:
            print(f"   erro ({e}); tentando de novo em {10 * (t + 1)} s")
            time.sleep(10 * (t + 1))
    return pd.DataFrame()


def cobertura(tabela, tickers, sufixo=""):
    linhas = []
    for t in tickers:
        c = t + sufixo
        if c in tabela.columns and tabela[c].notna().any():
            s = tabela[c].dropna()
            linhas.append((t, "ok", s.index[0].date(), s.index[-1].date(), len(s)))
        else:
            linhas.append((t, "sem dados", None, None, 0))
    return linhas


def baixar_cdi():
    """CDI diário do Banco Central (SGS 12), em blocos de até 10 anos (limite da API)."""
    import requests
    blocos = []
    ano = 2000
    hoje = pd.Timestamp.today()
    while ano <= hoje.year:
        ini, fim = f"01/01/{ano}", f"31/12/{min(ano + 9, hoje.year)}"
        url = ("https://api.bcb.gov.br/dados/serie/bcdata.sgs.12/dados"
               f"?formato=json&dataInicial={ini}&dataFinal={fim}")
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        blocos.append(pd.DataFrame(r.json()))
        ano += 10
        time.sleep(1)
    cdi = pd.concat(blocos)
    cdi["data"] = pd.to_datetime(cdi["data"], dayfirst=True)
    cdi["cdi_%_ao_dia"] = cdi["valor"].astype(float)
    return cdi.set_index("data")[["cdi_%_ao_dia"]].sort_index()


def main():
    os.makedirs(PASTA_LOTES, exist_ok=True)
    os.chdir(DESTINO)

    # 1) índices globais: abertura e fechamento SEM ajuste (índices de preço; a abertura importa para os fusos)
    arq = os.path.join(PASTA_LOTES, "indices.csv")
    todos = [t for g in INDICES.values() for t in g]
    if not os.path.exists(arq):
        print(f"índices globais ({len(todos)})")
        baixar(todos, campos=("Open", "Close"), ajustar=False).to_csv(arq)
    ind = pd.read_csv(arq, index_col=0, parse_dates=True).sort_index()
    ind.index.name = "data"
    ind.to_csv("indices_globais.csv.gz", float_format="%.8g", compression="gzip")

    # 2) ações da B3: fechamento ajustado, em lotes
    lotes = [B3[i:i + LOTE] for i in range(0, len(B3), LOTE)]
    print(f"{len(B3)} tickers da B3 em {len(lotes)} lotes")
    for k, lote in enumerate(lotes, 1):
        arq = os.path.join(PASTA_LOTES, f"b3_{k:03d}.csv")
        if os.path.exists(arq):
            continue
        print(f"lote {k}/{len(lotes)}")
        baixar(lote).to_csv(arq)
        time.sleep(PAUSA)
    partes = [pd.read_csv(os.path.join(PASTA_LOTES, f), index_col=0, parse_dates=True)
              for f in sorted(os.listdir(PASTA_LOTES)) if f.startswith("b3_")]
    b3 = pd.concat([p for p in partes if not p.empty], axis=1)
    b3 = b3.loc[:, ~b3.columns.duplicated()].dropna(how="all", axis=1).sort_index()
    b3.index.name = "data"
    b3.to_csv("precos_b3.csv.gz", float_format="%.8g", compression="gzip")

    # 3) CDI
    try:
        baixar_cdi().to_csv("cdi.csv.gz", float_format="%.8g", compression="gzip")
        print("CDI ok")
    except Exception as e:
        print(f"CDI não baixou ({e}). Não tem problema: dá para seguir sem ele.")

    # 4) cobertura
    cob = [("indice",) + x for x in cobertura(ind, todos, "|Close")]
    cob += [("b3",) + x for x in cobertura(b3, B3)]
    cob = pd.DataFrame(cob, columns=["grupo", "ticker_yahoo", "status", "primeira_data", "ultima_data", "n_dias"])
    cob.to_csv("cobertura_etapa5.csv", index=False)
    for g in ("indice", "b3"):
        c = cob[cob.grupo == g]
        print(f"{g}: {(c.status == 'ok').sum()} de {len(c)} com dados")
    print(f"\nPronto. Arquivos em {DESTINO}")


if __name__ == "__main__":
    main()
