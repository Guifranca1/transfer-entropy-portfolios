"""
Monta a base de dados do projeto na pasta dados/ (nada disto é versionado no Git).

  1. Composição histórica do S&P 500 (repositório público fja05680/sp500, licença MIT)
     -> dados/composicao_sp500.csv e dados/tickers.csv
  2. Preços de fechamento ajustados (dividendos e desdobramentos) do Yahoo Finance
     -> dados/precos.csv.gz, dados/indices.csv.gz (^GSPC, ^SP500TR, ^IRX), dados/cobertura.csv

Uso:  python codigo/baixar_dados.py
Pode ser interrompido e rodado de novo: os lotes de preços já baixados ficam em dados/_lotes.
Os termos de uso do Yahoo Finance não permitem redistribuir os preços; por isso cada pessoa baixa a própria cópia.
"""
import io
import os
import sys
import time
import urllib.request
import urllib.parse
import pandas as pd

from dados_base import PASTA

URL_COMPOSICAO = ("https://raw.githubusercontent.com/fja05680/sp500/master/"
                  + urllib.parse.quote("S&P 500 Historical Components & Changes (Updated).csv"))
INICIO = "1999-12-01"
LOTE = 50
PAUSA = 2


def baixar_composicao():
    print("baixando composição histórica do S&P 500 ...")
    with urllib.request.urlopen(URL_COMPOSICAO, timeout=60) as r:
        comp = pd.read_csv(io.BytesIO(r.read()))
    comp.to_csv(PASTA / "composicao_sp500.csv", index=False)
    comp["date"] = pd.to_datetime(comp["date"])
    d = comp[comp["date"] >= "2000-01-01"]
    primeira, ultima = {}, {}
    for data, ts in zip(d["date"], d["tickers"]):
        for t in ts.split(","):
            t = t.strip()
            primeira.setdefault(t, data)
            ultima[t] = data
    tick = pd.DataFrame({"ticker_sp500": list(primeira)})
    tick["ticker_yahoo"] = tick["ticker_sp500"].str.replace(".", "-", regex=False)
    tick["primeira_data_no_indice"] = tick["ticker_sp500"].map(primeira).dt.date
    tick["ultima_data_no_indice"] = tick["ticker_sp500"].map(ultima).dt.date
    tick.sort_values("ticker_sp500").to_csv(PASTA / "tickers.csv", index=False)
    print(f"   {len(tick)} tickers passaram pelo índice desde 2000")
    return tick


def baixar_yahoo(tickers, yf, tentativas=3):
    for t in range(tentativas):
        try:
            d = yf.download(tickers, start=INICIO, auto_adjust=True, progress=False,
                            threads=True, group_by="column")
            if d is None or d.empty:
                return pd.DataFrame()
            close = d["Close"]
            if isinstance(close, pd.Series):
                close = close.to_frame(tickers[0])
            return close
        except Exception as e:
            print(f"   erro ({e}); nova tentativa em {10 * (t + 1)} s")
            time.sleep(10 * (t + 1))
    return pd.DataFrame()


def main():
    try:
        import yfinance as yf
    except ImportError:
        sys.exit("Falta o yfinance:  pip install -r requirements.txt")
    os.makedirs(PASTA, exist_ok=True)
    tick = baixar_composicao()
    tickers = tick["ticker_yahoo"].tolist()
    pasta_lotes = PASTA / "_lotes"
    os.makedirs(pasta_lotes, exist_ok=True)
    lotes = [tickers[i:i + LOTE] for i in range(0, len(tickers), LOTE)]
    for k, lote in enumerate(lotes, 1):
        arq = pasta_lotes / f"lote_{k:03d}.csv"
        if arq.exists():
            continue
        print(f"preços: lote {k}/{len(lotes)}")
        baixar_yahoo(lote, yf).to_csv(arq)
        time.sleep(PAUSA)
    partes = [pd.read_csv(f, index_col=0, parse_dates=True) for f in sorted(pasta_lotes.glob("*.csv"))]
    precos = pd.concat([p for p in partes if not p.empty], axis=1)
    precos = precos.loc[:, ~precos.columns.duplicated()].dropna(how="all", axis=1).sort_index()
    precos.index.name = "data"
    precos.to_csv(PASTA / "precos.csv.gz", float_format="%.8g", compression="gzip")
    idx = baixar_yahoo(["^GSPC", "^SP500TR", "^IRX"], yf)
    idx.index.name = "data"
    idx.to_csv(PASTA / "indices.csv.gz", float_format="%.8g", compression="gzip")
    cob = [(t, "ok", precos[t].first_valid_index().date(), precos[t].last_valid_index().date(),
            int(precos[t].notna().sum())) if t in precos.columns else (t, "sem dados", None, None, 0)
           for t in tickers]
    pd.DataFrame(cob, columns=["ticker_yahoo", "status", "primeira_data", "ultima_data", "n_dias"]) \
        .to_csv(PASTA / "cobertura.csv", index=False)
    print(f"pronto: {sum(c[1] == 'ok' for c in cob)} de {len(cob)} tickers com preço; {len(precos)} dias")


if __name__ == "__main__":
    main()
