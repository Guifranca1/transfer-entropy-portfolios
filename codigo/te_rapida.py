"""Transferência de Entropia vetorizada (k = l = 1), validada contra o porte do código original.

TE(i <- j) = sum p(a,b,c) log2[ p(a,b,c) p(b) / (p(a,b) p(b,c)) ],
com a = X_i(t+1), b = X_i(t) e c = fonte:
  - modo "defasado":      c = X_j(t)     -> TE causal de Schreiber (Y_t -> X_{t+1})
  - modo "contemporaneo": c = X_j(t+1)   -> equivale à LETE do TCC (bloco [defasada <- original])
"""
import numpy as np


def simbolizar_quantis(R, k):
    """Classes 0..k-1 por quantis de cada ativo (tercis para k = 3)."""
    T, N = R.shape
    ranks = np.argsort(np.argsort(R, axis=0, kind="mergesort"), axis=0)
    return np.minimum((ranks * k) // T, k - 1).astype(np.int64)


def simbolizar_passo(R, passo=0.5):
    """Discretização do código original (passo fixo sobre o mínimo global)."""
    minihist = passo * np.floor((1 / passo) * R.min())
    S = np.ceil((R - minihist) / passo).astype(np.int64)
    return S - S.min()


def _te_bloco(a, b, C, K):
    """a, b: (T,) do alvo; C: (T, N) fontes. Devolve TE (N,) em bits."""
    T, N = C.shape
    base = (a * K + b) * K
    codigo = base[:, None] + C + (np.arange(N) * K ** 3)[None, :]
    n = np.bincount(codigo.ravel(), minlength=N * K ** 3).reshape(N, K, K, K).astype(float)
    n_ab = n.sum(axis=3, keepdims=True)
    n_bc = n.sum(axis=1, keepdims=True)
    n_b = n.sum(axis=(1, 3), keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        termo = n * np.log2(n * n_b / (n_ab * n_bc))
    termo[n == 0] = 0.0
    return termo.sum(axis=(1, 2, 3)) / T


def matriz_te(S, modo="defasado", fontes=None):
    """S: (T, N) símbolos inteiros. Devolve TE[i, j] = TE da fonte j para o alvo i."""
    S = np.asarray(S, dtype=np.int64)
    K = int(S.max()) + 1
    T, N = S.shape
    if fontes is None:
        fontes = S
    C = fontes[:-1] if modo == "defasado" else fontes[1:]
    TE = np.empty((N, N))
    for i in range(N):
        TE[i] = _te_bloco(S[1:, i], S[:-1, i], C, K)
    return TE


def matriz_ete(S, modo="defasado", NR=100, rng=None, devolver_pvalor=False):
    """ETE de Marschinski e Kantz: TE menos a média da TE com a FONTE embaralhada (NR permutações).
    O alvo e seu passado ficam intactos. Opcionalmente devolve o p-valor de permutação de cada par."""
    rng = np.random.default_rng(0) if rng is None else rng
    TE = matriz_te_blas(S, modo)
    soma = np.zeros_like(TE)
    maiores = np.zeros_like(TE)
    T, N = S.shape
    for _ in range(NR):
        perm = np.argsort(rng.random((T, N)), axis=0)
        Sf = np.take_along_axis(S, perm, axis=0)
        R = matriz_te_blas(S, modo, fontes=Sf)
        soma += R
        maiores += R >= TE
    ete = TE - soma / NR
    if devolver_pvalor:
        return ete, TE, (maiores + 1) / (NR + 1)
    return ete, TE


def matriz_te_blas(S, modo="defasado", fontes=None):
    """Mesma TE de matriz_te, calculada de uma vez por produto de matrizes de indicadores (BLAS).
    n[i, a, b, j, c] = sum_t 1{a_i(t)=a, b_i(t)=b} * 1{c_j(t)=c}."""
    S = np.asarray(S, dtype=np.int64)
    K = int(S.max()) + 1
    T, N = S.shape
    if fontes is None:
        fontes = S
    C = fontes[:-1] if modo == "defasado" else fontes[1:]
    ab = S[1:] * K + S[:-1]                                   # (T-1, N), valores 0..K^2-1
    Aoh = np.zeros((T - 1, N, K * K), dtype=np.float32)
    np.put_along_axis(Aoh, ab[:, :, None], 1.0, axis=2)
    Coh = np.zeros((T - 1, N, K), dtype=np.float32)
    np.put_along_axis(Coh, C[:, :, None], 1.0, axis=2)
    n = (Aoh.reshape(T - 1, -1).T @ Coh.reshape(T - 1, -1)).reshape(N, K, K, N, K)
    n_ab = n.sum(axis=4, keepdims=True)
    n_bc = n.sum(axis=1, keepdims=True)
    n_b = n.sum(axis=(1, 4), keepdims=True)
    pos = n > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        x = n * n_b / (n_ab * n_bc)
    lg = np.zeros_like(x)
    np.log2(x, out=lg, where=pos)
    return (n * lg).sum(axis=(1, 2, 4), dtype=np.float64) / (T - 1)
