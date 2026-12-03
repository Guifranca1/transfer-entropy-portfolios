"""Matrizes de risco e otimização de carteiras."""
import numpy as np
import cvxpy as cp
from sklearn.covariance import LedoitWolf
from te_rapida import simbolizar_quantis, simbolizar_passo, matriz_te, matriz_ete


# ---------------------------------------------------------------- utilidades
def projetar_psd(M, piso=1e-10):
    M = 0.5 * (M + M.T)
    v, Q = np.linalg.eigh(M)
    neg = int((v < 0).sum())
    v = np.maximum(v, piso * max(v.max(), 1e-12))
    return (Q * v) @ Q.T, neg


def para_correlacao(M):
    d = np.sqrt(np.clip(np.diag(M), 1e-16, None))
    C = M / np.outer(d, d)
    np.fill_diagonal(C, 1.0)
    return C


# ---------------------------------------------------------------- matrizes de risco
def cov_amostral(R):
    return np.cov(R, rowvar=False)


def cov_ledoit_wolf(R):
    return LedoitWolf().fit(R).covariance_


def cov_lete_original(R, rng):
    """Réplica fiel do 'CovarLETE' do TCC: passo 0,5; série aumentada [R(t+1), R(t)];
    ETE com UMA permutação de todas as colunas; bloco [defasada <- original]; LETE .* sigma*sigma'; simetrização."""
    N = R.shape[1]
    aio = R.std(axis=0, ddof=1)
    AF = np.hstack([R[1:], R[:-1]])
    S = simbolizar_passo(AF, 0.5)
    TE = matriz_te(S, "defasado")
    Sr = np.take_along_axis(S, np.argsort(rng.random(S.shape), axis=0), axis=0)
    RTE = matriz_te(Sr, "defasado")
    LETE = (TE - RTE)[N:, :N]
    C = LETE * np.outer(aio, aio)
    return 0.5 * (C + C.T), LETE


def cov_lete_corrigida(R, k=3, NR=100, rng=None):
    """Versão corrigida:
    1) símbolos por quantis de cada ativo (k classes), não pelo sinal;
    2) ETE contemporânea (a mesma grandeza que a LETE do TCC mede) com a FONTE embaralhada, média de NR permutações;
    3) informação em bits -> escala de correlação: r = sinal(rho) * sqrt(1 - exp(-2 I ln2))
       (coeficiente informacional de Linfoot; para normais, I = -1/2 ln(1 - rho^2) e r = |rho|);
    4) simetrização, projeção na matriz PSD mais próxima, Sigma = D r D."""
    S = simbolizar_quantis(R, k)
    ete, _ = matriz_ete(S, "contemporaneo", NR=NR, rng=rng)
    I = np.clip(0.5 * (ete + ete.T), 0, None) * np.log(2)
    r = np.sqrt(1 - np.exp(-2 * I)) * np.sign(np.corrcoef(R, rowvar=False))
    np.fill_diagonal(r, 1.0)
    r, neg = projetar_psd(r)
    r = para_correlacao(r)
    d = R.std(axis=0, ddof=1)
    return r * np.outer(d, d), {"autovalores_negativos": neg}


def rede_te_causal(R, k=3, NR=100, alfa=0.05, rng=None):
    """Rede direcionada de TE defasada (Y_t -> X_{t+1}), só arestas significativas no teste de permutação."""
    S = simbolizar_quantis(R, k)
    ete, te, p = matriz_ete(S, "defasado", NR=NR, rng=rng, devolver_pvalor=True)
    A = np.where((p < alfa) & (ete > 0), ete, 0.0)       # A[i, j] = peso de j -> i
    np.fill_diagonal(A, 0.0)
    forca_entrada = A.sum(axis=1)                         # eq. 13 corrigida: soma do que chega em i
    forca_saida = A.sum(axis=0)                           # eq. 14 corrigida: soma do que sai de j
    Asim = A + A.T
    x = np.ones(len(A))
    for _ in range(200):                                  # centralidade de autovetor (potência)
        y = Asim @ x
        if np.linalg.norm(y) == 0:
            break
        x = y / np.linalg.norm(y)
    return {"A": A, "entrada": forca_entrada, "saida": forca_saida, "autovetor": x,
            "densidade": float((A > 0).sum() / (len(A) * (len(A) - 1)))}


# ---------------------------------------------------------------- otimização
def _resolver(H, mu=None, alvo=None):
    N = H.shape[0]
    w = cp.Variable(N)
    cons = [cp.sum(w) == 1, w >= 0, w <= 1]
    if alvo is not None:
        cons.append(mu @ w >= alvo)
    prob = cp.Problem(cp.Minimize(cp.quad_form(w, cp.psd_wrap(H))), cons)
    prob.solve(solver=cp.CLARABEL)
    if w.value is None or prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(f"otimização falhou: {prob.status}")
    v = np.clip(w.value, 0, None)
    return v / v.sum()


def carteiras_fronteira(H, mu, niveis=(0.0, 0.25, 0.5)):
    """Nível 0 = variância mínima global (GMV). Nível q = retorno-alvo
    r_GMV + q (max(mu) - r_GMV), com restrição de DESIGUALDADE (evita o ramo ineficiente).
    mu é estimado SÓ com dados passados."""
    H, _ = projetar_psd(H)
    H = H / np.mean(np.diag(H))            # escala numérica
    w0 = _resolver(H)
    r0 = float(mu @ w0)
    out = []
    for q in niveis:
        if q == 0:
            out.append(w0)
        else:
            alvo = r0 + q * (mu.max() - r0)
            out.append(_resolver(H, mu, alvo))
    return out


def top5(w):
    idx = np.argsort(-w)[:5]
    v = np.zeros_like(w)
    v[idx] = w[idx]
    return v / v.sum()


# ---------------------------------------------------------------- etapa 1: estimadores adicionais
def cov_ledoit_wolf_nao_linear(R):
    """Shrinkage não linear analítico de Ledoit e Wolf (2020, Annals of Statistics 48(5)).
    Porte direto do código MATLAB dos autores (analytical_shrinkage), com média amostral removida."""
    X = R - R.mean(0)
    n, p = X.shape
    n = n - 1                                          # graus de liberdade após remover a média
    S = X.T @ X / n
    lam, U = np.linalg.eigh(S)
    ordem = np.argsort(lam)
    lam, U = lam[ordem], U[:, ordem]
    lam = lam[max(0, p - n):]
    m = len(lam)
    L = np.tile(lam[:, None], (1, m))
    h = n ** (-1 / 3)
    H = h * L.T
    x = (L - L.T) / H
    ftil = (3 / 4 / np.sqrt(5)) * np.mean(np.maximum(1 - x ** 2 / 5, 0) / H, axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        Hf = (-3 / 10 / np.pi) * x + (3 / 4 / np.sqrt(5) / np.pi) * (1 - x ** 2 / 5) * \
            np.log(np.abs((np.sqrt(5) - x) / (np.sqrt(5) + x)))
    borda = np.isclose(np.abs(x), np.sqrt(5))
    Hf[borda] = (-3 / 10 / np.pi) * x[borda]
    Hftil = np.mean(Hf / H, axis=1)
    if p <= n:
        c = p / n
        d = lam / ((np.pi * c * lam * ftil) ** 2 + (1 - c - np.pi * c * lam * Hftil) ** 2)
    else:
        Hf0 = (1 / np.pi) * (3 / 10 / h ** 2 + 3 / 4 / np.sqrt(5) / h * (1 - 1 / 5 / h ** 2)
                             * np.log((1 + np.sqrt(5) * h) / (1 - np.sqrt(5) * h))) * np.mean(1 / lam)
        d0 = 1 / (np.pi * (p - n) / n * Hf0)
        d1 = lam / (np.pi ** 2 * lam ** 2 * (ftil ** 2 + Hftil ** 2))
        d = np.r_[np.full(p - n, d0), d1]
    return (U * d) @ U.T


def cov_rmt_corte(R):
    """Limpeza da correlação por matrizes aleatórias (Laloux et al., 1999; Bouchaud e Potters):
    autovalores abaixo do limite de Marchenko-Pastur viram sua média (o traço se mantém)."""
    T, N = R.shape
    C = np.corrcoef(R, rowvar=False)
    v, Q = np.linalg.eigh(C)
    lim = (1 + np.sqrt(N / T)) ** 2
    ruido = v < lim
    if ruido.any():
        v = v.copy()
        v[ruido] = v[ruido].mean()
    C2 = para_correlacao((Q * v) @ Q.T)
    d = R.std(axis=0, ddof=1)
    return C2 * np.outer(d, d)


def pesos_hrp(R):
    """Hierarchical Risk Parity (López de Prado, 2016): agrupamento por distância de correlação
    (ligação simples), quase-diagonalização e bissecção recursiva com variância inversa."""
    from scipy.cluster.hierarchy import linkage, leaves_list
    from scipy.spatial.distance import squareform
    cov = np.cov(R, rowvar=False)
    corr = para_correlacao(cov)
    dist = np.sqrt(np.clip(0.5 * (1 - corr), 0, None))
    np.fill_diagonal(dist, 0)
    ordem = list(leaves_list(linkage(squareform(dist, checks=False), method="single")))
    w = np.ones(len(ordem))

    def var_cluster(itens):
        c = cov[np.ix_(itens, itens)]
        ivp = 1 / np.diag(c)
        ivp /= ivp.sum()
        return ivp @ c @ ivp

    grupos = [ordem]
    while grupos:
        grupos = [g[i:j] for g in grupos for i, j in ((0, len(g) // 2), (len(g) // 2, len(g))) if len(g) > 1]
        for k in range(0, len(grupos), 2):
            g1, g2 = grupos[k], grupos[k + 1]
            v1, v2 = var_cluster(g1), var_cluster(g2)
            a = 1 - v1 / (v1 + v2)
            w[g1] *= a
            w[g2] *= 1 - a
    return w / w.sum()
