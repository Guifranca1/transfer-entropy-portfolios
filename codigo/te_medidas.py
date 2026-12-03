"""Etapa 2: medidas alternativas de TE defasada (Y_t -> X_{t+1}, histórico 1) e teste de permutação comum.

Medidas: M0 retornos em tercis; M1 |r| em tercis; M2 padrões ordinais (m=3); M3 Rényi (alfa=0,5) nos tercis;
M4 Kraskov (KSG, JIDT, k=4) nos retornos contínuos.
A significância é sempre por embaralhamento da fonte: p = (#{TE_emb >= TE} + 1) / (NR + 1).
"""
import os
import numpy as np
from te_rapida import simbolizar_quantis, matriz_te_blas

ALFA_RENYI = 0.5


def simbolizar_ordinal(R, m=3):
    """Padrão ordinal de (r_{t-m+1}, ..., r_t) -> inteiro 0..m!-1."""
    T, N = R.shape
    janelas = np.stack([R[i:T - m + 1 + i] for i in range(m)], axis=2)     # (T-m+1, N, m)
    ordem = np.argsort(janelas, axis=2, kind="mergesort")
    pesos = m ** np.arange(m)[::-1]
    cod = (ordem * pesos).sum(axis=2)
    _, inv = np.unique(cod, return_inverse=True)                            # rótulos compactos 0..K-1
    return inv.reshape(cod.shape).astype(np.int64)


def _contagens(S, fontes, K):
    T, N = S.shape
    C = fontes[:-1]
    ab = S[1:] * K + S[:-1]
    Aoh = np.zeros((T - 1, N, K * K), dtype=np.float32)
    np.put_along_axis(Aoh, ab[:, :, None], 1.0, axis=2)
    Coh = np.zeros((T - 1, N, K), dtype=np.float32)
    np.put_along_axis(Coh, C[:, :, None], 1.0, axis=2)
    n = (Aoh.reshape(T - 1, -1).T @ Coh.reshape(T - 1, -1)).reshape(N, K, K, N, K).astype(np.float64)
    return n          # n[i, a, b, j, c]


def matriz_te_renyi(S, fontes=None, alfa=ALFA_RENYI):
    """TE de Rényi de Jizba et al. (2012), com distribuições de escolta:
    T = 1/(1-alfa) log2 [ sum_b rho(b) sum_a p(a|b)^alfa / sum_{b,c} rho(b,c) sum_a p(a|b,c)^alfa ]."""
    S = np.asarray(S, dtype=np.int64)
    K = int(S.max()) + 1
    fontes = S if fontes is None else fontes
    n = _contagens(S, fontes, K)
    n_bc = n.sum(axis=1)                     # (N, b, N, c)
    n_ab = n.sum(axis=4)                     # (N, a, b, N)
    n_b = n_ab.sum(axis=1)                   # (N, b, N)
    with np.errstate(divide="ignore", invalid="ignore"):
        p_a_b = np.where(n_b[:, None] > 0, n_ab / n_b[:, None], 0.0)
        p_a_bc = np.where(n_bc[:, None] > 0, n / n_bc[:, None], 0.0)
    pb = n_b ** alfa
    rho_b = pb / pb.sum(axis=1, keepdims=True)
    num = (rho_b * (p_a_b ** alfa).sum(axis=1)).sum(axis=1)                 # (N, N)
    pbc = n_bc ** alfa
    rho_bc = pbc / pbc.sum(axis=(1, 3), keepdims=True)
    den = (rho_bc * (p_a_bc ** alfa).sum(axis=1)).sum(axis=(1, 3))
    return np.log2(num / den) / (1 - alfa)


def _perm(S, rng):
    T, N = S.shape
    return np.take_along_axis(S, np.argsort(rng.random((T, N)), axis=0), axis=0)


def significancia_simbolica(S, funcao, NR, rng):
    TE = funcao(S, S)
    maiores = np.zeros_like(TE)
    soma = np.zeros_like(TE)
    for _ in range(NR):
        X = funcao(S, _perm(S, rng))
        maiores += X >= TE
        soma += X
    p = (maiores + 1) / (NR + 1)
    np.fill_diagonal(p, 1.0)
    return TE, TE - soma / NR, p


def _shannon(S, F):
    return matriz_te_blas(S, "defasado", fontes=F)


def _renyi(S, F):
    return matriz_te_renyi(S, F)


def medida(R, codigo, NR, rng):
    """Devolve (TE, ETE, p) da medida pedida, com TE[i, j] = fonte j -> alvo i."""
    if codigo == "M0":
        return significancia_simbolica(simbolizar_quantis(R, 3), _shannon, NR, rng)
    if codigo == "M1":
        return significancia_simbolica(simbolizar_quantis(np.abs(R), 3), _shannon, NR, rng)
    if codigo == "M2":
        return significancia_simbolica(simbolizar_ordinal(R, 3), _shannon, NR, rng)
    if codigo == "M3":
        return significancia_simbolica(simbolizar_quantis(R, 3), _renyi, NR, rng)
    if codigo == "M4":
        return kraskov(R, NR, int(rng.integers(1 << 30)))
    raise ValueError(codigo)


_JVM = {}


def _calc_kraskov():
    if "calc" not in _JVM:
        import jpype
        if not jpype.isJVMStarted():
            jar = os.environ.get("JIDT_JAR")
            if not jar:
                raise RuntimeError("M4 (Kraskov) usa o JIDT: baixe infodynamics.jar (github.com/jlizier/jidt) "
                                   "e defina a variável de ambiente JIDT_JAR com o caminho do arquivo.")
            jpype.startJVM(classpath=[jar])
        C = jpype.JClass("infodynamics.measures.continuous.kraskov.TransferEntropyCalculatorKraskov")
        c = C()
        c.setProperty("k", "4")
        _JVM.update(calc=c, jpype=jpype)
    return _JVM["calc"], _JVM["jpype"]


def kraskov(R, NR, semente):
    """KSG do JIDT (algoritmo 1, k = 4 vizinhos, histórico 1). Pequeno ruído (padrão do JIDT, com semente)
    desfaz empates; o JIDT embaralha a fonte NR vezes em computeSignificance."""
    c, jpype = _calc_kraskov()
    c.setProperty("NOISE_LEVEL_TO_ADD", "1e-8")
    jpype.JClass("java.util.Random")      # garante a classe carregada
    T, N = R.shape
    Z = (R - R.mean(0)) / R.std(0)
    cols = [jpype.JArray(jpype.JDouble)(Z[:, j].tolist()) for j in range(N)]
    TE = np.zeros((N, N))
    ETE = np.zeros((N, N))
    p = np.ones((N, N))
    rng = np.random.default_rng(semente)
    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            c.initialise(1)
            c.setObservations(cols[j], cols[i])
            v = c.computeAverageLocalOfObservations()
            perms = jpype.JArray(jpype.JInt, 2)([rng.permutation(T - 1).astype(int).tolist() for _ in range(NR)])
            dist = np.array(c.computeSignificance(perms).distribution)
            TE[i, j] = v
            ETE[i, j] = v - dist.mean()
            p[i, j] = ((dist >= v).sum() + 1) / (NR + 1)
    return TE, ETE, p


def significancia_condicional(S, funcao, NR, rng):
    """Permutação condicional (exploratória): para cada alvo i, embaralha a fonte só entre instantes com o mesmo
    estado passado do alvo, X_i(t). Preserva a dependência contemporânea entre fonte e alvo e testa
    apenas X_i(t+1) independente de Y_j(t) dado X_i(t)."""
    T, N = S.shape
    TE = funcao(S, S)
    maiores = np.zeros_like(TE)
    soma = np.zeros_like(TE)
    b = S[:-1]
    for _ in range(NR):
        for i in range(N):
            F = S.copy()
            for g in np.unique(b[:, i]):
                idx = np.where(b[:, i] == g)[0]
                F[idx] = F[idx[rng.permutation(len(idx))]]
            linha = funcao(S, F)[i]
            maiores[i] += linha >= TE[i]
            soma[i] += linha
    p = (maiores + 1) / (NR + 1)
    np.fill_diagonal(p, 1.0)
    return TE, TE - soma / NR, p


def medida_condicional(R, codigo, NR, rng):
    S = simbolizar_quantis(np.abs(R) if codigo == "M1" else R, 3)
    funcao = _renyi if codigo == "M3" else _shannon
    return significancia_condicional(S, funcao, NR, rng)
