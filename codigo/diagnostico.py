"""
Camada de diagnostico do gemeo digital: gera residuos a partir do gemeo
(replica em malha aberta alimentada pela corrente medida) e aplica testes de decisao.

Indicadores
  D1  residuo de tensao em repouso (quase-OCV): r_V medio no ultimo minuto de cada repouso
  D2  corrente de autodescarga estimada pela tendencia de D1 (curto interno, ISC)
  D3  razao de resistencia ohmica na partida de cada pulso (conexao degradada / R0)
  D4  residuo termico  r_T = T_med - T_gemeo  (media movel causal de 15 min)
O gemeo so e considerado valido para SOC >= 20 % (faixa em que foi validado).
"""
import numpy as np
from gemeo import media_movel_causal

JANELA_T = 900.0
SOC_MIN_VALIDO = 0.20
REPOUSO_MIN = 50.0      # s
JANELA_ISC = 3 * 3600.0  # s, janela da regressao de D2


def _repousos(I, t):
    rep = np.abs(I) < 0.01
    seg = []; k = 0; n = len(t)
    while k < n:
        if rep[k]:
            j = k
            while j + 1 < n and rep[j + 1]:
                j += 1
            if t[j] - t[k] >= REPOUSO_MIN:
                seg.append((k, j))
            k = j + 1
        else:
            k += 1
    return seg


def gerar_indicadores(gem, t, I, V, T, Tenv, soc0, T0):
    tw = gem.simular(t, I, soc0, Tenv=Tenv, T0=T0)
    valido = tw["soc"] >= SOC_MIN_VALIDO
    rV = V - tw["V"]
    rT = T - tw["T"]
    rT_mm = media_movel_causal(rT, t, JANELA_T)

    # D1 e D2
    d1 = []   # (indice, residuo V, residuo em SOC)
    for k, j in _repousos(I, t):
        if not valido[j]:
            continue
        m = slice(max(k, j - 59), j + 1)
        r = float(np.mean(rV[m]))
        d1.append((j, r, r / gem.docv(tw["soc"][j])))
    d2 = []
    for a, (j, _, _) in enumerate(d1):
        pts = [(t[jj], x) for jj, _, x in d1[:a + 1] if t[j] - t[jj] <= JANELA_ISC]
        if len(pts) >= 3 and pts[-1][0] - pts[0][0] >= 3600:
            tt = np.array([p[0] for p in pts]); xx = np.array([p[1] for p in pts])
            incl = np.polyfit(tt - tt[0], xx, 1)[0]
            d2.append((j, -incl * gem.Q * 3600.0))   # A

    # D3: so na partida dos pulsos (repouso -> corrente)
    d3 = []
    # o registrador nem sempre alinha V e I na mesma amostra: usa a variacao
    # entre k-2 e k+1 tanto na medida quanto no gemeo
    for k in range(2, len(t) - 1):
        if abs(I[k - 1]) < 0.05 and abs(I[k]) > 2.0 and valido[k]:
            dI = I[k] - I[k - 1]
            Rm = -(V[k + 1] - V[k - 2]) / dI
            Rg = -(tw["V"][k + 1] - tw["V"][k - 2]) / dI
            d3.append((k, Rm / Rg))

    return dict(gemeo=tw, valido=valido, rV=rV, rT=rT, rT_mm=rT_mm, d1=d1, d2=d2, d3=d3)


def calibrar(ind, margem=1.5):
    """Limiares a partir da operacao sadia (linha de base do gemeo)."""
    base_r = float(np.median([x for _, x in ind["d3"]]))
    return {
        "D1": margem * max(abs(r) for _, r, _ in ind["d1"]),
        "D2": max(margem * max(abs(x) for _, x in ind["d2"]), 0.010),
        "D3_base": base_r,
        "D3": max(margem * max(abs(x / base_r - 1) for _, x in ind["d3"]), 0.10),
        "D4": max(2.0 * float(np.max(np.abs(ind["rT_mm"]))), 0.5),
    }


def alarmes(ind, lim):
    a = {}
    ev = [j for j, r, _ in ind["d1"] if abs(r) > lim["D1"]]
    a["D1"] = ev[0] if ev else None
    ev = [j for j, x in ind["d2"] if x > lim["D2"]]
    a["D2"] = ev[0] if ev else None
    ev = [k for k, x in ind["d3"] if abs(x / lim["D3_base"] - 1) > lim["D3"]]
    a["D3"] = ev[0] if ev else None
    idx = np.flatnonzero(np.abs(ind["rT_mm"]) > lim["D4"])
    a["D4"] = int(idx[0]) if len(idx) else None
    return a
