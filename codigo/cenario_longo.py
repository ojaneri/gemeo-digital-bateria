"""
Cenario de longo prazo (30 dias): uso diario de um veiculo leve, com um curto
interno (ISC) que surge no dia 10 e evolui de soft (3 kohm) para hard (~10 ohm).

A "celula fisica" e uma planta simulada DIFERENTE do gemeo (parametros +-10-20 %,
capacidade 1 % menor, ruido de medicao). O gemeo:
  - e ressincronizado (SOC = 100 %) ao fim de cada carga CC-CV;
  - mede, em cada repouso noturno, a queda de tensao nao explicada pelo modelo
    -> estimativa da corrente de autodescarga I_isc (indicador D2);
  - aprende a linha de base nos dias 1-7 (comissionamento).
O BMS convencional so ve limites fixos de tensao, temperatura e corrente.
"""
import math
import numpy as np
from gemeo import Gemeo, bms_convencional

DT = 2.0
DIA = 86400.0


def perfil_conducao(rng, dur_s):
    """Perfil urbano sintetico: aceleracoes, cruzeiro, frenagem regenerativa e paradas."""
    n = int(dur_s / DT); I = np.zeros(n); k = 0
    while k < n:
        tipo = rng.choice(["acel", "cruz", "regen", "parada"], p=[0.25, 0.35, 0.2, 0.2])
        d = int(rng.uniform(5, 40) / DT) if tipo != "cruz" else int(rng.uniform(20, 120) / DT)
        val = {"acel": rng.uniform(2, 7), "cruz": rng.uniform(0.4, 1.5),
               "regen": -rng.uniform(0.5, 2.5), "parada": 0.0}[tipo]
        I[k:k + d] = val; k += d
    return I


def rodar(gem, dias=30, dia_isc=10, R_ini=3000.0, R_fim=10.0, semente=7):
    rng = np.random.default_rng(semente)
    # planta (celula fisica) diferente do gemeo
    pp = {k: v * (1.10 if k.startswith("R") else 1.20) for k, v in gem.par.items()}
    planta = Gemeo(gem.soc_ocv, gem.v_ocv + 0.002, gem.soc_par, pp, Q=gem.Q * 0.99,
                   Cth=gem.Cth, Rth=gem.Rth, dT0=0.0, dudt=gem.dudt)
    tau_d = (dias - dia_isc) / math.log(R_ini / R_fim)

    def R_isc(tdia):
        return math.inf if tdia < dia_isc else R_ini * math.exp(-(tdia - dia_isc) / tau_d)

    n = int(dias * DIA / DT)
    t = np.arange(n) * DT
    # agenda de corrente solicitada (a carga CV e resolvida dentro do laco)
    modo = np.zeros(n, dtype=np.int8)       # 0 repouso, 1 conducao, 2 carga
    Ireq = np.zeros(n)
    for d in range(dias):
        for h0 in (7.5, 18.0):
            a = int((d * DIA + h0 * 3600) / DT); p = perfil_conducao(rng, 45 * 60)
            Ireq[a:a + len(p)] = p; modo[a:a + len(p)] = 1
        a = int((d * DIA + 22 * 3600) / DT); b = min(n, int((d * DIA + 29.0 * 3600) / DT))
        modo[a:b] = 2
    Tenv = 25 + 3 * np.sin(2 * np.pi * (t / DIA - 0.375))

    V = np.empty(n); I = np.empty(n); T = np.empty(n); soc_real = np.empty(n); Iisc_real = np.empty(n)
    s, v1, v2, v3, Tk = 0.9, 0.0, 0.0, 0.0, 25.0
    R3, ta3 = 0.008, 7200.0   # ramo de difusao lenta que o gemeo NAO modela
    fim_carga = []; carregando_cv = False; terminou = False
    Ich = 0.5 * gem.Q
    for k in range(n):
        R0, R1, ta1, R2, ta2 = planta.p(s)
        ocv = planta.ocv(s) + planta.dudt * (Tk - 25.0) - v3   # OCV depende de T (nao modelado)
        if modo[k] == 2:
            if k == 0 or modo[k - 1] != 2:
                carregando_cv = False; terminou = False
            if terminou:
                Ik = 0.0
            else:
                Ik = -Ich
                Vt = ocv - v1 - v2 - R0 * Ik
                if Vt >= 4.2 or carregando_cv:
                    carregando_cv = True
                    Ik = -(4.2 - (ocv - v1 - v2)) / R0
                    if -Ik < 0.05 * gem.Q:
                        Ik = 0.0; terminou = True; fim_carga.append(k)
        else:
            Ik = Ireq[k]
            if Ik > 0 and ocv - v1 - v2 - R0 * Ik < 2.5:   # protecao de subtensao corta a tracao
                Ik = 0.0
            if Ik < 0 and ocv - v1 - v2 - R0 * Ik > 4.2:   # sem regeneracao com a celula cheia
                Ik = 0.0
        Ri = R_isc(t[k] / DIA)
        Vt = ocv - v1 - v2 - R0 * Ik
        Ii = Vt / Ri if math.isfinite(Ri) else 0.0
        Itot = Ik + Ii
        Vt = ocv - v1 - v2 - R0 * Itot
        V[k] = Vt; I[k] = Ik; T[k] = Tk; soc_real[k] = s; Iisc_real[k] = Ii
        q = Itot * (ocv - Vt) + Itot * (Tk + 273.15) * planta.dudt + Ii * Vt
        Tk += DT / planta.Cth * (q - (Tk - Tenv[k]) / planta.Rth)
        a1 = math.exp(-DT / ta1); a2 = math.exp(-DT / ta2)
        s -= Itot * DT / (3600 * planta.Q)
        v1 = a1 * v1 + R1 * (1 - a1) * Itot
        v2 = a2 * v2 + R2 * (1 - a2) * Itot
        a3 = math.exp(-DT / ta3); v3 = a3 * v3 + R3 * (1 - a3) * Itot
    # ruido dos sensores (o que o BMS realmente le)
    Vm = V + rng.normal(0, 1.0e-3, n)
    Im = I + rng.normal(0, 5e-3, n) * (np.abs(I) > 0)
    Tm = T + rng.normal(0, 0.05, n)

    # ---- gemeo: um trecho por noite (fim da carga -> 07:29) --------------
    noites = []
    for kc in fim_carga:
        d = int((t[kc] - 12 * 3600) // DIA)   # carga pode terminar apos 0 h
        kf = int(((d + 1) * DIA + 7.48 * 3600) / DT)
        if kf >= n:
            break
        seg = slice(kc, kf + 1)
        tw = gem.simular(t[seg], Im[seg], 1.0)
        r = Vm[seg] - tw["V"]
        tt = t[seg] - t[kc]
        k1 = np.searchsorted(tt, 3600.0)          # ignora a 1a hora (relaxacao)
        A = np.vstack([tt[k1:], np.ones(len(tt) - k1)]).T
        incl = np.linalg.lstsq(A, r[k1:], rcond=None)[0][0]
        i_isc = -incl / gem.docv(tw["soc"][-1]) * gem.Q * 3600.0
        noites.append(dict(dia=t[kf] / DIA, k=kf, i_isc=i_isc,
                           R_real=R_isc(t[kf] / DIA), Iisc_real=float(np.mean(Iisc_real[seg]))))
    conv, flag = bms_convencional(Vm, Tm, Im)
    return dict(t=t, V=Vm, I=Im, T=Tm, soc_real=soc_real, Iisc_real=Iisc_real,
                noites=noites, conv=conv, dia_isc=dia_isc, R_isc=R_isc)


def avaliar(res, dias_base=7, k_sigma=5.0, minimo=1.0e-3):
    base = np.array([x["i_isc"] for x in res["noites"] if x["dia"] < dias_base + 1])
    mu, sd = float(np.mean(base)), float(np.std(base, ddof=1))
    lim = mu + max(k_sigma * sd, minimo)
    alarme = next((x for x in res["noites"] if x["dia"] > dias_base + 1 and x["i_isc"] > lim), None)
    return dict(mu=mu, sd=sd, lim=lim, alarme=alarme)
