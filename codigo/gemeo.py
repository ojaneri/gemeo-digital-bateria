"""
Gemeo digital de celula Li-ion (INR21700, dados FZJ/DigiBatt HPPC a 25 degC)
para deteccao precoce de falhas.

Camadas do gemeo:
  1. Modelo eletrico 2RC com parametros dependentes do SOC (identificados do HPPC)
  2. Modelo termico concentrado (1 no) identificado do ensaio de descarga a 5 A
  3. Sincronizacao com a celula real por Filtro de Kalman Estendido (EKF)
  4. Camada de diagnostico: residuos gerados pelo gemeo + testes de decisao
     (CUSUM, janela, razao de resistencia, autodescarga em repouso)

Convencao: corrente I > 0 = descarga.
"""
import math
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares

Q_NOM = 4.90  # Ah, capacidade adotada (descarga completa medida: 4,89 Ah a 5 A e no HPPC)


# ---------------------------------------------------------------------------
# Dados
# ---------------------------------------------------------------------------
def carregar(arq):
    d = pd.read_csv(arq)
    df = pd.DataFrame({
        "t": d["Program Duration#s"].values / 1000.0,  # coluna esta em ms
        "I": -d["Current#A"].values,                    # + descarga
        "V": d["Voltage#V"].values,
        "T": d["T1#degC"].values,
        "Tenv": d["Tenv#degC"].values,
        "Ah": d["AhAccu#Ah"].values,
        "passo": d["Step"].values,
        "status": d["Status"].values,
    })
    df["bloco"] = (df.passo != df.passo.shift()).cumsum()
    # SOC de referencia: 100 % ao fim de cada carga completa
    ah_fim_b2 = df.loc[df.bloco == 2, "Ah"].iloc[-1]   # apos carga CC + repouso
    ah_fim_b4 = df.loc[df.bloco == 4, "Ah"].iloc[-1]   # apos carga CC-CV
    soc = np.where(df.bloco <= 3, 1 - (ah_fim_b2 - df.Ah) / Q_NOM,
                   1 - (ah_fim_b4 - df.Ah) / Q_NOM)
    df["soc_ref"] = soc
    return df


def blocos_repouso_longo(df, dur_min=1700.0):
    out = []
    for b, g in df.groupby("bloco"):
        if g.status.iloc[0] == "PAU" and g.t.iloc[-1] - g.t.iloc[0] >= dur_min:
            out.append(b)
    return out


# ---------------------------------------------------------------------------
# Tabela de consulta rapida (escalares)
# ---------------------------------------------------------------------------
class LUT:
    def __init__(self, x, y):
        self.x0 = float(x[0]); self.dx = float(x[1] - x[0]); self.n = len(x)
        self.y = np.asarray(y, float); self.yl = self.y.tolist()

    def __call__(self, v):
        f = (v - self.x0) / self.dx
        if f <= 0:
            return self.yl[0]
        if f >= self.n - 1:
            return self.yl[-1]
        i = int(f); w = f - i
        return self.yl[i] * (1 - w) + self.yl[i + 1] * w

    def vec(self, v):
        return np.interp(v, self.x0 + self.dx * np.arange(self.n), self.y)


# ---------------------------------------------------------------------------
# Gemeo digital
# ---------------------------------------------------------------------------
class Gemeo:
    def __init__(self, soc_ocv, v_ocv, soc_par, par, Q=Q_NOM, Cth=60.0, Rth=10.0, dT0=0.0, dudt=0.0):
        self.Q = Q
        self.soc_ocv, self.v_ocv = np.asarray(soc_ocv), np.asarray(v_ocv)
        pch = PchipInterpolator(self.soc_ocv, self.v_ocv, extrapolate=True)
        g = np.linspace(-0.05, 1.05, 2201)
        self.ocv = LUT(g, pch(g))
        self.docv = LUT(g, np.clip(pch.derivative()(g), 0.05, None))
        self.soc_par = np.asarray(soc_par)
        self.par = {k: np.asarray(v) for k, v in par.items()}  # R0,R1,tau1,R2,tau2
        gp = np.linspace(0, 1, 201)
        self.lut = {k: LUT(gp, np.interp(gp, self.soc_par, v)) for k, v in self.par.items()}
        self.Cth, self.Rth, self.dT0, self.dudt = Cth, Rth, dT0, dudt

    def p(self, soc):
        L = self.lut
        return L["R0"](soc), L["R1"](soc), L["tau1"](soc), L["R2"](soc), L["tau2"](soc)

    # -- simulacao em malha aberta (o "replica" virtual) --------------------
    def simular(self, t, I, soc0, Tenv=None, T0=None, v10=0.0, v20=0.0,
                escala_R=1.0, I_extra=None, Rth_fator=None, q_extra=None):
        n = len(t)
        V = np.empty(n); soc = np.empty(n); v1a = np.empty(n); v2a = np.empty(n)
        T = np.empty(n) if Tenv is not None else None
        s, v1, v2 = soc0, v10, v20
        Tk = (Tenv[0] + self.dT0) if (T0 is None and Tenv is not None) else T0
        for k in range(n):
            Ik = I[k] + (I_extra[k] if I_extra is not None else 0.0)
            R0, R1, ta1, R2, ta2 = self.p(s)
            R0 *= escala_R
            ocv = self.ocv(s)
            V[k] = ocv - v1 - v2 - R0 * Ik
            soc[k] = s; v1a[k] = v1; v2a[k] = v2
            if T is not None:
                T[k] = Tk
            if k == n - 1:
                break
            dt = t[k + 1] - t[k]
            if T is not None:
                q = Ik * (ocv - V[k]) + Ik * (Tk + 273.15) * self.dudt + (q_extra[k] if q_extra is not None else 0.0)
                Rth = self.Rth * (Rth_fator[k] if Rth_fator is not None else 1.0)
                Tk = Tk + dt / self.Cth * (q - (Tk - Tenv[k] - self.dT0) / Rth)
            a1 = math.exp(-dt / ta1); a2 = math.exp(-dt / ta2)
            s = s - Ik * dt / (3600.0 * self.Q)
            v1 = a1 * v1 + R1 * (1 - a1) * Ik
            v2 = a2 * v2 + R2 * (1 - a2) * Ik
        return dict(V=V, soc=soc, v1=v1a, v2=v2a, T=T)

    # -- sincronizacao com a celula real: EKF --------------------------------
    def ekf(self, t, I, V, soc0, P0=(1e-2, 1e-4, 1e-4), q=(1e-9, 1e-8, 1e-8), r=(2e-3) ** 2):
        n = len(t)
        x = np.array([soc0, 0.0, 0.0]); P = np.diag(P0)
        Qd = np.diag(q)
        soc = np.empty(n); inov = np.empty(n); S_ = np.empty(n); v12 = np.empty((n, 2))
        for k in range(n):
            R0, R1, ta1, R2, ta2 = self.p(x[0])
            Vh = self.ocv(x[0]) - x[1] - x[2] - R0 * I[k]
            H = np.array([self.docv(x[0]), -1.0, -1.0])
            PH = P @ H
            S = H @ PH + r
            K = PH / S
            e = V[k] - Vh
            x = x + K * e
            P = P - np.outer(K, PH)
            soc[k] = x[0]; inov[k] = e; S_[k] = S; v12[k] = x[1:]
            if k == n - 1:
                break
            dt = t[k + 1] - t[k]
            a1 = math.exp(-dt / ta1); a2 = math.exp(-dt / ta2)
            x = np.array([x[0] - I[k] * dt / (3600 * self.Q),
                          a1 * x[1] + R1 * (1 - a1) * I[k],
                          a2 * x[2] + R2 * (1 - a2) * I[k]])
            A = np.diag([1.0, a1, a2])
            P = A @ P @ A.T + Qd * dt
        return dict(soc=soc, inov=inov, S=S_, v1=v12[:, 0], v2=v12[:, 1])


# ---------------------------------------------------------------------------
# Identificacao automatica dos parametros (OCV, 2RC, termico)
# ---------------------------------------------------------------------------
def identificar_ocv(df):
    L = blocos_repouso_longo(df)
    pts = []
    for b in L:
        g = df[df.bloco == b]
        if b >= 5:
            pts.append((g.soc_ref.iloc[-1], g.V.iloc[-1]))
    pts = sorted(pts)
    s = np.array([p[0] for p in pts]); v = np.array([p[1] for p in pts])
    s = np.clip(s, 0, 1)
    return s, v, L


def _sim_fixo(t, I, soc0, ocv_fn, Q, th):
    R0, R1, ta1, R2, ta2 = th
    n = len(t); V = np.empty(n)
    s, v1, v2 = soc0, 0.0, 0.0
    dts = np.diff(t)
    for k in range(n):
        V[k] = ocv_fn(s) - v1 - v2 - R0 * I[k]
        if k < n - 1:
            dt = dts[k]
            a1 = math.exp(-dt / ta1); a2 = math.exp(-dt / ta2)
            s -= I[k] * dt / (3600 * Q)
            v1 = a1 * v1 + R1 * (1 - a1) * I[k]
            v2 = a2 * v2 + R2 * (1 - a2) * I[k]
    return V


def identificar_2rc(df, soc_ocv, v_ocv, L):
    pch = PchipInterpolator(soc_ocv, v_ocv, extrapolate=True)
    g = np.linspace(-0.05, 1.05, 2201)
    ocv_fn = LUT(g, pch(g))
    res = []
    hppc = [b for b in L if b >= 5]
    for b0, b1 in zip(hppc[:-1], hppc[1:]):
        w = df[(df.bloco > b0) & (df.bloco <= b1)]
        t = w.t.values; I = w.I.values; V = w.V.values
        soc0 = w.soc_ref.iloc[0]
        # o OCV no inicio da janela e conhecido (fim do repouso longo anterior);
        # um pequeno deslocamento d0 absorve o erro da tabela dentro da janela
        def fres(th):
            Vs = _sim_fixo(t, I, soc0, ocv_fn, Q_NOM, th[:5]) + th[5]
            return Vs - V
        th0 = [0.020, 0.010, 15.0, 0.015, 400.0, 0.0]
        lb = [1e-3, 1e-4, 1.0, 1e-4, 60.0, -0.02]
        ub = [0.1, 0.1, 60.0, 0.2, 4000.0, 0.02]
        sol = least_squares(fres, th0, bounds=(lb, ub), x_scale=[0.01, 0.01, 10, 0.01, 300, 0.005])
        rmse = math.sqrt(np.mean(sol.fun ** 2))
        # SOC representativo: meio da descarga longa
        soc_mid = soc0 - 0.05
        res.append(dict(soc=soc_mid, R0=sol.x[0], R1=sol.x[1], tau1=sol.x[2], R2=sol.x[3],
                        tau2=sol.x[4], d0=sol.x[5], rmse=rmse, b0=b0, b1=b1))
    return pd.DataFrame(res).sort_values("soc").reset_index(drop=True)


def identificar_termico(df, gem, blocos=(3, 4)):
    """Modelo termico de 1 no: Cth dT/dt = q - (T - Tenv - dT0)/Rth,
    q = I (OCV - V) + I (T+273,15) dU/dT  (calor irreversivel + entropico)."""
    w = df[df.bloco.isin(blocos)]
    t = w.t.values; I = w.I.values; V = w.V.values; T = w["T"].values; Te = w.Tenv.values
    ocv = gem.ocv.vec(w.soc_ref.values)
    qirr = I * (ocv - V)
    rep = df[df.bloco.isin(blocos_repouso_longo(df))]
    dT0 = float(np.median(rep["T"] - rep.Tenv))

    def fres(th):
        Cth, Rth, dudt = th
        Tk = T[0]; out = np.empty(len(t))
        for k in range(len(t)):
            out[k] = Tk
            if k < len(t) - 1:
                dt = t[k + 1] - t[k]
                q = qirr[k] + I[k] * (Tk + 273.15) * dudt
                Tk = Tk + dt / Cth * (q - (Tk - Te[k] - dT0) / Rth)
        return out - T
    sol = least_squares(fres, [60.0, 10.0, 0.0], bounds=([5, 1, -1e-3], [500, 80, 1e-3]),
                        x_scale=[50, 5, 1e-4])
    return (sol.x[0], sol.x[1], dT0, sol.x[2]), math.sqrt(np.mean(sol.fun ** 2))


# ---------------------------------------------------------------------------
# Ferramentas de decisao (camada de diagnostico)
# ---------------------------------------------------------------------------
def cusum(x, nu, h):
    """CUSUM bilateral: retorna g+, g- e o primeiro indice de alarme (ou None)."""
    gp = np.zeros(len(x)); gm = np.zeros(len(x)); a = None
    p = m = 0.0
    for k, v in enumerate(x):
        p = max(0.0, p + v - nu); m = max(0.0, m - v - nu)
        gp[k] = p; gm[k] = m
        if a is None and (p > h or m > h):
            a = k
    return gp, gm, a


def media_movel_causal(x, t, janela_s):
    out = np.empty(len(x)); j = 0; s = 0.0
    for k in range(len(x)):
        s += x[k]
        while t[k] - t[j] > janela_s:
            s -= x[j]; j += 1
        out[k] = s / (k - j + 1)
    return out


def bms_convencional(V, T, I, Vmin=2.5, Vmax=4.2 + 0.03, Tmax=55.0, Imax=15.0):
    """Protecao por limites fixos, como num BMS basico (tensao, temperatura, corrente)."""
    flag = (V < Vmin) | (V > Vmax) | (T > Tmax) | (np.abs(I) > Imax)
    idx = np.flatnonzero(flag)
    return (int(idx[0]) if len(idx) else None), flag
