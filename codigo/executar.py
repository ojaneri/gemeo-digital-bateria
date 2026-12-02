"""
Roda o trabalho inteiro: identificacao -> validacao -> cenarios de falha -> figuras.
Uso:  python executar.py        (a partir da pasta codigo/)
Saidas: ../figuras/*.png, ../resultados/*.json, ../simulador/parametros.js
"""
import json, os, sys
sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from gemeo import (carregar, identificar_ocv, identificar_2rc, identificar_termico, Gemeo,
                   bms_convencional, Q_NOM)
from diagnostico import gerar_indicadores, calibrar, alarmes
import cenario_longo

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ARQ = os.path.join(BASE, "dados", "FZJ__INR21700__20250606__HPPC__25degC__Digatron.csv")
FIG = os.path.join(BASE, "figuras"); RES = os.path.join(BASE, "resultados")
os.makedirs(FIG, exist_ok=True); os.makedirs(RES, exist_ok=True)

plt.rcParams.update({"figure.dpi": 130, "font.size": 9, "axes.grid": True, "grid.alpha": 0.3,
                     "axes.spines.top": False, "axes.spines.right": False})
C_MED, C_GEM, C_FALHA, C_ALARME, C_CONV = "#1f2937", "#2563eb", "#dc2626", "#16a34a", "#9333ea"


def salvar(fig, nome):
    fig.tight_layout(); fig.savefig(os.path.join(FIG, nome)); plt.close(fig)
    print("  figura:", nome)


# ---------------------------------------------------------------------------
print("1) Identificacao")
df = carregar(ARQ)
s_ocv, v_ocv, L = identificar_ocv(df)
P = identificar_2rc(df, s_ocv, v_ocv, L)
gem = Gemeo(s_ocv, v_ocv, P.soc, {k: P[k] for k in ["R0", "R1", "tau1", "R2", "tau2"]})
(th, rm_T) = identificar_termico(df, gem)
gem.Cth, gem.Rth, gem.dT0, gem.dudt = th
print(P.round(4).to_string())
print("  termico: Cth=%.1f J/K Rth=%.2f K/W dU/dT=%.2e V/K (RMSE %.2f K)" % (th[0], th[1], th[3], rm_T))

# figura: ensaio
fig, ax = plt.subplots(3, 1, figsize=(9, 6), sharex=True)
th_ = (df.t - df.t.iloc[0]) / 3600
ax[0].plot(th_, df.V, color=C_MED, lw=0.6); ax[0].set_ylabel("Tensão (V)")
ax[1].plot(th_, df.I, color=C_GEM, lw=0.6); ax[1].set_ylabel("Corrente (A)\n+ descarga")
ax[2].plot(th_, df["T"], color=C_FALHA, lw=0.6, label="célula"); ax[2].plot(th_, df.Tenv, color="gray", lw=0.6, label="câmara")
ax[2].set_ylabel("Temperatura (°C)"); ax[2].set_xlabel("Tempo (h)"); ax[2].legend(loc="upper right")
t_hppc = (df.t[df.bloco >= 6].iloc[0] - df.t.iloc[0]) / 3600
for a in ax:
    a.axvspan(0, t_hppc, color="#fef3c7", alpha=0.6, lw=0)
ax[0].text(t_hppc / 2, 2.6, "validação\n(5 A contínuo)", ha="center", fontsize=8)
ax[0].text(t_hppc + 4, 2.6, "identificação (HPPC)", ha="center", fontsize=8)
fig.suptitle("Dados reais: célula INR21700, ensaio HPPC a 25 °C (FZJ/DigiBatt)")
salvar(fig, "01_dados_ensaio.png")

# figura: OCV e parametros
fig, ax = plt.subplots(1, 3, figsize=(10, 3.2))
sg = np.linspace(0, 1, 200)
ax[0].plot(sg, gem.ocv.vec(sg), color=C_GEM); ax[0].plot(s_ocv, v_ocv, "o", color=C_MED, ms=4)
ax[0].set_xlabel("SOC"); ax[0].set_ylabel("OCV (V)"); ax[0].set_title("OCV × SOC (fim dos repousos)")
ax[1].plot(P.soc, 1e3 * P.R0, "o-", label="R0"); ax[1].plot(P.soc, 1e3 * P.R1, "s-", label="R1")
ax[1].plot(P.soc, 1e3 * P.R2, "^-", label="R2"); ax[1].set_xlabel("SOC"); ax[1].set_ylabel("mΩ")
ax[1].set_title("Resistências do 2RC"); ax[1].legend()
ax[2].semilogy(P.soc, P.tau1, "o-", label="τ1 (rápida)"); ax[2].semilogy(P.soc, P.tau2, "s-", label="τ2 (lenta)")
ax[2].set_xlabel("SOC"); ax[2].set_ylabel("s"); ax[2].set_title("Constantes de tempo"); ax[2].legend()
salvar(fig, "02_parametros.png")

# ---------------------------------------------------------------------------
print("2) Validacao do gemeo")
val = {}
fig, ax = plt.subplots(2, 2, figsize=(10, 5.5), sharex="col")
for col, (nome, m) in enumerate([("HPPC (identificação)", df.bloco >= 6),
                                 ("5 A contínuo (validação)", (df.bloco >= 3) & (df.bloco <= 5))]):
    w = df[m]; t = w.t.values
    r = gem.simular(t, w.I.values, w.soc_ref.iloc[0], Tenv=w.Tenv.values, T0=w["T"].iloc[0])
    e = r["V"] - w.V.values; ok = w.soc_ref.values >= 0.2
    eT = r["T"] - w["T"].values
    val[nome] = dict(rmse_V_mV=float(1e3 * np.sqrt(np.mean(e[ok] ** 2))),
                     max_V_mV=float(1e3 * np.max(np.abs(e[ok]))),
                     rmse_T_K=float(np.sqrt(np.mean(eT ** 2))))
    hh = (t - t[0]) / 3600
    ax[0, col].plot(hh, w.V, color=C_MED, lw=0.8, label="medido")
    ax[0, col].plot(hh, r["V"], color=C_GEM, lw=0.8, ls="--", label="gêmeo")
    ax[0, col].set_title(f"{nome}\nRMSE {val[nome]['rmse_V_mV']:.1f} mV (SOC ≥ 20 %)")
    ax[0, col].set_ylabel("V"); ax[0, col].legend()
    ax[1, col].plot(hh, w["T"], color=C_MED, lw=0.8, label="medido")
    ax[1, col].plot(hh, r["T"], color=C_FALHA, lw=0.8, ls="--", label="gêmeo térmico")
    ax[1, col].set_title(f"RMSE {val[nome]['rmse_T_K']:.2f} K"); ax[1, col].set_ylabel("°C")
    ax[1, col].set_xlabel("Tempo (h)"); ax[1, col].legend()
print(" ", val)
salvar(fig, "03_validacao.png")

# EKF
w = df[df.bloco >= 6]; t = w.t.values
E = gem.ekf(t, w.I.values, w.V.values, soc0=0.70)
es = E["soc"] - w.soc_ref.values; hh = (t - t[0]) / 3600
conv_k = np.flatnonzero(np.abs(es) < 0.02)[0]
val["EKF"] = dict(soc0_errado=0.70, tempo_convergencia_h=float(hh[conv_k]),
                  rmse_soc_apos_conv=float(np.sqrt(np.mean(es[conv_k:][w.soc_ref.values[conv_k:] >= 0.2] ** 2))))
fig, ax = plt.subplots(2, 1, figsize=(9, 4.5), sharex=True)
ax[0].plot(hh, w.soc_ref, color=C_MED, label="SOC de referência (contagem de Ah)")
ax[0].plot(hh, E["soc"], color=C_GEM, ls="--", label="SOC do gêmeo (EKF, início em 70 %)")
ax[0].set_ylabel("SOC"); ax[0].legend()
ax[1].plot(hh, 1e3 * E["inov"], color=C_GEM, lw=0.5); ax[1].set_ylabel("Inovação (mV)")
ax[1].set_xlabel("Tempo (h)"); ax[1].set_ylim(-30, 30)
fig.suptitle("Sincronização do gêmeo com a célula real (EKF)")
salvar(fig, "04_ekf.png")

# ---------------------------------------------------------------------------
print("3) Cenarios de falha sobre os dados reais")
w = df[df.bloco >= 6]
t = w.t.values; I = w.I.values; V = w.V.values; T = w["T"].values; Te = w.Tenv.values
soc0, T0 = 1.0, T[0]
ind0 = gerar_indicadores(gem, t, I, V, T, Te, soc0, T0)
lim = calibrar(ind0)
print("  limiares:", {k: round(float(v), 4) for k, v in lim.items()})

# planta perturbada usada apenas para calcular o efeito fisico da falha (evita "crime inverso")
pp = {k: gem.par[k] * (1.1 if k.startswith("R") else 0.9) for k in gem.par}
gp = Gemeo(s_ocv, v_ocv, P.soc, pp); gp.Cth, gp.Rth, gp.dT0, gp.dudt = th
hh = (t - t[0]) / 3600; TF = 1.5; on = hh >= TF
base = gp.simular(t, I, soc0, Tenv=Te, T0=T0)


def efeito(**kw):
    f = gp.simular(t, I, soc0, Tenv=Te, T0=T0, **kw)
    return f["V"] - base["V"], f["T"] - base["T"]


casos = {}
casos["F1 — Sensor de tensão com deriva (+3 mV/h)"] = (V + np.where(on, 3e-3 * (hh - TF), 0), T, "D1")
dV, dT = efeito(I_extra=np.where(on, V / 100.0, 0), q_extra=np.where(on, V ** 2 / 100.0, 0))
casos["F2 — Curto interno soft (R_isc = 100 Ω)"] = (V + dV, T + dT, "D2")
dV, dT = efeito(I_extra=np.where(on, V / 300.0, 0), q_extra=np.where(on, V ** 2 / 300.0, 0))
casos["F2b — Curto interno soft (R_isc = 300 Ω)"] = (V + dV, T + dT, "D1")
dR = 0.006
_, dT = efeito(q_extra=np.where(on, dR * I ** 2, 0))
casos["F3 — Conexão degradada (+6 mΩ ≈ +30 % R0)"] = (V - np.where(on, dR * I, 0), T + dT, "D3")
_, dT = efeito(Rth_fator=np.where(on, 3.0, 1.0))
casos["F4 — Falha de arrefecimento (Rth × 3)"] = (V, T + dT, "D4")

tabela = []
nomesD = {"D1": "resíduo de tensão em repouso", "D2": "autodescarga estimada",
          "D3": "razão de resistência", "D4": "resíduo térmico"}
for nome, (Vf, Tf, Dprinc) in casos.items():
    ind = gerar_indicadores(gem, t, I, Vf, Tf, Te, soc0, T0)
    a = alarmes(ind, lim)
    conv, _ = bms_convencional(Vf, Tf, I)
    atraso = {k: (None if x is None else float(hh[x] - TF)) for k, x in a.items()}
    primeiros = [v for v in atraso.values() if v is not None]
    linha = dict(falha=nome, inicio_h=TF, atrasos_h=atraso,
                 gemeo_h=(min(primeiros) if primeiros else None),
                 convencional_h=(None if conv is None else float(hh[conv] - TF)))
    tabela.append(linha); print("  ", linha)

    fig, ax = plt.subplots(4, 1, figsize=(9, 7.5), sharex=True)
    tw = ind["gemeo"]
    ax[0].plot(hh, Vf, color=C_MED, lw=0.6, label="medido (com falha)")
    ax[0].plot(hh, tw["V"], color=C_GEM, lw=0.6, ls="--", label="gêmeo")
    ax[0].set_ylabel("V"); ax[0].legend(loc="lower left")
    j1 = [x[0] for x in ind["d1"]]
    ax[1].plot(hh[j1], [1e3 * x[1] for x in ind["d1"]], "o-", color=C_GEM, ms=3)
    ax[1].axhline(1e3 * lim["D1"], color=C_ALARME, ls=":"); ax[1].axhline(-1e3 * lim["D1"], color=C_ALARME, ls=":")
    ax[1].set_ylabel("D1 (mV)")
    if ind["d2"]:
        j2 = [x[0] for x in ind["d2"]]
        ax[1].twinx().plot(hh[j2], [1e3 * x[1] for x in ind["d2"]], "s--", color="#f59e0b", ms=3, label="D2 (mA)")
    j3 = [x[0] for x in ind["d3"]]
    ax[2].plot(hh[j3], [x[1] / lim["D3_base"] for x in ind["d3"]], "o", color=C_GEM, ms=3)
    ax[2].axhline(1 + lim["D3"], color=C_ALARME, ls=":"); ax[2].axhline(1 - lim["D3"], color=C_ALARME, ls=":")
    ax[2].set_ylabel("D3 R/R_base")
    ax[3].plot(hh, ind["rT_mm"], color=C_FALHA, lw=0.8)
    ax[3].axhline(lim["D4"], color=C_ALARME, ls=":"); ax[3].axhline(-lim["D4"], color=C_ALARME, ls=":")
    ax[3].set_ylabel("D4 (K)"); ax[3].set_xlabel("Tempo (h)")
    for a_ in ax:
        a_.axvline(TF, color=C_FALHA, lw=1.2)
        if linha["gemeo_h"] is not None:
            a_.axvline(TF + linha["gemeo_h"], color=C_ALARME, lw=1.5)
        if linha["convencional_h"] is not None:
            a_.axvline(TF + linha["convencional_h"], color=C_CONV, lw=1.5, ls="--")
    txt_g = "não detectou" if linha["gemeo_h"] is None else f"{linha['gemeo_h']:.2f} h"
    txt_c = "não detectou" if linha["convencional_h"] is None else f"{linha['convencional_h']:.2f} h"
    fig.suptitle(f"{nome}\nfalha em {TF} h (vermelho) · gêmeo: {txt_g} (verde) · BMS convencional: {txt_c} (roxo)")
    salvar(fig, "05_falha_" + nome.split(" ")[0] + ".png")

# falso alarme: dados reais sadios nao usados na calibracao
h = df[(df.bloco >= 3) & (df.bloco <= 5)]
ih = gerar_indicadores(gem, h.t.values, h.I.values, h.V.values, h["T"].values, h.Tenv.values,
                       h.soc_ref.iloc[0], h["T"].iloc[0])
fa = alarmes(ih, lim)
falsos = {k: v is not None for k, v in fa.items()}
print("  falsos alarmes (validacao):", falsos)

# figura resumo
fig, ax = plt.subplots(figsize=(9, 3.6))
nomes = [x["falha"].split(" — ")[0] for x in tabela]
yg = [x["gemeo_h"] if x["gemeo_h"] is not None else np.nan for x in tabela]
yc = [x["convencional_h"] if x["convencional_h"] is not None else 7.4 for x in tabela]
xx = np.arange(len(nomes))
ax.bar(xx - 0.2, yg, 0.4, color=C_ALARME, label="Gêmeo digital")
ax.bar(xx + 0.2, yc, 0.4, color=C_CONV, alpha=0.8, label="BMS convencional (limites fixos)")
for i, x in enumerate(tabela):
    if x["convencional_h"] is None:
        ax.text(i + 0.2, 7.5, "não\ndetectou", ha="center", va="bottom", fontsize=7)
    if x["gemeo_h"] is not None:
        ax.text(i - 0.2, x["gemeo_h"] + 0.1, f"{x['gemeo_h']:.1f}", ha="center", fontsize=7)
ax.set_xticks(xx); ax.set_xticklabels([x["falha"].split(" — ")[1] for x in tabela], fontsize=7)
ax.set_ylabel("Tempo até o alarme (h)"); ax.set_ylim(0, 9); ax.legend(loc="upper left")
ax.set_title("Tempo de detecção após o início da falha (dados reais + falha injetada)")
salvar(fig, "06_resumo_deteccao.png")

# ---------------------------------------------------------------------------
print("4) Cenario de 30 dias (ISC progressivo)")
lg = cenario_longo.rodar(gem)
av = cenario_longo.avaliar(lg)
tc = lg["t"][lg["conv"]] / 86400 if lg["conv"] is not None else None
longo = dict(dia_inicio=lg["dia_isc"], limiar_mA=1e3 * av["lim"],
             gemeo_dia=float(av["alarme"]["dia"]), gemeo_R_isc=float(av["alarme"]["R_real"]),
             conv_dia=(None if tc is None else float(tc)), conv_R_isc=(None if tc is None else float(lg["R_isc"](tc))))
print(" ", longo)
fig, ax = plt.subplots(3, 1, figsize=(9, 7), sharex=True)
td = lg["t"] / 86400
ax[0].plot(td[::30], lg["V"][::30], color=C_MED, lw=0.4); ax[0].set_ylabel("V medido")
ax[0].axhline(2.5, color=C_CONV, ls=":", lw=1)
ax[1].plot(td[::30], lg["soc_real"][::30], color=C_GEM, lw=0.6); ax[1].set_ylabel("SOC real")
d = [x["dia"] for x in lg["noites"]]
ax[2].semilogy(d, [max(1e3 * x["i_isc"], 1e-2) for x in lg["noites"]], "o-", color=C_GEM, ms=3, label="I_isc estimada pelo gêmeo")
ax[2].semilogy(d, [max(1e3 * x["Iisc_real"], 1e-2) for x in lg["noites"]], "k--", lw=1, label="I_isc real (desconhecida pelo BMS)")
ax[2].axhline(1e3 * av["lim"], color=C_ALARME, ls=":", label="limiar (linha de base dos dias 1–7)")
ax[2].set_ylabel("mA"); ax[2].set_xlabel("Dia"); ax[2].legend(loc="upper left", fontsize=7)
for a_ in ax:
    a_.axvline(lg["dia_isc"], color=C_FALHA, lw=1.2)
    a_.axvline(longo["gemeo_dia"], color=C_ALARME, lw=1.5)
    if tc is not None:
        a_.axvline(tc, color=C_CONV, lw=1.5, ls="--")
    a_.axvspan(longo["gemeo_dia"], tc if tc else td[-1], color="#dcfce7", alpha=0.5, lw=0)
ax[0].set_title(f"Curto interno progressivo — gêmeo alarma no dia {longo['gemeo_dia']:.1f} "
                f"(R_isc ≈ {longo['gemeo_R_isc']:.0f} Ω)\nBMS convencional no dia {tc:.1f} "
                f"(R_isc ≈ {longo['conv_R_isc']:.0f} Ω) · faixa verde = janela de intervenção "
                f"de {tc - longo['gemeo_dia']:.0f} dias")
salvar(fig, "07_longo_prazo_isc.png")

# ---------------------------------------------------------------------------
json.dump(dict(parametros=P.to_dict("records"), termico=dict(Cth=th[0], Rth=th[1], dT0=th[2], dUdT=th[3]),
               validacao=val, limiares={k: float(v) for k, v in lim.items()}, falhas=tabela,
               falsos_alarmes_validacao=falsos, longo_prazo=longo),
          open(os.path.join(RES, "resultados.json"), "w", encoding="utf-8"), indent=2, ensure_ascii=False)

# parametros para o simulador interativo (HTML)
js = dict(Q=Q_NOM, soc_ocv=list(map(float, s_ocv)), v_ocv=list(map(float, v_ocv)),
          soc_par=list(map(float, P.soc)), R0=list(P.R0), R1=list(P.R1), tau1=list(P.tau1),
          R2=list(P.R2), tau2=list(P.tau2), Cth=float(th[0]), Rth=float(th[1]), dUdT=float(th[3]),
          limiares={k: float(v) for k, v in lim.items()})
os.makedirs(os.path.join(BASE, "simulador"), exist_ok=True)
with open(os.path.join(BASE, "simulador", "parametros.js"), "w", encoding="utf-8") as f:
    f.write("// Gerado por codigo/executar.py a partir do ensaio HPPC real\nconst PARAM = "
            + json.dumps(js, indent=1) + ";\n")
print("Pronto.")
