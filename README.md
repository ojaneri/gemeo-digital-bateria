# Gêmeo digital de bateria para detecção precoce de falhas

Trabalho final da disciplina **EL41L: Tópicos Especiais em Processamento de Energias: Sistemas de Gerenciamento de Baterias** (PPGEE, UTFPR Ponta Grossa).

**Tema:** gêmeo digital de bateria / BMS
**Problema:** usar um gêmeo digital para detectar falhas **antes** que o BMS convencional (limites fixos de tensão, corrente e temperatura) perceba algo errado.

![Resumo da detecção](figuras/06_resumo_deteccao.png)

## Resultados principais

| Cenário (falha a partir de 1,5 h, dados reais + falha injetada) | Gêmeo digital | BMS convencional |
|---|---|---|
| F1: sensor de tensão com deriva (+3 mV/h) | **3,8 h** (D1) | não detectou |
| F2: curto interno soft, R_isc = 100 Ω (≈ 37 mA) | **1,1 h** (D1) | 6,7 h (subtensão) |
| F2b: curto interno soft, R_isc = 300 Ω (≈ 12 mA) | **2,9 h** (D1) | não detectou |
| F3: conexão degradada (+6 mΩ ≈ +30 % de R0) | **0,23 h** (D3, 1º pulso) | não detectou |
| F4: falha de arrefecimento (R_th × 3) | **6,8 h** (D4) | não detectou |
| Dados reais sadios não usados na calibração (5 A contínuo) | 0 falsos alarmes | — |

**Cenário de 30 dias:** um curto interno surge no dia 10 e evolui de 3 kΩ para cerca de 10 Ω. O gêmeo alarma **na primeira noite (dia 10,3, R_isc ≈ 2,7 kΩ, I_isc ≈ 1,3 mA)**. O BMS convencional só percebe no **dia 29,8** (R_isc ≈ 11 Ω), quando a célula já sofre subtensão. São **19 dias de janela de intervenção**.

![Cenário de 30 dias](figuras/07_longo_prazo_isc.png)

## Simulador interativo (para a apresentação)

**Online:** https://ojaneri.github.io/simulador-gemeo-bateria/

`simulador/index.html` roda no navegador, sem instalar nada. Ele usa os parâmetros identificados do ensaio real e permite escolher:

- perfil de uso (veículo urbano, pulsos HPPC, ciclagem), corrente de pico, duração e temperatura ambiente;
- tipo de falha (curto interno, conexão degradada, deriva do sensor de tensão, offset do sensor de corrente, falha de arrefecimento), intensidade e instante de início;
- erro de modelo do gêmeo em relação à célula e ruído do sensor;
- limiares dos detectores (ou calibração automática numa rodada sadia) e limites do BMS convencional.

O botão **▶ Simular** anima a operação no tempo e mostra quando o gêmeo alarma e quando o BMS convencional alarma.

Para abrir (o navegador precisa carregar `parametros.js`, então use um servidor local):

```powershell
python -m http.server 8000 --directory simulador
```

Depois acesse http://localhost:8000. Abrir o `index.html` com duplo clique também costuma funcionar no Chrome e no Edge.

## Arquitetura do gêmeo

```
Célula física ──► Sensores do BMS (V, I, T) ──► Gêmeo digital ──► Resíduos ──► Decisão
                                                 ├ modelo elétrico 2RC (parâmetros × SOC)
                                                 ├ modelo térmico de 1 nó (+ calor entrópico)
                                                 └ sincronização: EKF / ressincronização no fim da carga
```

O gêmeo recebe **a mesma corrente medida** que a célula e prevê a tensão e a temperatura esperadas para uma célula sadia. A diferença entre medido e previsto gera os resíduos (geração de resíduo → avaliação → decisão, como na Aula 5):

| Indicador | O que mede | Falha-alvo |
|---|---|---|
| **D1**: resíduo de tensão em repouso | V_med − V_gêmeo no último minuto de cada repouso (quase-OCV, onde o modelo é mais confiável) | ISC, deriva de sensor, erro de SOC |
| **D2**: autodescarga estimada | tendência de D1 convertida em corrente: I_isc = −Q·d(r/(dOCV/dSOC))/dt | curto interno (ISC) |
| **D3**: razão de resistência | ΔV/ΔI medido ÷ ΔV/ΔI do gêmeo na partida de cada pulso | conexão degradada, aumento de R0 |
| **D4**: resíduo térmico | T_med − T_gêmeo (média móvel de 15 min) | arrefecimento, calor extra (ISC, conexão) |

Os limiares são calibrados na **operação sadia** (linha de base) com margem de 1,5× (2× no térmico). O gêmeo só é considerado válido para SOC ≥ 20 %, a faixa em que foi validado.

## Metodologia

1. **Dados reais.** Célula INR21700 (Li-ion), ensaio HPPC a 25 °C em ciclador Digatron (FZJ/DigiBatt, Zenodo [17289383](https://zenodo.org/records/17289383)), a mesma base usada na Aula 3. São 13,3 h amostradas a 1 Hz.
2. **Identificação automática** (`codigo/gemeo.py`):
   - capacidade Q = 4,90 Ah (descarga completa de 4,89 Ah medida);
   - curva OCV × SOC a partir do fim dos repousos de 30 min (11 pontos, interpolação PCHIP);
   - 2RC (R0, R1, τ1, R2, τ2) por mínimos quadrados, simulando cada janela de SOC do HPPC (pulsos + descarga de 10 % + repouso);
   - modelo térmico (C_th = 180 J/K, R_th = 5,4 K/W, dU/dT = 4,4×10⁻⁵ V/K) ajustado na descarga e na carga a 5 A.
3. **Validação.** RMSE de tensão de 3,5 mV no HPPC e 24,7 mV em descarga contínua de 5 A, que não entrou no ajuste (SOC ≥ 20 %). RMSE térmico de 0,3 a 0,7 K. O EKF, iniciado com SOC errado (70 % contra 100 %), converge em 1,7 h e depois fica com RMSE de 0,6 % de SOC.
4. **Injeção de falhas.** Dados reais de falha são raros e não podem ser provocados em campo (Aula 5). Por isso as falhas foram **injetadas sobre os dados reais**. O efeito físico (tensão e calor) é calculado por uma "planta" com parâmetros 10 % diferentes dos do gêmeo, para evitar o *crime inverso* de usar o mesmo modelo para gerar e detectar a falha.
5. **Longo prazo.** Uma planta simulada (2RC com +10 % em R, +20 % em τ, 1 % menos capacidade, um terceiro ramo RC lento **não modelado** pelo gêmeo, OCV dependente da temperatura e ruído de sensores) opera 30 dias de uso urbano diário com recarga CC-CV noturna. O gêmeo é ressincronizado no fim de cada carga e mede a autodescarga em cada repouso noturno. A linha de base vem dos dias 1 a 7.

![Validação](figuras/03_validacao.png)
![Parâmetros](figuras/02_parametros.png)

## Limitações (para discussão)

- Uma única célula, uma única temperatura (25 °C) e um único estado de envelhecimento. Os parâmetros não dependem de T nem de SOH.
- Sem histerese de OCV. O erro sobe em corrente contínua alta (24,7 mV a 5 A) e abaixo de 20 % de SOC.
- Amostragem de 1 s: R0 incorpora parte da dinâmica rápida.
- Isolamento parcial. D1/D2 respondem tanto a ISC quanto a deriva de sensor; o sinal do resíduo e o térmico ajudam, mas separar os dois com segurança exigiria redundância (por exemplo, soma das células × tensão do pack).
- Falhas injetadas (híbrido real + modelo), não falhas reais.
- O cenário de 30 dias é simulado. O resultado depende da qualidade do repouso noturno e da linha de base.

## Como reproduzir

```powershell
pip install -r requirements.txt
```

```powershell
cd codigo; python executar.py
```

Gera `figuras/*.png`, `resultados/resultados.json` e `simulador/parametros.js` (em cerca de 1 min).

## Estrutura

```
codigo/gemeo.py          modelo 2RC + térmico, EKF, identificação automática
codigo/diagnostico.py    indicadores D1–D4, calibração e alarmes
codigo/cenario_longo.py  cenário de 30 dias com ISC progressivo
codigo/executar.py       pipeline completo (identificação → validação → falhas → figuras)
dados/                   ensaio HPPC real (FZJ/DigiBatt)
figuras/                 figuras geradas
resultados/              métricas em JSON e log da execução
simulador/               simulador interativo em HTML/JS
```

## Referências

- Shi, R. et al. *J. Power Sources* 695 (2026) 241343. DOI: 10.1016/j.jpowsour.2026.241343: modos de falha, resíduos, CUSUM.
- Hu, X. et al. *IEEE Ind. Electron. Mag.* 14(3) (2020) 65–91. DOI: 10.1109/MIE.2020.2964814: diagnóstico baseado em modelo.
- El-Mahdy, M. H. et al. *J. Energy Storage* 152 (2026) 120794. DOI: 10.1016/j.est.2026.120794: falhas de sensores e sistema.
- Xiong, R. et al. *iScience* 23 (2020) 101010. DOI: 10.1016/j.isci.2020.101010: diagnóstico de falhas em baterias.
- Madani et al. *Batteries* 11 (2025) 426. DOI: 10.3390/batteries11110426: modelos de circuito equivalente em BMS.
- García, A. et al. *Energy* 322 (2025) 135601. DOI: 10.1016/j.energy.2025.135601: protocolo HPPC.
- FZJ/DigiBatt, ensaio HPPC INR21700, Zenodo record 17289383.
- Material de aula da disciplina EL41L (Prof. Dr. José Rodolfo Galvão), Aulas 3, 4, 5 e 8.
