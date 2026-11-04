# Proteção de ataque, candidato v4 (identidade nos bins de ataque)

Base: `618fbd0`. Este patch **inclui e substitui o mecanismo do v3** (`PRE_ECHO_V3.md` fica como
histórico). Medido na faixa de teste (211,5 s, 192 kHz, 440→444, CLI sem limitador).

## O que mudou em relação ao v3

- Ideia (da literatura: Bonada, "fator 1 durante o ataque"; Röbel 2003): nos bins marcados como
  ataque o motor passa a **emitir o próprio espectro de análise** (sem remapear a frequência e sem a
  rotação acumulada). Com f ≈ 1 o deslocamento que o remapeamento daria ao ataque é no máximo
  (f−1)·N/2 amostras, então nada audível se perde, e todos os quadros que contêm o ataque o
  reconstroem exatamente.
- O detector (por bin, energia suavizada ±24 bins subindo ≥ 3 dB acima do piso dos últimos 5
  quadros) agora só atua **acima de 1,5 kHz**. Com piso de 150 Hz o gate da rajada tonal de 1 kHz
  falhava (razão de subida 11,8×): a "saia" não transposta de um ataque tonal bate com o núcleo
  transposto. Parciais tonais proeminentes continuam fora (pico ≥ 4× a mediana vizinha).
- O alinhamento por rodadas do v3 foi mantido **apenas para quadros impulsivos** (cliques).
- `EngineConfig::transientAnchor` (padrão ligado) / `pps_render --transient on|off`; desligado
  reproduz o v2 bit a bit.

## Resultado, faixa inteira (v2 → v3 → v4)

| | v2 | v3 | **v4** |
|---|---|---|---|
| pré-eco [−10,−3] ms, banda > 1,5 kHz (mediana) | +4,68 dB | +1,21 | **+0,08** |
| pré-eco [−3,−0,5] ms | +5,51 | +1,54 | **+0,18** |
| pré-eco [−25,−10] ms | +2,26 | +0,04 | **−0,56** |
| subida preservada (≤ 1,1×) | 9/48 | 22/48 | **28/46** |
| ataques com pré-eco ≥ +3 dB | 35/48 | 17/48 | **11/46** |
| pico do ataque | −2,92 dB | −1,22 | **−0,59** |
| nível RMS L/R vs original | −0,44/−0,15 | −0,54/−0,18 | **−0,38/−0,14** |
| ρ(L,R) (original 0,1926) | 0,187 | 0,1860 | 0,1851 |
| afinação, média ± σ filtrada (alvo 15,667 cents) | 15,669 ± 0,137 | 15,648 ± 0,142 | 15,674 ± 0,134 |
| alinhamento global (amostras) | +36,8 (σ 8,8) | +37,9 (σ 6,0) | **+2,0 (σ 4,7)** |
| parciais: σ de energia / de pico (dB) | 0,052 / 0,116 | 0,042 / 0,220 | 0,033 / 0,153 |
| pico bruto L (dBFS) | +0,96 | +1,23 | **+1,73** |
| gate E (rajada 1 kHz): mediana / pior caso | 1,75 / 7,43 | 2,10 / 8,84 | 1,69 / 4,54 |

Trechos de 12 s (pré-eco [−10,−3] ms; v2 → v3 → v4): A +4,38 → +0,48 → −0,13; B +3,65 → +0,08 → −0,43.
Nível sustentado fora dos ataques, 5–16 kHz: v2 −0,38/−0,48, v3 −0,58/−0,63, **v4 −0,07/−0,06** dB.
Clique isolado (gate F): −3,2 → −0,4 dB nos 4 modos (192/48 kHz, Alta/Eficiente).

## Custos e riscos

- **Pico bruto L +1,73 dBFS** (v3 +1,23; v2 +0,96): mais amostras acima de 1,0. Com a proteção de ganho
  ligada o teto reduziria ≈ 2,7 dB (v2: ≈ 1,96 dB). Exporte em float.
- Bins de ataque acima de 1,5 kHz **não são transpostos** (inaudível em ruído; **não ouvi**). Ataques
  tonais agudos (cordas dedilhadas, piano) não foram medidos em música.
- O bug de DC/Nyquist (limitação 2 do handoff) continua: DC ≈ 1e−4.
- Não verificado para o v4: modos Eficiente e 48 kHz **em música** (só o gate sintético do clique),
  MSVC/Windows, Audacity, clone limpo + validador VST3, ASan/UBSan (ver o HANDOFF), escuta.
- Sintético: o gate de pré-eco com chimbal sintético **não foi refeito** para a identidade (no v3 ele
  não mostrava benefício). Se mostrar, vira gate determinístico de pré-eco.

## Como foi medido

Render da faixa em 6 segmentos (0–62, 52–122, 112–147, 137–172, 162–197, 187–211,5 s) com 5 s de
aquecimento descartado; emendas em 57, 117, 142, 167 e 192 s (ataques a < 0,4 s delas excluídos:
46 de 48). Mesmos scripts do handoff (`basic`, `pitch_meas`, `align`, `partial_levels`, `spec_long`) e
`trans_full.py` (alinhamento local por ataque, banda > 1,5 kHz). Testes: `dsp_tests` 34/34,
`regression_tests` 15/15, `regression_tests_detect_legacy` 6/6, build sem avisos.
