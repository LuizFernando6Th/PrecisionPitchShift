# Proteção de ataque (v3) — pré-eco

Base: `618fbd0`. **O pré-eco foi reduzido, não eliminado.** Medido na faixa de teste
(211,5 s, 192 kHz, 440→444, CLI sem limitador, 48 ataques).

## O que mudou

- Causa medida: a rotação compartilhada `R[k]` acumula um atraso `(f−1)·T` que difere
  entre regiões; um ataque (banda larga) se espalha no tempo. Com a rotação desligada o
  pré-eco some (diagnóstico), mas ela é necessária para os parciais estacionários.
- Um detector por bin (energia suavizada em ±24 bins subindo ≥ 3 dB acima do piso dos
  últimos 5 quadros, ≥ 150 Hz) marca os bins do ataque. Bins marcados, e todos os bins
  de um quadro impulsivo (`crestFire`), saem da rotação por guia, exceto os de parciais
  tonais proeminentes (pico ≥ 4× a mediana vizinha). Nos quadros seguintes do mesmo ataque
  o bin usa uma rotação linear em ω (um atraso puro de `(f−1)·H` por quadro) para que as
  3–4 cópias do ataque somem coerentes; após 2 quadros toma-se nova referência.
- `EngineConfig::transientAnchor` (padrão **ligado**) / `pps_render --transient on|off`.
  Desligado = comportamento anterior, **bit-idêntico** (verificado nos trechos de teste).
- Sem alocação na thread de áudio (buffers em `configure()`), sem `getenv`, sem mudança
  em `src/plugin/`, parâmetros, latência ou estado.
- `pps_render` passa a informar o **pico bruto** antes do corte do WAV (o WAV é limitado
  a ±1,0) e `--crest`.

## Resultado (faixa inteira, banda > 1,5 kHz, mesmo método do relatório anterior)

| | v2 | v3 |
|---|---|---|
| pré-eco [−25,−10] ms | +2,26 dB | +0,04 dB |
| pré-eco [−10,−3] ms (mediana; quartis) | +4,68 dB (+2,7…+6,5) | **+1,21 dB (0,0…+5,1)** |
| pré-eco [−3,−0,5] ms | +5,51 dB | +1,54 dB |
| subida 10–90% (original 3,31 ms) | 9,34 ms (razão 1,94) | 6,30 ms (razão 1,18) |
| pico do ataque | −2,92 dB | −1,22 dB |
| ataques com pré-eco ≤ +1 dB / ≥ +3 dB / ≥ +6 dB | 4 / 35 / 16 de 48 | **23 / 17 / 11 de 48** |
| subida preservada (≤ 1,1×) | 9/48 | 22/48 |
| kick (40–250 Hz), subida | 10,65 → 10,85 ms | 10,65 → 10,75 ms |

Outros modos (trechos de 12 s, mediana do pré-eco [−10,−3] ms, v2 → v3; ataques ≥ +3 dB):
192 kHz Alta +4,38→+0,48 (10→3 de 12) e +3,61→+0,06 (3→2 de 5); 192 kHz Alta 440→436
+5,11→+1,19 (10→4 de 12); 192 kHz Eficiente +2,90→−0,17 (6→5 de 12) e +4,77→+0,47 (3→1 de 5);
48 kHz Alta +3,62→−0,18 (8→1 de 12) e +4,24→−0,15 (3→2 de 5); 48 kHz Eficiente +2,65→−0,64
(6→5 de 12) e +4,58→+0,45 (3→1 de 5). A mediana melhora em todos; a cauda persiste.

Energia de um clique isolado (gate F, determinístico), desligado → ligado: 192k Alta
−3,17→−0,43 dB; 192k Eficiente −3,14→−0,40; 48k Alta −3,27→−0,42; 48k Eficiente −2,93→−0,38.
É a limitação "−3,03 dB estrutural" do handoff.

## O que NÃO foi conseguido

- **Pré-eco zero:** metade dos ataques ainda tem ≥ +3 dB (17/48) e o quartil superior
  chega a +5,1 dB.
- **Não generaliza para um chimbal sintético** (ruído 2–20 kHz sobre leito tonal): +7,8 dB
  ligado contra +7,3 dB desligado em 192 kHz Alta (+4,7/+4,1, +9,1/+8,3, +7,1/+6,8 nos
  outros modos). O benefício está medido em música, em uma faixa; por isso o pré-eco em si
  **não** tem gate sintético (só o clique, que é determinístico).
- Variantes testadas e descartadas (todas medidas): reancorar a cada quadro (pré-eco ~0 mas
  −2 dB de nível no sustentado 1,5–5 kHz); detector por banda no tempo; ancorar só na borda
  de subida (pior); centralizar a referência (pior); relógio de episódio comum a todos os
  bins (bom no sintético, volta ao baseline na música); limiar/suavização/rodada máxima
  (nenhum leva perto de zero). O limite parece ser da abordagem (vocoder de fase por
  quadros), não dos parâmetros.

## Custos (o resto), v2 → v3

- Nível (CLI, sem limitador): faixa inteira −0,44/−0,15 → **−0,54/−0,18 dB** (L/R); trechos
  −0,31…−0,37/−0,10…−0,12 → −0,42…−0,50/−0,13…−0,16 dB, concentrado em 0,6–10 kHz
  (−0,15…−0,19 dB). Espectro de longo prazo v3: −0,1…−0,5 dB abaixo de 1 kHz e
  −0,6…−1,2 dB entre 1,25 e 18 kHz (não medido para o v2 na mesma base).
- **Picos:** pico bruto L **+1,23 dBFS** (v2: +0,96); R +0,68 dBFS nos primeiros 62 s;
  38 amostras acima de 1,0 (v2: 21). Com a proteção de ganho ligada o teto reduziria
  ≈ 2,23 dB em vez de ≈ 1,96 dB.
- Parciais: espalhamento de energia dentro do segmento 0,052 → 0,042 dB (igual/melhor);
  de **pico** 0,116 → **0,220 dB**. Afinação: média filtrada 15,669 → 15,648 cents (alvo
  15,667), parciais dentro de ±0,6 cent 111/141 → 101/140, erro máximo de Δf
  0,48 → **1,27 Hz**.
- Estéreo: ρ 0,187 → 0,186; ILD médio |Δ| 0,26/0,19/0,13/0,15 → 0,28/0,22/0,15/0,20 dB.
- Alinhamento +36,8 → +37,9 amostras; "saia" dos parciais −0,31 → −0,29 dB.
- Gate E (rajada de 1 kHz): mediana da razão de subida 1,75 → 2,10, pior caso 7,43 → 8,84.
- Falsos positivos do detector em ruído estacionário: 2,7% dos bins marcados.
- CPU: um detector O(bins) por quadro (sem IFFT extra); não cronometrado separadamente.

## Verificação (esta árvore)

`dsp_tests` 34/34, `regression_tests` 15/15, `regression_tests_detect_legacy` 6/6, também
sob ASan+UBSan sem erros; aplicado em clone limpo do `618fbd0`: build sem avisos nos
nossos fontes, `ctest` 3/3, validador da Steinberg 47/47 (Linux, GCC).
**Não verificado:** MSVC/Windows, host real (Audacity) com o v3, escuta. O render da
faixa inteira foi feito em 4 segmentos com 5 s de aquecimento (emendas em 57, 117 e 177 s).
