# CHANGES — ataques tonais acima de 1,5 kHz (`tonalAttackRise`)

Aplica-se sobre o candidato v4 (`pps_v4_candidate_vs_618fbd0.patch`) e os três commits de desempenho.

## Problema
O v4 protege da âncora forçada de ataque todo pico espectral que se destaca 4× da vizinhança
(`kTonalRatio`), para não destruir a coerência de parciais estacionários. Isso também protegia o
**início de uma nota tonal**, que é um ataque, e ele saía borrado.
- Música (conjunto v1, 76 ataques): nos ataques que falham, a fração tonal da energia de 1,5–16 kHz
  é 0,43 (mediana) contra 0,09 nos que passam (Spearman +0,30, p = 0,009). Não é o intervalo até o
  ataque anterior (falha 20% com intervalo curto, 16% com longo).
- Rajadas tonais com piso de ruído (3e-4): subida do ataque 5,4× (3 kHz) e 8,1× (6 kHz), pré-eco +38 e
  +36 dB. O gate E (1 kHz) fica abaixo do piso de 1,5 kHz do detector e não via isso.

## O que mudou
- `EngineConfig::tonalAttackRise` (padrão **1,55**; **0 = desligado = comportamento anterior, bit a bit**).
  Um pico tonal cuja magnitude subiu mais que esse fator em relação ao quadro anterior (máximo de ±1 bin)
  é tratado como ataque e deixa de ser protegido. CLI: `--tonal-attack-rise X`.
- Gate G (3 e 6 kHz, 16 alinhamentos), com controle desligado que precisa falhar.

## Escolha de 1,55 (critério: fidelidade ao original; faixa de 211,5 s, 192 kHz)
| fator | ΔRMS L/R (dB) | pico (dBFS) | ataques ≤ +1 dB: v1 / ≥12 dB / ≥9 dB | sust. 1,5–5 kHz L/R | sust. 5–16 kHz L/R | bandas ≤ 0,2 dB do ideal |
|---|---|---|---|---|---|---|
| v4 (0) | −0,376/−0,143 | +1,73 | 83% / 86% / 78% | −0,48/−0,75 | −0,21/−0,30 | 5/20 |
| 2,0 | −0,400/−0,147 | +1,43 | 87% / 90% / 82% | −0,52/−0,77 | −0,26/−0,34 | 4/20 |
| 1,7 | −0,417/−0,148 | +1,20 | 89% / 90% / 83% | −0,55/−0,79 | −0,30/−0,35 | 4/20 |
| **1,55** | −0,429/−0,149 | **+0,90** | **92% / 93% / 84%** | −0,57/−0,80 | −0,33/−0,37 | 4/20 |
| 1,4 | −0,450/−0,150 | +0,90 | 93% / 94% / 84% | −0,62/−0,81 | −0,37/−0,38 | 4/20 |
1,55 domina 1,4 (mesmo ataque e pico, menos perda). De 1,7 para 1,55: +3 pontos de ataques e −0,3 dB de pico
por 0,012 dB de nível. "Ideal" = original reamostrado por 110/111.

Gate G (tom de 2 ms de subida, sem ruído de fundo): ligado, 3 kHz mediana 0,99 e 16/16 em [0,9; 1,1];
6 kHz mediana 1,08 e **8/16** (exatamente o limite). Controle desligado: 3 kHz mediana 3,34 e 1/16; 6 kHz
mediana 6,60 e 0/16. `ctest` 3/3; o `--expect-legacy-fails` também detecta o motor legacy no gate G.

## Não mudou (ou dentro do ruído)
Estéreo (Δρ −0,0075 → −0,0070; ILD máx. 0,27 dB, igual); afinação global (erro mediano −0,040 → −0,041 cent,
ruído da medida ~0,025); clique −0,43 dB; gate E (1 kHz) mediana 1,69.

## Limitações / não verificado
- O nível sustentado piora um pouco: 5–16 kHz em L chega a −0,12 dB contra v4 (limite que eu havia fixado: 0,1 dB).
  O mecanismo do custo não foi medido.
- Ataques fracos (contraste 9–15 dB) ficam em ~84%; o resíduo ali não é tonal. Em 6 kHz o experimento com
  ruído de fundo deu 10/16; o gate G passa com 8/16, sem folga.
- O pico bruto segue +0,90 dBFS (original −1,09; original reamostrado −1,10).
- A configuração sem nenhuma proteção tonal corrige as rajadas por inteiro, mas não terminou de ser medida em música.
- Uma faixa de música, 76 ataques (erro-padrão ±3,4 pontos). Medida LSD tentada e descartada (piso ~5 dB, não discrimina).
- **MSVC, Audacity e escuta não verificados.**

---

# CHANGES — desempenho: tabela de pico mais próximo e `wrapPi` em O(1)

Base: `618fbd0`. Nenhuma mudança de algoritmo de áudio; só custo de execução.

## Perfil que motivou (gprof, v4, 12 s estéreo a 192 kHz)
`updateSharedRotation` 55,5% do tempo, `estimateTrueFrequencies` 33,0%, FFT inteira ~4,6%.
O gargalo não era a FFT.

## O que mudou
1. **Tabela "pico mais próximo"** (`phase_processor.{h,cpp}`): para cada bin, o motor varria
   linearmente todos os picos do quadro (duas vezes) — custo O(bins × picos). Agora uma tabela
   esquerda/direita montada em O(bins + picos) responde em O(1). Mesmo desempate (menor índice).
   **Saída idêntica bit a bit**: base 4/4 trechos; v4 7/7 (música a 192 kHz, ruído e as variantes
   `--shared-rotation off`, `--phaselock off`, `--transient off`, `--quality efficient`).
   As tabelas são dimensionadas em `resize()`; `tools/python/check_realtime_safety.py`: PASS.
2. **`wrapPi` em O(1)** (`spectral_processor.cpp`, só em `estimateTrueFrequencies`): o argumento
   chega a ~1,3e4 rad (`omega = 2π·hop·k/N`), e o laço `while` subtraía 2π até ~2000 vezes por bin
   por quadro. **Não é bit a bit** (o laço acumulava ~1e-11 rad de erro de arredondamento):
   diferença de saída entre −170 e −198 dB re o sinal (máx. 3e-8, ~1 ulp de float32).
3. **`tools/cpp/wav_io.cpp`**: o escritor WAV float32 não corta mais em ±1,0 (picos brutos preservados;
   PCM inteiro continua cortando). Antes, o arquivo gravado era cortado mesmo em float.

## Números medidos (Linux, GCC 13, `-O2`, sandbox de 1 núcleo)
| trecho | base | + tabela | + `wrapPi` |
|---|---|---|---|
| música, 12 s, 192 kHz, padrão | 31,10 s (0,39× tempo real) | 13,42 s | **7,57 s (1,59× tempo real)** |
| música, 5 s, 192 kHz, padrão | 13,21 s | 5,70 s | 3,15 s |
| música, 5 s, `--shared-rotation off` | 23,26 s | 5,83 s | 3,30 s |
| ruído, 20 s, 48 kHz, `--shared-rotation off` | 8,95 s | 3,84 s | 2,99 s |

`ctest` 3/3 e saída dos gates idêntica à anterior (base: 16 linhas; v4: 17 linhas); `ctest` do v4
caiu de 87,8 s para 51,8 s só com a tabela.

## Limitações / não verificado
- Medido só com GCC no Linux (1 núcleo); **MSVC e Audacity não verificados**. O tempo é do sandbox,
  não da sua máquina.
- Só 192 kHz (música) e 48 kHz (ruído); 44,1 kHz não medido em velocidade.
- O gprof só amostra código do executável (o tempo em `libm` não aparece) e o `-O2` embaralha a atribuição.
- Sobra custo em `mapSpectrum`, na FFT de dupla precisão complexa e em `detectAttackBins`. Para referência,
  o Signalsmith Stretch roda a 13,9× tempo real no mesmo sandbox (medido); o PPS continua mais lento.
- Pico bruto (+0,5 a +2,8 dB acima do original) e perda de nível (−0,41 dB em ruído) **não mudaram**.

---

# CHANGES — modelo de fase com rotação compartilhada (v2)

Base: `c1f2cbf` (que já trazia o protótipo sem `getenv`, nunca compilado/testado).

## O que mudou

- **Motor (padrão do plugin):** fase de saída = fase de *análise* reinterpolada por
  canal + uma rotação `R[k]` **única para todos os canais**, avançada a
  `(f-1)·ω`. O integrador antigo (`f·ω`, por canal, sem realimentação) continua
  disponível **apenas** para comparação: `EngineConfig::sharedRotation = false`
  ou `pps_render --shared-rotation off`.
- **Sem variável de ambiente e sem chave de compilação.** Removida a opção CMake
  `PPS_LEGACY_PHASE` (deixava o plugin trocar de motor em silêncio). Verificado
  por `grep`, por `nm` em `libpps_dsp.a` e nos objetos/`.so` do plugin: nenhuma
  referência a `getenv`.
- **Twist:** continua igual ao motor original (`kFixTwistSign = false`), travado
  por teste.
- **`phaseLock` agora é respeitado** no caminho novo (antes era ignorado, e o teste
  "engineA" passava sem testar nada). Custo, só em modo de comparação
  (`--phaselock off`): ruído −2,65 dB (com lock: −0,77 dB). O plugin usa sempre
  `phaseLock = true`.
- Contadores de diagnóstico (`--count-transients`) voltam a funcionar.
- `check_realtime_safety.py` cobre também `mapSpectrum` e `updateSharedRotation`
  (verificação estática de tokens; não prova tempo real).
- **Não alterado:** parâmetros, latência reportada, formato de estado, UI,
  `src/plugin/` (0 arquivos), workflow.
- **Testes novos:** `tests/cpp/regression_tests.cpp` (`regression_tests` e
  `regression_tests_detect_legacy`). Sinais gerados em C++; nenhum arquivo de áudio.

## Números medidos (Linux, GCC 13, `-O2`, sandbox de 1 núcleo)

| gate (192 kHz, N=16384) | limite | rotação | legado |
|---|---|---|---|
| A bypass f=1,0, ruído mono | \|ΔRMS\|≤0,05 dB; nulo≤−120 dB (1–60 kHz) | +0,0000 dB; −217,5 dB | −4,07 dB; −0,7 dB |
| B ruído estéreo ρ=0,5, 440→444 | \|Δρ\|≤0,03; \|ΔRMS\|≤1 dB | 0,495→0,500; −0,45/−0,45 dB | 0,495→0,007; −4,64/−4,59 dB |
| C 118 tons estéreo (IPD/ILD) | ≤1°; ≤0,1 dB | 0,04°; 0,007 dB | até 43,7°; 0,26 dB |
| D comb de 30 tons × 3 fases | σ ≤ 0,5 dB | σ 0,002 dB | σ até 1,3 dB (sem. 1) / 2,5 dB |
| E rajada 1 kHz, 16 alinhamentos | mediana ≤3 e ≥6/16 em 0,9–1,1 | mediana 1,75; 8/16; pior 7,43 | mediana 10,25; 2/16; pior 17,54 |

Semente padrão (1). Sementes 2 e 3: produção passa 14/14 com margens parecidas; o
auto-teste do legado detecta os 5 gates nas 3 sementes (no gate D, semente 1, só 1
das 3 fases de tons falha: margem fina).

- **Gate E ≠ proposta original.** A razão de subida depende de onde a rajada cai na
  grade de hop: com a correção vai de 0,97 a 7,43 (8/16 alinhamentos dentro de
  0,9–1,1); no legado, de 1,04 a 17,5. O "274→269" do handoff vale para um
  alinhamento. Por isso o gate usa mediana e fração, não um único ponto.
- **Gates C e D foram desenhados para não serem vazios:** com tons a partir de n=0,
  ou numa grade densa, o legado passa. Precisa de onset após silêncio e de tons
  esparsos (conjunto de referência do `gen.py`); `--expect-legacy-fails` prova a
  detecção a cada `ctest`.
- Gates sintéticos pelo CLI: `G_v2` reproduz `results/syn_rot.txt` **linha a linha**;
  legado da v2 é **bit-idêntico** ao motor de `05b8d9d` nos 9 renders; v2 padrão é
  bit-idêntica ao protótipo `PPS_ROT=1` em 7/9 (os 2 diferentes são `--phaselock off`).
- `ctest`: 3/3 em 95 s. ASan+UBSan: sem erros (34/34, 14/14, 5/5).
- CPU, mesmo render estéreo de 6 s a 192 kHz: 19,2 s (novo) vs 38,8 s (original).
- Alvo VST3 compilado no Linux (SDK `v3.7.14_build_55`); validador Steinberg: 47
  testes aprovados, 0 falhas.
- Trecho real de 10 s (faixa, 60–70 s), CLI, `--autogain off`: mesmo nº de frames;
  ΔRMS −0,37/−0,11 dB; atraso de conteúdo +40 amostras (0,21 ms).

## Limitações que esta mudança NÃO resolve

1. **Transientes largos:** energia de clique −3,03 dB (estrutural; reproduzido:
   −3,03/−3,11 dB). Subida 10–90% 3,31→9,10 ms na faixa (registrado no handoff,
   não refeito). Pré-eco da rajada tonal varia com o alinhamento (ver gate E).
2. **Bins 0 e N/2** gravados como magnitude (`pitch_engine.cpp`): DC ≈1e-4 e resíduo
   no nulo (reproduzido: −42,6 dB re pico² no 2º clique em f=1,0; nulo em banda cheia
   −76,2 dB é do handoff, não refeito). **Não tocado nem testado**; o gate A mede só 1–60 kHz e não cobre esses bins.
3. **Pico real da faixa +0,96 dBFS** (handoff): com `Protecao de Ganho Automatica`
   **ligada** (default: desligada), o teto reduz ≈1,96 dB. É política de teto.
4. **`PPS_TWIST` (sinal do twist):** desligado; o efeito absoluto em música não fechou.

## Não verificado

- Build **MSVC/Windows** (só o CI faz) e compilação dos testes novos em MSVC.
  Se um teste falhar no CI, o workflow para antes de "Locate"/"Upload": sem artefato.
- **Audacity** e o tratamento de latência pelo host (README diz "compensada
  automaticamente"; não conferi). Mudança de fator durante o render (automação) e
  rotação "congelada" ao voltar a f=1,0: não testadas.
- Mudar `Processamento` (Alta Precisão↔Eficiente) muda a latência; não há
  `restartComponent` em `src/plugin/` (grep), então o host pode não ser avisado.
  Por leitura de código, não testado em host.
