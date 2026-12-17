// PrecisionPitchShift — offline render CLI (test/measurement front-end).
// Exercises the exact DSP core shipped in the VST3 (PitchEngine, double).
//
// Usage:
//   pps_render --in in.wav --out out.wav --source 440 --target 444
//              [--quality high|efficient] [--autogain on|off] (default off; offline on is global two-pass)
//              [--ceiling-db -1.0] [--block 512]
//              [--transient on|off]       (default on = pre-echo protection; off = v2 behaviour)
//              [--shared-rotation on|off] (default on = production phase model;
//                                          off = legacy per-channel integrator,
//                                          for A/B comparison only)
//
// No resampling is performed: out sample rate == in sample rate, always.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "dsp/gain_control.h"
#include "dsp/pitch_engine.h"
#include "dsp/fft.h"
#include "dsp/spectral_processor.h"
#include "dsp/phase_processor.h"
#include "dsp/alias_protection.h"
#include "wav_io.h"

namespace {
struct Args {
    std::string in, out;
    double source = 440.0, target = 444.0;
    std::string quality = "high";
    bool autogain = false;
    double ceilingDb = -1.0;
    bool phaselock = true; // default ON (measured best); --phaselock off to compare
    bool sharedRotation = true; // production phase model; --shared-rotation off = legacy
    bool transient = true;      // pre-echo protection; --transient off = v2 behaviour
    double tonalRise = 1.55;    // --tonal-attack-rise X (0 = off: tonal peaks always protected, the previous behaviour)
    // level compensation (see src/dsp/level_control.h); the defaults are the engine's own
    bool levelComp = pps::EngineConfig{}.levelComp;                // --level-comp on|off
    double levelTau = pps::EngineConfig{}.levelCompTauSec;         // --level-tau SEC
    int levelBands = pps::EngineConfig{}.levelCompBandsPerOctave;  // --level-bands PER_OCTAVE
    int levelBandsHigh = pps::EngineConfig{}.levelCompBandsPerOctaveHigh; // --level-bands-high PER_OCTAVE
    double levelSplitHz = pps::EngineConfig{}.levelCompSplitHz;    // --level-split-hz HZ
    double levelLinkHz = pps::EngineConfig{}.levelCompLinkHz;      // --level-link-hz HZ (0 = off)
    double levelMinHz = pps::EngineConfig{}.levelCompMinHz;        // --level-min-hz HZ
    double levelFastTau = pps::EngineConfig{}.levelCompFastTauSec; // --level-fast-tau SEC (0 = off)
    double levelMaxDb = pps::EngineConfig{}.levelCompMaxGainDb;    // --level-max-db DB
    std::string levelDiag;      // --level-diag FILE.json: retention statistics (also works with --level-comp off)
    double crest = -1.0;        // >=0 overrides EngineConfig::crestThreshold (diagnostics)
    int block = 512;
    int depth = 32;
    int fft = 0;
    std::string window = "hann";
    bool countTransients = false;
    // Diagnostic dump: --dump-bins k0,k1 --dump-frames N --dump-out file.csv
    // Writes per-frame analysis (mag + estimated true frequency) for bins
    // [k0..k1] of channel 0. No pitch shifting; for validating estimators.
    int dumpK0 = -1, dumpK1 = -1, dumpFrames = 0;
    std::string dumpOut;
};

bool parse(int argc, char** argv, Args& a) {
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto need = [&](std::string& dst) {
            if (i + 1 >= argc) return false;
            dst = argv[++i];
            return true;
        };
        std::string v;
        if (k == "--in") { if (!need(a.in)) return false; }
        else if (k == "--out") { if (!need(a.out)) return false; }
        else if (k == "--source") { if (!need(v)) return false; a.source = std::stod(v); }
        else if (k == "--target") { if (!need(v)) return false; a.target = std::stod(v); }
        else if (k == "--quality") { if (!need(a.quality)) return false; }
        else if (k == "--autogain") {
            if (!need(v)) return false;
            a.autogain = (v == "on" || v == "1" || v == "true");
        }
        else if (k == "--ceiling-db") { if (!need(v)) return false; a.ceilingDb = std::stod(v); }
        else if (k == "--phaselock") {
            if (!need(v)) return false;
            a.phaselock = (v == "on" || v == "1" || v == "true");
        }
        else if (k == "--shared-rotation") {
            if (!need(v)) return false;
            if (v == "on" || v == "1" || v == "true") a.sharedRotation = true;
            else if (v == "off" || v == "0" || v == "false") a.sharedRotation = false;
            else return false;
        }
        else if (k == "--transient") {
            if (!need(v)) return false;
            if (v == "on" || v == "1" || v == "true") a.transient = true;
            else if (v == "off" || v == "0" || v == "false") a.transient = false;
            else return false;
        }
        else if (k == "--tonal-attack-rise") { if (!need(v)) return false; a.tonalRise = std::stod(v); }
        else if (k == "--level-comp") {
            if (!need(v)) return false;
            if (v == "on" || v == "1" || v == "true") a.levelComp = true;
            else if (v == "off" || v == "0" || v == "false") a.levelComp = false;
            else return false;
        }
        else if (k == "--level-bands-high") { if (!need(v)) return false; a.levelBandsHigh = std::stoi(v); }
        else if (k == "--level-link-hz") { if (!need(v)) return false; a.levelLinkHz = std::stod(v); }
        else if (k == "--level-split-hz") { if (!need(v)) return false; a.levelSplitHz = std::stod(v); }
        else if (k == "--level-tau") { if (!need(v)) return false; a.levelTau = std::stod(v); }
        else if (k == "--level-min-hz") { if (!need(v)) return false; a.levelMinHz = std::stod(v); }
        else if (k == "--level-fast-tau") { if (!need(v)) return false; a.levelFastTau = std::stod(v); }
        else if (k == "--level-bands") { if (!need(v)) return false; a.levelBands = std::stoi(v); }
        else if (k == "--level-max-db") { if (!need(v)) return false; a.levelMaxDb = std::stod(v); }
        else if (k == "--level-diag") { if (!need(a.levelDiag)) return false; }
        else if (k == "--crest") { if (!need(v)) return false; a.crest = std::stod(v); }
        else if (k == "--block") { if (!need(v)) return false; a.block = std::stoi(v); }
        else if (k == "--depth") { if (!need(v)) return false; a.depth = std::stoi(v); }
        else if (k == "--fft") { if (!need(v)) return false; a.fft = std::stoi(v); }
        else if (k == "--window") { if (!need(a.window)) return false; }
        else if (k == "--count-transients") { a.countTransients = true; }
        else if (k == "--dump-bins") {
            if (!need(v)) return false;
            const std::size_t c = v.find(',');
            if (c == std::string::npos) return false;
            a.dumpK0 = std::stoi(v.substr(0, c));
            a.dumpK1 = std::stoi(v.substr(c + 1));
        }
        else if (k == "--dump-frames") { if (!need(v)) return false; a.dumpFrames = std::stoi(v); }
        else if (k == "--dump-out") { if (!need(a.dumpOut)) return false; }
        else return false;
    }
    const bool dumpMode = a.dumpFrames > 0 && !a.dumpOut.empty() && a.dumpK0 >= 0;
    if (dumpMode) return !a.in.empty() && a.dumpK1 >= a.dumpK0;
    return !a.in.empty() && !a.out.empty() && a.source > 0.0 && a.target > 0.0 &&
           a.block > 0 && (a.depth == 16 || a.depth == 24 || a.depth == 32);
}
} // namespace

int main(int argc, char** argv) {
    Args a;
    if (!parse(argc, argv, a)) {
        std::fprintf(stderr,
                     "usage: pps_render --in in.wav --out out.wav --source X --target Y "
                     "[--quality high|efficient] [--autogain on|off] (default off; offline on is global two-pass) [--ceiling-db DB] "
                     "[--block N] [--depth 16|24|32] [--fft N] [--window hann|bh] "
                     "[--phaselock on|off] [--shared-rotation on|off] [--transient on|off]\n"
                     "   or: pps_render --in in.wav --dump-bins k0,k1 --dump-frames N "
                     "--dump-out d.csv (analysis diagnostic)\n");
        return 2;
    }
    pps::wav::AudioFile af;
    std::string err;
    if (!pps::wav::read(a.in, af, err)) {
        std::fprintf(stderr, "read failed: %s\n", err.c_str());
        return 1;
    }
    if (a.dumpFrames > 0 && a.dumpK0 >= 0) {
        // --- Diagnostic: dump analysis magnitudes + true frequencies -------
        const std::size_t N =
            a.fft > 0 ? static_cast<std::size_t>(a.fft)
                      : pps::suggestedFftSize(af.sampleRate, pps::QualityMode::HighPrecision);
        const int H = static_cast<int>(N / 4);
        const std::size_t nb = N / 2 + 1;
        std::vector<double> win;
        pps::makeWindow(
            win, N,
            (a.window == "bh" || a.window == "blackmanharris")
                ? pps::WindowType::BlackmanHarris
                : pps::WindowType::Hann);
        pps::PhaseState st;
        st.resize(nb);
        std::vector<std::complex<double>> spec(nb), work;
        std::vector<double> frame(N), wframe(N), mag(nb), pha(nb), tru(nb),
                            magS(nb), phaS(nb), prevSyn(nb, 0.0), scratch(nb, 1.0), scratchB(nb, 0.0);
        pps::PhaseState pst;
        pst.resize(nb);
        // Source/target only affect factor for the synthesis replication.
        const double dumpFactor = 444.0 / 440.0;
        std::vector<double> dguard;
        pps::computeAliasGuard(dguard, N, dumpFactor);
        FILE* f = std::fopen(a.dumpOut.c_str(), "w");
        if (!f) { std::fprintf(stderr, "cannot open dump output\n"); return 1; }
        std::fprintf(f, "frame,bin,mag,trueHz,synHz,anaPha,synPha\n");
        const std::size_t n = af.channels[0].size();
        int dumped = 0;
        for (std::size_t off = 0; off + N <= n && dumped < a.dumpFrames; off += H, ++dumped) {
            for (std::size_t i = 0; i < N; ++i) frame[i] = af.channels[0][off + i];
            for (std::size_t i = 0; i < N; ++i) wframe[i] = frame[i] * win[i];
            pps::rfft(wframe.data(), spec.data(), N, work);
            for (std::size_t k = 0; k < nb; ++k) {
                mag[k] = std::abs(spec[k]);
                pha[k] = std::arg(spec[k]);
            }
            if (!st.initialized) {
                for (std::size_t k = 0; k < nb; ++k)
                    tru[k] = pps::kTwoPi * static_cast<double>(k) / static_cast<double>(N);
                st.initialized = true;
            } else {
                pps::estimateTrueFrequencies(pha.data(), st.prevAnalysis.data(), tru.data(),
                                             nb, N, H);
            }
            for (int k = a.dumpK0; k <= a.dumpK1 && k >= 0; ++k)
                std::fprintf(f, "%d,%d,%.6f,%.4f,%.4f,%.4f,%.4f\n", dumped, k, mag[k],
                             tru[k] * af.sampleRate / pps::kTwoPi, 0.0,
                             pha[static_cast<std::size_t>(k)], 0.0);
            // Replicate synthesis to record the actually applied advance rate.
            pps::propagateFrame(mag.data(), pha.data(), tru.data(), magS.data(),
                                phaS.data(), dguard.data(), nb, N, dumpFactor, H,
                                false, pst, true, scratch, scratchB);
            pst.initialized = true;
            if (dumped > 0) {
                for (int k = a.dumpK0; k <= a.dumpK1 && k >= 0; ++k) {
                    const double adv = (phaS[k] - prevSyn[k]) /
                                       static_cast<double>(H) * af.sampleRate /
                                       pps::kTwoPi;
                    std::fprintf(f, "%d,syn%d,%.6f,%.4f,%.4f,%.4f,%.4f\n", dumped, k, magS[k],
                                 0.0, adv, 0.0, phaS[k]);
                }
            }
            for (std::size_t k = 0; k < nb; ++k) prevSyn[k] = phaS[k];
            st.prevAnalysis = pha;
            st.prevMag = mag;
        }
        std::fclose(f);
        std::printf("dumped %d frames to %s\n", dumped, a.dumpOut.c_str());
        return 0;
    }
    pps::EngineConfig cfg;
    cfg.sampleRate = af.sampleRate;
    cfg.numChannels = af.numChannels;
    cfg.factor = a.target / a.source;
    cfg.maxBlockSize = static_cast<std::size_t>(a.block);
    cfg.quality = (a.quality == "efficient") ? pps::QualityMode::Efficient
                                            : pps::QualityMode::HighPrecision;
    cfg.phaseLock = a.phaselock;
    cfg.sharedRotation = a.sharedRotation;
    cfg.transientAnchor = a.transient;
    cfg.tonalAttackRise = a.tonalRise;
    cfg.levelComp = a.levelComp;
    cfg.levelCompTauSec = a.levelTau;
    cfg.levelCompBandsPerOctave = a.levelBands;
    cfg.levelCompFastTauSec = a.levelFastTau;
    cfg.levelCompMinHz = a.levelMinHz;
    cfg.levelCompMaxGainDb = a.levelMaxDb;
    cfg.levelCompBandsPerOctaveHigh = a.levelBandsHigh;
    cfg.levelCompSplitHz = a.levelSplitHz;
    cfg.levelCompLinkHz = a.levelLinkHz;
    cfg.levelMeasure = !a.levelDiag.empty();
    if (a.crest >= 0.0) cfg.crestThreshold = a.crest;
    cfg.fftSizeOverride = a.fft > 0 ? static_cast<std::size_t>(a.fft) : 0;
    cfg.window = (a.window == "bh" || a.window == "blackmanharris")
                     ? pps::WindowType::BlackmanHarris
                     : pps::WindowType::Hann;
    pps::PitchEngine eng;
    if (!eng.configure(cfg)) {
        std::fprintf(stderr, "engine configure failed\n");
        return 1;
    }
    // Offline correctness: pre-roll P zeros + post-roll P zeros, then trim.
    const std::size_t n = af.channels[0].size();
    const std::size_t P = eng.latencySamples();
    const std::size_t L = eng.latencySamples();

    auto renderOnce = [&](pps::PitchEngine& engine, std::vector<std::vector<double>>& dst,
                          bool applyGain, double gainValue) {
        const std::size_t nExt = n + 2 * P;
        dst.assign(static_cast<std::size_t>(af.numChannels), std::vector<double>(nExt, 0.0));
        for (int c = 0; c < af.numChannels; ++c)
            for (std::size_t i = 0; i < n; ++i)
                dst[static_cast<std::size_t>(c)][P + i] = af.channels[c][i];

        std::vector<const double*> ip(static_cast<std::size_t>(af.numChannels));
        std::vector<double*> op(static_cast<std::size_t>(af.numChannels));
        for (std::size_t off = 0; off < nExt; off += static_cast<std::size_t>(a.block)) {
            const int m = static_cast<int>(std::min<std::size_t>(a.block, nExt - off));
            for (int c = 0; c < af.numChannels; ++c) {
                ip[static_cast<std::size_t>(c)] = dst[static_cast<std::size_t>(c)].data() + off;
                op[static_cast<std::size_t>(c)] = dst[static_cast<std::size_t>(c)].data() + off;
            }
            engine.process(ip.data(), op.data(), m);
            if (applyGain) {
                for (int c = 0; c < af.numChannels; ++c)
                    for (int i = 0; i < m; ++i)
                        op[static_cast<std::size_t>(c)][i] *= gainValue;
            }
        }
    };

    std::vector<std::vector<double>> rendered;
    double appliedGain = 1.0;

    if (a.autogain) {
        // True offline global gain: render once, measure the global peak, then
        // rerender from a fresh engine and apply one fixed scalar. This avoids
        // the causal gain pumping of the realtime plugin path.
        pps::PitchEngine measureEngine;
        if (!measureEngine.configure(cfg)) {
            std::fprintf(stderr, "measure engine configure failed\n");
            return 1;
        }
        renderOnce(measureEngine, rendered, false, 1.0);
        double peak = 0.0;
        for (const auto& ch : rendered)
            for (double v : ch) peak = std::max(peak, std::fabs(v));
        const double ceiling = pps::GainProtection::dbToLinear(a.ceilingDb);
        appliedGain = (peak > ceiling && peak > 0.0) ? ceiling / peak : 1.0;
        rendered.clear();

        pps::PitchEngine finalEngine;
        if (!finalEngine.configure(cfg)) {
            std::fprintf(stderr, "final engine configure failed\n");
            return 1;
        }
        renderOnce(finalEngine, rendered, true, appliedGain);
        eng = std::move(finalEngine);
    } else {
        renderOnce(eng, rendered, false, 1.0);
    }

    const std::size_t T = L + P;
    for (int c = 0; c < af.numChannels; ++c)
        for (std::size_t i = 0; i < n; ++i)
            af.channels[c][i] = rendered[static_cast<std::size_t>(c)][T + i];
    {   // The WAV writer clamps to +-1.0, so report the true (unclamped) peak here.
        double pk[2] = {0.0, 0.0};
        std::size_t over = 0;
        for (int c = 0; c < af.numChannels; ++c)
            for (std::size_t i = 0; i < n; ++i) {
                const double v = std::fabs(af.channels[c][i]);
                if (c < 2) pk[c] = std::max(pk[c], v);
                if (v > 1.0) ++over;
            }
        std::printf("raw peak (before the WAV clamp): L %.5f (%+.3f dBFS)  R %.5f (%+.3f dBFS), samples > 1.0: %zu\n",
                    pk[0], 20.0 * std::log10(pk[0] + 1e-30), pk[1], 20.0 * std::log10(pk[1] + 1e-30), over);
    }
    if (!pps::wav::write(a.out, af, a.depth, err)) {
        std::fprintf(stderr, "write failed: %s\n", err.c_str());
        return 1;
    }
    std::printf("rendered %.6f Hz -> %.6f Hz (factor %.9f) @ %.0f Hz, %d ch, %zu frames, "
                "latency %zu, peak %.4f, gain %.4f\n",
                a.source, a.target, cfg.factor, af.sampleRate, af.numChannels, n,
                eng.latencySamples(), 0.0, appliedGain);
    if (!a.levelDiag.empty()) {
        FILE* jf = std::fopen(a.levelDiag.c_str(), "w");
        if (!jf) { std::fprintf(stderr, "cannot write %s\n", a.levelDiag.c_str()); return 1; }
        const auto& lv = eng.levelControl();
        const double binHz = af.sampleRate / static_cast<double>(eng.fftSize());
        std::fprintf(jf, "{\"fft\": %zu, \"hop\": %d, \"olaGain\": %.17g, \"sampleRate\": %.0f, \"centreBins\": [", eng.fftSize(), eng.hopSize(), eng.olaGain(), af.sampleRate);
        for (std::size_t b = 0; b < lv.numBands(); ++b) std::fprintf(jf, "%s%.1f", b ? "," : "", lv.bandCentreBin(b));
        std::fprintf(jf, "], \"binHz\": %.17g, \"channels\": [", binHz);
        auto arr = [&](const char* name, const std::vector<double>& v) {
            std::fprintf(jf, "\"%s\": [", name);
            for (std::size_t i = 0; i < v.size(); ++i) std::fprintf(jf, "%s%.17g", i ? "," : "", v[i]);
            std::fprintf(jf, "]");
        };
        for (int c = 0; c < af.numChannels; ++c) {
            const auto& t = lv.totals(c);
            std::fprintf(jf, "%s{\"frames\": %lld, \"inEnergy\": %.17g, \"sPre\": %.17g, \"sPost\": %.17g, \"dE\": %.17g, \"ea\": %.17g, \"cross\": %.17g, \"dETime\": %.17g, \"maxRelErr\": %.17g, \"ea0\": %.17g, \"cross0\": %.17g, \"tgtIn\": %.17g, \"shadowFreq\": %.17g, \"maxRelErrShadow\": %.17g, ",
                         c ? "," : "", t.frames, t.inEnergy, t.sPre, t.sPost, t.dE, t.ea, t.cross, t.dETime, t.maxRelErr, t.ea0, t.cross0, t.tgtIn, t.shadowFreq, t.maxRelErrShadow);
            arr("bandDE", t.bandDE); std::fprintf(jf, ", "); arr("bandTarget", t.bandTarget); std::fprintf(jf, ", ");
            arr("bandPre", t.bandPre); std::fprintf(jf, ", "); arr("bandIn", t.bandIn); std::fprintf(jf, ", "); arr("bandTgtIn", t.bandTgtIn); std::fprintf(jf, ", ");
            std::vector<double> gdb; for (std::size_t b = 0; b < lv.numBands(); ++b) gdb.push_back(lv.bandGainDb(c, b));
            arr("finalGainDb", gdb); std::fprintf(jf, "}");
        }
        std::fprintf(jf, "]}\n");
        std::fclose(jf);
    }
    if (a.countTransients)
        std::fprintf(stderr, "attack bins flagged: %lld / %lld (%.2f%%)\n", eng.dbgAttackBins(), eng.dbgAttackTotal(),
                     100.0 * eng.dbgAttackBins() / (eng.dbgAttackTotal() ? eng.dbgAttackTotal() : 1));
    if (a.countTransients)
        std::fprintf(stderr,
                     "frames with anchored bins: %lld / %lld (%.1f%%); "
                     "anchored bins: %lld / %lld (%.2f%%)\n",
                     eng.dbgTransient(), eng.dbgFrames(),
                     100.0 * eng.dbgTransient() / (eng.dbgFrames() ? eng.dbgFrames() : 1),
                     eng.dbgAnchoredBins(), eng.dbgTotalBins(),
                     100.0 * eng.dbgAnchoredBins() / (eng.dbgTotalBins() ? eng.dbgTotalBins() : 1));
    return 0;
}
