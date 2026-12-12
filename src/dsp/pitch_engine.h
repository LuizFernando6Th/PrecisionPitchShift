// PrecisionPitchShift — streaming phase-vocoder pitch-shift engine.
//
// Design contract (see README § Limitações):
//   f_out = f_in * factor,  factor = Y/X          (global spectral scaling)
//   Fs_processing = Fs_host                        (no internal resampling;
//                                                   host-sized blocks only)
//   duration preserved (synthesis hop == analysis hop)
//   band limit = Nyquist = Fs/2                    (no fixed 20 kHz filter)
//   content above Nyquist after scaling is discarded with a smooth guard,
//   never folded back (alias_protection).
//   all internal processing in float64 (double).
//   stereo: identical mapping/window/hop on every channel, shared transient
//   decisions — no inter-channel delay, no panorama change.
//
// Quality modes:
//   HighPrecision : FFT sized for ~10 Hz resolution at the host rate
//                   (4096 @44.1/48k, 8192 @88.2/96k, 16384 @176.4/192k),
//                   hop = N/4.
//   Efficient     : half the FFT size (lower CPU/latency, more smear).
//
// Latency = fftSize samples (reported to the host via getLatencySamples).
#pragma once

#include <complex>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "gain_control.h"
#include "ring_buffer.h"
#include "phase_processor.h"
#include "spectral_processor.h"
#include "level_control.h"

namespace pps {

enum class QualityMode { HighPrecision = 0, Efficient = 1 };

struct EngineConfig {
    double sampleRate = 48000.0;
    int numChannels = 2;
    double factor = 1.0; // Y / X
    QualityMode quality = QualityMode::HighPrecision;
    double crestThreshold = 10.0; // time-domain crest: globally impulsive
                                  // frames anchor every bin (isolated clicks)
    bool phaseLock = true; // peak-rate lock (see phase_processor.h)
    std::size_t fftSizeOverride = 0;  // 0 = automatic per sample rate
    WindowType window = WindowType::Hann;
    std::size_t maxBlockSize = 8192; // host/CLI block ceiling; used for preallocation
    // Phase model (MUST stay the last member: EngineConfig is aggregate-
    // initialised positionally as {sampleRate, numChannels, factor, quality}).
    //   true  (default, what the plugin uses): output phase = reinterpolated
    //         ANALYSIS phase of each channel + ONE rotation R[k] shared by all
    //         channels, advanced at (factor-1)*omega. Preserves level and
    //         inter-channel phase/level relations.
    //   false: legacy path — every channel integrates its own estimated
    //         frequencies (factor*omega) with no feedback from the analysis
    //         phase. Kept ONLY for A/B comparison in tests and pps_render
    //         (--shared-rotation off); never selected by environment
    //         variables or by preprocessor switches.
    bool sharedRotation = true;
    // Pre-echo protection (shared-rotation path only; MUST stay after sharedRotation).
    // true (default): bins above 1.5 kHz whose smoothed energy rises sharply above the
    // floor of the last few frames (an attack) bypass the frequency remapping and the
    // accumulated rotation (identity), so the attack keeps its original timing instead of
    // being spread by the rotation; impulsive frames (clicks) keep their energy.
    // false = v2 behaviour, bit-identical (kept for A/B comparison in tests and
    // pps_render --transient off).
    bool transientAnchor = true;
    double tonalAttackRise = 1.55; // see SharedRotation::tonalAttackRise (0 = off). Chosen from measurements, see CHANGES.md
    // Level compensation (shared-rotation path only; MUST stay after tonalAttackRise). See level_control.h.
    // false = previous behaviour, bit-identical. OFF by default for now: see "Limitações" in CHANGES.md
    // (stable tones and isolated clicks are not robust yet). The parameters are the measured ones.
    bool levelComp = false;
    double levelCompTauSec = 2.0;
    int levelCompBandsPerOctave = 1;
    double levelCompMinHz = 200.0;  // lower edge of the first band above DC; everything below is one band
    double levelCompMaxGainDb = 6.0;
    double levelCompFastTauSec = 0.15; // 0 = no fast broadband stage
    bool levelCompRefInput = true; // gain target = energy of the ideal shifted signal (input) instead of the synthesis spectrum
    bool levelMeasure = false; // collect the retention statistics (pps_render --level-diag) even without the gain
};

std::size_t suggestedFftSize(double sampleRate, QualityMode q);

class PitchEngine {
public:
    PitchEngine();
    bool configure(const EngineConfig& cfg);
    void reset();
    void setFactor(double factor); // Y/X, > 0

    std::size_t latencySamples() const { return fftSize_; }
    std::size_t fftSize() const { return fftSize_; }
    std::size_t maxBlockSize() const { return maxBlockSize_; }
    int hopSize() const { return hop_; }
    double olaGain() const { return olaGain_; }
    double sampleRate() const { return sampleRate_; }
    int numChannels() const { return numChannels_; }
    double factor() const { return factor_; }

    // Streaming block processing. In/out are non-interleaved float64 arrays
    // sized [numChannels][numSamples]. Sample rate must equal the configured
    // host rate (the engine never resamples).
    void process(const double* const* in, double** out, int numSamples);

    long long dbgFrames() const { return dbgFrames_; }
    long long dbgTransient() const { return dbgTransient_; }
    long long dbgAnchoredBins() const { return dbgAnchoredBins_; }
    long long dbgAttackBins() const { return dbgAttackBins_; }
    long long dbgAttackTotal() const { return dbgAttackTotal_; }
    long long dbgTotalBins() const { return dbgTotalBins_; }

private:
    struct Channel {
        RingBuffer inFifo;            // pending input samples
        RingBuffer outFifo;           // ready output samples
        std::vector<double> ola;      // overlap-add accumulator (fftSize)
        PhaseState phase;
        // Per-frame scratch:
        std::vector<double> frame, windowed, synthFrame;
        std::vector<std::complex<double>> specA, specS;
        std::vector<double> magA, phaA, trueF, magS, phaS;
        std::vector<double> scratch;  // cos table for Dirichlet mapping
        std::vector<double> scratch2; // sin table for Dirichlet mapping
        std::vector<std::complex<double>> work;
    };

    void processBlock(const double* const* in, double** out, int numSamples);

    EngineConfig cfg_{};
    double sampleRate_ = 48000.0;
    int numChannels_ = 0;
    double factor_ = 1.0;
    std::size_t maxBlockSize_ = 8192;
    std::size_t fftSize_ = 0;
    int hop_ = 0;
    double olaGain_ = 1.0;
    std::vector<double> window_;
    std::vector<double> guard_;
    std::vector<Channel> channels_;
    SharedRotation shared_;
    LevelControl level_;
    std::vector<double> magRef_, trueRef_, outMagRef_;
    bool rotMode_ = false;
    long long consumed_ = 0; // total input samples appended (all channels alike)
    long long drained_ = 0;  // total output samples released
    // Diagnostics (CLI --count-transients): frames processed, frames with
    // any anchored bin, and total anchored bins (vs total bins processed).
    // Attack detector (all scratch allocated in configure(), never in processBlock).
    void detectAttackBins(std::size_t nb);
    static constexpr int kFluxL = 5;      // frames in the floor memory
    static constexpr int kFluxHalf = 24;  // smoothing half-width (bins)
    std::vector<std::uint8_t> forceMask_; // per OUTPUT bin: 1 = attack
    std::vector<double> fluxPs_, fluxRing_, fluxFloor_, fluxCum_;
    int fluxCount_ = 0, fluxPos_ = 0;
    long long dbgAttackBins_ = 0, dbgAttackTotal_ = 0;
    long long dbgFrames_ = 0;
    long long dbgTransient_ = 0;
    long long dbgAnchoredBins_ = 0;
    long long dbgTotalBins_ = 0;
    long long dbgGuideSwitches_ = 0;
    long long dbgGuideAssignments_ = 0;
public:
    long long dbgGuideSwitches() const { return dbgGuideSwitches_; }
    const LevelControl& levelControl() const { return level_; }
    long long dbgGuideAssignments() const { return dbgGuideAssignments_; }
private:
};

} // namespace pps
