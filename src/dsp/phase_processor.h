// PrecisionPitchShift — phase propagation for the phase-vocoder shifter.
//
// For each output bin k we track a synthesis phase advanced every hop by
//   synth[k] += trueFreqMapped[k] * hop,
// where trueFreqMapped is the instantaneous (unwrapped, interpolated)
// analysis frequency scaled by `factor`. Vertical coherence is improved by
// anchoring each new frame's non-peak bins to interpolated analysis phases
// during detected transients (attack preservation), and by letting strong
// spectral peaks dominate neighbouring bins (lightweight identity phase
// locking) — without any cross-channel divergence: L/R share the same
// mapping and transient decisions (see pitch_engine).
#pragma once

#include <complex>
#include <cstddef>
#include <cstdint>
#include <vector>
#include <algorithm>

namespace pps {

constexpr double kTwoPi = 6.28318530717958647692;

// Wrap phase difference to [-pi, pi].
inline double wrapPi(double x) {
    while (x > 3.14159265358979323846) x -= kTwoPi;
    while (x < -3.14159265358979323846) x += kTwoPi;
    return x;
}

// Per-channel phase state for one STFT stream.
struct PhaseState {
    std::vector<double> prevAnalysis; // N/2+1
    std::vector<double> synthesis;    // N/2+1
    std::vector<double> prevMag;      // N/2+1 (per-bin attack decisions)
    std::vector<int> guidePeak;       // tracked analysis-peak bin per output bin
    std::vector<double> prevRate;     // previous synthesis angular rate (rad/sample)
    std::vector<char> prevRateValid;  // true once a previous rate exists
    std::vector<char> anchored;       // scratch: attack-anchored output bins
    std::vector<std::size_t> peaks;   // scratch: current-frame analysis peaks
    std::vector<int> pkLeft, pkRight; // scratch: nearest-peak lookup (see buildPeakLookup)
    bool initialized = false;
    std::size_t anchoredBins = 0; // bins anchored in the last propagate call
    std::size_t guideSwitches = 0; // guide changes in the last frame
    std::size_t peakCount = 0; // number of valid entries in peaks[]

    void resize(std::size_t numBins) {
        prevAnalysis.assign(numBins, 0.0);
        synthesis.assign(numBins, 0.0);
        prevMag.assign(numBins, 0.0);
        guidePeak.assign(numBins, -1);
        prevRate.assign(numBins, 0.0);
        prevRateValid.assign(numBins, 0);
        anchored.assign(numBins, 0);
        peaks.assign((numBins + 1) / 2, 0);
        pkLeft.assign(numBins, -1); pkRight.assign(numBins, -1);
        initialized = false;
        anchoredBins = 0;
        guideSwitches = 0;
        peakCount = 0;
    }

    void reset() {
        std::fill(prevAnalysis.begin(), prevAnalysis.end(), 0.0);
        std::fill(synthesis.begin(), synthesis.end(), 0.0);
        std::fill(prevMag.begin(), prevMag.end(), 0.0);
        std::fill(guidePeak.begin(), guidePeak.end(), -1);
        std::fill(prevRate.begin(), prevRate.end(), 0.0);
        std::fill(prevRateValid.begin(), prevRateValid.end(), 0);
        std::fill(anchored.begin(), anchored.end(), 0);
        peakCount = 0;
        initialized = false;
        anchoredBins = 0;
        guideSwitches = 0;
    }
};

// Spectral-mapping taps per side (Lanczos-8 Dirichlet kernel).
constexpr int kSpectralTaps = 8;

// Per-bin attack anchoring: anchor bin k only when it carries significant
// NEW energy — magnitude above an absolute floor (relative to frame peak)
// AND grown by kAttackRatio vs the previous frame — or when the frame is
// globally impulsive (crestFire). Sustained partials (stable mags) keep
// propagating even through drum hits: re-anchoring them all on every hit
// kicks their phases several times per second (audible chorus/phaser on
// guitar and voice with dense mixes — measured). Noise-floor bins (tiny
// magnitudes fluctuating wildly in ratio) are excluded by the floor.
constexpr double kAttackRatio = 2.5;
constexpr double kAbsFloorRel = 1e-4; // -80 dB relative to frame peak

// Advances synthesis phases for one frame.
//   anaMag/anaPhase : analysis spectrum (N/2+1)
//   trueFreq        : instantaneous frequency per analysis bin (rad/sample)
//   outMag/outPhase : synthesis spectrum to fill (N/2+1)
//   guard           : input-side alias guard (N/2+1)
//   fftSize         : STFT size (for the Dirichlet phase twist)
//   factor          : pitch factor Y/X
//   hop             : hop size in samples
//   crestFire       : whole frame is impulsive: anchor all bins (attacks win
//                     over sustain; masked content underneath is inaudible)
//   state           : persistent per-channel state (updated in place;
//                     prevMag drives per-bin attack decisions)
//   phaseLock       : peak-rate locking: each output bin advances at the
//                     instantaneous rate of the nearest ANALYSIS peak instead
//                     of its own interpolated rate (fixes wrapped skirt rates)
//   cosT/sinT       : scratch buffers (N/2+1), resized as needed
//
// Spectral mapping uses a finite windowed-sinc/Lanczos-8 interpolation with
// a causal phase twist. It is a practical bandlimited approximation, not a
// mathematically infinite-support exact Dirichlet reconstruction. Linear magnitude/phase interpolation is WRONG here: the spectrum
// oscillates (pi alternation between adjacent bins) faster than the bin
// spacing, so blending across bins synthesises meaningless mid-values and
// collapses partials by up to -14 dB at unlucky alignments (measured).
void propagateFrame(const double* anaMag, const double* anaPhase,
                    const double* trueFreq, double* outMag, double* outPhase,
                    const double* guard, std::size_t numBins, std::size_t fftSize,
                    double factor, int hop, bool crestFire, PhaseState& state,
                    bool phaseLock, std::vector<double>& cosT,
                    std::vector<double>& sinT);


// ===== Shared-rotation phase model (default engine path) ==================
// out_phase[c][k] = analysis_phase_interp[c][k] + rot[k]   (rot shared by all channels)
//
// Why: the legacy model (propagateFrame above) makes the output phase the
// integral of estimated frequencies, with no feedback from the analysis phase
// and independently per channel. Any estimation error accumulates, partials
// lose level through incoherent overlap-add, and L/R phase relations drift.
// Here every channel keeps its OWN reinterpolated analysis phase (so
// inter-channel phase/level relations are inherited exactly) and only the
// small residual rotation (factor-1)*omega*hop is integrated, once, for all
// channels. Bins are re-anchored (rot = 0) on new energy / impulsive frames.
struct SharedRotation {
    std::vector<double> rot, rotNew;
    std::vector<double> rate, rateNew;
    std::vector<char> rateValid, rateValidNew;
    std::vector<int> guide;
    std::vector<double> prevMagRef;
    std::vector<char> anchored;
    // Transient-aware path (see updateSharedRotation): bins inside the core of a prominent
    // stationary partial (never force-anchored) and, per bin, the frames since its aligned
    // run started (+1; 0 = not in a run).
    std::vector<char> tonal;
    std::vector<unsigned char> runPrev, runNew;
    bool transientAware = false;
    double tonalAttackRise = 1.55; // a tonal peak that rose by more than this factor vs the previous frame (+-1 bin) is an ATTACK, not a stationary
                                       // partial, and is no longer protected from forced attack anchoring. 0 = off (peaks always protected: previous behaviour)
    std::vector<std::size_t> peaks;
    std::vector<int> pkLeft, pkRight; // scratch: nearest-peak lookup (see buildPeakLookup)
    std::size_t peakCount = 0;
    std::size_t anchoredBins = 0;
    std::size_t guideSwitches = 0; // guide changes in the last frame (diagnostic)
    bool initialized = false;
    void resize(std::size_t nb) {
        rot.assign(nb, 0.0); rotNew.assign(nb, 0.0);
        rate.assign(nb, 0.0); rateNew.assign(nb, 0.0);
        rateValid.assign(nb, 0); rateValidNew.assign(nb, 0);
        guide.assign(nb, -1); prevMagRef.assign(nb, 0.0);
        anchored.assign(nb, 0); tonal.assign(nb, 0); runPrev.assign(nb, 0); runNew.assign(nb, 0);
        peaks.assign((nb + 1) / 2, 0);
        pkLeft.assign(nb, -1); pkRight.assign(nb, -1);
        peakCount = 0; anchoredBins = 0; guideSwitches = 0; initialized = false;
    }
    void reset() { resize(rot.size()); }
};
void mapSpectrum(const double* anaMag, const double* anaPhase, const double* guard,
                 std::size_t numBins, std::size_t fftSize, double factor,
                 double* outMag, double* outPhase,
                 std::vector<double>& cosT, std::vector<double>& sinT);
// phaseLock: same meaning as EngineConfig::phaseLock. true = non-anchored bins
// follow the rate/rotation of the nearest tracked analysis peak; false = each
// bin integrates its own estimated rate (no peak guide).
//
// forceAnchor (nullable, per OUTPUT bin) + st.transientAware: pre-echo protection.
// The rotation R[k] accumulates a delay of (f-1)*T that differs between regions, which
// spreads a broadband attack in time (pre-echo). Bins flagged as attack are therefore
// anchored every frame (R = 0) unless they belong to a prominent stationary partial, and
// the ENGINE outputs the analysis spectrum itself for them (identity, no frequency
// remapping: Bonada's "stretch factor 1 during the attack"). For f close to 1 the
// remapping displacement of an attack is at most (f-1)*N/2 samples, so nothing audible
// is lost, while every frame that contains the attack reconstructs it exactly.
// Impulsive frames (crestFire) keep the old treatment, with one improvement: consecutive
// impulsive frames share the time reference of the frame that anchored them (R advances
// linearly in frequency, a pure delay of (f-1)*H per frame) so that the 3-4 overlapping
// copies of a click add coherently (without it a click loses ~3 dB of energy); after
// kMaxRun frames a new reference is taken, which bounds the displacement.
// With st.transientAware == false the function behaves exactly as before.
void updateSharedRotation(const double* magRef, const double* trueRef,
                          const double* outMagRef, std::size_t numBins,
                          double factor, int hop, bool crestFire, bool phaseLock,
                          const std::uint8_t* forceAnchor, SharedRotation& st);

} // namespace pps
