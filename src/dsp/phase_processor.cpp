// PrecisionPitchShift — phase propagation implementation.
#include "phase_processor.h"

#include <cmath>
#include <cassert>
#include <algorithm>

namespace pps {

// Nearest-peak lookup. peaks[0..count) must be strictly ascending (they are: built by an ascending bin scan).
// left[b] = index of the largest peak <= b, right[b] = index of the smallest peak >= b (-1 if none).
// O(numBins + count) to build, O(1) per query. nearestPeakIdx() returns EXACTLY what the former linear
// scan returned: the first index (lowest bin) among equal minimal distances; ties go to the lower peak.
static inline void buildPeakLookup(const std::size_t* peaks, std::size_t count, std::size_t numBins,
                                   std::vector<int>& left, std::vector<int>& right) {
    assert(left.size() == numBins && right.size() == numBins);   // sized in resize(): no allocation in the audio path
    int li = -1;
    std::size_t next = 0;
    for (std::size_t b = 0; b < numBins; ++b) {
        while (next < count && peaks[next] <= b) { li = static_cast<int>(next); ++next; }
        left[b] = li;
        right[b] = (li >= 0 && peaks[li] == b) ? li : (next < count ? static_cast<int>(next) : -1);
    }
}

static inline std::size_t nearestPeakIdx(const std::size_t* peaks, std::size_t numBins,
                                         const std::vector<int>& left, const std::vector<int>& right, double x) {
    const std::size_t b = static_cast<std::size_t>(x);                       // floor (x >= 0)
    const std::size_t cb = (static_cast<double>(b) == x) ? b : std::min(b + 1, numBins - 1);
    const int L = left[b], R = right[cb];
    if (L < 0) return static_cast<std::size_t>(R);
    if (R < 0 || R == L) return static_cast<std::size_t>(L);
    const double dL = std::fabs(x - static_cast<double>(peaks[L]));
    const double dR = std::fabs(x - static_cast<double>(peaks[R]));
    return static_cast<std::size_t>(dR < dL ? R : L);                          // tie -> lower peak (as the linear scan)
}

void propagateFrame(const double* anaMag, const double* anaPhase,
                    const double* trueFreq, double* outMag, double* outPhase,
                    const double* guard, std::size_t numBins, std::size_t fftSize,
                    double factor, int hop, bool crestFire, PhaseState& state,
                    bool phaseLock, std::vector<double>& cosT,
                    std::vector<double>& sinT) {
    const double invFactor = 1.0 / factor;
    const double hd = static_cast<double>(hop);
    const double lastBin = static_cast<double>(numBins - 1);
    const bool wasInit = state.initialized;
    // Peak-rate locking defers phase advance to the lock block below (which
    // advances each NON-ANCHORED bin at its peak's rate).
    const bool lockActive = phaseLock && wasInit && numBins >= 3;
    assert(cosT.size() == numBins && sinT.size() == numBins);
    assert(state.anchored.size() == numBins &&
           state.peaks.size() >= (numBins + 1) / 2);
    if (cosT.size() != numBins || sinT.size() != numBins ||
        state.anchored.size() != numBins ||
        state.peaks.size() < (numBins + 1) / 2) {
        return;
    }
    double framePeak = 0.0;
    for (std::size_t k = 0; k < numBins; ++k) {
        cosT[k] = std::cos(anaPhase[k]);
        sinT[k] = std::sin(anaPhase[k]);
        if (anaMag[k] > framePeak) framePeak = anaMag[k];
    }
    const double absFloor = framePeak * kAbsFloorRel;
    constexpr double kPi = 3.14159265358979323846;
    const double twistK = kPi * static_cast<double>(fftSize - 1) /
                          static_cast<double>(fftSize);
    std::fill(state.anchored.begin(), state.anchored.end(), 0);
    state.peakCount = 0;
    state.guideSwitches = 0;
    std::size_t nAnchored = 0;

    for (std::size_t k = 0; k < numBins; ++k) {
        const double j = static_cast<double>(k) * invFactor; // source position
        double m = 0.0, ph = 0.0, tf = 0.0;
        std::size_t j0 = 0, j1 = 0;
        double frac = 0.0;
        const bool inRange = (j <= lastBin);
        if (inRange) {
            j0 = static_cast<std::size_t>(j);
            j1 = j0 + 1;
            if (j1 > numBins - 1) j1 = numBins - 1;
            frac = j - static_cast<double>(j0);
            // Dirichlet (windowed-sinc with causal phase twist) interpolation
            // of the COMPLEX spectrum: exact bandlimited resampling, immune
            // to the pi alternation between adjacent bins.
            double re = 0.0, im = 0.0;
            const long long jc = static_cast<long long>(j + 0.5); // nearest
            for (int dt = -kSpectralTaps; dt < kSpectralTaps; ++dt) {
                const long long jj = jc + dt;
                if (jj < 0 || jj >= static_cast<long long>(numBins)) continue;
                const double d = j - static_cast<double>(jj);
                double wmag;
                if (d > -1e-9 && d < 1e-9) {
                    wmag = 1.0;
                } else {
                    const double a = kPi * d;
                    wmag = (std::sin(a) / a) * (std::sin(a / kSpectralTaps) /
                                                (a / kSpectralTaps));
                }
                const double tw = twistK * d;
                const double ctw = std::cos(tw), stw = std::sin(tw);
                // weight (complex) times guarded analysis bin (complex)
                const std::size_t u = static_cast<std::size_t>(jj);
                const double ar = anaMag[u] * guard[u] * cosT[u];
                const double ai = anaMag[u] * guard[u] * sinT[u];
                const double wr = wmag * ctw, wi = wmag * stw;
                re += ar * wr - ai * wi;
                im += ar * wi + ai * wr;
            }
            m = std::sqrt(re * re + im * im);
            ph = std::atan2(im, re);
            if (!(ph == ph)) { ph = 0.0; m = 0.0; } // both-zero guard
            // Instantaneous rate still via (peak-locked or interpolated)
            // true frequencies; only used when NOT rate-locked.
            const double t0 = trueFreq[j0], t1 = trueFreq[j1];
            tf = (t0 * (1.0 - frac) + t1 * frac) * factor;
        }
        outMag[k] = m;
        // Per-bin selective attack anchoring: anchor only bins carrying
        // significant NEW energy — above the absolute floor and grown vs
        // the previous frame INTERPOLATED at the same source position —
        // or during globally impulsive frames. Sustained partials keep
        // propagating even under drum hits (no phase kicks: no chorus).
        bool anchor = !wasInit || crestFire;
        if (!anchor && wasInit && inRange && m > absFloor &&
            k < state.prevMag.size()) {
            const double pm = state.prevMag[j0] * (1.0 - frac) +
                              state.prevMag[j1] * frac;
            anchor = (pm <= 0.0) || (m > kAttackRatio * pm);
        }
        if (anchor) {
            state.synthesis[k] = ph;
            state.anchored[k] = 1;
            ++nAnchored;
        } else if (!lockActive) {
            // Integrate the instantaneous-frequency trajectory with a
            // trapezoidal step instead of holding the current rate constant
            // for the whole hop. This suppresses hop-rate FM on vibrato while
            // preserving the same phase endpoint for a stationary tone.
            const double stepRate =
                (std::fabs(factor - 1.0) < 1e-12)
                    ? tf
                    : (state.prevRateValid[k]
                           ? 0.5 * (state.prevRate[k] + tf)
                           : tf);
            state.synthesis[k] += stepRate * hd;
        }
        if (!lockActive) {
            state.prevRate[k] = tf;
            state.prevRateValid[k] = 1;
        }
        outPhase[k] = state.synthesis[k];
    }
    state.anchoredBins = nAnchored;

    // Peak-rate locking: the instantaneous-frequency estimator only
    // resolves +-frameRate/2 around each bin centre, so bins in a partial's
    // skirt (>~2 bins from centre) wrap by +-frameRate (e.g. 393.1 instead of
    // 440 Hz at 48 kHz). Every NON-ANCHORED output bin advances at the rate
    // of the nearest ANALYSIS peak (peaks sit at partial centres, where
    // estimates are unambiguous), while magnitudes/anchors come from
    // Dirichlet mapping.
    if (lockActive) {
        // 1) Analysis peaks: local maxima with >=6 dB contrast over the
        // surrounding +-3 bins (rejects sidelobe ripples).
        for (std::size_t k = 1; k + 1 < numBins; ++k) {
            if (!(anaMag[k] >= anaMag[k - 1] && anaMag[k] > anaMag[k + 1])) continue;
            if (anaMag[k] <= 1e-9) continue;
            double vmin = anaMag[k];
            for (int d = 1; d <= 3; ++d) {
                if (k >= static_cast<std::size_t>(d)) vmin = std::min(vmin, anaMag[k - d]);
                if (k + d < numBins) vmin = std::min(vmin, anaMag[k + d]);
            }
            if (anaMag[k] >= 2.0 * vmin &&
                state.peakCount < state.peaks.size())
                state.peaks[state.peakCount++] = k;
        }
        if (state.peakCount > 0) {
            buildPeakLookup(state.peaks.data(), state.peakCount, numBins, state.pkLeft, state.pkRight);
            // 2) Temporally track the nearest current peak instead of making
            // a memoryless nearest-peak decision. A partial with vibrato can
            // move across one or more FFT bins; switching guides merely because
            // the geometric nearest bin changed creates frame-rate phase FM.
            // Hysteresis: retain a tracked peak while it remains within 2 bins
            // of its previous location, within 0.75 bin of the best geometric
            // candidate, and no more than 6 dB weaker.
            constexpr double kTrackMaxBins = 2.0;
            constexpr double kSwitchMarginBins = 0.75;
            constexpr double kKeepMinMagRatio = 0.5;

            for (std::size_t k = 1; k + 1 < numBins; ++k) {
                if (state.anchored[k]) continue;
                const double j = static_cast<double>(k) * invFactor;
                if (j > lastBin) continue;

                std::size_t best = state.peaks[nearestPeakIdx(state.peaks.data(), numBins, state.pkLeft, state.pkRight, j)];
                double bestD = std::fabs(j - static_cast<double>(best));

                std::size_t guide = best;
                const int previous = state.guidePeak[k];
                if (previous >= 0 && previous < static_cast<int>(numBins)) {
                    std::size_t tracked = state.peaks[nearestPeakIdx(state.peaks.data(), numBins, state.pkLeft, state.pkRight,
                                                                     static_cast<double>(previous))];
                    double trackedMove = std::fabs(static_cast<double>(tracked) - static_cast<double>(previous));

                    const double trackedD =
                        std::fabs(j - static_cast<double>(tracked));
                    const double bestMag = anaMag[best];
                    const double trackedMag = anaMag[tracked];
                    const bool sameTrack =
                        trackedMove <= kTrackMaxBins &&
                        trackedD <= bestD + kSwitchMarginBins &&
                        trackedMag >= kKeepMinMagRatio * bestMag;
                    if (sameTrack) guide = tracked;
                }

                if (previous >= 0 && guide != static_cast<std::size_t>(previous))
                    ++state.guideSwitches;
                state.guidePeak[k] = static_cast<int>(guide);
                const double currentRate = trueFreq[guide] * factor;
                const double stepRate =
                    (std::fabs(factor - 1.0) < 1e-12)
                        ? currentRate
                        : (state.prevRateValid[k]
                               ? 0.5 * (state.prevRate[k] + currentRate)
                               : currentRate);
                state.synthesis[k] += stepRate * hd;
                state.prevRate[k] = currentRate;
                state.prevRateValid[k] = 1;
                outPhase[k] = state.synthesis[k];
            }
        } else {
            // No trustworthy analysis peak exists: fall back to the regular
            // rate estimate rather than freezing phase.
            for (std::size_t k = 0; k < numBins; ++k) {
                if (state.anchored[k]) {
                    state.prevRate[k] = (trueFreq[k] * factor);
                    state.prevRateValid[k] = 1;
                    continue;
                }
                const double currentRate = trueFreq[k] * factor;
                const double stepRate = state.prevRateValid[k]
                                            ? 0.5 * (state.prevRate[k] + currentRate)
                                            : currentRate;
                state.synthesis[k] += stepRate * hd;
                state.prevRate[k] = currentRate;
                state.prevRateValid[k] = 1;
                outPhase[k] = state.synthesis[k];
            }
        }
    }
}


// ===== Shared-rotation phase model (default engine path) ==================
// NOTE on the twist sign: with an FFT using the e^{-j} convention, the Dirichlet
// kernel requires the NEGATIVE twist plus an e^{-jk(1-1/f)} recentering. That
// correction was confirmed on synthetic clicks/tone bursts and on the kernel
// itself, but its absolute effect on the content delay of REAL MUSIC did not
// close (envelope-lag on the test track: +36/+44 samples with rotation alone,
// -35/-30 with rotation + corrected twist), so it stays OFF and this path uses
// exactly the same twist as the legacy mapping in propagateFrame. Flip
// kFixTwistSign only after re-validating the full gate battery on music.
// There is intentionally NO environment-variable switch (a plugin has no
// environment to read); tests lock the OFF state.
static constexpr bool kFixTwistSign = false;
void mapSpectrum(const double* anaMag, const double* anaPhase, const double* guard,
                 std::size_t numBins, std::size_t fftSize, double factor,
                 double* outMag, double* outPhase,
                 std::vector<double>& cosT, std::vector<double>& sinT) {
    const double invFactor = 1.0 / factor;
    const double lastBin = static_cast<double>(numBins - 1);
    constexpr double kPi = 3.14159265358979323846;
    const double twistK = kPi * static_cast<double>(fftSize - 1) / static_cast<double>(fftSize);
    for (std::size_t k = 0; k < numBins; ++k) {
        cosT[k] = std::cos(anaPhase[k]); sinT[k] = std::sin(anaPhase[k]);
    }
    for (std::size_t k = 0; k < numBins; ++k) {
        const double j = static_cast<double>(k) * invFactor;
        double m = 0.0, ph = 0.0;
        if (j <= lastBin) {
            double re = 0.0, im = 0.0;
            const long long jc = static_cast<long long>(j + 0.5);
            for (int dt = -kSpectralTaps; dt < kSpectralTaps; ++dt) {
                const long long jj = jc + dt;
                if (jj < 0 || jj >= static_cast<long long>(numBins)) continue;
                const double d = j - static_cast<double>(jj);
                double wmag;
                if (d > -1e-9 && d < 1e-9) wmag = 1.0;
                else {
                    const double a = kPi * d;
                    wmag = (std::sin(a) / a) * (std::sin(a / kSpectralTaps) / (a / kSpectralTaps));
                }
                const double tw = (kFixTwistSign ? -1.0 : 1.0) * twistK * d;
                const double ctw = std::cos(tw), stw = std::sin(tw);
                const std::size_t u = static_cast<std::size_t>(jj);
                const double ar = anaMag[u] * guard[u] * cosT[u];
                const double ai = anaMag[u] * guard[u] * sinT[u];
                const double wr = wmag * ctw, wi = wmag * stw;
                re += ar * wr - ai * wi; im += ar * wi + ai * wr;
            }
            m = std::sqrt(re * re + im * im); ph = std::atan2(im, re);
            if (kFixTwistSign) ph -= kPi * static_cast<double>(k) * (1.0 - invFactor);
            if (!(ph == ph)) { ph = 0.0; m = 0.0; }
        }
        outMag[k] = m; outPhase[k] = ph;
    }
}

void updateSharedRotation(const double* magRef, const double* trueRef,
                          const double* outMagRef, std::size_t numBins,
                          double factor, int hop, bool crestFire, bool phaseLock,
                          const std::uint8_t* forceAnchor, SharedRotation& st) {
    const double invFactor = 1.0 / factor;
    const double hd = static_cast<double>(hop);
    const double lastBin = static_cast<double>(numBins - 1);
    const bool wasInit = st.initialized;
    double framePeak = 0.0;
    for (std::size_t k = 0; k < numBins; ++k) if (outMagRef[k] > framePeak) framePeak = outMagRef[k];
    const double absFloor = framePeak * kAbsFloorRel;
    std::fill(st.anchored.begin(), st.anchored.end(), 0);
    st.anchoredBins = 0;
    st.guideSwitches = 0;
    // 1) analysis peaks (same rule as the original lock block) on the channel-power-sum magnitude.
    // With phaseLock off no peak is searched, so every non-anchored bin falls
    // through to the "own rate" branch below (mirrors propagateFrame's !lockActive).
    st.peakCount = 0;
    for (std::size_t k = 1; phaseLock && k + 1 < numBins; ++k) {
        if (!(magRef[k] >= magRef[k - 1] && magRef[k] > magRef[k + 1])) continue;
        if (magRef[k] <= 1e-9) continue;
        double vmin = magRef[k];
        for (int d = 1; d <= 3; ++d) {
            if (k >= static_cast<std::size_t>(d)) vmin = std::min(vmin, magRef[k - d]);
            if (k + d < numBins) vmin = std::min(vmin, magRef[k + d]);
        }
        if (magRef[k] >= 2.0 * vmin && st.peakCount < st.peaks.size()) st.peaks[st.peakCount++] = k;
    }
    if (st.peakCount > 0) buildPeakLookup(st.peaks.data(), st.peakCount, numBins, st.pkLeft, st.pkRight);
    // Tonal cores: forced (attack) anchoring must not touch bins of a prominent stationary
    // partial, or its phase coherence is destroyed. A peak is tonal when it stands
    // kTonalRatio above the median of its neighbourhood (+-16 bins without the +-3 core);
    // noise maxima reach only ~2x.
    constexpr double kTonalRatio = 4.0;
    constexpr unsigned char kMaxRun = 2;   // aligned runs: impulsive (crestFire) frames only
    const bool aware = st.transientAware && forceAnchor != nullptr;
    if (aware) {
        std::fill(st.tonal.begin(), st.tonal.end(), static_cast<char>(0));
        for (std::size_t q = 0; q < st.peakCount; ++q) {
            const std::size_t pk = st.peaks[q];
            double buf[26];
            int n = 0;
            for (int d = -16; d <= 16; ++d) {
                if (d >= -3 && d <= 3) continue;
                const long long idx = static_cast<long long>(pk) + d;
                if (idx < 0 || idx >= static_cast<long long>(numBins)) continue;
                buf[n++] = magRef[static_cast<std::size_t>(idx)];
            }
            if (n < 8) continue;
            std::nth_element(buf, buf + n / 2, buf + n);
            if (magRef[pk] >= kTonalRatio * buf[n / 2]) {
                if (st.tonalAttackRise > 0.0) {
                    double pm = st.prevMagRef[pk];
                    if (pk > 0) pm = std::max(pm, st.prevMagRef[pk - 1]);
                    if (pk + 1 < numBins) pm = std::max(pm, st.prevMagRef[pk + 1]);
                    if (magRef[pk] > st.tonalAttackRise * pm) continue;   // rising peak = tonal attack: not protected
                }
                const long long kc = static_cast<long long>(static_cast<double>(pk) * factor + 0.5);
                for (long long o = kc - 2; o <= kc + 2; ++o)
                    if (o >= 0 && o < static_cast<long long>(numBins)) st.tonal[static_cast<std::size_t>(o)] = 1;
            }
        }
    }
    constexpr double kTrackMaxBins = 2.0, kSwitchMarginBins = 0.75, kKeepMinMagRatio = 0.5;
    for (std::size_t k = 0; k < numBins; ++k) {
        const double j = static_cast<double>(k) * invFactor;
        const bool inRange = (j <= lastBin);
        bool anchor = !wasInit || (crestFire && !aware);
        bool run = false;
        st.runNew[k] = 0;
        if (aware && !anchor) {
            if (crestFire) {
                // Impulsive frame: aligned run (see the header).
                if (st.runPrev[k] > 0 && st.runPrev[k] <= kMaxRun) {
                    run = true;
                    st.runNew[k] = static_cast<unsigned char>(st.runPrev[k] + 1);
                } else {
                    anchor = true;
                    st.runNew[k] = 1;
                }
            } else if (forceAnchor[k] != 0 && !st.tonal[k]) {
                anchor = true;   // attack bin: the engine outputs the analysis spectrum itself (identity)
            }
        }
        if (!anchor && inRange && outMagRef[k] > absFloor) {
            const std::size_t j0 = static_cast<std::size_t>(j);
            std::size_t j1 = j0 + 1; if (j1 > numBins - 1) j1 = numBins - 1;
            const double frac = j - static_cast<double>(j0);
            const double pm = st.prevMagRef[j0] * (1.0 - frac) + st.prevMagRef[j1] * frac;
            anchor = (pm <= 0.0) || (outMagRef[k] > kAttackRatio * pm);
        }
        if (!inRange) { st.rotNew[k] = 0.0; st.rateValidNew[k] = 0; continue; }
        if (anchor) {
            st.anchored[k] = 1; ++st.anchoredBins;
            st.rotNew[k] = 0.0;
            st.rateNew[k] = (factor - 1.0) * trueRef[std::min<std::size_t>(static_cast<std::size_t>(j + 0.5), numBins - 1)];
            st.rateValidNew[k] = 1;
            continue;
        }
        if (run) {
            // Aligned run (see the header): rotation LINEAR in frequency = a delay of (f-1)*H
            // per frame, common to every frame of this bin's run.
            const double om = 3.14159265358979323846 * j / lastBin; // centre frequency of analysis bin j
            st.rotNew[k] = st.rot[k] + (factor - 1.0) * om * hd;
            st.rateNew[k] = (factor - 1.0) * om; st.rateValidNew[k] = 1;
            continue;
        }
        if (st.peakCount == 0) {   // no trustworthy peak: own rate
            const std::size_t jn = std::min<std::size_t>(static_cast<std::size_t>(j + 0.5), numBins - 1);
            const double now = (factor - 1.0) * trueRef[jn];
            const double step = st.rateValid[k] ? 0.5 * (st.rate[k] + now) : now;
            st.rotNew[k] = st.rot[k] + step * hd; st.rateNew[k] = now; st.rateValidNew[k] = 1;
            continue;
        }
        std::size_t best = st.peaks[nearestPeakIdx(st.peaks.data(), numBins, st.pkLeft, st.pkRight, j)];
        double bestD = std::fabs(j - static_cast<double>(best));
        std::size_t g = best;
        const int previous = st.guide[k];
        if (previous >= 0 && previous < static_cast<int>(numBins)) {
            std::size_t tracked = st.peaks[nearestPeakIdx(st.peaks.data(), numBins, st.pkLeft, st.pkRight, static_cast<double>(previous))];
            double trackedMove = std::fabs(static_cast<double>(tracked) - static_cast<double>(previous));
            const double trackedD = std::fabs(j - static_cast<double>(tracked));
            if (trackedMove <= kTrackMaxBins && trackedD <= bestD + kSwitchMarginBins &&
                magRef[tracked] >= kKeepMinMagRatio * magRef[best]) g = tracked;
        }
        if (previous >= 0 && g != static_cast<std::size_t>(previous)) ++st.guideSwitches;
        st.guide[k] = static_cast<int>(g);
        // rotation of the guide's OUTPUT bin (previous frame) advanced by (f-1)*omega_guide*hop
        std::size_t kg = static_cast<std::size_t>(static_cast<double>(g) * factor + 0.5);
        if (kg >= numBins) kg = numBins - 1;
        const double now = (factor - 1.0) * trueRef[g];
        const double step = st.rateValid[kg] ? 0.5 * (st.rate[kg] + now) : now;
        st.rotNew[k] = st.rot[kg] + step * hd;
        st.rateNew[k] = now; st.rateValidNew[k] = 1;
    }
    st.rot.swap(st.rotNew); st.rate.swap(st.rateNew); st.rateValid.swap(st.rateValidNew);
    for (std::size_t k = 0; k < numBins; ++k) st.prevMagRef[k] = magRef[k];
    st.runPrev.swap(st.runNew);
    st.initialized = true;
}

} // namespace pps
