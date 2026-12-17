// PrecisionPitchShift — DSP core: level retention meter and compensator.
//
// Why: the phase vocoder synthesises a spectrogram whose frames are not exactly consistent with each other, and
// overlap-add keeps only part of that energy. With y = g * sum_m w * IFFT(S_m) the energy that frame m adds to the
// OLA buffer is   dE_m = sum_i (ola[i] + a[i])^2 - ola[i]^2,   a = g*w*IFFT(S_m),   and the ideal shifted signal
// would add g * E_in(moved by 1/factor). Per band, dE is computed exactly in the frequency domain (Parseval on the
// real arrays a and ola), compared with that target, smoothed in time, and the gain 1/sqrt(ratio) is applied to the
// synthesis spectrum before the IFFT. The ratio is measured on the spectrum AFTER the gain and brought back to gain 1
// (dE scales with G^2), so the estimator is open loop: there is no feedback to oscillate.
//
// Bands are SOFT: triangular weights between band centres that sum to 1, used both to measure the band energies and
// to interpolate the gain, so what is measured is what is corrected and a spectral line near a band edge is shared
// smoothly between two bands instead of switching.
// The reference is not g*E_in of the frame but the increment that a CONSISTENT engine would add to the OLA buffer for
// that frame, which depends on where in the window the energy sits (the first quarter of a window overlaps three
// earlier frames, the last quarter none): dE0 = sum_i c[i] u[i]^2 with c = g^2 (w^2 + 2 sum_{d>=1} w^2[i + d*hop]).
// It is computed in the frequency domain (c is smooth, so only a few bins couple). With this reference a rising or
// decaying signal reads as retention 1 in a consistent engine, so no frame has to be thrown away.
#pragma once

#include <complex>
#include <cstddef>
#include <vector>

namespace pps {

struct LevelConfig {
    bool compensate = false;      // apply the gain
    bool measure = false;         // collect LevelTotals even when not compensating
    double tauSec = 2.0;          // time constant of the per-band estimate
    double fastTauSec = 0.15;     // one broadband gain that follows the common part faster (0 = off)
    int bandsPerOctave = 1;       // from minHz to splitHz (below minHz: one band)
    int bandsPerOctaveHigh = 2;   // above splitHz
    double minHz = 200.0;
    double splitHz = 3200.0;
    double linkHz = 12800.0;      // bands centred above this share ONE estimate between the channels (0 = off)
    double maxGainDb = 6.0;       // retention cannot physically fall below 1/4 (-6.02 dB)
};

// Totals over the frames that have a full OLA history (from the 4th frame on), per channel.
// Energies are sums of squares in output units.
struct LevelTotals {
    long long frames = 0;
    double inEnergy = 0.0;   // sum ||U_m||^2/N   (windowed input)
    double sPre = 0.0;       // sum ||S_m||^2/N   (synthesis spectrum before the gain)
    double sPost = 0.0;      // after the gain
    double dE = 0.0;         // sum of OLA energy increments (frequency domain)
    double ea = 0.0;         // part of dE: sum (g a)^2
    double cross = 0.0;      // part of dE: sum 2 g a . ola_before
    double dETime = 0.0;     // the same dE recounted in the time domain (measure mode)
    double maxRelErr = 0.0;  // worst per-frame |dE_freq - dE_time| / dE_time
    double ea0 = 0.0, cross0 = 0.0; // same split for the ideal built from the INPUT frames
    double tgtIn = 0.0;      // sum of the reference, the consistent increment of the input moved by 1/factor
    double shadowFreq = 0.0; // sum of the consistent increment dE0 of the input, frequency domain (measure mode)
    double maxRelErrShadow = 0.0; // worst per-frame |dE0_freq - dE0_time| / dE0_time
    std::vector<double> bandDE, bandTarget, bandPre, bandIn, bandTgtIn; // per band sums (soft bands)
};

class LevelControl {
public:
    void configure(const LevelConfig& cfg, std::size_t fftSize, double sampleRate, int hop,
                   double olaGain, const std::vector<double>& window, int numChannels, double factor);
    void reset();
    bool active() const { return comp_ || cfg_.measure; }
    // New pitch factor: the estimate belongs to the old factor, so it starts again. At factor 1 the engine is an exact
    // identity (retention 1 by construction) and the compensation is bypassed so that the null stays exact.
    void setFactor(double factor);
    // After the synthesis spectrum is built: records energies, applies the gain.
    void beginFrame(int ch, const std::complex<double>* specA, std::complex<double>* specS,
                    const double* windowedInput);
    // After the IFFT, BEFORE the frame is added to the OLA buffer. specS is the spectrum after the gain.
    void endFrame(int ch, const std::complex<double>* specS, const double* ola, const double* synthFrame);

    std::size_t numBands() const { return centre_.size(); }
    double bandCentreBin(std::size_t b) const { return centre_[b]; }
    double bandGainDb(int ch, std::size_t b) const;
    const LevelTotals& totals(int ch) const { return st_[static_cast<std::size_t>(ch)].tot; }
    const LevelConfig& config() const { return cfg_; }

private:
    struct Chan {
        long long frame = 0;
        double neff = 0.0;
        double fnum = 0.0, fden = 0.0, fneff = 0.0, gainFast = 1.0;
        std::vector<double> num, den, gainBand, gainBin;
        std::vector<double> preB, postB, inB, tgtB, ein, sh;
        LevelTotals tot;
    };
    void resetEstimator();
    void clearTotals(Chan& s);
    void updateGains(Chan& s, bool useFast, double rawWeighted, double target);
    void add(std::vector<double>& arr, std::size_t k, double v) const {
        const std::size_t j = bandA_[k];
        const double f = fracB_[k];
        arr[j] += (1.0 - f) * v;
        if (f > 0.0) arr[j + 1] += f * v;
    }

    LevelConfig cfg_{};
    bool comp_ = false; // compensation in effect (cfg_.compensate and factor != 1)
    std::size_t n_ = 0, nb_ = 0;
    double g_ = 1.0, lambda_ = 0.0, lambdaFast_ = 0.0, maxGain_ = 2.0, factor_ = 1.0, binHz_ = 1.0;
    int warm_ = 3;
    static constexpr int kShadowJ = 6;
    bool hannKernel_ = false;
    std::vector<double> centre_;
    std::vector<std::size_t> bandA_;  // per bin: lower band of the pair that shares it
    std::vector<double> fracB_;       // per bin: weight of the upper band (0 = all to bandA_)
    std::vector<double> window_, wprev_, tmp_, scratch_[3];
    std::vector<double> chatRe_, chatIm_; // DFT of c[i] for 0..kShadowJ
    std::vector<std::complex<double>> pad_;
    std::vector<std::complex<double>> specAo_, specQ_, work_;
    std::vector<const double*> windowedPtr_;
    std::vector<Chan> st_;
};

} // namespace pps
