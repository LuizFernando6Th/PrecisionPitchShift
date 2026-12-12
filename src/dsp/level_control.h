// PrecisionPitchShift — DSP core: level retention meter and compensator.
//
// Why: the phase vocoder synthesises a spectrogram whose frames are not exactly
// consistent with each other. Overlap-add then keeps only part of that energy.
// With y = g * sum_m w * IFFT(S_m) the energy added to the OLA buffer by frame m is
//     dE_m = sum_i (ola[i] + a[i])^2 - ola[i]^2 = sum a^2 + 2 sum a.ola      (a = g*w*IFFT(S_m))
// and a consistent spectrogram adds g * ||S_m||^2 / N. The ratio of the two is the
// RETENTION of the frame (1 = nothing lost). Per band it is computed exactly in the
// frequency domain (Parseval on the real arrays a and ola), then smoothed in time, and
// the gain 1/sqrt(retention) is applied to the synthesis spectrum before the IFFT.
// Because the retention is measured on the spectrum AFTER the gain, it is independent
// of the gain itself: the estimator is open loop (no feedback, nothing to oscillate).
#pragma once

#include <complex>
#include <cstddef>
#include <vector>

namespace pps {

struct LevelConfig {
    bool compensate = false;  // apply the retention gain
    bool measure = false;     // collect LevelTotals even when not compensating
    double tauSec = 0.5;      // time constant of the retention estimate
    int bandsPerOctave = 1;   // band edges at minHz * 2^(i / bandsPerOctave)
    double minHz = 50.0;
    double maxGainDb = 6.0;   // retention cannot physically fall below 1/4 (-6.02 dB)
    // true : the target of each band is the INPUT energy of the band moved by 1/factor (the energy the ideal
    //        shifted signal has there): corrects retention and any magnitude-path error together.
    // false: the target is the synthesis spectrum itself (restores the retention only).
    bool referenceInput = true;
    // Second, faster stage: ONE broadband gain (all bands together, so it has many more samples than any
    // band) that follows the common part of the level error with this time constant. 0 = off.
    double fastTauSec = 0.0;
};

// Totals over the frames that have a full OLA history (from the 4th frame on),
// per channel. Energies are sums of squares in output units.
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
    double tgtIn = 0.0;      // sum of the input-referenced target, g * E_in moved by 1/factor
    std::vector<double> bandDE, bandTarget, bandPre, bandIn, bandTgtIn; // per band sums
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
    // After the IFFT, BEFORE the frame is added to the OLA buffer.
    void endFrame(int ch, const double* ola, const double* synthFrame);

    std::size_t numBands() const { return edge_.size() > 1 ? edge_.size() - 1 : 0; }
    std::size_t bandEdge(std::size_t i) const { return edge_[i]; }
    double bandGainDb(int ch, std::size_t b) const;
    const LevelTotals& totals(int ch) const { return st_[static_cast<std::size_t>(ch)].tot; }
    const LevelConfig& config() const { return cfg_; }

private:
    struct Chan {
        long long frame = 0;
        double neff = 0.0;
        double fnum = 0.0, fden = 0.0, fneff = 0.0, gainFast = 1.0;
        std::vector<double> num, den, gainBand, gainBin;
        std::vector<double> preB, postB, inB, tgtB; // current frame, per band
        LevelTotals tot;
    };
    void updateGains(Chan& s, double rawWeighted, double target);
    void resetEstimator();

    LevelConfig cfg_{};
    bool comp_ = false; // compensation in effect (cfg_.compensate and factor != 1)
    std::size_t n_ = 0, nb_ = 0;
    double g_ = 1.0, lambda_ = 0.0, lambdaFast_ = 0.0, maxGain_ = 2.0, factor_ = 1.0;
    int warm_ = 3;
    std::vector<std::size_t> edge_;
    std::vector<double> center_, window_, wprev_, cum_;
    std::vector<Chan> st_;
    std::vector<double> tmp_, scratchB_[3];
    std::vector<std::complex<double>> specAo_, specQ_, work_;
    std::vector<const double*> windowedPtr_;
};

} // namespace pps
