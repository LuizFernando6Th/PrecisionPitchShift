#include "dsp/level_control.h"

#include "dsp/fft.h"

#include <algorithm>
#include <cmath>

namespace pps {

namespace {
constexpr double kPrior = 4.0;       // frames WITH SIGNAL of confidence before a gain is trusted in full
constexpr double kActive = 1e-9;      // per-frame target energy (output units) below which a frame carries no information
}

void LevelControl::configure(const LevelConfig& cfg, std::size_t fftSize, double sampleRate, int hop,
                             double olaGain, const std::vector<double>& window, int numChannels, double factor) {
    cfg_ = cfg;
    factor_ = factor;
    comp_ = cfg.compensate && std::fabs(factor - 1.0) > 1e-9;
    cum_.assign(fftSize / 2 + 2, 0.0);
    n_ = fftSize;
    nb_ = fftSize / 2 + 1;
    g_ = olaGain;
    window_ = window;
    maxGain_ = std::pow(10.0, cfg.maxGainDb / 20.0);
    const double hopSec = static_cast<double>(hop) / sampleRate;
    lambda_ = cfg.tauSec > 0.0 ? std::exp(-hopSec / cfg.tauSec) : 0.0;
    lambdaFast_ = cfg.fastTauSec > 0.0 ? std::exp(-hopSec / cfg.fastTauSec) : 0.0;
    warm_ = std::max(0, static_cast<int>(fftSize / static_cast<std::size_t>(hop)) - 1);
    // band edges (bins): [0, minHz*2^(i/b), ...] up to the last bin; at least 3 bins per band
    edge_.clear();
    edge_.push_back(0);
    const double binHz = sampleRate / static_cast<double>(fftSize);
    const int bpo = std::max(1, cfg.bandsPerOctave);
    for (int i = 0;; ++i) {
        const double f = cfg.minHz * std::pow(2.0, static_cast<double>(i) / bpo);
        const std::size_t k = static_cast<std::size_t>(std::llround(f / binHz));
        if (k + 3 >= nb_) break;
        if (k >= edge_.back() + 3) edge_.push_back(k);
    }
    if (nb_ - edge_.back() < 3 && edge_.size() > 1) edge_.pop_back();
    edge_.push_back(nb_);
    const std::size_t nbands = edge_.size() - 1;
    center_.assign(nbands, 0.0);
    for (std::size_t b = 0; b < nbands; ++b)
        center_[b] = 0.5 * static_cast<double>(edge_[b] + edge_[b + 1] - 1);
    // ideal built from the input frames needs sum_{d>=1} w^2[i + d*hop]
    wprev_.assign(n_, 0.0);
    for (std::size_t i = 0; i < n_; ++i)
        for (std::size_t j = i + static_cast<std::size_t>(hop); j < n_; j += static_cast<std::size_t>(hop))
            wprev_[i] += window_[j] * window_[j];
    tmp_.assign(n_, 0.0);
    specAo_.assign(nb_, {});
    specQ_.assign(nb_, {});
    work_.resize(n_);
    windowedPtr_.assign(static_cast<std::size_t>(numChannels), nullptr);
    st_.assign(static_cast<std::size_t>(numChannels), Chan{});
    for (auto& s : st_) {
        s.num.assign(nbands, 0.0);
        s.den.assign(nbands, 0.0);
        s.gainBand.assign(nbands, 1.0);
        s.gainBin.assign(nb_, 1.0);
        s.preB.assign(nbands, 0.0);
        s.postB.assign(nbands, 0.0);
        s.inB.assign(nbands, 0.0);
        s.tgtB.assign(nbands, 0.0);
        s.tot.bandTgtIn.assign(nbands, 0.0);
        s.tot.bandDE.assign(nbands, 0.0);
        s.tot.bandTarget.assign(nbands, 0.0);
        s.tot.bandPre.assign(nbands, 0.0);
        s.tot.bandIn.assign(nbands, 0.0);
    }
    for (auto& v : scratchB_) v.assign(nbands, 0.0);
}

void LevelControl::resetEstimator() {
    for (auto& s : st_) {
        s.neff = 0.0;
        s.fnum = s.fden = s.fneff = 0.0;
        s.gainFast = 1.0;
        std::fill(s.num.begin(), s.num.end(), 0.0);
        std::fill(s.den.begin(), s.den.end(), 0.0);
        std::fill(s.gainBand.begin(), s.gainBand.end(), 1.0);
        std::fill(s.gainBin.begin(), s.gainBin.end(), 1.0);
    }
}

void LevelControl::setFactor(double factor) {
    if (factor == factor_) return;
    factor_ = factor;
    comp_ = cfg_.compensate && std::fabs(factor - 1.0) > 1e-9;
    resetEstimator();
}

void LevelControl::reset() {
    for (auto& s : st_) {
        s.frame = 0;
        s.neff = 0.0;
        s.fnum = s.fden = s.fneff = 0.0;
        s.gainFast = 1.0;
        std::fill(s.num.begin(), s.num.end(), 0.0);
        std::fill(s.den.begin(), s.den.end(), 0.0);
        std::fill(s.gainBand.begin(), s.gainBand.end(), 1.0);
        std::fill(s.gainBin.begin(), s.gainBin.end(), 1.0);
        const auto nbands = s.num.size();
        s.tot = LevelTotals{};
        s.tot.bandDE.assign(nbands, 0.0);
        s.tot.bandTarget.assign(nbands, 0.0);
        s.tot.bandPre.assign(nbands, 0.0);
        s.tot.bandIn.assign(nbands, 0.0);
        s.tot.bandTgtIn.assign(nbands, 0.0);
    }
}

double LevelControl::bandGainDb(int ch, std::size_t b) const {
    const Chan& s = st_[static_cast<std::size_t>(ch)];
    return 20.0 * std::log10(s.gainBand[b] * s.gainFast);
}

void LevelControl::beginFrame(int ch, const std::complex<double>* specA, std::complex<double>* specS,
                              const double* windowedInput) {
    Chan& s = st_[static_cast<std::size_t>(ch)];
    windowedPtr_[static_cast<std::size_t>(ch)] = windowedInput;
    const std::size_t nbands = edge_.size() - 1;
    const double invN = 1.0 / static_cast<double>(n_);
    cum_[0] = 0.0;
    for (std::size_t k = 0; k < nb_; ++k)
        cum_[k + 1] = cum_[k] + ((k == 0 || k == nb_ - 1) ? 1.0 : 2.0) * std::norm(specA[k]);
    // frontier between bins e-1 and e sits at frequency (e-0.5) bins; the ideal moves it to (e-0.5)/factor
    auto cumAt = [&](std::size_t e) {
        if (e == 0) return 0.0;
        if (e >= nb_) e = nb_;
        double pos = (static_cast<double>(e) - 0.5) / factor_ + 0.5;
        pos = std::min(std::max(pos, 0.0), static_cast<double>(nb_));
        const std::size_t i = std::min(static_cast<std::size_t>(pos), nb_ - 1);
        return cum_[i] + (pos - static_cast<double>(i)) * (cum_[i + 1] - cum_[i]);
    };
    for (std::size_t b = 0; b < nbands; ++b)
        s.tgtB[b] = std::max(0.0, cumAt(edge_[b + 1]) - cumAt(edge_[b])) * invN;
    for (std::size_t b = 0; b < nbands; ++b) {
        double pre = 0.0, post = 0.0, in = 0.0;
        for (std::size_t k = edge_[b]; k < edge_[b + 1]; ++k) {
            const double wk = (k == 0 || k == nb_ - 1) ? 1.0 : 2.0;
            const double p = std::norm(specS[k]);
            pre += wk * p;
            in += wk * std::norm(specA[k]);
            if (comp_) {
                specS[k] *= s.gainBin[k];
                post += wk * std::norm(specS[k]);
            } else {
                post += wk * p;
            }
        }
        s.preB[b] = pre * invN;
        s.postB[b] = post * invN;
        s.inB[b] = in * invN;
    }
}

void LevelControl::endFrame(int ch, const double* ola, const double* synthFrame) {
    Chan& s = st_[static_cast<std::size_t>(ch)];
    const std::size_t nbands = edge_.size() - 1;
    if (s.frame < warm_) { ++s.frame; return; }
    for (std::size_t i = 0; i < n_; ++i) tmp_[i] = g_ * window_[i] * synthFrame[i];
    rfft(tmp_.data(), specAo_.data(), n_, work_);
    rfft(ola, specQ_.data(), n_, work_);
    const double invN = 1.0 / static_cast<double>(n_);
    double dE = 0.0, ea = 0.0, cross = 0.0;
    for (std::size_t b = 0; b < nbands; ++b) {
        double e = 0.0, c = 0.0;
        for (std::size_t k = edge_[b]; k < edge_[b + 1]; ++k) {
            const double wk = (k == 0 || k == nb_ - 1) ? 1.0 : 2.0;
            e += wk * std::norm(specAo_[k]);
            c += wk * 2.0 * (specAo_[k].real() * specQ_[k].real() + specAo_[k].imag() * specQ_[k].imag());
        }
        e *= invN; c *= invN;
        scratchB_[0][b] = e + c;
        ea += e; cross += c; dE += e + c;
    }
    LevelTotals& t = s.tot;
    ++t.frames;
    double sIn = 0.0, sPre = 0.0, sPost = 0.0;
    for (std::size_t b = 0; b < nbands; ++b) {
        sIn += s.inB[b]; sPre += s.preB[b]; sPost += s.postB[b];
        t.bandDE[b] += scratchB_[0][b];
        t.bandTarget[b] += g_ * s.postB[b];
        t.bandPre[b] += s.preB[b];
        t.bandIn[b] += s.inB[b];
        t.bandTgtIn[b] += g_ * s.tgtB[b];
        t.tgtIn += g_ * s.tgtB[b];
    }
    t.inEnergy += sIn; t.sPre += sPre; t.sPost += sPost;
    t.dE += dE; t.ea += ea; t.cross += cross;
    if (cfg_.measure) {
        double dt = 0.0;
        for (std::size_t i = 0; i < n_; ++i) dt += tmp_[i] * tmp_[i] + 2.0 * tmp_[i] * ola[i];
        t.dETime += dt;
        t.maxRelErr = std::max(t.maxRelErr, std::fabs(dE - dt) / std::max(std::fabs(dt), 1e-300));
        const double* u = windowedPtr_[static_cast<std::size_t>(ch)];
        double e0 = 0.0, x0 = 0.0;
        for (std::size_t i = 0; i < n_; ++i) {
            const double u2 = u[i] * u[i];
            e0 += window_[i] * window_[i] * u2;
            x0 += u2 * wprev_[i];
        }
        t.ea0 += g_ * g_ * e0;
        t.cross0 += 2.0 * g_ * g_ * x0;
    }
    if (comp_) {
        double rawW = 0.0, tgtS = 0.0;
        for (std::size_t b = 0; b < nbands; ++b) {
            // the increment measured with the gain applied, brought back to gain 1 (scale law dE ~ G^2)
            const double raw = s.postB[b] > 1e-300 ? scratchB_[0][b] * (s.preB[b] / s.postB[b]) : scratchB_[0][b];
            const double tgt = g_ * (cfg_.referenceInput ? s.tgtB[b] : s.preB[b]);
            s.num[b] = lambda_ * s.num[b] + raw;
            s.den[b] = lambda_ * s.den[b] + tgt;
            rawW += s.gainBand[b] * s.gainBand[b] * raw;
            tgtS += tgt;
        }
        s.neff = lambda_ * s.neff + (tgtS > kActive ? 1.0 : 0.0);
        updateGains(s, rawW, tgtS);
    }
    ++s.frame;
}

void LevelControl::updateGains(Chan& s, double rawWeighted, double target) {
    const std::size_t nbands = edge_.size() - 1;
    const double conf = s.neff / (s.neff + kPrior);
    for (std::size_t b = 0; b < nbands; ++b) {
        if (!(s.den[b] > 1e-20) || !(s.num[b] > 0.0)) continue; // silence: keep the last gain
        double gain = 1.0 / std::sqrt(s.num[b] / s.den[b]);
        gain = std::min(std::max(gain, 1.0 / maxGain_), maxGain_);
        s.gainBand[b] = std::exp(conf * std::log(gain));
    }
    if (lambdaFast_ > 0.0) {
        s.fnum = lambdaFast_ * s.fnum + rawWeighted;
        s.fden = lambdaFast_ * s.fden + target;
        s.fneff = lambdaFast_ * s.fneff + (target > kActive ? 1.0 : 0.0);
        if (s.fden > 1e-20 && s.fnum > 0.0) {
            const double lim = std::pow(10.0, 1.5 / 20.0); // the fast stage only trims: +-1.5 dB
            double gf = std::sqrt(s.fden / s.fnum);
            gf = std::min(std::max(gf, 1.0 / lim), lim);
            s.gainFast = std::exp((s.fneff / (s.fneff + kPrior)) * std::log(gf));
        }
    }
    // per-bin gain: linear in dB between band centres, flat outside the first/last centre
    std::size_t b = 0;
    for (std::size_t k = 0; k < nb_; ++k) {
        const double kk = static_cast<double>(k);
        while (b + 1 < nbands && kk > center_[b + 1]) ++b;
        if (nbands == 1 || kk <= center_[0]) { s.gainBin[k] = s.gainBand[0] * s.gainFast; continue; }
        if (kk >= center_[nbands - 1]) { s.gainBin[k] = s.gainBand[nbands - 1] * s.gainFast; continue; }
        const double a = (kk - center_[b]) / (center_[b + 1] - center_[b]);
        s.gainBin[k] = s.gainFast * std::exp((1.0 - a) * std::log(s.gainBand[b]) + a * std::log(s.gainBand[b + 1]));
    }
}

} // namespace pps
