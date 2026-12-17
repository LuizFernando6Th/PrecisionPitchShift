#include "dsp/level_control.h"

#include "dsp/fft.h"

#include <algorithm>
#include <cmath>

namespace pps {

namespace {
constexpr double kPrior = 4.0;     // frames WITH SIGNAL of confidence before a gain is trusted in full
constexpr double kActive = 1e-9;   // per-frame target energy (output units) below which a frame carries no information
constexpr double kPi = 3.14159265358979323846;
}

void LevelControl::configure(const LevelConfig& cfg, std::size_t fftSize, double sampleRate, int hop,
                             double olaGain, const std::vector<double>& window, int numChannels, double factor) {
    cfg_ = cfg;
    factor_ = factor;
    comp_ = cfg.compensate && std::fabs(factor - 1.0) > 1e-9;
    n_ = fftSize;
    nb_ = fftSize / 2 + 1;
    g_ = olaGain;
    window_ = window;
    maxGain_ = std::pow(10.0, cfg.maxGainDb / 20.0);
    const double hopSec = static_cast<double>(hop) / sampleRate;
    lambda_ = cfg.tauSec > 0.0 ? std::exp(-hopSec / cfg.tauSec) : 0.0;
    lambdaFast_ = cfg.fastTauSec > 0.0 ? std::exp(-hopSec / cfg.fastTauSec) : 0.0;
    warm_ = std::max(0, static_cast<int>(fftSize / static_cast<std::size_t>(hop)) - 1);
    // the Hann kernel (1/2, -1/4, -1/4) gives the spectrum of w*IFFT(S) without a transform
    hannKernel_ = true;
    for (std::size_t i = 0; i < n_ && hannKernel_; ++i)
        if (std::fabs(window_[i] - (0.5 - 0.5 * std::cos(2.0 * kPi * static_cast<double>(i) / static_cast<double>(n_)))) > 1e-12)
            hannKernel_ = false;
    // band edges (bins): DC .. minHz, then bandsPerOctave up to splitHz, then bandsPerOctaveHigh; >= 3 bins per band
    const double binHz = sampleRate / static_cast<double>(fftSize);
    binHz_ = binHz;
    std::vector<std::size_t> edge{0};
    const int lo = std::max(1, cfg.bandsPerOctave), hi = std::max(1, cfg.bandsPerOctaveHigh);
    double f = cfg.minHz;
    while (true) {
        const std::size_t k = static_cast<std::size_t>(std::llround(f / binHz));
        if (k + 3 >= nb_) break;
        if (k >= edge.back() + 3) edge.push_back(k);
        f *= std::pow(2.0, 1.0 / (f < cfg.splitHz ? lo : hi));
    }
    if (nb_ - edge.back() < 3 && edge.size() > 1) edge.pop_back();
    edge.push_back(nb_);
    const std::size_t nbands = edge.size() - 1;
    centre_.assign(nbands, 0.0);
    for (std::size_t b = 0; b < nbands; ++b) centre_[b] = 0.5 * static_cast<double>(edge[b] + edge[b + 1] - 1);
    // soft partition of unity: triangles between neighbouring centres, flat below the first and above the last
    bandA_.assign(nb_, 0);
    fracB_.assign(nb_, 0.0);
    std::size_t b = 0;
    for (std::size_t k = 0; k < nb_; ++k) {
        const double kk = static_cast<double>(k);
        while (b + 1 < nbands && kk > centre_[b + 1]) ++b;
        if (nbands == 1 || kk <= centre_[0]) { bandA_[k] = 0; fracB_[k] = 0.0; }
        else if (kk >= centre_[nbands - 1]) { bandA_[k] = nbands - 2; fracB_[k] = 1.0; }
        else { bandA_[k] = b; fracB_[k] = (kk - centre_[b]) / (centre_[b + 1] - centre_[b]); }
    }
    // the ideal built from the input frames needs sum_{d>=1} w^2[i + d*hop]
    wprev_.assign(n_, 0.0);
    for (std::size_t i = 0; i < n_; ++i)
        for (std::size_t j = i + static_cast<std::size_t>(hop); j < n_; j += static_cast<std::size_t>(hop))
            wprev_[i] += window_[j] * window_[j];
    tmp_.assign(n_, 0.0);
    specAo_.assign(nb_, {});
    specQ_.assign(nb_, {});
    work_.resize(n_);
    // DFT of c[i] = g^2 (w^2[i] + 2 wprev[i]) at 0..kShadowJ (c is smooth, so the rest is negligible; checked in measure mode)
    chatRe_.assign(kShadowJ + 1, 0.0);
    chatIm_.assign(kShadowJ + 1, 0.0);
    for (std::size_t i = 0; i < n_; ++i) {
        const double c = g_ * g_ * (window_[i] * window_[i] + 2.0 * wprev_[i]);
        for (int m = 0; m <= kShadowJ; ++m) {
            const double ang = 2.0 * kPi * static_cast<double>(m) * static_cast<double>(i) / static_cast<double>(n_);
            chatRe_[static_cast<std::size_t>(m)] += c * std::cos(ang);
            chatIm_[static_cast<std::size_t>(m)] -= c * std::sin(ang);
        }
    }
    pad_.assign(nb_ + 2 * kShadowJ, {});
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
        s.ein.assign(nb_, 0.0);
        s.sh.assign(nb_, 0.0);
        clearTotals(s);
    }
    for (auto& v : scratch_) v.assign(nbands, 0.0);
}

void LevelControl::clearTotals(Chan& s) {
    const std::size_t nbands = centre_.size();
    s.tot = LevelTotals{};
    s.tot.bandDE.assign(nbands, 0.0);
    s.tot.bandTarget.assign(nbands, 0.0);
    s.tot.bandPre.assign(nbands, 0.0);
    s.tot.bandIn.assign(nbands, 0.0);
    s.tot.bandTgtIn.assign(nbands, 0.0);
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
    resetEstimator();
    for (auto& s : st_) { s.frame = 0; clearTotals(s); }
}

double LevelControl::bandGainDb(int ch, std::size_t b) const {
    const Chan& s = st_[static_cast<std::size_t>(ch)];
    return 20.0 * std::log10(s.gainBand[b] * s.gainFast);
}

void LevelControl::beginFrame(int ch, const std::complex<double>* specA, std::complex<double>* specS,
                              const double* windowedInput) {
    Chan& s = st_[static_cast<std::size_t>(ch)];
    windowedPtr_[static_cast<std::size_t>(ch)] = windowedInput;
    std::fill(s.preB.begin(), s.preB.end(), 0.0);
    std::fill(s.postB.begin(), s.postB.end(), 0.0);
    std::fill(s.inB.begin(), s.inB.end(), 0.0);
    std::fill(s.tgtB.begin(), s.tgtB.end(), 0.0);
    for (std::size_t k = 0; k < nb_; ++k) {
        const double e = ((k == 0 || k == nb_ - 1) ? 1.0 : 2.0) * std::norm(specA[k]);
        s.ein[k] = e;
        add(s.inB, k, e);
    }
    // consistent increment of the input, per bin (see the header): q_k = (1/N^2) Re{ c0 |U_k|^2 + 2 sum_m c[m] U_k conj(U_{k+m}) }
    {
        const std::size_t J = static_cast<std::size_t>(kShadowJ);
        for (std::size_t k = 0; k < nb_; ++k) pad_[J + k] = specA[k];
        for (std::size_t j = 1; j <= J; ++j) {
            pad_[J - j] = std::conj(specA[j]);                       // U_{-j} = conj(U_j)
            pad_[J + nb_ - 1 + j] = std::conj(specA[nb_ - 1 - j]);   // U_{N/2+j} = conj(U_{N/2-j})
        }
        const double invN2 = 1.0 / (static_cast<double>(n_) * static_cast<double>(n_));
        for (std::size_t k = 0; k < nb_; ++k) {
            const std::complex<double> uk = pad_[J + k];
            double acc = chatRe_[0] * std::norm(uk);
            for (std::size_t m = 1; m <= J; ++m) {
                const std::complex<double> p = uk * std::conj(pad_[J + k + m]);
                acc += 2.0 * (chatRe_[m] * p.real() - chatIm_[m] * p.imag());
            }
            s.sh[k] = ((k == 0 || k == nb_ - 1) ? 1.0 : 2.0) * acc * invN2;
        }
    }
    const double invF = 1.0 / factor_;
    for (std::size_t k = 0; k < nb_; ++k) {
        const double wk = (k == 0 || k == nb_ - 1) ? 1.0 : 2.0;
        const double pre = wk * std::norm(specS[k]);
        add(s.preB, k, pre);
        if (comp_) {
            specS[k] *= s.gainBin[k];
            add(s.postB, k, wk * std::norm(specS[k]));
        } else {
            add(s.postB, k, pre);
        }
        // energy the ideal shifted signal has in this bin: the input density at k/factor, divided by factor
        const double pos = static_cast<double>(k) * invF;
        const std::size_t i = static_cast<std::size_t>(pos);
        if (i < nb_) {
            const double fr = pos - static_cast<double>(i);
            const double v = s.sh[i] * (1.0 - fr) + (i + 1 < nb_ ? s.sh[i + 1] * fr : 0.0);
            add(s.tgtB, k, v * invF);
        }
    }
    const double invN = 1.0 / static_cast<double>(n_);
    for (std::size_t b = 0; b < centre_.size(); ++b) {
        s.preB[b] *= invN; s.postB[b] *= invN; s.inB[b] *= invN;   // (the reference already carries 1/N^2)
    }
}

void LevelControl::endFrame(int ch, const std::complex<double>* specS, const double* ola, const double* synthFrame) {
    Chan& s = st_[static_cast<std::size_t>(ch)];
    const std::size_t nbands = centre_.size();
    double tgtTot = 0.0;
    for (std::size_t b = 0; b < nbands; ++b) tgtTot += s.tgtB[b];
    const bool measureFrame = s.frame >= warm_;
    const bool totalSkip = !(tgtTot > kActive);
    if (!measureFrame) { ++s.frame; return; }

    // ---- spectrum of the gained frame a = g*w*IFFT(S) and of the OLA buffer before the frame is added
    if (hannKernel_) {
        for (std::size_t k = 0; k < nb_; ++k) {
            const std::complex<double> lo = k == 0 ? std::conj(specS[1]) : specS[k - 1];
            const std::complex<double> hi = k + 1 == nb_ ? std::conj(specS[nb_ - 2]) : specS[k + 1];
            specAo_[k] = g_ * (0.5 * specS[k] - 0.25 * (lo + hi));
        }
    } else {
        for (std::size_t i = 0; i < n_; ++i) tmp_[i] = g_ * window_[i] * synthFrame[i];
        rfft(tmp_.data(), specAo_.data(), n_, work_);
    }
    rfft(ola, specQ_.data(), n_, work_);
    const double invN = 1.0 / static_cast<double>(n_);
    std::vector<double>& dEb = scratch_[0];
    std::fill(dEb.begin(), dEb.end(), 0.0);
    double ea = 0.0, cross = 0.0;
    for (std::size_t k = 0; k < nb_; ++k) {
        const double wk = (k == 0 || k == nb_ - 1) ? 1.0 : 2.0;
        const double e = wk * std::norm(specAo_[k]);
        const double c = wk * 2.0 * (specAo_[k].real() * specQ_[k].real() + specAo_[k].imag() * specQ_[k].imag());
        add(dEb, k, e + c);
        ea += e; cross += c;
    }
    ea *= invN; cross *= invN;
    for (std::size_t b = 0; b < nbands; ++b) dEb[b] *= invN;
    const double dE = ea + cross;

    LevelTotals& t = s.tot;
    ++t.frames;
    double sIn = 0.0, sPre = 0.0, sPost = 0.0;
    for (std::size_t b = 0; b < nbands; ++b) {
        sIn += s.inB[b]; sPre += s.preB[b]; sPost += s.postB[b];
        t.bandDE[b] += dEb[b];
        t.bandTarget[b] += g_ * s.postB[b];
        t.bandPre[b] += s.preB[b];
        t.bandIn[b] += s.inB[b];
        t.bandTgtIn[b] += s.tgtB[b];
    }
    t.tgtIn += tgtTot;
    t.inEnergy += sIn; t.sPre += sPre; t.sPost += sPost;
    t.dE += dE; t.ea += ea; t.cross += cross;
    if (cfg_.measure) {
        for (std::size_t i = 0; i < n_; ++i) tmp_[i] = g_ * window_[i] * synthFrame[i];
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
        double shf = 0.0;
        for (std::size_t k = 0; k < nb_; ++k) shf += s.sh[k];
        t.shadowFreq += shf;
        const double sht = g_ * g_ * (e0 + 2.0 * x0);
        t.maxRelErrShadow = std::max(t.maxRelErrShadow, std::fabs(shf - sht) / std::max(std::fabs(sht), 1e-300));
    }
    if (comp_) {
        double rawW = 0.0, tgtS = 0.0;
        for (std::size_t b = 0; b < nbands; ++b) {
            s.num[b] *= lambda_;
            s.den[b] *= lambda_;
            if (!(s.tgtB[b] > 1e-20)) continue;
            // the increment measured with the gain applied, brought back to gain 1 (scale law dE ~ G^2)
            const double raw = s.postB[b] > 1e-300 ? dEb[b] * (s.preB[b] / s.postB[b]) : dEb[b];
            const double tgt = s.tgtB[b];
            s.num[b] += raw;
            s.den[b] += tgt;
            rawW += s.gainBand[b] * s.gainBand[b] * raw;
            tgtS += tgt;
        }
        s.neff *= lambda_;
        if (!totalSkip) s.neff += 1.0;
        updateGains(s, !totalSkip, rawW, tgtS);
    }
    ++s.frame;
}

void LevelControl::updateGains(Chan& s, bool useFast, double rawWeighted, double target) {
    const std::size_t nbands = centre_.size();
    const double conf = s.neff / (s.neff + kPrior);
    for (std::size_t b = 0; b < nbands; ++b) {
        double num = s.num[b], den = s.den[b];
        if (cfg_.linkHz > 0.0 && centre_[b] * binHz_ >= cfg_.linkHz) { // noise-like HF: the loss does not depend on the channel
            num = den = 0.0;
            for (const Chan& o : st_) { num += o.num[b]; den += o.den[b]; }
        }
        if (!(den > 1e-20) || !(num > 0.0)) continue; // no usable history: keep the last gain
        double gain = 1.0 / std::sqrt(num / den);
        gain = std::min(std::max(gain, 1.0 / maxGain_), maxGain_);
        s.gainBand[b] = std::exp(conf * std::log(gain));
    }
    if (lambdaFast_ > 0.0) {
        s.fnum *= lambdaFast_;
        s.fden *= lambdaFast_;
        s.fneff *= lambdaFast_;
        if (useFast && target > kActive) {
            s.fnum += rawWeighted;
            s.fden += target;
            s.fneff += 1.0;
        }
        if (s.fden > 1e-20 && s.fnum > 0.0) {
            const double lim = std::pow(10.0, 1.5 / 20.0); // the fast stage only trims: +-1.5 dB
            double gf = std::sqrt(s.fden / s.fnum);
            gf = std::min(std::max(gf, 1.0 / lim), lim);
            s.gainFast = std::exp((s.fneff / (s.fneff + kPrior)) * std::log(gf));
        }
    }
    // per-bin gain with the same soft weights that measure the bands
    for (std::size_t k = 0; k < nb_; ++k) {
        const std::size_t j = bandA_[k];
        const double f = fracB_[k];
        const double lg = f > 0.0 ? (1.0 - f) * std::log(s.gainBand[j]) + f * std::log(s.gainBand[j + 1]) : std::log(s.gainBand[j]);
        s.gainBin[k] = s.gainFast * std::exp(lg);
    }
}

} // namespace pps
