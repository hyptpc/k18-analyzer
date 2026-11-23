// -*- C++ -*-

#include "D5Track.hh"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <set>
#include <vector>

#include <TMath.h>
#include <Minuit2/Minuit2Minimizer.h>
#include <Math/Functor.h>

#include "DCLocalTrack.hh"
#include "DCLTrackHit.hh"
#include "D5TransMatrix.hh"

#define DEBUG_D5 0

namespace
{
  auto& gD5Mtx = D5TransMatrix::GetInstance();

  void
  BuildTransportInput(Double_t x0, Double_t u0, Double_t y0, Double_t v0,
                      Double_t delta, Double_t z_ref_in, Double_t* in)
  {
    in[0] = x0 + u0 * z_ref_in;
    in[1] = TMath::ATan(u0) * 1000.0;
    in[2] = y0 + v0 * z_ref_in;
    in[3] = TMath::ATan(v0) * 1000.0;
    in[4] = delta;
  }

  Double_t
  WireResidual(const DCLTrackHit* hit, Double_t x_pred, Double_t y_pred)
  {
    const Double_t a = hit->GetTiltAngle() * TMath::DegToRad();
    const Double_t scal =
      x_pred * TMath::Cos(a) + y_pred * TMath::Sin(a);
    return hit->GetLocalHitPos() - scal;
  }

  Double_t
  WireResidualChi2(const DCLTrackHit* hit, Double_t x_pred, Double_t y_pred)
  {
    const Double_t resi = WireResidual(hit, x_pred, y_pred);
    const Double_t reso = hit->GetResolution();
    return (resi * resi) / (reso * reso);
  }

  Double_t
  AddTrackWireChi2(const DCLocalTrack* track,
                   Double_t x0, Double_t u0, Double_t y0, Double_t v0,
                   const DCLTrackHit* skip)
  {
    Double_t chisqr = 0.0;
    const Int_t nhit = track->GetNHit();
    for (Int_t i=0; i<nhit; ++i) {
      const auto* hit = track->GetHit(i);
      if (hit == skip) continue;
      const Double_t z_hit = hit->GetZ();
      const Double_t x_pred = x0 + u0 * z_hit;
      const Double_t y_pred = y0 + v0 * z_hit;
      chisqr += WireResidualChi2(hit, x_pred, y_pred);
    }
    return chisqr;
  }
}

//_____________________________________________________________________________
D5Track::D5Track(const DCLocalTrack* blc1, const DCLocalTrack* blc2)
  : m_trk_blc1(blc1),
    m_trk_blc2(blc2),
    m_is_fitted(false),
    m_delta(0.0),
    m_momentum(0.0),
    m_d5_chi2(-1.0),
    m_d5_ndf(0),
    m_minuit_status(-1),
    m_cov_valid(false),
    m_cov_status(0),
    m_fit_x0(0.0),
    m_fit_u0(0.0),
    m_fit_y0(0.0),
    m_fit_v0(0.0),
    m_p0(gD5Mtx.GetCentralMomentum()),
    m_mtxout_x(0.0),
    m_mtxout_u(0.0),
    m_mtxout_y(0.0),
    m_mtxout_v(0.0),
    m_excluded_hit(nullptr)
{
  std::memset(m_param_cov, 0, sizeof(m_param_cov));
}

//_____________________________________________________________________________
Double_t
D5Track::ParamCov(Int_t i, Int_t j) const
{
  if (i < 0 || i >= kNumFitPar || j < 0 || j >= kNumFitPar)
    return std::numeric_limits<Double_t>::quiet_NaN();
  return m_param_cov[i * kNumFitPar + j];
}

//_____________________________________________________________________________
D5Track::~D5Track()
{
}

//_____________________________________________________________________________
Int_t
D5Track::CalcNDF() const
{
  const Int_t nhit_blc1 = m_trk_blc1 ? m_trk_blc1->GetNHit() : 0;
  const Int_t nhit_blc2 = m_trk_blc2 ? m_trk_blc2->GetNHit() : 0;
  return nhit_blc1 + nhit_blc2 - kNumFitPar;
}

//_____________________________________________________________________________
void
D5Track::SetupMinuitVariables(ROOT::Minuit2::Minuit2Minimizer& minimizer,
                              const Double_t* start) const
{
  minimizer.SetVariable(0, "x_blc1", start[0], 0.1);
  minimizer.SetVariable(1, "u_blc1", start[1], 0.001);
  minimizer.SetVariable(2, "y_blc1", start[2], 0.1);
  minimizer.SetVariable(3, "v_blc1", start[3], 0.001);
  minimizer.SetVariable(4, "delta", start[4], 0.01);
}

//_____________________________________________________________________________
Bool_t
D5Track::RunMinuit(const Double_t* start, UInt_t max_calls,
                   std::vector<Double_t>& xs, Double_t& chi2, Int_t& status,
                   Double_t* cov25, Int_t* cov_status, Bool_t* cov_valid)
{
  if (cov_valid) *cov_valid = false;
  if (cov_status) *cov_status = 0;
  if (cov25) std::memset(cov25, 0, sizeof(Double_t) * static_cast<std::size_t>(kNumFitPar * kNumFitPar));

  ROOT::Minuit2::Minuit2Minimizer minimizer("Migrad");
  minimizer.SetMaxFunctionCalls(max_calls);
  minimizer.SetTolerance(0.001);
  minimizer.SetPrintLevel(0);

  ROOT::Math::Functor f(this, &D5Track::operator(), kNumFitPar);
  minimizer.SetFunction(f);
  SetupMinuitVariables(minimizer, start);
  if (!minimizer.Minimize()) return false;
  // Record Status for DST / ranking; do not reject on Status alone
  // (Status=1 cov-posdef is common and OK for 1x1-track pairs).
  status = minimizer.Status();

  const Double_t* x = minimizer.X();
  if (!x) return false;
  for (Int_t i = 0; i < kNumFitPar; ++i) {
    if (!TMath::Finite(x[i])) return false;
  }
  xs.assign(x, x + kNumFitPar);
  chi2 = minimizer.MinValue();

  if (cov25) {
    // CovMatrixStatus: 0=not calculated, 1=approx, 2=full accurate, 3=full forced.
    if (minimizer.CovMatrixStatus() == 0)
      minimizer.Hesse();
    const Int_t cstat = minimizer.CovMatrixStatus();
    if (cov_status) *cov_status = cstat;
    Double_t tmp[kNumFitPar * kNumFitPar];
    minimizer.GetCovMatrix(tmp);
    Bool_t all_finite = true;
    for (Int_t i = 0; i < kNumFitPar * kNumFitPar; ++i) {
      if (!TMath::Finite(tmp[i])) {
        all_finite = false;
        break;
      }
    }
    // Require a calculated matrix (approx or better); exclude status 0.
    const Bool_t usable = all_finite && cstat >= 1;
    if (usable) {
      std::memcpy(cov25, tmp, sizeof(tmp));
      if (cov_valid) *cov_valid = true;
    }
  }
  return true;
}

//_____________________________________________________________________________
void
D5Track::ReadFitParameters(const Double_t* xs)
{
  m_par.assign(xs, xs + kNumFitPar);
  m_fit_x0 = xs[0];
  m_fit_u0 = xs[1];
  m_fit_y0 = xs[2];
  m_fit_v0 = xs[3];
  m_delta  = xs[4];
}

//_____________________________________________________________________________
Double_t
D5Track::GetD5ZIn() const
{
  return gD5Mtx.IsRefPlaneReady() ? gD5Mtx.GetD5ZIn() : D5TransMatrix::RefZIn;
}

//_____________________________________________________________________________
Double_t
D5Track::GetD5ZOut() const
{
  return gD5Mtx.IsRefPlaneReady() ? gD5Mtx.GetD5ZOut() : D5TransMatrix::RefZOut;
}

//_____________________________________________________________________________
Bool_t
D5Track::CalcMomentum()
{
  if (!m_trk_blc1 || !m_trk_blc2 || !gD5Mtx.IsReady()) return false;

  m_is_fitted = false;
  m_excluded_hit = nullptr;
  m_cov_valid = false;
  m_cov_status = 0;
  std::memset(m_param_cov, 0, sizeof(m_param_cov));
  m_d5_ndf = CalcNDF();
  if (m_d5_ndf < 1) return false;

  const Double_t start[kNumFitPar] = {
    m_trk_blc1->GetX0(), m_trk_blc1->GetU0(),
    m_trk_blc1->GetY0(), m_trk_blc1->GetV0(), 0.0 };
  std::vector<Double_t> xs;
  Double_t chi2 = 0.0;
  if (!RunMinuit(start, kMaxCallsFull, xs, chi2, m_minuit_status,
                 m_param_cov, &m_cov_status, &m_cov_valid))
    return false;
  ReadFitParameters(xs.data());

  m_momentum = m_p0 * (1.0 + m_delta/100.0);
  m_d5_chi2 = chi2;
  if (!TMath::Finite(m_momentum) || !(m_momentum > 0.)
      || !TMath::Finite(m_d5_chi2)) {
    return false;
  }

  const Double_t z_ref_in = gD5Mtx.GetD5ZIn();
  Double_t in[5];
  BuildTransportInput(m_fit_x0, m_fit_u0, m_fit_y0, m_fit_v0,
                      m_delta, z_ref_in, in);
  Double_t out[4];
  if (!gD5Mtx.Transport(in, out)) return false;
  if (!TMath::Finite(out[0]) || !TMath::Finite(out[1])
      || !TMath::Finite(out[2]) || !TMath::Finite(out[3])) {
    return false;
  }
  m_mtxout_x = out[0];
  m_mtxout_u = TMath::Tan(out[1] / 1000.0); // mrad -> dx/dz
  m_mtxout_y = out[2];
  m_mtxout_v = TMath::Tan(out[3] / 1000.0);
  if (!TMath::Finite(m_mtxout_u) || !TMath::Finite(m_mtxout_v)) return false;

  m_is_fitted = true;

#if DEBUG_D5
  const Double_t z_ref_out = gD5Mtx.GetD5ZOut();
  const Int_t nhit_blc1 = m_trk_blc1->GetNHit();
  const Int_t nhit_blc2 = m_trk_blc2->GetNHit();
  std::cout << "[D5 Layer Debug] | D5ZIn: " << z_ref_in
            << " | D5ZOut: " << z_ref_out << std::endl;
  std::cout << "   BLC1 hits: " << nhit_blc1 << std::endl;
  for (Int_t i=0; i<nhit_blc1; ++i) {
    const auto* hit = m_trk_blc1->GetHit(i);
    Double_t z_hit = hit->GetZ();
    Double_t x_pred = m_fit_x0 + m_fit_u0 * z_hit;
    Double_t y_pred = m_fit_y0 + m_fit_v0 * z_hit;
    const Double_t a = hit->GetTiltAngle() * TMath::DegToRad();
    const Double_t scal =
      x_pred * TMath::Cos(a) + y_pred * TMath::Sin(a);
    std::cout << "   BLC1 L#" << hit->GetLayer()
              << " | Z: " << z_hit
              << " | meas: " << hit->GetLocalHitPos()
              << " | pred: " << scal
              << " | resi: " << (hit->GetLocalHitPos() - scal)
              << std::endl;
  }
  std::cout << "   BLC2 hits: " << nhit_blc2 << std::endl;
  for (Int_t i=0; i<nhit_blc2; ++i) {
    const auto* hit = m_trk_blc2->GetHit(i);
    Double_t z_hit = hit->GetZ();
    Double_t dz = z_hit - z_ref_out;
    Double_t x_pred = m_mtxout_x + m_mtxout_u * dz;
    Double_t y_pred = m_mtxout_y + m_mtxout_v * dz;
    const Double_t a = hit->GetTiltAngle() * TMath::DegToRad();
    const Double_t scal =
      x_pred * TMath::Cos(a) + y_pred * TMath::Sin(a);
    std::cout << "   BLC2 L#" << hit->GetLayer()
              << " | Z: " << z_hit
              << " | meas: " << hit->GetLocalHitPos()
              << " | pred: " << scal
              << " | resi: " << (hit->GetLocalHitPos() - scal)
              << std::endl;
  }
#endif

  return true;
}

//_____________________________________________________________________________
Double_t
D5Track::GetResidualX() const
{
  if (!m_is_fitted) return -999.0;
  const Double_t z_ref_out = GetD5ZOut();
  return m_trk_blc2->GetX(z_ref_out) - m_mtxout_x;
}

//_____________________________________________________________________________
Double_t
D5Track::GetResidualY() const
{
  if (!m_is_fitted) return -999.0;
  const Double_t z_ref_out = GetD5ZOut();
  return m_trk_blc2->GetY(z_ref_out) - m_mtxout_y;
}

//_____________________________________________________________________________
Double_t
D5Track::operator()(const Double_t* par)
{
  return CalcChi2(par);
}

//_____________________________________________________________________________
Double_t
D5Track::CalcChi2(const Double_t* par)
{
  const Double_t z_ref_in  = gD5Mtx.GetD5ZIn();
  const Double_t z_ref_out = gD5Mtx.GetD5ZOut();

  const Double_t x0 = par[0];
  const Double_t u0 = par[1];
  const Double_t y0 = par[2];
  const Double_t v0 = par[3];
  const Double_t delta = par[4];

  Double_t chisqr = AddTrackWireChi2(m_trk_blc1, x0, u0, y0, v0, m_excluded_hit);

  Double_t in[5];
  BuildTransportInput(x0, u0, y0, v0, delta, z_ref_in, in);
  Double_t out[4];
  if (!gD5Mtx.Transport(in, out)) return 1.0e10;

  const Double_t mu = TMath::Tan(out[1] / 1000.0);
  const Double_t mv = TMath::Tan(out[3] / 1000.0);

  const Int_t nhit = m_trk_blc2->GetNHit();
  for (Int_t i=0; i<nhit; ++i) {
    const auto* hit = m_trk_blc2->GetHit(i);
    if (hit == m_excluded_hit) continue;
    const Double_t z_hit = hit->GetZ();
    const Double_t dz = z_hit - z_ref_out;
    const Double_t x_pred = out[0] + mu * dz;
    const Double_t y_pred = out[2] + mv * dz;
    chisqr += WireResidualChi2(hit, x_pred, y_pred);
  }

  return chisqr;
}

//_____________________________________________________________________________
Double_t
D5Track::PredictLocalPos(const Double_t* par, Bool_t blc2,
                         const DCLTrackHit* hit) const
{
  const Double_t z_hit = hit->GetZ();
  Double_t x_pred = par[0] + par[1] * z_hit;
  Double_t y_pred = par[2] + par[3] * z_hit;
  if (blc2) {
    Double_t in[5];
    BuildTransportInput(par[0], par[1], par[2], par[3], par[4],
                        gD5Mtx.GetD5ZIn(), in);
    Double_t out[4];
    if (!gD5Mtx.Transport(in, out)) return TMath::QuietNaN();
    const Double_t dz = z_hit - gD5Mtx.GetD5ZOut();
    x_pred = out[0] + TMath::Tan(out[1] / 1000.0) * dz;
    y_pred = out[2] + TMath::Tan(out[3] / 1000.0) * dz;
  }
  const Double_t a = hit->GetTiltAngle() * TMath::DegToRad();
  return x_pred * TMath::Cos(a) + y_pred * TMath::Sin(a);
}

//_____________________________________________________________________________
Bool_t
D5Track::CalcExclusiveResidual(Bool_t blc2, Int_t ihit,
                               Double_t& resi, Double_t& pull)
{
  if (!m_is_fitted || static_cast<Int_t>(m_par.size()) != kNumFitPar) return false;
  const DCLocalTrack* track = blc2 ? m_trk_blc2 : m_trk_blc1;
  if (!track || ihit < 0 || ihit >= track->GetNHit()) return false;
  if (CalcNDF() - 1 < 1) return false;
  const DCLTrackHit* hit = track->GetHit(ihit);
  if (!hit) return false;

  // start from the full-fit solution: only one hit is removed, so Migrad
  // converges in a few iterations; the small call limit only cuts pathological cases
  m_excluded_hit = hit;
  std::vector<Double_t> xs;
  Double_t chi2 = 0.0;
  Int_t status = -1;
  const Bool_t ok = RunMinuit(m_par.data(), kMaxCallsExclusive, xs, chi2, status);
  m_excluded_hit = nullptr;
  if (!ok || !TMath::Finite(chi2)) return false;

  const Double_t pred = PredictLocalPos(xs.data(), blc2, hit);
  const Double_t reso = hit->GetResolution();
  if (!TMath::Finite(pred) || !(reso > 0.)) return false;
  resi = hit->GetLocalHitPos() - pred;
  pull = resi / reso;
  return TMath::Finite(resi) && TMath::Finite(pull);
}

//_____________________________________________________________________________
namespace
{
constexpr Double_t kRescueOrdinaryChi2Ndf = 100.; // chi2/ndf
constexpr Double_t kRescueGoodChi2Ndf = 10.;       // chi2/ndf
constexpr Double_t kRescueMaxMomSpan = 0.005;      // GeV/c

std::uint64_t
HitIdentityKey(const DCLTrackHit* hit)
{
  const auto layer = static_cast<std::uint64_t>(hit->GetLayer());
  const auto wire = static_cast<std::uint64_t>(hit->GetWire());
  const auto entry = static_cast<std::uint64_t>(hit->GetIndex());
  return (layer << 40) | (wire << 24) | entry;
}

Bool_t
TracksShareHit(const DCLocalTrack* a, const DCLocalTrack* b)
{
  if (!a || !b) return false;
  std::set<std::uint64_t> keys_b;
  const Int_t nb = b->GetNHit();
  for (Int_t i = 0; i < nb; ++i) {
    const auto* hit = b->GetHit(i);
    if (hit) keys_b.insert(HitIdentityKey(hit));
  }
  const Int_t na = a->GetNHit();
  for (Int_t i = 0; i < na; ++i) {
    const auto* hit = a->GetHit(i);
    if (hit && keys_b.count(HitIdentityKey(hit)))
      return true;
  }
  return false;
}

Bool_t
IsGoodBlcForRescue(const DCLocalTrack* tr, Double_t max_chi2_ndf)
{
  return tr && tr->GetNDF() > 0 && tr->GetChiSquare() < max_chi2_ndf;
}

Bool_t
IsRescueGoodPair(Double_t chi2_ndf, Double_t momentum)
{
  return TMath::Finite(chi2_ndf) && chi2_ndf < kRescueGoodChi2Ndf
    && TMath::Finite(momentum) && momentum > 0.;
}
} // namespace

//_____________________________________________________________________________
Bool_t
TryRescueBlcHypothesis(Int_t ordinary_n_blc1,
                       Int_t ordinary_n_blc2,
                       const DCLocalTrack* ordinary_blc1,
                       const DCLocalTrack* ordinary_blc2,
                       const std::vector<DCLocalTrack*>& hyp_blc1,
                       const std::vector<DCLocalTrack*>& hyp_blc2,
                       Double_t ordinary_best_chi2_ndf,
                       Double_t max_blc1_chi2_ndf,
                       Double_t max_blc2_chi2_ndf,
                       D5BlcRescueResult& out)
{
  out = D5BlcRescueResult{};
  if (ordinary_n_blc1 != 1 || ordinary_n_blc2 != 1)
    return false;
  if (!ordinary_blc1 || !ordinary_blc2)
    return false;

  const Bool_t need_rescue = !TMath::Finite(ordinary_best_chi2_ndf)
    || ordinary_best_chi2_ndf > kRescueOrdinaryChi2Ndf;
  if (!need_rescue)
    return false;

  struct Cand {
    const DCLocalTrack* blc1 = nullptr;
    const DCLocalTrack* blc2 = nullptr;
    Double_t chi2_ndf = 0.;
    Double_t momentum = 0.;
    Int_t minuit_status = 0;
    Double_t delta = 0.;
    Double_t chi2 = 0.;
    Int_t ndf = 0;
    Double_t residual_x = 0.;
    Double_t residual_y = 0.;
    Double_t mtxout_x = 0.;
    Double_t mtxout_u = 0.;
    Double_t mtxout_y = 0.;
    Double_t mtxout_v = 0.;
    Double_t fit_x0 = 0.;
    Double_t fit_u0 = 0.;
    Double_t fit_y0 = 0.;
    Double_t fit_v0 = 0.;
    Double_t d5_z_in = 0.;
    Double_t d5_z_out = 0.;
  };
  std::vector<Cand> good;
  Double_t p_min = std::numeric_limits<Double_t>::infinity();
  Double_t p_max = -std::numeric_limits<Double_t>::infinity();

  for (const auto* h1 : hyp_blc1) {
    if (!IsGoodBlcForRescue(h1, max_blc1_chi2_ndf)) continue;
    if (!TracksShareHit(h1, ordinary_blc1)) continue;
    for (const auto* h2 : hyp_blc2) {
      if (!IsGoodBlcForRescue(h2, max_blc2_chi2_ndf)) continue;
      if (!TracksShareHit(h2, ordinary_blc2)) continue;
      D5Track d5tr(h1, h2);
      if (!d5tr.CalcMomentum()) continue;
      const Double_t chi = d5tr.GetD5Chi2Ndf();
      const Double_t mom = d5tr.GetMomentum();
      if (!IsRescueGoodPair(chi, mom)) continue;
      p_min = std::min(p_min, mom);
      p_max = std::max(p_max, mom);
      Cand c;
      c.blc1 = h1;
      c.blc2 = h2;
      c.chi2_ndf = chi;
      c.momentum = mom;
      c.minuit_status = d5tr.GetMinuitStatus();
      c.delta = d5tr.GetDelta();
      c.chi2 = d5tr.GetD5Chi2();
      c.ndf = d5tr.GetD5Ndf();
      c.residual_x = d5tr.GetResidualX();
      c.residual_y = d5tr.GetResidualY();
      c.mtxout_x = d5tr.GetMtxoutX();
      c.mtxout_u = d5tr.GetMtxoutU();
      c.mtxout_y = d5tr.GetMtxoutY();
      c.mtxout_v = d5tr.GetMtxoutV();
      c.fit_x0 = d5tr.GetFitX0();
      c.fit_u0 = d5tr.GetFitU0();
      c.fit_y0 = d5tr.GetFitY0();
      c.fit_v0 = d5tr.GetFitV0();
      c.d5_z_in = d5tr.GetD5ZIn();
      c.d5_z_out = d5tr.GetD5ZOut();
      good.push_back(c);
    }
  }

  if (good.empty())
    return false;
  if (!(p_max - p_min <= kRescueMaxMomSpan))
    return false;

  std::size_t best = 0;
  for (std::size_t k = 1; k < good.size(); ++k) {
    const auto& a = good[k];
    const auto& b = good[best];
    if (a.chi2_ndf != b.chi2_ndf) {
      if (a.chi2_ndf < b.chi2_ndf) best = k;
    } else if (a.minuit_status != b.minuit_status) {
      if (a.minuit_status < b.minuit_status) best = k;
    }
  }

  const auto& sel = good[best];
  out.adopted = true;
  out.blc1 = sel.blc1;
  out.blc2 = sel.blc2;
  out.delta = sel.delta;
  out.momentum = sel.momentum;
  out.chi2 = sel.chi2;
  out.ndf = sel.ndf;
  out.chi2_ndf = sel.chi2_ndf;
  out.minuit_status = sel.minuit_status;
  out.residual_x = sel.residual_x;
  out.residual_y = sel.residual_y;
  out.mtxout_x = sel.mtxout_x;
  out.mtxout_u = sel.mtxout_u;
  out.mtxout_y = sel.mtxout_y;
  out.mtxout_v = sel.mtxout_v;
  out.fit_x0 = sel.fit_x0;
  out.fit_u0 = sel.fit_u0;
  out.fit_y0 = sel.fit_y0;
  out.fit_v0 = sel.fit_v0;
  out.d5_z_in = sel.d5_z_in;
  out.d5_z_out = sel.d5_z_out;
  return true;
}
