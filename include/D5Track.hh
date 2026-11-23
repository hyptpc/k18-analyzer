// -*- C++ -*-

#ifndef D5_TRACK_HH
#define D5_TRACK_HH

#include <TString.h>
#include <vector>

#include "D5TransMatrix.hh"

class DCLocalTrack;
class DCLTrackHit;

namespace ROOT {
namespace Minuit2 {
class Minuit2Minimizer;
}
}

//_____________________________________________________________________________
class D5Track
{
public:
  static const TString& ClassName();
  D5Track(const DCLocalTrack* blc1, const DCLocalTrack* blc2);
  ~D5Track();

private:
  D5Track();
  D5Track(const D5Track&);
  D5Track& operator=(const D5Track&);

private:
  const DCLocalTrack* m_trk_blc1;
  const DCLocalTrack* m_trk_blc2;

  Bool_t   m_is_fitted;
  Double_t m_delta;
  Double_t m_momentum;
  Double_t m_d5_chi2;
  Int_t    m_d5_ndf;
  Int_t    m_minuit_status;
  Bool_t   m_cov_valid;
  Int_t    m_cov_status;
  Double_t m_param_cov[25]; // row-major 5x5: (x,u,y,v,delta)

  Double_t m_fit_x0;
  Double_t m_fit_u0;
  Double_t m_fit_y0;
  Double_t m_fit_v0;

  Double_t m_p0;

  Double_t m_mtxout_x;
  Double_t m_mtxout_u; // dx/dz (same as BLC), not mrad
  Double_t m_mtxout_y;
  Double_t m_mtxout_v; // dy/dz (same as BLC), not mrad

  std::vector<Double_t> m_par;

  // hit left out of the chi2 (exclusive refit); nullptr for the normal fit
  const DCLTrackHit* m_excluded_hit;

public:
  Bool_t   CalcMomentum();
  Bool_t   IsFitted() const { return m_is_fitted; }

  Double_t GetDelta() const { return m_delta; }
  Double_t GetMomentum() const { return m_momentum; }
  Double_t GetD5Chi2() const { return m_d5_chi2; }
  Int_t    GetD5Ndf() const { return m_d5_ndf; }
  Int_t    GetMinuitStatus() const { return m_minuit_status; }
  Bool_t   CovValid() const { return m_cov_valid; }
  Int_t    CovStatus() const { return m_cov_status; }
  // Fit-parameter covariance in (x,u,y,v,delta); valid only when CovValid().
  const Double_t* ParamCov() const { return m_param_cov; }
  Double_t ParamCov(Int_t i, Int_t j) const;
  Double_t GetD5Chi2Ndf() const
  {
    return m_d5_ndf > 0 ? m_d5_chi2 / static_cast<Double_t>(m_d5_ndf) : -1.0;
  }

  Double_t GetFitX0() const { return m_fit_x0; }
  Double_t GetFitU0() const { return m_fit_u0; }
  Double_t GetFitY0() const { return m_fit_y0; }
  Double_t GetFitV0() const { return m_fit_v0; }

  const DCLocalTrack* GetTrkBlc1() const { return m_trk_blc1; }
  const DCLocalTrack* GetTrkBlc2() const { return m_trk_blc2; }

  Double_t GetMtxoutX() const { return m_mtxout_x; }
  Double_t GetMtxoutU() const { return m_mtxout_u; } // dx/dz (BLC)
  Double_t GetMtxoutY() const { return m_mtxout_y; }
  Double_t GetMtxoutV() const { return m_mtxout_v; } // dy/dz (BLC)

  Double_t GetD5ZIn() const;
  Double_t GetD5ZOut() const;

  Double_t GetResidualX() const;
  Double_t GetResidualY() const;

  Double_t   operator()(const Double_t* par);

  // Exclusive refit: leave hit ihit of BLC1 (blc2=false) or BLC2 out, refit from the
  // full-fit solution and return the residual of that hit and residual / Res.
  // Returns false (nothing filled) when not fitted, ndf < 1, Minuit fails or not finite.
  // The full-fit results are not changed.
  Bool_t     CalcExclusiveResidual(Bool_t blc2, Int_t ihit,
                                   Double_t& resi, Double_t& pull);

private:
  static constexpr Int_t kNumFitPar = 5;

  static constexpr UInt_t kMaxCallsFull = 1000000;
  static constexpr UInt_t kMaxCallsExclusive = 10000;

  Int_t      CalcNDF() const;
  void       SetupMinuitVariables(ROOT::Minuit2::Minuit2Minimizer& minimizer,
                                  const Double_t* start) const;
  // Optional cov_* outs: filled only when non-null. Exclusive refit passes nullptr.
  Bool_t     RunMinuit(const Double_t* start, UInt_t max_calls,
                       std::vector<Double_t>& xs, Double_t& chi2, Int_t& status,
                       Double_t* cov25 = nullptr, Int_t* cov_status = nullptr,
                       Bool_t* cov_valid = nullptr);
  Double_t   PredictLocalPos(const Double_t* par, Bool_t blc2,
                             const DCLTrackHit* hit) const;
  void       ReadFitParameters(const Double_t* xs);
  Double_t   CalcChi2(const Double_t* par);
};

//_____________________________________________________________________________
inline const TString&
D5Track::ClassName()
{
  static TString s_name("D5Track");
  return s_name;
}

// Limited BLC alternate-hypothesis rescue for D5 (single-track events).
// Adopted tracks are pointers into the hypothesis containers (not owned here).
struct D5BlcRescueResult
{
  Bool_t adopted = false;
  const DCLocalTrack* blc1 = nullptr;
  const DCLocalTrack* blc2 = nullptr;
  Double_t delta = 0.;
  Double_t momentum = 0.;
  Double_t chi2 = 0.;
  Int_t ndf = 0;
  Double_t chi2_ndf = 0.;
  Int_t minuit_status = -1;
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

// ordinary_best_chi2_ndf: NaN if no ordinary D5 pair.
// Requires ordinary_n_blc1 == ordinary_n_blc2 == 1. Thresholds in GeV/c / chi2/ndf.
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
                       D5BlcRescueResult& out);

#endif
