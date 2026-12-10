// -*- C++ -*-

#ifndef HSTRACK_HH
#define HSTRACK_HH

#include <vector>

#include <Rtypes.h>
#include <TVector3.h>

class HSTrack
{
public:
  enum Status {
    kInit = 0,
    kPassed,
    kNoField,
    kInvalidInput,
    kExceedMaxStep,
    nStatus
  };

  // Start-state / plane-state size: (x, y, u, v).
  static constexpr Int_t kStateDim = 4;
  // RK CordParameter size: (x, y, u, v, q) with q = kShsMapChargeSign * charge / p.
  static constexpr Int_t kJacCols = 5;

  // start_z is required (HypTPC frame [mm]); (x,y,u,v) are at this plane.
  HSTrack(Double_t xout, Double_t yout,
          Double_t uout, Double_t vout, Double_t start_z, Double_t p);

  static HSTrack GlobalToHypTPC(Double_t x_global, Double_t y_global,
                                Double_t u_global, Double_t v_global,
                                Double_t z_global, Double_t p);

  // Default false: legacy 10 mm VP grid + pad-required filter (other users).
  // true: 1 mm VP in target z-band (incl. Z_TARGET) and keep padless VPs there.
  void EnableDenseTargetVP(Bool_t enable = true) { m_dense_target_vp = enable; }
  Bool_t DenseTargetVP() const { return m_dense_target_vp; }

  // RK start z in the HypTPC frame [mm]; constructor (x,y,u,v) are at this plane.
  Double_t StartZ() const { return m_start_z; }

  // Beam charge (±1). Default -1. q = kShsMapChargeSign * charge / p in Propagate.
  void SetCharge(Int_t charge) { m_charge = charge; }
  Int_t Charge() const { return m_charge; }

  // Optional start covariance in HypTPC-local (x,y,u,v,q), row-major 5x5.
  // Call before Propagate(). Cleared by ClearStartCov().
  void ClearStartCov();
  Bool_t SetStartCovXYUVQ(const Double_t cov5x5[25]);
  Bool_t StartCovValid() const { return m_start_cov_valid; }

  Bool_t Propagate();

  Int_t StatusCode() const { return m_status; }
  Bool_t IsPassed() const { return m_status == kPassed; }

  const std::vector<TVector3>& VPPosition() const { return m_vp_position; }
  const std::vector<TVector3>& VPMomentum() const { return m_vp_momentum; }

  std::vector<Double_t> VPX() const;
  std::vector<Double_t> VPY() const;
  std::vector<Double_t> VPZ() const;
  std::vector<Double_t> VPU() const;
  std::vector<Double_t> VPV() const;
  std::vector<Double_t> VPP() const;

  // (x,y,u,v) and 4x4 cov at the VP nearest to z (within tol_mm).
  // Requires Propagate() success and a valid start cov for CovXYUVAtZ.
  Bool_t StateXYUVAtZ(Double_t z, Double_t state[kStateDim],
                      Double_t tol_mm = 0.6) const;
  Bool_t CovXYUVAtZ(Double_t z, Double_t cov4x4[16],
                    Double_t tol_mm = 0.6) const;

  // Legacy / default VP z list (no dense target band).
  static const std::vector<Double_t>& VPZPlanes();

private:
  void ClearResults();
  void FillInvalidResults();
  const std::vector<Double_t>& ActiveVPZPlanes() const;
  Int_t FindVPIndex(Double_t z, Double_t tol_mm) const;

  Double_t m_xout;
  Double_t m_yout;
  Double_t m_uout;
  Double_t m_vout;
  Double_t m_momentum;
  Double_t m_start_z;
  Int_t m_charge;
  Int_t m_status;
  Bool_t m_dense_target_vp;

  Bool_t m_start_cov_valid;
  Double_t m_start_cov[25]; // (x,y,u,v,q)

  std::vector<TVector3> m_vp_position;
  std::vector<TVector3> m_vp_momentum;
  // Per-VP Jacobian d(x,y,u,v)/d(x0,y0,u0,v0,q), row-major 4x5.
  std::vector<Double_t> m_vp_jac;
};

// D5 ParamCov (x,u,y,v,delta) → HypTPC-local start cov (x,y,u,v,q).
// q = kShsMapChargeSign * charge / p with p = p0*(1+delta/100).
Bool_t
HSTrackBuildStartCovFromD5Param(
  Double_t fit_x0,
  Double_t fit_u0,
  Double_t fit_y0,
  Double_t fit_v0,
  Double_t delta,
  Double_t p0,
  Double_t z_ref_in,
  Double_t z_out_global,
  Int_t charge,
  const Double_t param_cov[25],
  Double_t start_cov_xyuvq[25]
);

#endif
