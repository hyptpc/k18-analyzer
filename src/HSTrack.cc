// -*- C++ -*-

#include "HSTrack.hh"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>

#include <TMath.h>

#include "D5TransMatrix.hh"
#include "DCGeomMan.hh"
#include "FieldMan.hh"
#include "RungeKuttaUtilities.hh"
#include "ThreeVector.hh"
#include "TPCPadHelper.hh"

namespace
{
const Double_t kInvalidVal = -9999.;
const Double_t kHSStepZ =   10.;
const Int_t    kMaxStep = 10000;
const Bool_t   kPrintVPHSField = false;

// RK q = kShsMapChargeSign * charge / p (FieldMan SHS map).
constexpr Double_t kShsMapChargeSign = -1.;

constexpr Int_t kJacRows = HSTrack::kStateDim;
constexpr Int_t kJacCols = HSTrack::kJacCols;
constexpr Int_t kJacSize = kJacRows * kJacCols;

// Legacy TPCHS / default sampling: upstream residuals + 10 mm through TPC.
const std::vector<Double_t>& VPZPlanesImpl()
{
  static const std::vector<Double_t> planes = [] {
    std::vector<Double_t> out = {-243., -235., -225., -214., -206.};
    for (Double_t z = -196.; z <= 244.; z += 10.) out.push_back(z);
    out.push_back(250.);
    return out;
  }();
  return planes;
}

// Kp option: same as standard outside the target band; 1 mm inside
// [Z_TARGET - TARGET_RADIUS, Z_TARGET + TARGET_RADIUS], always include Z_TARGET.
const std::vector<Double_t>& VPZPlanesDenseTarget()
{
  static const std::vector<Double_t> planes = [] {
    const Double_t z_lo = tpc::Z_TARGET - tpc::TARGET_RADIUS;
    const Double_t z_hi = tpc::Z_TARGET + tpc::TARGET_RADIUS;
    std::vector<Double_t> out = {-243., -235., -225., -214., -206.};
    for (Double_t z = -196.; z <= 244. + 1.e-9; z += 10.) {
      if (z >= z_lo - 1.e-9 && z <= z_hi + 1.e-9)
        continue;
      out.push_back(z);
    }
    for (Double_t z = z_lo; z <= z_hi + 1.e-9; z += 1.)
      out.push_back(z);
    out.push_back(tpc::Z_TARGET);
    out.push_back(250.);
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end(),
                          [](Double_t a, Double_t b) {
                            return TMath::Abs(a - b) < 1.e-6;
                          }),
              out.end());
    return out;
  }();
  return planes;
}

Bool_t IsInvalidVector(const TVector3& v)
{
  return v.X() == kInvalidVal && v.Y() == kInvalidVal && v.Z() == kInvalidVal;
}

void
FillJacFromPoint(const RKTrajectoryPoint& pt, Double_t jac[kJacSize])
{
  // Rows: x,y,u,v ; cols: x0,y0,u0,v0,q
  jac[0 * kJacCols + 0] = pt.dXdX();
  jac[0 * kJacCols + 1] = pt.dXdY();
  jac[0 * kJacCols + 2] = pt.dXdU();
  jac[0 * kJacCols + 3] = pt.dXdV();
  jac[0 * kJacCols + 4] = pt.dXdQ();
  jac[1 * kJacCols + 0] = pt.dYdX();
  jac[1 * kJacCols + 1] = pt.dYdY();
  jac[1 * kJacCols + 2] = pt.dYdU();
  jac[1 * kJacCols + 3] = pt.dYdV();
  jac[1 * kJacCols + 4] = pt.dYdQ();
  jac[2 * kJacCols + 0] = pt.dUdX();
  jac[2 * kJacCols + 1] = pt.dUdY();
  jac[2 * kJacCols + 2] = pt.dUdU();
  jac[2 * kJacCols + 3] = pt.dUdV();
  jac[2 * kJacCols + 4] = pt.dUdQ();
  jac[3 * kJacCols + 0] = pt.dVdX();
  jac[3 * kJacCols + 1] = pt.dVdY();
  jac[3 * kJacCols + 2] = pt.dVdU();
  jac[3 * kJacCols + 3] = pt.dVdV();
  jac[3 * kJacCols + 4] = pt.dVdQ();
}

void
LerpJac(const Double_t a[kJacSize], const Double_t b[kJacSize],
        Double_t f, Double_t out[kJacSize])
{
  for (Int_t i = 0; i < kJacSize; ++i)
    out[i] = a[i] + f * (b[i] - a[i]);
}

void
MulJCJT(const Double_t jac[kJacSize], const Double_t cov5[25],
        Double_t cov4[16])
{
  // C4 = J (4x5) * C5 (5x5) * J^T
  Double_t jc[kJacRows * kJacCols];
  for (Int_t i = 0; i < kJacRows; ++i) {
    for (Int_t j = 0; j < kJacCols; ++j) {
      Double_t sum = 0.;
      for (Int_t k = 0; k < kJacCols; ++k)
        sum += jac[i * kJacCols + k] * cov5[k * kJacCols + j];
      jc[i * kJacCols + j] = sum;
    }
  }
  for (Int_t i = 0; i < kJacRows; ++i) {
    for (Int_t j = 0; j < kJacRows; ++j) {
      Double_t sum = 0.;
      for (Int_t k = 0; k < kJacCols; ++k)
        sum += jc[i * kJacCols + k] * jac[j * kJacCols + k];
      cov4[i * kJacRows + j] = sum;
    }
  }
  for (Int_t i = 0; i < kJacRows; ++i) {
    for (Int_t j = i + 1; j < kJacRows; ++j) {
      const Double_t sym = 0.5 * (cov4[i * kJacRows + j] + cov4[j * kJacRows + i]);
      cov4[i * kJacRows + j] = sym;
      cov4[j * kJacRows + i] = sym;
    }
  }
}

// Global mtxout (x,y,u,v) + p → HypTPC-local (x,y,u,v,q).
Bool_t
GlobalMtxToLocalXYUVQ(
  Double_t x_g, Double_t y_g, Double_t u_g, Double_t v_g, Double_t z_g,
  Double_t p, Int_t charge, Double_t local[5]
)
{
  if (!(p > 0.) || !std::isfinite(p) || (charge != -1 && charge != 1))
    return false;
  auto& geom = DCGeomMan::GetInstance();
  const ThreeVector pos_local
    = geom.Global2LocalPos("HypTPC", ThreeVector(x_g, y_g, z_g));
  const ThreeVector dir_local
    = geom.Global2LocalDir("HypTPC", ThreeVector(u_g, v_g, 1.));
  Double_t u_local = u_g;
  Double_t v_local = v_g;
  if (TMath::Abs(dir_local.z()) > 1.e-12) {
    u_local = dir_local.x() / dir_local.z();
    v_local = dir_local.y() / dir_local.z();
  }
  local[0] = pos_local.x();
  local[1] = pos_local.y();
  local[2] = u_local;
  local[3] = v_local;
  local[4] = kShsMapChargeSign * static_cast<Double_t>(charge) / p;
  for (Int_t i = 0; i < 5; ++i) {
    if (!std::isfinite(local[i]))
      return false;
  }
  return true;
}

Bool_t
MtxoutFromFitTheta(
  const Double_t theta[5], Double_t z_ref_in,
  Double_t mtx[4]
)
{
  auto& mtx_man = D5TransMatrix::GetInstance();
  if (!mtx_man.IsReady())
    return false;
  Double_t in[5];
  in[0] = theta[0] + theta[1] * z_ref_in;
  in[1] = TMath::ATan(theta[1]) * 1000.0;
  in[2] = theta[2] + theta[3] * z_ref_in;
  in[3] = TMath::ATan(theta[3]) * 1000.0;
  in[4] = theta[4];
  Double_t out[4];
  if (!mtx_man.Transport(in, out))
    return false;
  mtx[0] = out[0];
  mtx[1] = TMath::Tan(out[1] / 1000.0);
  mtx[2] = out[2];
  mtx[3] = TMath::Tan(out[3] / 1000.0);
  for (Int_t i = 0; i < 4; ++i) {
    if (!TMath::Finite(mtx[i]))
      return false;
  }
  return true;
}
}

//_____________________________________________________________________________
HSTrack::HSTrack(Double_t xout, Double_t yout,
                 Double_t uout, Double_t vout, Double_t start_z, Double_t p)
  : m_xout(xout),
    m_yout(yout),
    m_uout(uout),
    m_vout(vout),
    m_momentum(p),
    m_start_z(start_z),
    m_charge(-1),
    m_status(kInit),
    m_dense_target_vp(false),
    m_start_cov_valid(false),
    m_vp_position(),
    m_vp_momentum(),
    m_vp_jac()
{
  std::memset(m_start_cov, 0, sizeof(m_start_cov));
  FillInvalidResults();
}

//_____________________________________________________________________________
void
HSTrack::ClearStartCov()
{
  m_start_cov_valid = false;
  std::memset(m_start_cov, 0, sizeof(m_start_cov));
}

//_____________________________________________________________________________
Bool_t
HSTrack::SetStartCovXYUVQ(const Double_t cov5x5[25])
{
  ClearStartCov();
  if (!cov5x5)
    return false;
  for (Int_t i = 0; i < 25; ++i) {
    if (!std::isfinite(cov5x5[i]))
      return false;
    m_start_cov[i] = cov5x5[i];
  }
  m_start_cov_valid = true;
  return true;
}

//_____________________________________________________________________________
HSTrack
HSTrack::GlobalToHypTPC(
  Double_t x_global,
  Double_t y_global,
  Double_t u_global,
  Double_t v_global,
  Double_t z_global,
  Double_t p
)
{
  auto& geom = DCGeomMan::GetInstance();
  const ThreeVector pos_local
    = geom.Global2LocalPos("HypTPC",
                           ThreeVector(x_global, y_global, z_global));
  const ThreeVector dir_local
    = geom.Global2LocalDir("HypTPC",
                           ThreeVector(u_global, v_global, 1.));

  Double_t u_local = u_global;
  Double_t v_local = v_global;
  if (TMath::Abs(dir_local.z()) > 1.e-12) {
    u_local = dir_local.x() / dir_local.z();
    v_local = dir_local.y() / dir_local.z();
  }

  return HSTrack(pos_local.x(), pos_local.y(), u_local, v_local,
                 pos_local.z(), p);
}

//_____________________________________________________________________________
const std::vector<Double_t>&
HSTrack::VPZPlanes()
{
  return VPZPlanesImpl();
}

//_____________________________________________________________________________
const std::vector<Double_t>&
HSTrack::ActiveVPZPlanes() const
{
  return m_dense_target_vp ? VPZPlanesDenseTarget() : VPZPlanesImpl();
}

//_____________________________________________________________________________
void
HSTrack::ClearResults()
{
  m_vp_position.clear();
  m_vp_momentum.clear();
  m_vp_jac.clear();
}

//_____________________________________________________________________________
void
HSTrack::FillInvalidResults()
{
  ClearResults();
  const auto& planes = ActiveVPZPlanes();
  m_vp_position.assign(planes.size(), TVector3(kInvalidVal, kInvalidVal, kInvalidVal));
  m_vp_momentum.assign(planes.size(), TVector3(kInvalidVal, kInvalidVal, kInvalidVal));
  m_vp_jac.assign(planes.size() * kJacSize, 0.);
}

//_____________________________________________________________________________
Bool_t
HSTrack::Propagate()
{
  FillInvalidResults();
  m_status = kInit;

  if(!FieldMan::GetInstance().IsReady()){
    m_status = kNoField;
    return false;
  }
  if(m_momentum <= 0. || !std::isfinite(m_momentum) ||
     !std::isfinite(m_xout) || !std::isfinite(m_yout) ||
     !std::isfinite(m_uout) || !std::isfinite(m_vout) ||
     !std::isfinite(m_start_z) ||
     (m_charge != -1 && m_charge != 1)){
    m_status = kInvalidInput;
    return false;
  }

  const auto& planes = ActiveVPZPlanes();
  // Start at (x,y,u,v) on m_start_z (HypTPC frame; K18 VO is at -1149.7).
  // Jacobian seed is identity in (x,y,u,v,q).
  const RKCordParameter ini(m_xout, m_yout, m_start_z, m_uout, m_vout,
                            kShsMapChargeSign * static_cast<Double_t>(m_charge)
                              / m_momentum);
  RKTrajectoryPoint prev(ini,
                         1., 0., 0., 0., 0.,
                         0., 1., 0., 0., 0.,
                         0., 0., 1., 0., 0.,
                         0., 0., 0., 1., 0.,
                         0.);

  std::size_t ivp = 0;
  for(Int_t istep=0; istep<kMaxStep && ivp<planes.size(); ++istep){
    const RKTrajectoryPoint next = RK::PropagateOnce(kHSStepZ, prev);
    const ThreeVector pos1 = prev.PositionInGlobal();
    const ThreeVector pos2 = next.PositionInGlobal();
    Double_t jac1[kJacSize];
    Double_t jac2[kJacSize];
    FillJacFromPoint(prev, jac1);
    FillJacFromPoint(next, jac2);

    while(ivp<planes.size() &&
          (pos1.z() - planes[ivp])*(pos2.z() - planes[ivp]) <= 0.){
      const Double_t denom = pos2.z() - pos1.z();
      if(TMath::Abs(denom) < 1.e-9)
        break;
      const Double_t f = (planes[ivp] - pos1.z())/denom;
      const ThreeVector mom1 = prev.MomentumInGlobal();
      const ThreeVector mom2 = next.MomentumInGlobal();
      const ThreeVector pos = pos1 + f*(pos2 - pos1);
      const ThreeVector mom = mom1 + f*(mom2 - mom1);
      m_vp_position[ivp].SetXYZ(pos.x(), pos.y(), planes[ivp]);
      m_vp_momentum[ivp].SetXYZ(mom.x(), mom.y(), mom.z());
      Double_t jac_f[kJacSize];
      LerpJac(jac1, jac2, f, jac_f);
      for (Int_t i = 0; i < kJacSize; ++i)
        m_vp_jac[ivp * kJacSize + i] = jac_f[i];
      if(kPrintVPHSField){
        const ThreeVector field = FieldMan::GetInstance().GetField(pos);
        std::cout << "[HSTrack] VPHS" << ivp+1
                  << " pos=(" << pos.x() << ", " << pos.y()
                  << ", " << planes[ivp] << ")"
                  << " B=(" << field.x() << ", " << field.y()
                  << ", " << field.z() << ")"
                  << std::endl;
      }
      ++ivp;
    }
    prev = next;
  }

  if (ivp == planes.size()) {
    std::vector<TVector3> valid_position;
    std::vector<TVector3> valid_momentum;
    std::vector<Double_t> valid_jac;
    valid_position.reserve(m_vp_position.size());
    valid_momentum.reserve(m_vp_momentum.size());
    valid_jac.reserve(m_vp_jac.size());
    for (std::size_t i = 0; i < m_vp_position.size(); ++i) {
      const TVector3& pos = m_vp_position[i];
      const Bool_t in_target_band =
        TMath::Abs(pos.Z() - tpc::Z_TARGET) <= tpc::TARGET_RADIUS + 1.e-6;
      // Default: require an actual pad (skip inter-layer gaps).
      // Dense-target mode: keep padless VPs inside the target band (beam @ vtx).
      if (!(m_dense_target_vp && in_target_band)
          && tpc::FindPadID(pos.Z(), pos.X()) < 0)
        continue;
      valid_position.push_back(pos);
      valid_momentum.push_back(m_vp_momentum[i]);
      valid_jac.insert(valid_jac.end(),
                       m_vp_jac.begin() + static_cast<Long64_t>(i * kJacSize),
                       m_vp_jac.begin() + static_cast<Long64_t>((i + 1) * kJacSize));
    }
    m_vp_position.swap(valid_position);
    m_vp_momentum.swap(valid_momentum);
    m_vp_jac.swap(valid_jac);
  }
  m_status = (ivp == planes.size()) ? kPassed : kExceedMaxStep;
  return IsPassed();
}

//_____________________________________________________________________________
Int_t
HSTrack::FindVPIndex(Double_t z, Double_t tol_mm) const
{
  Int_t best = -1;
  Double_t best_dz = std::numeric_limits<Double_t>::max();
  for (std::size_t i = 0; i < m_vp_position.size(); ++i) {
    if (IsInvalidVector(m_vp_position[i]))
      continue;
    const Double_t dz = TMath::Abs(m_vp_position[i].Z() - z);
    if (dz < best_dz) {
      best_dz = dz;
      best = static_cast<Int_t>(i);
    }
  }
  if (best < 0 || best_dz > tol_mm)
    return -1;
  return best;
}

//_____________________________________________________________________________
Bool_t
HSTrack::StateXYUVAtZ(Double_t z, Double_t state[kStateDim], Double_t tol_mm) const
{
  if (!state || !IsPassed())
    return false;
  const Int_t ivp = FindVPIndex(z, tol_mm);
  if (ivp < 0)
    return false;
  const TVector3& pos = m_vp_position[ivp];
  const TVector3& mom = m_vp_momentum[ivp];
  if (IsInvalidVector(pos) || IsInvalidVector(mom) || TMath::Abs(mom.Z()) < 1.e-12)
    return false;
  state[0] = pos.X();
  state[1] = pos.Y();
  state[2] = mom.X() / mom.Z();
  state[3] = mom.Y() / mom.Z();
  for (Int_t i = 0; i < kStateDim; ++i) {
    if (!std::isfinite(state[i]))
      return false;
  }
  return true;
}

//_____________________________________________________________________________
Bool_t
HSTrack::CovXYUVAtZ(Double_t z, Double_t cov4x4[16], Double_t tol_mm) const
{
  if (!cov4x4 || !IsPassed() || !m_start_cov_valid)
    return false;
  const Int_t ivp = FindVPIndex(z, tol_mm);
  if (ivp < 0)
    return false;
  if (m_vp_jac.size() < static_cast<std::size_t>((ivp + 1) * kJacSize))
    return false;
  MulJCJT(&m_vp_jac[ivp * kJacSize], m_start_cov, cov4x4);
  for (Int_t i = 0; i < 16; ++i) {
    if (!std::isfinite(cov4x4[i]))
      return false;
  }
  return true;
}

//_____________________________________________________________________________
std::vector<Double_t>
HSTrack::VPX() const
{
  std::vector<Double_t> out;
  out.reserve(m_vp_position.size());
  for(const auto& pos : m_vp_position) out.push_back(pos.X());
  return out;
}

//_____________________________________________________________________________
std::vector<Double_t>
HSTrack::VPY() const
{
  std::vector<Double_t> out;
  out.reserve(m_vp_position.size());
  for(const auto& pos : m_vp_position) out.push_back(pos.Y());
  return out;
}

//_____________________________________________________________________________
std::vector<Double_t>
HSTrack::VPZ() const
{
  std::vector<Double_t> out;
  out.reserve(m_vp_position.size());
  for(const auto& pos : m_vp_position) out.push_back(pos.Z());
  return out;
}

//_____________________________________________________________________________
std::vector<Double_t>
HSTrack::VPU() const
{
  std::vector<Double_t> out;
  out.reserve(m_vp_momentum.size());
  for(const auto& mom : m_vp_momentum)
    out.push_back(!IsInvalidVector(mom) && mom.Z() != 0. ? mom.X()/mom.Z() : kInvalidVal);
  return out;
}

//_____________________________________________________________________________
std::vector<Double_t>
HSTrack::VPV() const
{
  std::vector<Double_t> out;
  out.reserve(m_vp_momentum.size());
  for(const auto& mom : m_vp_momentum)
    out.push_back(!IsInvalidVector(mom) && mom.Z() != 0. ? mom.Y()/mom.Z() : kInvalidVal);
  return out;
}

//_____________________________________________________________________________
std::vector<Double_t>
HSTrack::VPP() const
{
  std::vector<Double_t> out;
  out.reserve(m_vp_momentum.size());
  for(const auto& mom : m_vp_momentum)
    out.push_back(!IsInvalidVector(mom) ? mom.Mag() : kInvalidVal);
  return out;
}

//_____________________________________________________________________________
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
)
{
  if (!param_cov || !start_cov_xyuvq)
    return false;
  if (!(p0 > 0.) || !std::isfinite(p0) || (charge != -1 && charge != 1))
    return false;
  for (Int_t i = 0; i < 25; ++i) {
    if (!std::isfinite(param_cov[i]))
      return false;
  }

  const Double_t theta0[5] = {fit_x0, fit_u0, fit_y0, fit_v0, delta};
  const Double_t kJacStep[5] = {1.e-2, 1.e-5, 1.e-2, 1.e-5, 1.e-3};
  Double_t jac[5 * 5]; // d(x,y,u,v,q)_local / d(x0,u0,y0,v0,delta)

  for (Int_t j = 0; j < 5; ++j) {
    Double_t th_p[5];
    Double_t th_m[5];
    for (Int_t k = 0; k < 5; ++k) {
      th_p[k] = theta0[k];
      th_m[k] = theta0[k];
    }
    th_p[j] += kJacStep[j];
    th_m[j] -= kJacStep[j];

    Double_t mtx_p[4];
    Double_t mtx_m[4];
    if (!MtxoutFromFitTheta(th_p, z_ref_in, mtx_p)
        || !MtxoutFromFitTheta(th_m, z_ref_in, mtx_m))
      return false;
    const Double_t p_p = p0 * (1.0 + th_p[4] / 100.0);
    const Double_t p_m = p0 * (1.0 + th_m[4] / 100.0);
    Double_t loc_p[5];
    Double_t loc_m[5];
    if (!GlobalMtxToLocalXYUVQ(mtx_p[0], mtx_p[2], mtx_p[1], mtx_p[3],
                               z_out_global, p_p, charge, loc_p)
        || !GlobalMtxToLocalXYUVQ(mtx_m[0], mtx_m[2], mtx_m[1], mtx_m[3],
                                  z_out_global, p_m, charge, loc_m))
      return false;
    const Double_t inv_2h = 0.5 / kJacStep[j];
    for (Int_t i = 0; i < 5; ++i)
      jac[i * 5 + j] = (loc_p[i] - loc_m[i]) * inv_2h;
  }

  // Reorder ParamCov from (x,u,y,v,delta) to match jac columns (same order).
  Double_t jc[5 * 5];
  for (Int_t i = 0; i < 5; ++i) {
    for (Int_t j = 0; j < 5; ++j) {
      Double_t sum = 0.;
      for (Int_t k = 0; k < 5; ++k)
        sum += jac[i * 5 + k] * param_cov[k * 5 + j];
      jc[i * 5 + j] = sum;
    }
  }
  for (Int_t i = 0; i < 5; ++i) {
    for (Int_t j = 0; j < 5; ++j) {
      Double_t sum = 0.;
      for (Int_t k = 0; k < 5; ++k)
        sum += jc[i * 5 + k] * jac[j * 5 + k];
      start_cov_xyuvq[i * 5 + j] = sum;
    }
  }
  for (Int_t i = 0; i < 5; ++i) {
    for (Int_t j = i + 1; j < 5; ++j) {
      const Double_t sym = 0.5 * (start_cov_xyuvq[i * 5 + j]
                                  + start_cov_xyuvq[j * 5 + i]);
      start_cov_xyuvq[i * 5 + j] = sym;
      start_cov_xyuvq[j * 5 + i] = sym;
    }
  }
  for (Int_t i = 0; i < 25; ++i) {
    if (!std::isfinite(start_cov_xyuvq[i]))
      return false;
  }
  return true;
}
