// -*- C++ -*-

#include "HtofPid.hh"

#include <algorithm>

#include <TMath.h>

#include "Kinematics.hh"
#include "MathTools.hh"

namespace
{
const Double_t qnan = TMath::QuietNaN();

// TOF path normalization length [mm]: nsigma_path = nsigma * L / TOF_PATH_NORM_MM.
constexpr Double_t TOF_PATH_NORM_MM = 500.;
}

//_____________________________________________________________________________
HtofPid::Result::Result()
{
  for (Int_t i = 0; i < kNHypothesis; ++i) {
    nsigma_path[i] = qnan;
    logL_dedx[i] = logL_tof[i] = logL_combined[i] = qnan;
  }
}

//_____________________________________________________________________________
HtofPid::HtofPid()
{
}

//_____________________________________________________________________________
HtofPid::~HtofPid()
{
}

//_____________________________________________________________________________
Bool_t
HtofPid::Load()
{
  return true;
}

//_____________________________________________________________________________
Double_t
HtofPid::HypothesisDedxNsigma(
  Int_t hypothesis,
  Double_t dedx,
  Double_t poq
) const
{
  if (hypothesis == kPion) return Kinematics::HypTPCdEdxNsigmaPion(dedx, poq);
  if (hypothesis == kKaon) return Kinematics::HypTPCdEdxNsigmaKaon(dedx, poq);
  return Kinematics::HypTPCdEdxNsigmaProton(dedx, poq);
}

//_____________________________________________________________________________
Double_t
HtofPid::HypothesisTofNsigma(
  Int_t hypothesis,
  Double_t poq,
  Double_t length,
  Double_t tof
) const
{
  if (hypothesis == kPion) return Kinematics::HypTPCHTOFNsigmaPion(poq, length, tof);
  if (hypothesis == kKaon) return Kinematics::HypTPCHTOFNsigmaKaon(poq, length, tof);
  return Kinematics::HypTPCHTOFNsigmaProton(poq, length, tof);
}

//_____________________________________________________________________________
Double_t
HtofPid::LogNormalDensity(
  Double_t nsigma,
  Double_t sigma
) const
{
  if (!TMath::Finite(nsigma) || !TMath::Finite(sigma) || !(sigma > 0.)) return qnan;
  return -0.5 * nsigma * nsigma - TMath::Log(TMath::Sqrt(2. * TMath::Pi()) * sigma);
}

//_____________________________________________________________________________
Double_t
HtofPid::DedxLogLikelihood(
  Int_t hypothesis,
  Double_t dedx,
  Double_t poq
) const
{
  const Double_t nsigma = HypothesisDedxNsigma(hypothesis, dedx, poq);
  const Double_t slope = HypothesisDedxNsigma(hypothesis, 1., poq)
                         - HypothesisDedxNsigma(hypothesis, 0., poq);
  if (!TMath::Finite(slope) || TMath::Abs(slope) < 1.e-12) return qnan;
  return LogNormalDensity(nsigma, 1. / TMath::Abs(slope));
}

//_____________________________________________________________________________
// TOF log-likelihood.
// Evaluate the raw 1/beta pull, the same way DedxLogLikelihood uses the raw dE/dx pull.
// Recover the 1/beta width from the TOF slope, because HypTPCHTOFNsigma* has already divided by sigma_inv_beta:
//   slope = c / (L * sigma_inv_beta)  =>  sigma_inv_beta = c / (L * |slope|).
// nsigma_path = nsigma * L/500 is a comparison branch only and is not used here.
Double_t
HtofPid::TofLogLikelihood(
  Int_t hypothesis,
  Double_t nsigma,
  Double_t poq,
  Double_t length,
  Int_t plane
) const
{
  if (plane < 0 || plane >= NumOfPlanesHTOF || !(length > 0.)) return qnan;
  const Double_t slope = HypothesisTofNsigma(hypothesis, poq, length, 1.)
                         - HypothesisTofNsigma(hypothesis, poq, length, 0.);
  if (!TMath::Finite(slope) || TMath::Abs(slope) < 1.e-12) return qnan;
  const Double_t sigma_inv_beta = MathTools::C() / (length * TMath::Abs(slope));
  return LogNormalDensity(nsigma, sigma_inv_beta);
}

//_____________________________________________________________________________
void
HtofPid::FillHypothesis(
  const Input& track,
  Int_t hypothesis,
  Double_t tof_nsigma,
  Result& pid_result
) const
{
  const Double_t poq    = track.p * track.charge;
  const Double_t length = track.L_sec;
  const Int_t    plane  = track.plane;
  pid_result.nsigma_path[hypothesis]  = TMath::Finite(length)
    ? tof_nsigma * length / TOF_PATH_NORM_MM : qnan;
  pid_result.logL_dedx[hypothesis]    = DedxLogLikelihood(hypothesis, track.dedx, poq);
  pid_result.logL_tof[hypothesis]
    = TofLogLikelihood(hypothesis, tof_nsigma, poq, length, plane);
  if (TMath::Finite(pid_result.logL_tof[hypothesis]))
    pid_result.tof_valid_mask |= (1 << hypothesis);
  if (TMath::Finite(pid_result.logL_dedx[hypothesis])
      && TMath::Finite(pid_result.logL_tof[hypothesis])) {
    pid_result.logL_combined[hypothesis]
      = pid_result.logL_dedx[hypothesis] + pid_result.logL_tof[hypothesis];
    pid_result.combined_valid_mask |= (1 << hypothesis);
  }
}

//_____________________________________________________________________________
HtofPid::Result
HtofPid::Evaluate(
  const Input& track
) const
{
  Result pid_result;
  FillHypothesis(track, kPion, track.nsigma_pi, pid_result);
  FillHypothesis(track, kKaon, track.nsigma_k, pid_result);
  FillHypothesis(track, kProton, track.nsigma_p, pid_result);
  if (pid_result.combined_valid_mask == 7) {
    pid_result.assignment = static_cast<Int_t>(
      std::max_element(pid_result.logL_combined, pid_result.logL_combined + kNHypothesis)
      - pid_result.logL_combined) + 1;
  }
  return pid_result;
}
