// -*- C++ -*-

#ifndef HTOF_PID_HH
#define HTOF_PID_HH

#include <TMath.h>
#include <TString.h>

#include "DetectorID.hh"

//_____________________________________________________________________________
// HTOF TOF × TPC dE/dx PID: log-likelihood assembly from the raw pulls.
// Raw HypTPC* nσ formulas stay in Kinematics.
class HtofPid
{
public:
  enum EHypothesis : Int_t {
    kPion        = 0,
    kKaon        = 1,
    kProton      = 2,
    kNHypothesis = 3
  };
  // Scalars needed to evaluate one track (DST Event is not known here).
  struct Input
  {
    Double_t p         = TMath::QuietNaN();
    Double_t charge    = TMath::QuietNaN();
    Double_t dedx      = TMath::QuietNaN();
    Double_t L_sec     = TMath::QuietNaN();
    Int_t    plane     = -1;
    Double_t nsigma_pi = TMath::QuietNaN();
    Double_t nsigma_k  = TMath::QuietNaN();
    Double_t nsigma_p  = TMath::QuietNaN();
  };

  struct Result
  {
    Double_t nsigma_path[kNHypothesis];
    Double_t logL_dedx[kNHypothesis];
    Double_t logL_tof[kNHypothesis];
    Double_t logL_combined[kNHypothesis];
    Int_t    tof_valid_mask      = 0;
    Int_t    combined_valid_mask = 0;
    Int_t    assignment          = 0;

    Result();
  };

  static const TString& ClassName();
  static HtofPid& GetInstance();
  ~HtofPid();

  // Likelihood uses the raw dE/dx and TOF nσ.
  Bool_t Load();

  Result Evaluate(const Input& track) const;

private:
  HtofPid();
  HtofPid(const HtofPid&);
  HtofPid& operator=(const HtofPid&);

  Double_t HypothesisDedxNsigma(Int_t hypothesis, Double_t dedx, Double_t poq) const;
  Double_t HypothesisTofNsigma(Int_t hypothesis, Double_t poq, Double_t length,
                               Double_t tof) const;
  Double_t LogNormalDensity(Double_t nsigma, Double_t sigma) const;
  Double_t DedxLogLikelihood(Int_t hypothesis, Double_t dedx, Double_t poq) const;
  Double_t TofLogLikelihood(Int_t hypothesis, Double_t nsigma, Double_t poq,
                            Double_t length, Int_t plane) const;

  void FillHypothesis(const Input& track, Int_t hypothesis, Double_t tof_nsigma,
                      Result& pid_result) const;
};

//_____________________________________________________________________________
inline const TString&
HtofPid::ClassName()
{
  static TString s_name("HtofPid");
  return s_name;
}

//_____________________________________________________________________________
inline HtofPid&
HtofPid::GetInstance()
{
  static HtofPid s_instance;
  return s_instance;
}

#endif
