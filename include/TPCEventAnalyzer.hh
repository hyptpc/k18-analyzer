// -*- C++ -*-

#ifndef TPC_EVENT_ANALYZER_HH
#define TPC_EVENT_ANALYZER_HH

#include <string>
#include <vector>

#include <TString.h>
#include <TVector3.h>

#include "DetectorID.hh"

class TPCRawData;
class TPCAnalyzer;
class TPCReconstructor;
class TPCVertex;
class TPCLTrackHit;
class TPCLocalTrack;
class TPCLocalTrackHelix;

struct TPCBaselineInfo {
  Int_t row = -1;
  Int_t layer = -1;
  Double_t rms = 0.0;
  Bool_t valid = kFALSE;
};

//_____________________________________________________________________________
class TPCEventAnalyzer
{
public:
  static void SetDstCalibFlag(Bool_t dst_calib_flag) { m_dst_calib_flag = dst_calib_flag; }
  static Bool_t GetDstCalibFlag() { return m_dst_calib_flag; }

  TPCEventAnalyzer();
  ~TPCEventAnalyzer();

private:

public:
  void TPCRawHit(const TPCRawData& TPCrawData, int event_number);
  TPCBaselineInfo TPCBaselineHit(const TPCRawData& TPCrawData);
  Int_t TPCCorHit(const TPCRawData& TPCrawData);

  void SetClock(const std::vector<Double_t>& clkTpc) { m_clkTpc = clkTpc; }
  void FillCoBoClockTime(const TString& prefix, Int_t layer, Int_t row,
                         Double_t ctime, const TVector3& local_pos, Double_t ref_y);

  static Bool_t ValidateCoboClocks(const std::vector<Double_t>& clk_tpc);
  static std::string DecodePidCandidates(Int_t pid_code);

  static Double_t CalcTruncatedMean(const std::vector<Double_t>& cumulative_vec, Double_t fraction);

  void FillTrkHist(const TPCLocalTrack* track);
  void FillTrkHitHist(TPCLTrackHit* hit, const TPCLocalTrack* track);
  void FillTrkParamHist(
    Int_t nhits, Double_t chisqr,
    Double_t x0, Double_t y0, Double_t u0, Double_t v0
  );
  void FillBcOutTrackHist(
    Double_t chisqr_bcout,
    Double_t x0_bcout, Double_t y0_bcout,
    Double_t u0_bcout, Double_t v0_bcout,
    Double_t xtgt_bcout, Double_t ytgt_bcout,
    Double_t utgt_bcout, Double_t vtgt_bcout
  );
  void FillTPCBcOutTgtResidualHist(
    Double_t tpc_xtgt, Double_t tpc_ytgt, Double_t tpc_utgt, Double_t tpc_vtgt,
    Double_t bcout_xtgt, Double_t bcout_ytgt, Double_t bcout_utgt, Double_t bcout_vtgt
  );
  void FillResidualHist(
    const TString& prefix,
    Int_t layer, Int_t row, Int_t pad,
    Double_t res_x, Double_t res_y,
    Double_t ref_x, Double_t ref_y,
    Bool_t in_window,
    Double_t ctime, const TVector3& local_pos
  );
  void FillTPCBcOutTrackingResidualPullHist(
    Int_t layer, Int_t center_row, Bool_t valid_tpc_resolution,
    const TVector3& trk_res_global,
    const TVector3& trk_res_local,
    const TVector3& trk_pull_global,
    const TVector3& trk_pull_local,
    Double_t cl_ref_x, Double_t cl_ref_y_tpc, Double_t cl_ref_y_bcout,
    const TVector3& cl_res
  );
  void FillHelixHitHist(TPCLTrackHit* hit, Bool_t fill_cluster_detail, Int_t track_pid);
  void FillHelixPidHist(const TPCLocalTrackHelix* track,
                        Int_t pid_code,
                        Double_t dedx);
  void FillHelixLambdaMassHist(const TPCVertex* vertex);
  void FillHelixK0ShortMassHist(const TPCVertex* vertex);

  // DstTPCHelixHTOF
  void FillHelixHtofCandHist(const std::vector<Int_t>& seg,
                             const std::vector<Double_t>& len,
                             const std::vector<Double_t>& plane_dist,
                             const std::vector<Double_t>& radial_offset,
                             const std::vector<Double_t>& horizontal,
                             const std::vector<Double_t>& vertical);
  void FillHelixHtofStage(Int_t stage);
  void FillHelixHtofMatchHist(Double_t plane_dist, Double_t radial_offset,
                              Double_t horizontal, Double_t vertical,
                              Int_t seg_offset, Double_t L_sec);
  void FillHelixHtofTofHist(Double_t htof_ctof, Double_t L_sec, Double_t L_beam,
                            Double_t mass_square, Int_t vertex_source,
                            Double_t p_vtx, Int_t charge, Int_t pid,
                            Double_t t_sec,
                            Double_t dt_pi, Double_t dt_k, Double_t dt_p,
                            Double_t extrap_seg);
  void FillHelixHtofLh2Hist(Double_t L_lh2, Double_t dt_pi_lh2,
                            Double_t dt_p_lh2, Double_t dt_p, Double_t p_vtx);

private:
  inline static Bool_t m_dst_calib_flag = false;

  std::vector<Double_t> m_clkTpc;
};

#endif
