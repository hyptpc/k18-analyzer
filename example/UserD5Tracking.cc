// -*- C++ -*-

#include "VEvent.hh"

#include <algorithm>
#include <iostream>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

#include <TMath.h>
#include <TTree.h>

#include "ConfMan.hh"
#include "DetectorID.hh"
#include "DCAnalyzer.hh"
#include "DCDriftParamMan.hh"
#include "DCGeomMan.hh"
#include "DCLocalTrack.hh"
#include "DCTdcCalibMan.hh"
#include "D5Track.hh"
#include "D5TransMatrix.hh"
#include "EventAnalyzer.hh"
#include "HistTools.hh"
#include "RawData.hh"
#include "RootHelper.hh"
#include "UnpackerManager.hh"
#include "UserParamMan.hh"

#define DEBUG_D5 0

namespace
{
using hddaq::unpacker::GUnpacker;
auto& gD5Mtx = D5TransMatrix::GetInstance();
auto& gUnpacker = GUnpacker::get_instance();
const auto& gUser = UserParamMan::GetInstance();

TTree* tree;

struct Event
{
  UInt_t run_number;
  UInt_t event_number;
  beam::EBeamFlag beam_flag;
  Int_t status;

  Int_t ntrack_blc1;
  Int_t ntrack_blc2;
  Int_t ntrack_d5;

  Double_t d5_z_in;
  Double_t d5_z_out;

  std::vector<Double_t> blc1_x;
  std::vector<Double_t> blc1_y;
  std::vector<Double_t> blc1_u;
  std::vector<Double_t> blc1_v;
  std::vector<Double_t> blc1_chi2;

  std::vector<Double_t> blc2_x;
  std::vector<Double_t> blc2_y;
  std::vector<Double_t> blc2_u;
  std::vector<Double_t> blc2_v;
  std::vector<Double_t> blc2_chi2;

  std::vector<Int_t>    d5_blc1_trk;
  std::vector<Int_t>    d5_blc2_trk;
  std::vector<Double_t> d5_delta;
  std::vector<Double_t> d5_momentum;
  std::vector<Double_t> d5_fit_chi2;
  std::vector<Int_t>    d5_fit_ndf;
  std::vector<Double_t> d5_fit_chi2_ndf;
  std::vector<Int_t>    d5_minuit_status;
  std::vector<Int_t>    d5_pair_rank;
  std::vector<Double_t> d5_residual_x;
  std::vector<Double_t> d5_residual_y;
  std::vector<Double_t> d5_blc2out_x;
  std::vector<Double_t> d5_blc2out_y;
  std::vector<Double_t> d5_mtxout_x;
  std::vector<Double_t> d5_mtxout_u;
  std::vector<Double_t> d5_mtxout_y;
  std::vector<Double_t> d5_mtxout_v;
  std::vector<Double_t> d5_fit_x0;
  std::vector<Double_t> d5_fit_u0;
  std::vector<Double_t> d5_fit_y0;
  std::vector<Double_t> d5_fit_v0;
  // Fit-parameter covariance (x,u,y,v,delta); invalid → cov_valid=0, cov=NaN.
  std::vector<Int_t> d5_cov_valid;
  std::vector<Int_t> d5_cov_status;
  std::vector<std::vector<Double_t>> d5_param_cov;
};
Event event;

// BLC track quality cut on chi2/NDF (DCLocalTrack::GetChiSquare is already chi2/NDF);
// UserParam D5MaxBlc1Chi2Ndf / D5MaxBlc2Chi2Ndf override the defaults.
// LocalTrackSearch ranking: UserParam BlcTrackCandidateScore != 0 enables
// DCLTrackCompBlcScore (lambda=9); missing / 0 keeps DCLTrackComp.
constexpr Double_t kDefaultMaxBlc1Chi2Ndf = 50.0;
constexpr Double_t kDefaultMaxBlc2Chi2Ndf = 20.0;

Double_t
UserParamOr(const TString& key, Double_t def)
{
  return gUser.Has(key) ? gUser.GetParameter(key) : def;
}

Bool_t
IsGoodBlcTrack(const DCLocalTrack* tr, Double_t max_chi2_ndf)
{
  return tr && tr->GetNDF() > 0 && tr->GetChiSquare() < max_chi2_ndf;
}

void
AssignD5PairRanks()
{
  const Int_t n = static_cast<Int_t>(event.d5_fit_chi2_ndf.size());
  event.d5_pair_rank.assign(n, 0);
  if (n <= 0) return;

  std::vector<Int_t> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(),
            [](Int_t a, Int_t b) {
              const Double_t sa = event.d5_fit_chi2_ndf[a];
              const Double_t sb = event.d5_fit_chi2_ndf[b];
              if (sa != sb) return sa < sb;
              const Int_t sta = event.d5_minuit_status[a];
              const Int_t stb = event.d5_minuit_status[b];
              if (sta != stb) return sta < stb;
              return a < b;
            });
  for (Int_t r=0; r<n; ++r)
    event.d5_pair_rank[order[r]] = r;
}

void
PushD5Cov(const D5Track& d5tr)
{
  const Double_t qnan = std::numeric_limits<Double_t>::quiet_NaN();
  event.d5_cov_valid.push_back(d5tr.CovValid() ? 1 : 0);
  event.d5_cov_status.push_back(d5tr.CovStatus());
  std::vector<Double_t> pcov(25, qnan);
  if (d5tr.CovValid()) {
    const Double_t* src = d5tr.ParamCov();
    for (Int_t i = 0; i < 25; ++i)
      pcov[i] = src[i];
  }
  event.d5_param_cov.push_back(std::move(pcov));
}

void
PushD5CovInvalid()
{
  const Double_t qnan = std::numeric_limits<Double_t>::quiet_NaN();
  event.d5_cov_valid.push_back(0);
  event.d5_cov_status.push_back(0);
  event.d5_param_cov.push_back(std::vector<Double_t>(25, qnan));
}

void
PushD5Result(const D5Track& d5tr, Int_t i, Int_t j, const DCLocalTrack* tr2)
{
  event.d5_blc1_trk.push_back(i);
  event.d5_blc2_trk.push_back(j);
  event.d5_delta.push_back(d5tr.GetDelta());
  event.d5_momentum.push_back(d5tr.GetMomentum());
  event.d5_fit_chi2.push_back(d5tr.GetD5Chi2());
  event.d5_fit_ndf.push_back(d5tr.GetD5Ndf());
  event.d5_fit_chi2_ndf.push_back(d5tr.GetD5Chi2Ndf());
  event.d5_minuit_status.push_back(d5tr.GetMinuitStatus());
  event.d5_residual_x.push_back(d5tr.GetResidualX());
  event.d5_residual_y.push_back(d5tr.GetResidualY());
  event.d5_blc2out_x.push_back(tr2->GetX(event.d5_z_out));
  event.d5_blc2out_y.push_back(tr2->GetY(event.d5_z_out));
  event.d5_mtxout_x.push_back(d5tr.GetMtxoutX());
  event.d5_mtxout_u.push_back(d5tr.GetMtxoutU());
  event.d5_mtxout_y.push_back(d5tr.GetMtxoutY());
  event.d5_mtxout_v.push_back(d5tr.GetMtxoutV());
  event.d5_fit_x0.push_back(d5tr.GetFitX0());
  event.d5_fit_u0.push_back(d5tr.GetFitU0());
  event.d5_fit_y0.push_back(d5tr.GetFitY0());
  event.d5_fit_v0.push_back(d5tr.GetFitV0());
  PushD5Cov(d5tr);
}

void
ClearD5PairBranches()
{
  event.d5_blc1_trk.clear(); event.d5_blc2_trk.clear();
  event.d5_delta.clear(); event.d5_momentum.clear();
  event.d5_fit_chi2.clear(); event.d5_fit_ndf.clear();
  event.d5_fit_chi2_ndf.clear();
  event.d5_minuit_status.clear();
  event.d5_pair_rank.clear();
  event.d5_residual_x.clear(); event.d5_residual_y.clear();
  event.d5_blc2out_x.clear(); event.d5_blc2out_y.clear();
  event.d5_mtxout_x.clear(); event.d5_mtxout_u.clear();
  event.d5_mtxout_y.clear(); event.d5_mtxout_v.clear();
  event.d5_fit_x0.clear(); event.d5_fit_u0.clear();
  event.d5_fit_y0.clear(); event.d5_fit_v0.clear();
  event.d5_cov_valid.clear();
  event.d5_cov_status.clear();
  event.d5_param_cov.clear();
}

void
ReplaceSingleBlcBranch(Bool_t is_blc1, const DCLocalTrack* tr)
{
  if (!tr) return;
  if (is_blc1) {
    event.blc1_x.assign(1, tr->GetX0());
    event.blc1_y.assign(1, tr->GetY0());
    event.blc1_u.assign(1, tr->GetU0());
    event.blc1_v.assign(1, tr->GetV0());
    event.blc1_chi2.assign(1, tr->GetChiSquare());
    event.ntrack_blc1 = 1;
  } else {
    event.blc2_x.assign(1, tr->GetX0());
    event.blc2_y.assign(1, tr->GetY0());
    event.blc2_u.assign(1, tr->GetU0());
    event.blc2_v.assign(1, tr->GetV0());
    event.blc2_chi2.assign(1, tr->GetChiSquare());
    event.ntrack_blc2 = 1;
  }
}

void
PushRescuedD5Result(const D5BlcRescueResult& rescue)
{
  event.d5_blc1_trk.push_back(0);
  event.d5_blc2_trk.push_back(0);
  event.d5_delta.push_back(rescue.delta);
  event.d5_momentum.push_back(rescue.momentum);
  event.d5_fit_chi2.push_back(rescue.chi2);
  event.d5_fit_ndf.push_back(rescue.ndf);
  event.d5_fit_chi2_ndf.push_back(rescue.chi2_ndf);
  event.d5_minuit_status.push_back(rescue.minuit_status);
  event.d5_residual_x.push_back(rescue.residual_x);
  event.d5_residual_y.push_back(rescue.residual_y);
  event.d5_blc2out_x.push_back(rescue.blc2->GetX(event.d5_z_out));
  event.d5_blc2out_y.push_back(rescue.blc2->GetY(event.d5_z_out));
  event.d5_mtxout_x.push_back(rescue.mtxout_x);
  event.d5_mtxout_u.push_back(rescue.mtxout_u);
  event.d5_mtxout_y.push_back(rescue.mtxout_y);
  event.d5_mtxout_v.push_back(rescue.mtxout_v);
  event.d5_fit_x0.push_back(rescue.fit_x0);
  event.d5_fit_u0.push_back(rescue.fit_u0);
  event.d5_fit_y0.push_back(rescue.fit_y0);
  event.d5_fit_v0.push_back(rescue.fit_v0);
  // Rescue stores adopted tracks; re-fit once for ParamCov (same as PushD5Result).
  if (rescue.blc1 && rescue.blc2) {
    D5Track d5tr(rescue.blc1, rescue.blc2);
    if (d5tr.CalcMomentum())
      PushD5Cov(d5tr);
    else
      PushD5CovInvalid();
  } else {
    PushD5CovInvalid();
  }
}
}

//_____________________________________________________________________________
Bool_t
ProcessBegin()
{
  event.run_number = gUnpacker.get_run_number();
  event.event_number = gUnpacker.get_event_number();
  event.beam_flag = beam::kUnknown;
  event.status = 0;

  event.ntrack_blc1 = 0;
  event.ntrack_blc2 = 0;
  event.ntrack_d5 = 0;

  event.blc1_x.clear(); event.blc1_y.clear(); event.blc1_u.clear();
  event.blc1_v.clear(); event.blc1_chi2.clear();
  event.blc2_x.clear(); event.blc2_y.clear(); event.blc2_u.clear();
  event.blc2_v.clear(); event.blc2_chi2.clear();
  event.d5_blc1_trk.clear(); event.d5_blc2_trk.clear();
  event.d5_delta.clear(); event.d5_momentum.clear();
  event.d5_fit_chi2.clear(); event.d5_fit_ndf.clear();
  event.d5_fit_chi2_ndf.clear();
  event.d5_minuit_status.clear();
  event.d5_pair_rank.clear();
  event.d5_residual_x.clear(); event.d5_residual_y.clear();
  event.d5_blc2out_x.clear(); event.d5_blc2out_y.clear();
  event.d5_mtxout_x.clear(); event.d5_mtxout_u.clear();
  event.d5_mtxout_y.clear(); event.d5_mtxout_v.clear();
  event.d5_fit_x0.clear(); event.d5_fit_u0.clear();
  event.d5_fit_y0.clear(); event.d5_fit_v0.clear();
  event.d5_cov_valid.clear();
  event.d5_cov_status.clear();
  event.d5_param_cov.clear();

  event.d5_z_in  = gD5Mtx.IsRefPlaneReady() ? gD5Mtx.GetD5ZIn()  : D5TransMatrix::RefZIn;
  event.d5_z_out = gD5Mtx.IsRefPlaneReady() ? gD5Mtx.GetD5ZOut() : D5TransMatrix::RefZOut;

  return true;
}

//_____________________________________________________________________________
Bool_t
ProcessNormal()
{
  using root::HF1;

  RawData rawData;
  for (const auto& name : DCNameList.at("BcIn"))  rawData.DecodeHits(name);
  for (const auto& name : DCNameList.at("BcOut")) rawData.DecodeHits(name);

  EventAnalyzer evAna;
  HF1("Status", event.status++); // BLC raw decoded

  rawData.DecodeHits("TriggerFlag");
  evAna.TriggerFlag(rawData);
  HF1("Status", event.status++); // TriggerFlag

  rawData.DecodeHits("BAC");
  rawData.DecodeHits("BHT");
  event.beam_flag = evAna.BeamFlag(rawData);
  HF1("Status", event.status++); // BTOF / beam flag

  DCAnalyzer dcAna(rawData);
  dcAna.DecodeBcInHits();
  dcAna.DecodeBcOutHits();
  HF1("Status", event.status++); // DC hits decoded

  dcAna.TotCut("BLC1a"); dcAna.TotCut("BLC1b");
  dcAna.TotCut("BLC2a"); dcAna.TotCut("BLC2b");
  dcAna.DriftTimeCut("BLC1a"); dcAna.DriftTimeCut("BLC1b");
  dcAna.DriftTimeCut("BLC2a"); dcAna.DriftTimeCut("BLC2b");
  HF1("Status", event.status++); // DC hit cuts

  dcAna.TrackSearchBcIn();
  dcAna.TrackSearchBcOut();
  evAna.BcInTracking(dcAna);
  evAna.BcInTracking(dcAna, event.beam_flag);
  evAna.BcOutTracking(dcAna);
  evAna.BcOutTracking(dcAna, event.beam_flag);
  HF1("Status", event.status++); // BLC track search

  Int_t nt1 = dcAna.GetNtracksBcIn();
  Int_t nt2 = dcAna.GetNtracksBcOut();

  event.ntrack_blc1 = nt1;
  event.ntrack_blc2 = nt2;
  event.ntrack_d5 = 0;

  for (Int_t i=0; i<nt1; ++i) {
    const auto* tr = dcAna.GetTrackBcIn(i);
    event.blc1_x.push_back(tr->GetX0());
    event.blc1_y.push_back(tr->GetY0());
    event.blc1_u.push_back(tr->GetU0());
    event.blc1_v.push_back(tr->GetV0());
    event.blc1_chi2.push_back(tr->GetChiSquare());
  }
  for (Int_t i=0; i<nt2; ++i) {
    const auto* tr = dcAna.GetTrackBcOut(i);
    event.blc2_x.push_back(tr->GetX0());
    event.blc2_y.push_back(tr->GetY0());
    event.blc2_u.push_back(tr->GetU0());
    event.blc2_v.push_back(tr->GetV0());
    event.blc2_chi2.push_back(tr->GetChiSquare());
  }

  if (nt1 == 0 || nt2 == 0) {
    tree->Fill();
    return true;
  }
  HF1("Status", event.status++); // BLC1 & BLC2 both tracked

  if (!gD5Mtx.IsReady()) {
    tree->Fill();
    return true;
  }

  const Double_t max_blc1 = UserParamOr("D5MaxBlc1Chi2Ndf", kDefaultMaxBlc1Chi2Ndf);
  const Double_t max_blc2 = UserParamOr("D5MaxBlc2Chi2Ndf", kDefaultMaxBlc2Chi2Ndf);
  std::vector<Int_t> good_blc1;
  std::vector<Int_t> good_blc2;
  for (Int_t i=0; i<nt1; ++i) {
    if (IsGoodBlcTrack(dcAna.GetTrackBcIn(i), max_blc1))
      good_blc1.push_back(i);
  }
  for (Int_t j=0; j<nt2; ++j) {
    if (IsGoodBlcTrack(dcAna.GetTrackBcOut(j), max_blc2))
      good_blc2.push_back(j);
  }

  std::vector<std::pair<Int_t, Int_t>> d5_pairs;
  const Bool_t single_each = (nt1 == 1 && nt2 == 1);
  // Defer D5 QA hist until the final adopted pair on single-track events.
  const Bool_t defer_d5_qa = single_each;

  if (!good_blc1.empty() && !good_blc2.empty()) {
    for (Int_t i : good_blc1) {
      for (Int_t j : good_blc2) {
        const auto* tr1 = dcAna.GetTrackBcIn(i);
        const auto* tr2 = dcAna.GetTrackBcOut(j);

        D5Track d5tr(tr1, tr2);
        if (!d5tr.CalcMomentum()) continue;

        PushD5Result(d5tr, i, j, tr2);
        d5_pairs.emplace_back(i, j);

#if DEBUG_D5
        std::cout << "[D5 Debug] Event: " << event.event_number
                  << " | BLC1 Trk: " << i << " -> BLC2 Trk: " << j << "\n"
                  << "   - Momentum: " << d5tr.GetMomentum() << " GeV/c\n"
                  << "   - Chi2/ndf: " << d5tr.GetD5Chi2Ndf() << std::endl;
#endif

        if (!defer_d5_qa)
          evAna.D5Tracking(d5tr);
      }
    }
    AssignD5PairRanks();

    Bool_t rescued = false;
    const DCLocalTrack* rescue_tr1 = nullptr;
    const DCLocalTrack* rescue_tr2 = nullptr;

    if (defer_d5_qa) {
      Double_t ordinary_best_chi = std::numeric_limits<Double_t>::quiet_NaN();
      for (Double_t c : event.d5_fit_chi2_ndf) {
        if (!TMath::Finite(ordinary_best_chi) || c < ordinary_best_chi)
          ordinary_best_chi = c;
      }

      dcAna.TrackSearchBcInHypotheses();
      dcAna.TrackSearchBcOutHypotheses();
      D5BlcRescueResult rescue;
      if (TryRescueBlcHypothesis(nt1, nt2,
                                 dcAna.GetTrackBcIn(0),
                                 dcAna.GetTrackBcOut(0),
                                 dcAna.GetBcInHypothesisContainer(),
                                 dcAna.GetBcOutHypothesisContainer(),
                                 ordinary_best_chi,
                                 max_blc1, max_blc2, rescue)
          && rescue.adopted && rescue.blc1 && rescue.blc2) {
        ClearD5PairBranches();
        d5_pairs.clear();
        ReplaceSingleBlcBranch(true, rescue.blc1);
        ReplaceSingleBlcBranch(false, rescue.blc2);
        PushRescuedD5Result(rescue);
        d5_pairs.emplace_back(0, 0);
        AssignD5PairRanks();
        rescued = true;
        rescue_tr1 = rescue.blc1;
        rescue_tr2 = rescue.blc2;
      }

      if (rescued) {
        D5Track d5tr(rescue_tr1, rescue_tr2);
        if (d5tr.CalcMomentum())
          evAna.D5Tracking(d5tr);
      } else {
        for (size_t k = 0; k < d5_pairs.size(); ++k) {
          const Int_t i = d5_pairs[k].first;
          const Int_t j = d5_pairs[k].second;
          D5Track d5tr(dcAna.GetTrackBcIn(i), dcAna.GetTrackBcOut(j));
          if (!d5tr.CalcMomentum()) continue;
          evAna.D5Tracking(d5tr);
        }
      }
    }

    for (size_t k = 0; k < d5_pairs.size(); ++k) {
      if (event.d5_pair_rank[k] != 0) continue;
      const DCLocalTrack* tr1 = rescued ? rescue_tr1
        : dcAna.GetTrackBcIn(d5_pairs[k].first);
      const DCLocalTrack* tr2 = rescued ? rescue_tr2
        : dcAna.GetTrackBcOut(d5_pairs[k].second);
      D5Track d5tr(tr1, tr2);
      if (!d5tr.CalcMomentum()) continue;
      // exclusive refit per hit (heavy); UserParam D5WireResiExclusive 0 turns it off
      const Bool_t exclusive = !gUser.Has("D5WireResiExclusive")
        || gUser.GetParameter("D5WireResiExclusive") != 0.0;
      evAna.D5WireResiduals(d5tr, event.d5_z_out, event.beam_flag, exclusive);
    }

    HF1("Status", event.status++); // D5 fit loop done
  }
  event.ntrack_d5 = static_cast<Int_t>(event.d5_fit_chi2_ndf.size());

  tree->Fill();
  return true;
}

//_____________________________________________________________________________
Bool_t
ProcessEnd()
{
  return true;
}

//_____________________________________________________________________________
Bool_t
ConfMan::InitializeHistograms()
{
  hist::BuildStatus();
  hist::BuildTriggerFlag();
  hist::BuildDCRaw("BcIn", true);
  hist::BuildDCHit("BcIn", true);
  hist::BuildDCTrack("BcIn", true);
  hist::BuildDCRaw("BcOut", true);
  hist::BuildDCHit("BcOut", true);
  hist::BuildDCTrack("BcOut", true);
  hist::BuildD5Tracking(false);

  tree = new TTree("d5", "D5 tracking event data");
  tree->Branch("run_number", &event.run_number);
  tree->Branch("event_number", &event.event_number);
  tree->Branch("beam_flag", &event.beam_flag, "beam_flag/I");
  tree->Branch("status", &event.status);

  tree->Branch("ntrack_blc1", &event.ntrack_blc1);
  tree->Branch("ntrack_blc2", &event.ntrack_blc2);
  tree->Branch("ntrack_d5", &event.ntrack_d5);
  tree->Branch("d5_z_in", &event.d5_z_in);
  tree->Branch("d5_z_out", &event.d5_z_out);

  tree->Branch("blc1_x", &event.blc1_x);
  tree->Branch("blc1_y", &event.blc1_y);
  tree->Branch("blc1_u", &event.blc1_u);
  tree->Branch("blc1_v", &event.blc1_v);
  tree->Branch("blc1_chi2", &event.blc1_chi2);

  tree->Branch("blc2_x", &event.blc2_x);
  tree->Branch("blc2_y", &event.blc2_y);
  tree->Branch("blc2_u", &event.blc2_u);
  tree->Branch("blc2_v", &event.blc2_v);
  tree->Branch("blc2_chi2", &event.blc2_chi2);

  tree->Branch("d5_blc1_trk", &event.d5_blc1_trk);
  tree->Branch("d5_blc2_trk", &event.d5_blc2_trk);
  tree->Branch("d5_delta", &event.d5_delta);
  tree->Branch("d5_momentum", &event.d5_momentum);
  tree->Branch("d5_fit_chi2", &event.d5_fit_chi2);
  tree->Branch("d5_fit_ndf", &event.d5_fit_ndf);
  tree->Branch("d5_fit_chi2_ndf", &event.d5_fit_chi2_ndf);
  tree->Branch("d5_minuit_status", &event.d5_minuit_status);
  tree->Branch("d5_pair_rank", &event.d5_pair_rank);
  tree->Branch("d5_residual_x", &event.d5_residual_x);
  tree->Branch("d5_residual_y", &event.d5_residual_y);
  tree->Branch("d5_blc2out_x", &event.d5_blc2out_x);
  tree->Branch("d5_blc2out_y", &event.d5_blc2out_y);
  tree->Branch("d5_mtxout_x", &event.d5_mtxout_x);
  tree->Branch("d5_mtxout_u", &event.d5_mtxout_u);
  tree->Branch("d5_mtxout_y", &event.d5_mtxout_y);
  tree->Branch("d5_mtxout_v", &event.d5_mtxout_v);
  tree->Branch("d5_fit_x0", &event.d5_fit_x0);
  tree->Branch("d5_fit_u0", &event.d5_fit_u0);
  tree->Branch("d5_fit_y0", &event.d5_fit_y0);
  tree->Branch("d5_fit_v0", &event.d5_fit_v0);
  tree->Branch("d5_cov_valid", &event.d5_cov_valid);
  tree->Branch("d5_cov_status", &event.d5_cov_status);
  tree->Branch("d5_param_cov", &event.d5_param_cov);

  return true;
}

//_____________________________________________________________________________
Bool_t
ConfMan::InitializeParameterFiles()
{
  return
    (InitializeParameter<DCTdcCalibMan>("DCTDC")) &&
    (InitializeParameter<DCDriftParamMan>("DCDRFT")) &&
    (InitializeParameter<DCGeomMan>("DCGEO")) &&
    (InitializeParameter<D5TransMatrix>("D5MTX")) &&
    (InitializeParameter<UserParamMan>("USER"));
}

//_____________________________________________________________________________
Bool_t
ConfMan::FinalizeProcess()
{
  return true;
}
