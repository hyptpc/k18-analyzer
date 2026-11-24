// -*- C++ -*-

/*
//Comment by Wooseung

Track finding process
1. Hough-transform on the XZ plane
2. Hough-transform on the vertical plane
   -> Get initial track parameters.
3. Check residual(Houghdist) in the Hough-space and
make a inital track with clusters with small residual.

Track fitting process
1. First fitting with inital track.
2. If fitting is succeeded, check the residual of other cluster with the track.
If residual is acceptable, add cluster into the track.
3. If the track is extended by added clusters, then do fitting again. (recursive)

Especially near the target, two almost parallel tracks can be reconiged as a single track. So, there is a treatment to separate them.
track -> SeparateTracksAtTraget();

LocalTrackSearch/Helix are main functions of TPC tracking.
HoughTransformTest/Helix functions have only track finding algorithm for Hough-transform performace test. (no fitting)

//Veto process for accidental coincidence event
MarkingAccidentalTracks : find accidental beams
FindAccidentalCoincidenceTracks &&  MarkingClusteredAccidentalTracks: find accidental cpincidence track cluster for the reacted accidental event(not beam-thorugh)

Detailed fitting procedures are explained in the TPCLocalTrack/Helix.
*/

#include "TPCTrackSearch.hh"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <type_traits>

#include "ConfMan.hh"
#include "FieldMan.hh"
#include "DebugCounter.hh"
#include "DeleteUtility.hh"
#include "DetectorID.hh"
#include "FuncName.hh"
#include "HoughTransform.hh"
#include "TPCCluster.hh"
#include "TPCLocalTrack.hh"
#include "TPCLocalTrackHelix.hh"
#include "TPCLTrackHit.hh"
#include "TPCPadHelper.hh"
#include "TPCReconstructor.hh"
#include "TPCVertex.hh"
#include "UserParamMan.hh"

#define DebugDisp 0
#define FragmentedTrackTest 1
#define ReassignClusterTest 1
#define RemainingClustersTest 0 //not helpful

namespace
{
  // FUNC_NAME in template helpers needs ClassName in this namespace.
  inline const TString&
  ClassName()
  {
    return tpc::ClassName();
  }

  const auto qnan = TMath::QuietNaN();
  const auto& gUser = UserParamMan::GetInstance();
  const auto& gCounter = debug::ObjectCounter::GetInstance();
  const Int_t MaxNumOfTrackTPC = 30;

  Double_t
  TuneCut(const char* name, Double_t fallback)
  {
    return gUser.Has(name) ? gUser.GetParameter(name) : fallback;
  }

  const tpc::tuning::K18TagCuts&
  GetK18TagCuts()
  {
    const auto& d = tpc::tuning::kDefaultK18TagCuts;
    static const tpc::tuning::K18TagCuts cuts{
      TuneCut("K18MatchXZWindow", d.xz_window), TuneCut("K18MatchYWindow", d.y_window),
      TuneCut("K18AssociationMeanResidualMax", d.association_mean_residual),
      TuneCut("K18AssociationResidualMax", d.association_max_residual),
      static_cast<Int_t>(TuneCut("K18NormalMinUpstreamHits", d.normal_min_upstream_hits)),
      static_cast<Int_t>(TuneCut("K18DownstreamMinHits", d.downstream_min_hits)),
      static_cast<Int_t>(TuneCut("K18DownstreamMaxUpstreamHits", d.downstream_max_upstream_hits)),
      TuneCut("K18DownstreamResidualMax", d.downstream_residual_max),
      TuneCut("K18MinMatchedFraction", d.min_matched_fraction)
    };
    return cuts;
  }

  const tpc::tuning::AccidentalExtensionCuts&
  GetAccidentalExtensionCuts()
  {
    const auto& d = tpc::tuning::kDefaultAccidentalExtensionCuts;
    static const tpc::tuning::AccidentalExtensionCuts cuts{
      TuneCut("AccidentalExtensionMaxAbsDz", d.max_abs_dz),
      TuneCut("AccidentalExtensionMeanResidualMax", d.mean_residual_max),
      TuneCut("AccidentalExtensionResidualMax", d.residual_max),
      static_cast<Int_t>(TuneCut("AccidentalExtensionMaxFragmentHits", d.max_fragment_hits)),
      TuneCut("AccidentalExtensionMinMomNegative", d.min_mom_negative),
      TuneCut("AccidentalExtensionMinMomPositive", d.min_mom_positive)
    };
    return cuts;
  }

  const tpc::tuning::BeamFragmentExtensionCuts&
  GetBeamFragmentExtensionCuts()
  {
    const auto& d = tpc::tuning::kDefaultBeamFragmentExtensionCuts;
    static const tpc::tuning::BeamFragmentExtensionCuts cuts{
      TuneCut("BeamFragmentMergeMaxChi2NDF", d.max_chi2_ndf)
    };
    return cuts;
  }

  Double_t
  BeamTagMaxAbsDz()
  {
    return TuneCut("BeamLikeMaxAbsDzTPC", tpc::tuning::kDefaultBeamTagMaxAbsDz);
  }

  // MarkingBeamTracks: |p| band lower edge vs BeamMomentum() [GeV/c].
  constexpr Double_t BEAM_TAG_MOM_OFFSET_GEV = 0.2;

  // Fragment target-side merge: kink gate (deg / n-sigma). Beam-only G4 study values.
  constexpr Double_t FRAGMENT_MERGE_KINK_OFFSET_XZ_DEG = 1.76;
  constexpr Double_t FRAGMENT_MERGE_KINK_OFFSET_YZ_DEG = 0.16;
  constexpr Double_t FRAGMENT_MERGE_KINK_SIGMA_XZ_DEG = 2.01;
  constexpr Double_t FRAGMENT_MERGE_KINK_SIGMA_YZ_DEG = 1.77;
  constexpr Double_t FRAGMENT_MERGE_KINK_MAX_NSIGMA = 2.0;

  // Min helix radius [mm] to accept linear->helix conversion (HighMomHelixTrackSearch).
  // At B = 1 T, 200 mm corresponds to pT ~ 60 MeV/c (pT = 0.3 * B[T] * R[m]).
  const Double_t MIN_HELIX_RADIUS_LINEAR_CONVERT = 200.;
  // Generic vertex/fragment cuts (not K18-specific).
  const Double_t VertexDistCut = 30.;
  const Double_t ppi_distcut = 10.;
  const Double_t FragmentMergeClosestDistMax = 20.;

  // Maximum number of fitting steps
  const Int_t MaxFitSteps = 10;

  // Houghflags
  const Int_t GoodForTracking = 100;
  const Int_t K18Tracks = 200;

  const Int_t BadHoughTransform = 300;
  const Int_t BadForTracking = 400;
  const Int_t Candidate = 1000;

  // Minimum #hits for Calculate()/GetdEdx() on failed tracks.
  const Int_t MIN_HITS_FOR_FAILED_CALC = 2;

  // Tracks in the Hough-Space
  std::vector<Double_t> XZhough_x;
  std::vector<Double_t> XZhough_y;
  std::vector<Double_t> XZhough_z;
  std::vector<Double_t> Yhough_x;
  std::vector<Double_t> Yhough_y;


  //_____________________________________________________________________________
  // ReassignClustersNearTheTarget: closest hit in target volume (local coords).
  template <typename T>
  Bool_t
  FindClosestTargetHit(
    const T* track,
    Int_t max_layer,
    Int_t& hit_index
  )
  {
    if (!track) return false;
    hit_index = -1;
    Double_t best_r_xy = 1.e10;
    for (Int_t ih = 0, n = track->GetNHit(); ih < n; ++ih){
      TPCLTrackHit* hitp = track->GetHit(ih);
      if (!hitp) continue;
      if (hitp->GetLayer() > max_layer) continue;
      const TVector3& pos = hitp->GetLocalHitPos();
      const Double_t r_xy = TMath::Hypot(pos.x(), pos.y());
      if (r_xy >= tpc::TARGET_RADIUS) continue;
      if (TMath::Abs(pos.z()) >= tpc::TARGET_HALF_Y) continue;
      if (r_xy < best_r_xy){
        best_r_xy = r_xy;
        hit_index = ih;
      }
    }
    return hit_index >= 0;
  }

  //_____________________________________________________________________________
  // Connected components on track-id move edges (disjoint sets). Singleton ids stay alone.
  std::vector<std::vector<Int_t>>
  BuildConnectedComponents(
    const std::vector<Int_t>& ids,
    const std::vector<std::pair<Int_t, Int_t>>& edges
  )
  {
    const Int_t n = static_cast<Int_t>(ids.size());
    std::vector<Int_t> set_parent(n);
    for (Int_t i = 0; i < n; ++i) set_parent[i] = i;
    
    auto set_find = [&](Int_t x) -> Int_t {
      while (set_parent[x] != x){
        set_parent[x] = set_parent[set_parent[x]];
        x = set_parent[x];
      }
      return x;
    };
    
    auto set_index = [&](Int_t trackid) -> Int_t {
      auto it = std::find(ids.begin(), ids.end(), trackid);
      if (it == ids.end()) return -1;
      return static_cast<Int_t>(it - ids.begin());
    };

    for (const auto& edge : edges){
      const Int_t ia = set_index(edge.first);
      const Int_t ib = set_index(edge.second);
      if (ia < 0 || ib < 0) continue;
      const Int_t ra = set_find(ia);
      const Int_t rb = set_find(ib);
      if (ra != rb) set_parent[ra] = rb;
    }
    std::vector<std::vector<Int_t>> components(n);
    for (Int_t i = 0; i < n; ++i){
      components[set_find(i)].push_back(ids[i]);
    }
    return components;
  }

  //_____________________________________________________________________________
  // Evaluate DoFit for every trial; commit all into TrackCont or roll all back.
  // k18id (if != -9999) uses fit threshold 3. Nulls group_trials on both paths.
  template <typename T>
  Bool_t
  CommitTrialsAllOrNothing(
    std::vector<T*>& TrackCont,
    std::vector<T*>& group_trials,
    const std::vector<Int_t>& group_ids,
    Bool_t Exclusive,
    Int_t MinNumOfHits,
    Int_t k18id = -9999
  )
  {
    Bool_t fit_ok = true;
    for (std::size_t ig = 0; ig < group_trials.size(); ++ig){
      Int_t threshold = MinNumOfHits;
      if (group_ids[ig] == k18id) threshold = 3;
      T* trial = group_trials[ig];
      if (!trial->DoFit(threshold)){
        fit_ok = false;
        continue;
      }
      trial->SetClustersHoughFlag(GoodForTracking);
      trial->Calculate();
      if (Exclusive){
        trial->DoFitExclusive();
        trial->CalculateExclusive();
      }
    }

    if (fit_ok){
      for (std::size_t ig = 0; ig < group_trials.size(); ++ig){
        const Int_t trackid = group_ids[ig];
        T* prev_track = TrackCont[trackid];
        TrackCont[trackid] = group_trials[ig];
        delete prev_track;
        group_trials[ig] = nullptr;
      }
      return true;
    }

    for (std::size_t ig = 0; ig < group_trials.size(); ++ig){
      delete group_trials[ig];
      group_trials[ig] = nullptr;
      TrackCont[group_ids[ig]]->SetClustersHoughFlag(GoodForTracking);
    }
    return false;
  }

  // Cluster-reassign helpers without FitTrack. FitTrack callers live in namespace tpc.
  // IsGoodHitToAdd residual search init (Near / Vertex; keep distinct from historical code).
  const Double_t kNearTargetAssignResidualInit = 9999.;
  const Double_t kVertexAssignResidualInit = 1.e10;

  //_____________________________________________________________________________
  void
  UniqueSortIds(
    std::vector<Int_t>& ids
  )
  {
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
  }

  struct BestTrialPick {
    Int_t idx = -9999;
    Int_t trackid = -1;
  };

  //_____________________________________________________________________________
  // Smallest IsGoodHitToAdd residual among trials. No match → trackid stays -1.
  template <typename T>
  BestTrialPick
  FindBestTrialForCluster(
    const std::vector<T*>& trials,
    const std::vector<Int_t>& candidate_ids,
    TPCHit* hit,
    Double_t min_residual_init
  )
  {
    BestTrialPick best_trial;
    Double_t min_residual = min_residual_init;
    for (Int_t cand_idx = 0; cand_idx < (Int_t)trials.size(); ++cand_idx){
      if (!trials[cand_idx]) continue;
      Double_t residual = 0.;
      if (!trials[cand_idx]->IsGoodHitToAdd(hit, residual)) continue;
      if (min_residual <= residual) continue;
      min_residual = residual;
      best_trial.idx = cand_idx;
      best_trial.trackid = candidate_ids[cand_idx];
    }
    return best_trial;
  }

  //_____________________________________________________________________________
  // Assign stripped clusters to the best trial. Flag / edge policy differs by caller.
  // Vertex: Candidate before pick, GoodForTracking on keep.
  // NearTheTarget: pick first, then GoodForTracking (same order as before).
  template <typename T>
  Bool_t
  AssignStrippedClustersToTrials(
    std::vector<T*>& trials,
    const std::vector<Int_t>& candidate_ids,
    const std::vector<TPCHit*>& clusters,
    const std::vector<Int_t>& clusters_original_trackid,
    std::vector<Int_t>& reassign_candidates,
    std::vector<std::pair<Int_t, Int_t>>* move_edges,
    Bool_t set_candidate_flag_first,
    Double_t min_residual_init
  )
  {
    Bool_t reassign = false;
    for (Int_t i = 0; i < (Int_t)clusters.size(); ++i){
      TPCHit* cl = clusters[i];
      const Int_t orig_trackid = clusters_original_trackid[i];

      if (set_candidate_flag_first) cl->SetHoughFlag(Candidate);

      const BestTrialPick best_trial =
        FindBestTrialForCluster(trials, candidate_ids, cl, min_residual_init);

      if (!set_candidate_flag_first) cl->SetHoughFlag(GoodForTracking);

      if (orig_trackid == best_trial.trackid){
        if (set_candidate_flag_first) cl->SetHoughFlag(GoodForTracking);
        trials[best_trial.idx]->AddTPCHit(new TPCLTrackHit(cl));
        continue;
      }

      reassign = true;
      if (best_trial.trackid == -1){
        reassign_candidates.push_back(orig_trackid);
        cl->SetHoughFlag(0);
        continue;
      }

      reassign_candidates.push_back(orig_trackid);
      reassign_candidates.push_back(best_trial.trackid);
      if (move_edges){
        move_edges->push_back(std::make_pair(orig_trackid, best_trial.trackid));
      }
      trials[best_trial.idx]->AddTPCHit(new TPCLTrackHit(cl));
    }
    return reassign;
  }

  //_____________________________________________________________________________
  // Collect trials whose candidate_ids are in wanted_ids. Missing wanted id → false.
  // Optionally delete trials whose id is not wanted (and null their slots).
  template <typename T>
  Bool_t
  CollectTrialsForIds(
    std::vector<T*>& trials,
    const std::vector<Int_t>& candidate_ids,
    const std::vector<Int_t>& wanted_ids,
    std::vector<T*>& out_trials,
    std::vector<Int_t>& out_ids,
    Bool_t delete_unwanted
  )
  {
    out_trials.clear();
    out_ids.clear();
    out_trials.reserve(wanted_ids.size());
    out_ids.reserve(wanted_ids.size());

    if (delete_unwanted){
      for (Int_t i = 0; i < (Int_t)trials.size(); ++i){
        if (!trials[i]) continue;
        if (std::find(wanted_ids.begin(), wanted_ids.end(), candidate_ids[i])
           != wanted_ids.end()) continue;
        delete trials[i];
        trials[i] = nullptr;
      }
    }

    for (Int_t trackid : wanted_ids){
      Int_t found = -1;
      for (Int_t i = 0; i < (Int_t)trials.size(); ++i){
        if (candidate_ids[i] == trackid && trials[i]){
          found = i;
          break;
        }
      }
      if (found < 0) return false;
      out_trials.push_back(trials[found]);
      out_ids.push_back(trackid);
    }
    return true;
  }

  //_____________________________________________________________________________
  template <typename T>
  void
  NullTrialsForIds(
    std::vector<T*>& trials,
    const std::vector<Int_t>& candidate_ids,
    const std::vector<Int_t>& ids
  )
  {
    for (Int_t trackid : ids){
      for (Int_t i = 0; i < (Int_t)trials.size(); ++i){
        if (candidate_ids[i] != trackid) continue;
        trials[i] = nullptr;
      }
    }
  }

  //_____________________________________________________________________________
  // NearTheTarget: connected components on move edges, then all-or-nothing commit.
  template <typename T>
  Bool_t
  CommitReassignComponents(
    std::vector<T*>& TrackCont,
    std::vector<T*>& trial_tracks,
    const std::vector<Int_t>& candidates_trackid,
    const std::vector<Int_t>& reassign_candidates,
    const std::vector<std::pair<Int_t, Int_t>>& reassign_edges,
    Bool_t Exclusive,
    Int_t MinNumOfHits,
    Int_t k18id
  )
  {
    Bool_t any_committed = false;
    const auto components = BuildConnectedComponents(reassign_candidates, reassign_edges);

    for (Int_t i = 0; i < (Int_t)trial_tracks.size(); ++i){
      if (!trial_tracks[i]) continue;
      if (std::find(reassign_candidates.begin(), reassign_candidates.end(),
                   candidates_trackid[i]) != reassign_candidates.end()){
        continue;
      }
      delete trial_tracks[i];
      trial_tracks[i] = nullptr;
    }

    for (const auto& group : components){
      if (group.empty()) continue;

      std::vector<T*> group_trials;
      std::vector<Int_t> group_ids;
      if (!CollectTrialsForIds(trial_tracks, candidates_trackid, group,
                              group_trials, group_ids, false)){
        std::cout << FUNC_NAME + " FATAL Error missing trial for reassign track" << std::endl;
        for (Int_t trackid : group){
          for (Int_t cand_idx = 0; cand_idx < (Int_t)trial_tracks.size(); ++cand_idx){
            if (candidates_trackid[cand_idx] != trackid) continue;
            delete trial_tracks[cand_idx];
            trial_tracks[cand_idx] = nullptr;
          }
          TrackCont[trackid]->SetClustersHoughFlag(GoodForTracking);
        }
        continue;
      }

      if (CommitTrialsAllOrNothing(TrackCont, group_trials, group_ids,
                                  Exclusive, MinNumOfHits, k18id)){
        any_committed = true;
      }
      NullTrialsForIds(trial_tracks, candidates_trackid, group_ids);
    }
    return any_committed;
  }

  //_____________________________________________________________________________
  // NearTheTarget strip: closest target hits (up to MaxStrip), plus optional K18 trial.
  template <typename T>
  Bool_t
  StripNearTargetTrials(
    std::vector<T*>& TrackCont,
    Int_t MinNumOfHits,
    Int_t& k18id,
    std::vector<Int_t>& candidates_trackid,
    std::vector<T*>& trial_tracks,
    std::vector<TPCHit*>& clusters,
    std::vector<Int_t>& clusters_original_trackid
  )
  {
    const Int_t MaxTargetLayer = tpc::LAST_TGT_LAYER + 1;
    static const Int_t MaxStrip = 2;

    Bool_t any_stripped = false;
    k18id = -9999;
    const Int_t ntracks = TrackCont.size();
    for (Int_t trackid = 0; trackid < ntracks; ++trackid){
      T* track = TrackCont[trackid];
      if (track->GetIsAccidental() == 1) continue;
      if (track->GetIsK18() == 1) k18id = trackid;
      if (!tpc::IsInsideTargetCylinder(
           track->GetClosestDistVect() + TVector3(0., 0., tpc::Z_TARGET))) continue;

      Int_t ih = -1;
      if (!FindClosestTargetHit(track, MaxTargetLayer, ih)) continue;
      TPCLTrackHit* hitp = track->GetHit(ih);
      if (!hitp) continue;

      any_stripped = true;
      candidates_trackid.push_back(trackid);

      T* trial = new T(track);
      trial_tracks.push_back(trial);

      for (Int_t iter = 0; iter < MaxStrip; ++iter){
        if (trial->GetNHit() <= MinNumOfHits) break;

        if (iter > 0){
          if (!FindClosestTargetHit(trial, MaxTargetLayer, ih)) break;
          hitp = trial->GetHit(ih);
          if (!hitp) break;
        }

        TPCHit* cl = hitp->GetHit();
        T* strip = new T(trial);
        strip->EraseHit(ih);
        cl->SetHoughFlag(GoodForTracking);
        if (!strip->DoFit(MinNumOfHits)){
          delete strip;
          break;
        }

        clusters.push_back(cl);
        clusters_original_trackid.push_back(trackid);

        delete trial;
        trial = strip;
        trial_tracks.back() = trial;
      }
    }
    if (!any_stripped) return false;

    if (k18id != -9999){
      candidates_trackid.push_back(k18id);
      trial_tracks.push_back(new T(TrackCont[k18id]));
    }
    return true;
  }

  //_____________________________________________________________________________
  // Vertex reassign: hits within cluster_dist_max of each track's vtx approach.
  // false if both empty, or ambiguous (both nearest InOrder(0) and neither size==1).
  template <typename T>
  Bool_t
  CollectVertexCloseHitOrders(
    TPCVertex* vertex,
    T* tracks[2],
    Double_t cluster_dist_max,
    std::vector<Int_t> close_hit_orders[2]
  )
  {
    Int_t closest_hit_idx[2] = {0, 0};
    for (Int_t itrack = 0; itrack < 2; ++itrack){
      close_hit_orders[itrack].clear();
      const TVector3 vtx_pos = vertex->GetTrackPos(itrack);
      Double_t min_dist = 1.e10;
      for (Int_t ih = 0, n = tracks[itrack]->GetNHit(); ih < n; ++ih){
        const Double_t d =
          (tracks[itrack]->GetHitInOrder(ih)->GetLocalCalPosHelix() - vtx_pos).Mag();
        if (d < cluster_dist_max){
          close_hit_orders[itrack].push_back(tracks[itrack]->GetOrder(ih));
        }
        if (d < min_dist){
          closest_hit_idx[itrack] = ih;
          min_dist = d;
        }
      }
    }

    // Skip ambiguous geometry: both tracks' nearest hit is InOrder(0) (track end)
    // and neither has exactly one cluster in cluster_dist_max.
    if (closest_hit_idx[0] == 0 && closest_hit_idx[1] == 0 &&
       close_hit_orders[0].size() != 1 && close_hit_orders[1].size() != 1){
      return false;
    }
    if (close_hit_orders[0].empty() && close_hit_orders[1].empty()) return false;
    return true;
  }

  //_____________________________________________________________________________
  // Vertex reassign strip: Erase close hits, DoFit, fill trials/clusters.
  // DoFit failure clears trials and restores GoodForTracking on tracks[0..itrack].
  template <typename T>
  Bool_t
  StripVertexPairTrials(
    T* tracks[2],
    const Int_t trackids[2],
    const std::vector<Int_t> close_hit_orders[2],
    Int_t MinNumOfHits,
    std::vector<T*>& trial_tracks,
    std::vector<Int_t>& candidates_trackid,
    std::vector<TPCHit*>& clusters,
    std::vector<Int_t>& clusters_original_trackid
  )
  {
    trial_tracks.clear();
    candidates_trackid.clear();
    clusters.clear();
    clusters_original_trackid.clear();

    for (Int_t itrack = 0; itrack < 2; ++itrack){
      T* trial = new T(tracks[itrack]);
      trial->EraseHits(close_hit_orders[itrack]);
      if (!trial->DoFit(MinNumOfHits)){
        del::ClearContainer(trial_tracks);
        delete trial;
        for (Int_t t = 0; t <= itrack; ++t){
          tracks[t]->SetClustersHoughFlag(GoodForTracking);
        }
        return false;
      }
      trial_tracks.push_back(trial);
      candidates_trackid.push_back(trackids[itrack]);
      for (Int_t ord : close_hit_orders[itrack]){
        clusters.push_back(tracks[itrack]->GetHit(ord)->GetHit());
        clusters_original_trackid.push_back(trackids[itrack]);
      }
    }
    return true;
  }

  template <typename T> void
  CalcTracks(std::vector<T*>& TrackCont)
  {
    for(auto& track: TrackCont){
      track->Calculate();
    }
  }

  template <typename T> void
  DropFailedTracksBelowMinHits(std::vector<T*>& track_cont, Int_t min_hits)
  {
    for(Int_t i = static_cast<Int_t>(track_cont.size()) - 1; i >= 0; --i){
      T* track = track_cont[i];
      if(!track || track->GetNHit() < min_hits){
        delete track;
        track_cont.erase(track_cont.begin() + i);
      }
    }
  }

  //_____________________________________________________________________________
  template <typename T> void
  ExclusiveTracking(std::vector<T*>& TrackCont)
  {
    for(auto& track: TrackCont){
      track->DoFitExclusive();
      track->CalculateExclusive();
    }
  }

  template <typename T> void
  MarkingAccidentalTracks(std::vector<T*>& TrackCont)
  {
    for(auto& track: TrackCont){
      if(track && track->GetIsK18()!=1 && track->GetIsAccidental()!=1) track->CheckIsAccidental();
    }
  }

  //_____________________________________________________________________________
  // Beam split at the target continues straight; a scatter bends.
  // Compare a's helix direction at the target with a straight-line fit of b's hits.
  template <typename T>
  Bool_t
  IsStraightContinuation(const T* a, const T* b)
  {
    if constexpr (std::is_same_v<T, TPCLocalTrackHelix>) {
      const Double_t par[5] = {
        a->Getcx(), a->Getcy(), a->Getz0(), a->Getr(), a->Getdz()
      };
      const TVector3 da =
        a->CalcHelixMom(par, TMath::ATan2(-a->Getcy(), -a->Getcx()));
      Double_t sz = 0., szz = 0., sx = 0., sxz = 0., sy = 0., syz = 0.;
      const Int_t n = b->GetNHit();
      for (Int_t i = 0; i < n; ++i) {
        const TVector3 p = b->GetHit(i)->GetLocalHitPos();
        sz += p.z();
        szz += p.z() * p.z();
        sx += p.x();
        sxz += p.x() * p.z();
        sy += p.y();
        syz += p.y() * p.z();
      }
      const Double_t den = n * szz - sz * sz;
      if (n < 2 || den == 0. || da.z() == 0.) return false;
      const Double_t bx = (n * sxz - sx * sz) / den;
      const Double_t by = (n * syz - sy * sz) / den;
      const Double_t kxz =
        TMath::RadToDeg() * (TMath::ATan(da.x() / da.z()) - TMath::ATan(bx));
      const Double_t kyz =
        TMath::RadToDeg() * (TMath::ATan(da.y() / da.z()) - TMath::ATan(by));
      const Double_t rx =
        (kxz - FRAGMENT_MERGE_KINK_OFFSET_XZ_DEG) / FRAGMENT_MERGE_KINK_SIGMA_XZ_DEG;
      const Double_t ry =
        (kyz - FRAGMENT_MERGE_KINK_OFFSET_YZ_DEG) / FRAGMENT_MERGE_KINK_SIGMA_YZ_DEG;
      return rx * rx + ry * ry
             < FRAGMENT_MERGE_KINK_MAX_NSIGMA * FRAGMENT_MERGE_KINK_MAX_NSIGMA;
    }
    return true;
  }

  //_____________________________________________________________________________
  template <typename T>
  Bool_t
  PassesTargetCylinder(const T* track)
  {
    return tpc::IsInsideTargetCylinder(
      track->GetClosestDistVect() + TVector3(0., 0., tpc::Z_TARGET));
  }

  //_____________________________________________________________________________
  template <typename T>
  Bool_t
  HasHitDownstreamOfTarget(const T* track)
  {
    for (Int_t i = 0; i < track->GetNHit(); ++i) {
      if (track->GetHit(i)->GetLocalHitPos().z() > tpc::Z_TARGET) return true;
    }
    return false;
  }

  //_____________________________________________________________________________
  template <typename T>
  Bool_t
  HasBeamLikeMomentum(const T* track)
  {
    if constexpr (std::is_same_v<T, TPCLocalTrackHelix>) {
      return track->GetMom0().Mag()
             >= TPCLocalTrackHelix::BeamMomentum() - BEAM_TAG_MOM_OFFSET_GEV;
    }
    return true;
  }

  //_____________________________________________________________________________
  template <typename T> void
  MarkingBeamTracks(std::vector<T*>& TrackCont)
  {
    static const Bool_t BeamThroughTPC = (gUser.GetParameter("BeamThroughTPC") == 1.);
    if(BeamThroughTPC) return;

    const Double_t max_abs_dz = BeamTagMaxAbsDz();

    for(auto& track: TrackCont){
      if(!track || track->GetIsBeam()==1 || track->GetIsK18()==1) continue;
      if(track->GetCharge() == TPCLocalTrackHelix::BeamCharge() &&
         TMath::Abs(track->Getdz()) < max_abs_dz &&
         (HasBeamLikeMomentum(track) || !HasHitDownstreamOfTarget(track)) &&
         !(HasHitDownstreamOfTarget(track) && PassesTargetCylinder(track))){
        track->SetIsBeam(1);
      }
    }
  }

  template <typename T> void
  MarkingClusteredAccidentalTracks(std::vector<T*>& TrackCont, std::vector<TPCVertex*>& ClusteredVertexCont)
  {
    for(auto& vertex: ClusteredVertexCont){
      vertex->SetIsAccidental();
      Int_t ntracks = vertex->GetNTracks();
      for(Int_t i=0; i<ntracks; i++){
        Int_t id = vertex->GetTrackId(i);
        TrackCont[id]->SetIsAccidental();
      }
    }
  }

  //_____________________________________________________________________________
  //reset houghflag of remain clusters
  void
  ResetHoughFlag(const std::vector<TPCClusterContainer>& ClCont, Int_t flagID=Candidate)
  {

    for(Int_t layer=0; layer<NumOfLayersTPC; layer++){
      for(Int_t ci=0, n=ClCont[layer].size(); ci<n; ci++){
        auto cl = ClCont[layer][ci];
        TPCHit* hit = cl->GetMeanHit();
        if(hit->GetHoughFlag()==flagID) hit->SetHoughFlag(0);
      } //ci
    } //layer
  }

  //_____________________________________________________________________________
  template <typename T> void
  GetTrackClCont(T* track, std::vector<TVector3>& gHitPos)
  {

    Int_t n = track->GetNHit();
    for(Int_t i=0; i<n; ++i){
      TPCLTrackHit *hitp = track->GetHit(i);
      TVector3 pos = hitp->GetLocalHitPos();
      gHitPos.push_back(pos);
    }
  }

  //_____________________________________________________________________________
  template <typename T> Bool_t
  IsGood(T* track, Int_t MinNumOfHits)
  {

    Bool_t status = false;
    if(track->IsBackward()) status = true;
    else if(track->GetNHit() >= MinNumOfHits) status = true; //track w/ enough clusters
    return status;
  }

  //_____________________________________________________________________________
  //Convert a straight line track into helix track
  Bool_t
  ConvertTrack(TPCLocalTrack *LinearTrack, TPCLocalTrackHelix *HelixTrack)
  {

    Int_t n = LinearTrack->GetNHit();
    for(Int_t i=0; i<n; ++i){
      TPCLTrackHit *hitp = LinearTrack->GetHit(i);
      HelixTrack->AddTPCHit(hitp);
    }
    Double_t LinearPar[4];
    LinearTrack->GetParam(LinearPar);
    Bool_t status = HelixTrack->ConvertParam(LinearPar);
    delete LinearTrack;
    if(status &&
       HelixTrack->Getr() < MIN_HELIX_RADIUS_LINEAR_CONVERT) status = false;
    return status;
  }

  //_____________________________________________________________________________
  template <typename T> Bool_t
  AddClusters(T* Track, const std::vector<TPCClusterContainer>& ClCont, Int_t HoughFlag=0)
  {

    Bool_t status = false;
    //Residual check with other hits
    for(Int_t layer=0; layer<NumOfLayersTPC; layer++){
      for(Int_t ci=0, n=ClCont[layer].size(); ci<n; ci++){
        auto cl = ClCont[layer][ci];
        TPCHit* hit = cl->GetMeanHit();
        if(hit->GetHoughFlag()!=HoughFlag) continue;
        Double_t resi=0.;
        if(Track->IsGoodHitToAdd(hit, resi)){
          Int_t vtxflag = Track->GetVtxFlag();
          TVector3 pos  = hit->GetPosition();
          Int_t side    = Track->Side(pos);
          //Vertex inside the target : vtxflag = -1 or 1 / outside vtxflag = 0
          //if track and new cluster are on the same side and vertex in the target : vtxflag*side = 1
          //if vertex is outside of the target : vtxflag*side = 0
          if(vtxflag*side >= 0){
            Track->AddTPCHit(new TPCLTrackHit(hit));
            status = true;
          }
        }
        //else std::cout<<"resi "<<resi<<std::endl;
      } //ci
    } //layer
    return status;
  }
  // Re-tag completed generic/restored tracks against K18 RK VP references.
  void
  RetagRestoredK18Tracks(const std::vector<std::vector<TVector3>>& VPs,
                         std::vector<TPCLocalTrackHelix*>& TrackCont)
  {
    for (auto* track : TrackCont) {
      if (!track || track->GetIsK18() == 1 || track->GetNHit() == 0) continue;
      for (Int_t ivp = 0; ivp < static_cast<Int_t>(VPs.size()); ++ivp) {
        TPCLocalTrackHelix trackref;
        for (const auto& pos : VPs[ivp]) trackref.AddVPHit(pos);
        if (!trackref.DoVPFit()) continue;

        Int_t n_matched = 0, n_upstream = 0, n_downstream = 0;
        Double_t sum_residual = 0., max_residual = 0.;
        Double_t sum_downstream_residual = 0., max_downstream_residual = 0.;
        for (Int_t ihit = 0; ihit < track->GetNHit(); ++ihit) {
          TPCHit* hit = track->GetHitInOrder(ihit)->GetHit();
          Double_t residual = 0.;
          if (!trackref.ResidualCheck(hit->GetPosition(), GetK18TagCuts().xz_window, GetK18TagCuts().y_window, residual)) continue;
          ++n_matched;
          sum_residual += residual;
          max_residual = TMath::Max(max_residual, residual);
          if (hit->GetPosition().Z() < tpc::Z_TARGET - 10.) {
            ++n_upstream;
          }
          else {
            ++n_downstream;
            sum_downstream_residual += residual;
            max_downstream_residual = TMath::Max(max_downstream_residual, residual);
          }
        }

        if (n_matched < GetK18TagCuts().min_matched_fraction*track->GetNHit()) continue;
        const Double_t mean_residual = n_matched > 0
          ? sum_residual/n_matched : std::numeric_limits<Double_t>::max();
        const Double_t mean_downstream_residual = n_downstream > 0
          ? sum_downstream_residual/n_downstream : std::numeric_limits<Double_t>::max();
        const Bool_t normal_k18 = n_upstream >= GetK18TagCuts().normal_min_upstream_hits
          && mean_residual < GetK18TagCuts().association_mean_residual
          && max_residual < GetK18TagCuts().association_max_residual;
        const Bool_t downstream_dominant_k18 = n_upstream <= GetK18TagCuts().downstream_max_upstream_hits
          && n_downstream >= GetK18TagCuts().downstream_min_hits
          && mean_downstream_residual < GetK18TagCuts().downstream_residual_max
          && max_downstream_residual < GetK18TagCuts().downstream_residual_max;
        if (!normal_k18 && !downstream_dominant_k18) continue;

        track->SetIsK18();
        track->SetIsBeam();
        track->SetIsAccidental(0);
        track->SetTrackID(ivp);
        break;
      }
    }
  }

  // Merge duplicate K18 fragments only when both point to the same RK VP track.
  Bool_t
  MergeK18Fragments(const std::vector<std::vector<TVector3>>& VPs,
                    std::vector<TPCLocalTrackHelix*>& TrackCont,
                    Int_t MinNumOfHits)
  {
    Bool_t merged_any = false;
    Bool_t merged_in_pass = true;
    while (merged_in_pass) {
      merged_in_pass = false;
      for (Int_t i = 0; i < static_cast<Int_t>(TrackCont.size()) && !merged_in_pass; ++i) {
        TPCLocalTrackHelix* parent = TrackCont[i];
        if (!parent || parent->GetIsK18() != 1) continue;
        const Int_t ivp = parent->GetTrackID();
        if (ivp < 0 || ivp >= static_cast<Int_t>(VPs.size())) continue;

        TPCLocalTrackHelix trackref;
        for (const auto& pos : VPs[ivp]) trackref.AddVPHit(pos);
        if (!trackref.DoVPFit()) continue;
        Double_t RKHelixParam[5];
        trackref.GetParam(RKHelixParam);

        for (Int_t j = i + 1; j < static_cast<Int_t>(TrackCont.size()); ++j) {
          TPCLocalTrackHelix* fragment = TrackCont[j];
          if (!fragment || fragment->GetIsK18() != 1 || fragment->GetTrackID() != ivp) continue;

          TPCLocalTrackHelix* merged = new TPCLocalTrackHelix(parent);
          Int_t n_matched_fragment_hits = 0;
          for (Int_t ihit = 0; ihit < fragment->GetNHit(); ++ihit) {
            TPCHit* hit = fragment->GetHitInOrder(ihit)->GetHit();
            Bool_t already_on_track = false;
            for (Int_t iparent = 0; iparent < parent->GetNHit(); ++iparent)
              if (parent->GetHitInOrder(iparent)->GetHit() == hit) { already_on_track = true; break; }
            if (already_on_track) continue;
            Double_t residual = 0.;
            if (!trackref.ResidualCheck(hit->GetPosition(), GetK18TagCuts().xz_window, GetK18TagCuts().y_window, residual)) continue;
            merged->AddTPCHit(new TPCLTrackHit(hit));
            ++n_matched_fragment_hits;
          }

          if (n_matched_fragment_hits < GetK18TagCuts().min_matched_fraction*fragment->GetNHit() ||
              !merged->DoFit(RKHelixParam, MinNumOfHits)) {
            delete merged;
            continue;
          }

          merged->SetIsK18();
          merged->SetIsBeam();
          merged->SetIsAccidental(0);
          merged->SetTrackID(ivp);
          merged->SetClustersHoughFlag(K18Tracks);
          TrackCont[i] = merged;
          TrackCont.erase(TrackCont.begin() + j);
          delete parent;
          delete fragment;
          merged_any = true;
          merged_in_pass = true;
          break;
        }
      }
    }
    return merged_any;
  }

  // Keep one K18 tag per RK VP: the track with the smallest mean 3D residual wins.
  void
  KeepBestK18TrackPerVP(const std::vector<std::vector<TVector3>>& VPs,
                        std::vector<TPCLocalTrackHelix*>& TrackCont)
  {
    std::vector<Int_t> best_track(VPs.size(), -1);
    std::vector<Double_t> best_residual(VPs.size(), std::numeric_limits<Double_t>::max());
    for (Int_t itrack = 0; itrack < static_cast<Int_t>(TrackCont.size()); ++itrack) {
      TPCLocalTrackHelix* track = TrackCont[itrack];
      if (!track || track->GetIsK18() != 1 || track->GetNHit() == 0) continue;
      const Int_t ivp = track->GetTrackID();
      if (ivp < 0 || ivp >= static_cast<Int_t>(VPs.size())) continue;

      TPCLocalTrackHelix trackref;
      for (const auto& pos : VPs[ivp]) trackref.AddVPHit(pos);
      if (!trackref.DoVPFit()) continue;
      Double_t sum_residual = 0.;
      Int_t n_residual = 0;
      for (Int_t ihit = 0; ihit < track->GetNHit(); ++ihit) {
        Double_t residual = 0.;
        if (!trackref.ResidualCheck(track->GetHitInOrder(ihit)->GetHit()->GetPosition(),
                                    std::numeric_limits<Double_t>::max(),
                                    std::numeric_limits<Double_t>::max(), residual)) continue;
        sum_residual += residual;
        ++n_residual;
      }
      if (n_residual == 0) continue;
      const Double_t mean_residual = sum_residual/n_residual;
      if (mean_residual < best_residual[ivp]) {
        if (best_track[ivp] >= 0) TrackCont[best_track[ivp]]->SetIsK18(0);
        best_track[ivp] = itrack;
        best_residual[ivp] = mean_residual;
      }
      else {
        track->SetIsK18(0);
      }
    }
  }

  //_____________________________________________________________________________
  // True if track_id is already registered for fragment erase.
  Bool_t
  CandidateIdsContain(
    const std::vector<Int_t>& candidates,
    Int_t track_id
  )
  {
    return std::find(candidates.begin(), candidates.end(), track_id) != candidates.end();
  }

  //_____________________________________________________________________________
  // True if every hit lies in the beam-like corridor (IsBeamLikeHit).
  template <typename T>
  Bool_t
  AllHitsBeamLike(T* track)
  {
    for (Int_t ihit = 0; ihit < track->GetNHit(); ++ihit) {
      TPCHit* hit = track->GetHitInOrder(ihit)->GetHit();
      if (!track->IsBeamLikeHit(hit->GetPosition())) return false;
    }
    return true;
  }

  //_____________________________________________________________________________
  // Pass A gate: K18 / mixed beam-like / dist+mid-angle / target-cylinder vtx / candidates.
  template <typename T>
  Bool_t
  VertexMergePassesGate(
    TPCVertex* vertex,
    const std::vector<T*>& TrackCont,
    const std::vector<Int_t>& candidates
  )
  {
    const Int_t id0 = vertex->GetTrackId(0);
    const Int_t id1 = vertex->GetTrackId(1);
    if (TrackCont[id0]->GetIsK18() == 1 || TrackCont[id1]->GetIsK18() == 1) return false;

    const Bool_t isbeam1 = AllHitsBeamLike(TrackCont[id0]);
    const Bool_t isbeam2 = AllHitsBeamLike(TrackCont[id1]);
    const Bool_t both_beamlike = isbeam1 && isbeam2;
    if (isbeam1 != isbeam2) return false;

    const Double_t angle_window = 0.4 * TMath::Pi();
    if (vertex->GetClosestDist() > FragmentMergeClosestDistMax ||
        TMath::Abs(vertex->GetOpeningAngle() - 0.5 * TMath::Pi()) < angle_window) {
      return false;
    }

    if (!both_beamlike) {
      const TVector3 vtx = vertex->GetVertex();
      if (TMath::Hypot(vtx.x(), vtx.z() - tpc::Z_TARGET) < tpc::TARGET_RADIUS &&
          TMath::Abs(vtx.y()) < tpc::TARGET_HALF_Y) {
        return false;
      }
    }

    if (CandidateIdsContain(candidates, id0) || CandidateIdsContain(candidates, id1)) return false;
    return true;
  }

  //_____________________________________________________________________________
  // Longer track becomes trackid1 (parent for merge).
  template <typename T>
  void
  OrderTrackIdsByHitCount(
    TPCVertex* vertex,
    const std::vector<T*>& TrackCont,
    Int_t& trackid1,
    Int_t& trackid2
  )
  {
    trackid1 = vertex->GetTrackId(0);
    trackid2 = vertex->GetTrackId(1);
    if (TrackCont[trackid1]->GetNHit() < TrackCont[trackid2]->GetNHit()) {
      trackid1 = vertex->GetTrackId(1);
      trackid2 = vertex->GetTrackId(0);
    }
  }

  //_____________________________________________________________________________
  // new T(parent); optionally copy all fragment hits (Pass A/C). Pass B uses false.
  template <typename T>
  T*
  BuildMergedTrack(
    T* parent,
    T* fragment,
    Bool_t add_all_fragment_hits
  )
  {
    T* merged = new T(parent);
    if (add_all_fragment_hits) {
      for (Int_t ihit = 0; ihit < fragment->GetNHit(); ++ihit) {
        merged->AddTPCHit(new TPCLTrackHit(fragment->GetHitInOrder(ihit)->GetHit()));
      }
    }
    return merged;
  }

  //_____________________________________________________________________________
  // Restore GoodForTracking on both fragment pieces after a failed merge path.
  template <typename T>
  void
  RestoreFragmentFlags(T* track1, T* track2)
  {
    track1->SetClustersHoughFlag(GoodForTracking);
    track2->SetClustersHoughFlag(GoodForTracking);
  }

  //_____________________________________________________________________________
  // FitTrack; on size+1 run Calculate/Exclusive and optional CheckIsAccidental.
  // Ownership: merged_track becomes TrackCont.back() after a successful FitTrack.
  template <typename T>
  Bool_t
  TryFitMergedTrack(
    T*& merged_track,
    Bool_t call_check_accidental,
    Bool_t Exclusive,
    Int_t MinNumOfHits,
    const std::vector<TPCClusterContainer>& fit_cl_cont,
    std::vector<T*>& TrackCont,
    std::vector<T*>& TrackContFailed
  )
  {
    const Int_t n_before = TrackCont.size();
    tpc::FitTrack(merged_track, GoodForTracking, fit_cl_cont, TrackCont, TrackContFailed, MinNumOfHits);
    const Int_t n_after = TrackCont.size();
    if (n_before + 1 != n_after) return false;

    merged_track = TrackCont[n_after - 1];
    merged_track->Calculate();
    if (Exclusive) {
      merged_track->DoFitExclusive();
      merged_track->CalculateExclusive();
    }
    if (call_check_accidental) merged_track->CheckIsAccidental();
    return true;
  }

  //_____________________________________________________________________________
  // Pass A: TestMergedTrack → push candidates before FitTrack; fail → pop + retry list.
  template <typename T>
  void
  TryPassVertexMergeOne(
    TPCVertex* vertex,
    const std::vector<TPCClusterContainer>& ClCont,
    std::vector<T*>& TrackCont,
    std::vector<T*>& TrackContFailed,
    std::vector<Int_t>& candidates,
    std::vector<TPCVertex*>& candidates_VertexCont,
    Bool_t Exclusive,
    Int_t MinNumOfHits
  )
  {
    if (!VertexMergePassesGate(vertex, TrackCont, candidates)) return;

#if DebugDisp
    vertex->Print(FUNC_NAME + " Vertex candidate for merging tracks");
#endif

    Int_t trackid1 = 0;
    Int_t trackid2 = 0;
    OrderTrackIdsByHitCount(vertex, TrackCont, trackid1, trackid2);
    T* track1 = TrackCont[trackid1];
    T* track2 = TrackCont[trackid2];
    T* merged_track = BuildMergedTrack(track1, track2, true);

    if (!merged_track->TestMergedTrack()) {
      candidates_VertexCont.push_back(vertex);
      delete merged_track;
      return;
    }
    // Register fragment ids before FitTrack; pop both on fit failure.
    candidates.push_back(trackid1);
    candidates.push_back(trackid2);

#if DebugDisp
    merged_track->Print(FUNC_NAME + " Before fitting the merged track");
#endif

    if (TryFitMergedTrack(merged_track, true, Exclusive, MinNumOfHits, ClCont, TrackCont, TrackContFailed)) {
#if DebugDisp
      merged_track->Print(FUNC_NAME + " After fitting the merged track");
#endif
      return;
    }

    candidates_VertexCont.push_back(vertex);
    RestoreFragmentFlags(track1, track2);
    candidates.pop_back();
    candidates.pop_back();
  }

  //_____________________________________________________________________________
  // Pass B: clusters_fortest FitTrack (no TestMergedTrack); drop if lost hits > 3.
  template <typename T>
  void
  TryPassVertexRetryOne(
    TPCVertex* vertex,
    std::vector<T*>& TrackCont,
    std::vector<T*>& TrackContFailed,
    std::vector<Int_t>& candidates,
    Bool_t Exclusive,
    Int_t MinNumOfHits
  )
  {
    Int_t trackid1 = vertex->GetTrackId(0);
    Int_t trackid2 = vertex->GetTrackId(1);
    if (CandidateIdsContain(candidates, trackid1) || CandidateIdsContain(candidates, trackid2)) return;

#if DebugDisp
    vertex->Print(FUNC_NAME + " Vertex candidate for merging tracks");
#endif

    OrderTrackIdsByHitCount(vertex, TrackCont, trackid1, trackid2);
    T* track1 = TrackCont[trackid1];
    T* track2 = TrackCont[trackid2];
    T* merged_track = BuildMergedTrack(track1, track2, false);
    const Int_t total_nhit = track1->GetNHit() + track2->GetNHit();
    std::vector<TPCClusterContainer> clusters_fortest(NumOfLayersTPC);
    for (Int_t hitid = 0; hitid < track2->GetNHit(); ++hitid) {
      TPCHit* hit = track2->GetHitInOrder(hitid)->GetHit();
      hit->SetHoughFlag(0);
      const Int_t layer = hit->GetLayer();
      clusters_fortest[layer].push_back(hit->GetParentCluster());
    }

    if (!TryFitMergedTrack(merged_track, true, Exclusive, MinNumOfHits, clusters_fortest,
                           TrackCont, TrackContFailed)) {
      RestoreFragmentFlags(track1, track2);
      return;
    }

#if DebugDisp
    std::cout << FUNC_NAME << " #of bad clusters : " << total_nhit - merged_track->GetNHit() << std::endl;
#endif

    if (total_nhit - merged_track->GetNHit() > 3) {
      delete merged_track;
      TrackCont.pop_back();
      RestoreFragmentFlags(track1, track2);
      return;
    }

    candidates.push_back(trackid1);
    candidates.push_back(trackid2);
  }

  //_____________________________________________________________________________
  // Pass C: opposite target-side pairs; AllowTargetCrossingMerge + chi2/NDF
  // (no CheckIsAccidental).
  template <typename T>
  void
  PassRestoreFragmentTargetSidePairs(
    const std::vector<TPCClusterContainer>& ClCont,
    std::vector<T*>& TrackCont,
    std::vector<T*>& TrackContFailed,
    std::vector<Int_t>& candidates,
    Bool_t Exclusive,
    Int_t MinNumOfHits
  )
  {
    const auto& beam_extension_cuts = GetBeamFragmentExtensionCuts();
    const Int_t n_original_tracks = TrackCont.size();
    for (Int_t id1 = 0; id1 < n_original_tracks; ++id1) {
      if (CandidateIdsContain(candidates, id1)) continue;
      T* track1 = TrackCont[id1];
      Int_t nup1 = 0;
      Int_t ndown1 = 0;
      for (Int_t ihit = 0; ihit < track1->GetNHit(); ++ihit) {
        const TVector3 pos = track1->GetHitInOrder(ihit)->GetHit()->GetPosition();
        if (pos.z() < tpc::Z_TARGET) ++nup1;
        else ++ndown1;
      }
      if (nup1 == ndown1) continue;

      for (Int_t id2 = id1 + 1; id2 < n_original_tracks; ++id2) {
        if (CandidateIdsContain(candidates, id2)) continue;
        T* track2 = TrackCont[id2];
        Int_t nup2 = 0;
        Int_t ndown2 = 0;
        for (Int_t ihit = 0; ihit < track2->GetNHit(); ++ihit) {
          const TVector3 pos = track2->GetHitInOrder(ihit)->GetHit()->GetPosition();
          if (pos.z() < tpc::Z_TARGET) ++nup2;
          else ++ndown2;
        }
        if (nup2 == ndown2 || (nup1 > ndown1) == (nup2 > ndown2)) continue;

        T* parent = track1->GetNHit() >= track2->GetNHit() ? track1 : track2;
        T* fragment = parent == track1 ? track2 : track1;
        T* merged_track = new T(parent);
        merged_track->SetAllowTargetCrossingMerge();
        fragment->SetClustersHoughFlag(0);
        for (Int_t ihit = 0; ihit < fragment->GetNHit(); ++ihit) {
          TPCHit* hit = fragment->GetHitInOrder(ihit)->GetHit();
          merged_track->AddTPCHit(new TPCLTrackHit(hit));
        }
        if (!merged_track->TestMergedTrack()) {
          fragment->SetClustersHoughFlag(GoodForTracking);
          delete merged_track;
          continue;
        }

        const Int_t n_before = TrackCont.size();
        tpc::FitTrack(merged_track, GoodForTracking, ClCont, TrackCont, TrackContFailed, MinNumOfHits);
        if (TrackCont.size() == n_before + 1) {
          merged_track = TrackCont.back();
          merged_track->Calculate();
          if (Exclusive) {
            merged_track->DoFitExclusive();
            merged_track->CalculateExclusive();
          }
          if (merged_track->GetNHit() > parent->GetNHit() &&
              merged_track->GetChiSquare() < beam_extension_cuts.max_chi2_ndf &&
              IsStraightContinuation(parent, fragment)) {
            candidates.push_back(id1);
            candidates.push_back(id2);
            break;
          }
          TrackCont.pop_back();
          delete merged_track;
        }
        parent->SetClustersHoughFlag(GoodForTracking);
        fragment->SetClustersHoughFlag(GoodForTracking);
      }
    }
  }

  //_____________________________________________________________________________
  // Descending erase of merged fragment ids, then VertexSearch refresh.
  template <typename T>
  void
  EraseCandidatesAndRefreshVertices(
    std::vector<T*>& TrackCont,
    std::vector<TPCVertex*>& VertexCont,
    const std::vector<Int_t>& candidates
  )
  {
    if (candidates.empty()) return;

    std::vector<Int_t> sorted_ids = candidates;
    std::sort(sorted_ids.begin(), sorted_ids.end(), std::greater<Int_t>());
    for (Int_t track_id : sorted_ids) {
      T* prevtrack = TrackCont[track_id];
      TrackCont.erase(TrackCont.begin() + track_id);
      delete prevtrack;
    }

    del::ClearContainer(VertexCont);
    tpc::VertexSearch(TrackCont, VertexCont);
  }

} //namespace

namespace tpc{
//_____________________________________________________________________________
template <typename T> Bool_t
FitStep(T* Track,
	const std::vector<TPCClusterContainer>& ClCont,
	std::vector<T*>& TrackContFailed,
	Int_t MinNumOfHits)
{

  Bool_t status = true;
  if(Track->DoFit(MinNumOfHits)){
    Track->SetClustersHoughFlag(Candidate);

#if DebugDisp
    Track->Print(FUNC_NAME+" Fitting is succeeded");
    //Track->Print(FUNC_NAME+" Fitting is succeeded", true);
#endif
  }
  else{ //Fitting is failed. (reset clusters' Hough flag)
    Track->SetClustersHoughFlag(0);
    Track->SetFlag(0);
    TrackContFailed.push_back(Track);

#if DebugDisp
    Track->Print(FUNC_NAME+" Fitting is failed");
#endif
    status = false;
  }

  return status;
}

//_____________________________________________________________________________
// FitTrack: Iteratively extend a seed Track by adding clusters and re-fitting.
//
// while(true){
//   if(nstep > MaxFitSteps)                // safety stop (before copy)
//     -> finalize(Track); break
//
//   ExtendedTrack = copy(Track)            // work on a copy; promote on success
//
//   if(nstep > 0 && !AddClusters)          // no good clusters left
//     -> try BadHough / BadTracking pools (last-chance);
//        if still none -> finalize(Track); break
//
//   if(FitStep(ExtendedTrack))             // fit improved -> adopt
//     -> Track = ExtendedTrack
//   else                                   // fit degraded -> stop
//     -> finalize(Track); break
//
//   nstep++
// }
//
// finalize(track):
//   IsGood(track) ? TrackCont (Houghflag) : TrackContFailed (BadForTracking)
//   - hits in TrackContFailed may be reused as seeds by other tracks.
//_____________________________________________________________________________
template <typename T> void
FitTrack(T* Track, Int_t Houghflag,
         const std::vector<TPCClusterContainer>& ClCont,
         std::vector<T*>& TrackCont,
         std::vector<T*>& TrackContFailed,
         Int_t MinNumOfHits)
{

  std::chrono::milliseconds sec;
  auto fit_start = std::chrono::high_resolution_clock::now();

#if DebugDisp
  Track->Print(FUNC_NAME+" An initial track for fitting");
  //Track->Print(FUNC_NAME+" An initial track for fitting", true);
#endif

  Int_t nstep = 0;
  while(true){
    // nstep == 0 is the initial iteration: fit the seed track as-is.
    // MaxFitSteps check is harmless at nstep == 0 (always false),
    // and AddClusters is explicitly guarded by 'nstep > 0' below.
    if(nstep > MaxFitSteps){ //Tracking is over
      if(IsGood(Track, MinNumOfHits)){
#if DebugDisp
        Track->Print(FUNC_NAME+" Tracking is over. track is good for tracking");
        //Track->Print(FUNC_NAME+" Tracking is over. track is good for tracking", true);
#endif
        Track->SetClustersHoughFlag(Houghflag);
        TrackCont.push_back(Track);
      }
      else{
#if DebugDisp
        Track->Print(FUNC_NAME+" Tracking is over. track is not good for tracking");
        //Track->Print(FUNC_NAME+" Tracking is over. track is not good for tracking", true);
#endif
        Track->SetClustersHoughFlag(BadForTracking); //track w/ few clusters
        Track->SetFlag(0);
        TrackContFailed.push_back(Track);
      }
      break;
    }

    T *ExtendedTrack = new T(Track);
    Int_t thr_ncl = 0; // hit-count check is deferred to IsGood() at the end.

    if(nstep > 0 && !AddClusters(ExtendedTrack, ClCont)){
      // No more clusters for addding, then check for clusters of bad tracks.
      Bool_t add_badhough    = AddClusters(ExtendedTrack, ClCont, BadHoughTransform);
      Bool_t add_badtracking = AddClusters(ExtendedTrack, ClCont, BadForTracking);
      if(!add_badhough && !add_badtracking){
        delete ExtendedTrack;
        if(IsGood(Track, MinNumOfHits)){
#if DebugDisp
          Track->Print(FUNC_NAME+" track is good and no more cluster to add");
          //Track->Print(FUNC_NAME+" track is good and no more cluster to add", true);
#endif
          Track->SetClustersHoughFlag(Houghflag);
          TrackCont.push_back(Track);
        }
        else{
#if DebugDisp
          Track->Print(FUNC_NAME+" Track is not good and no more cluster to add");
          //Track->Print(FUNC_NAME+" Track is not good and no more cluster to add", true);
#endif
          Track->SetClustersHoughFlag(BadForTracking); //track w/ few clusters
          Track->SetFlag(0);
          TrackContFailed.push_back(Track);
        }
        break; //No more cluster to add
      }
    } // No more cluster to add

    //After adding more clusters, fitting starts.
    if(FitStep(ExtendedTrack, ClCont, TrackContFailed, thr_ncl)){
      delete Track;
      Track = ExtendedTrack; //Updates the track
#if DebugDisp
      std::cout << "extension" << std::endl;
#endif
    }
    else{
      if(nstep!=0 && IsGood(Track, MinNumOfHits)){
#if DebugDisp
        Track->Print(FUNC_NAME+" no more clusters to add");
        //Track->Print(FUNC_NAME+" no more clusters to add", true);
#endif
        Track->SetClustersHoughFlag(Houghflag);
        TrackCont.push_back(Track);
      }
      else{
#if DebugDisp
        std::cout << "delete" << std::endl;
#endif
        delete Track;
        Track = nullptr;
      }
      break; //Extended track's fitting is failed
    }

#if DebugDisp
    std::cout << FUNC_NAME + " # of fitting steps for tracking: " << nstep << std::endl;
    std::cout << FUNC_NAME + " #track : " << TrackCont.size() << " #failed track : " << TrackContFailed.size() << std::endl;
    std::cout << std::endl;
#endif

    nstep++;
  } //while

  auto fittingtime = std::chrono::high_resolution_clock::now();
  sec = std::chrono::duration_cast<std::chrono::milliseconds>(fittingtime - fit_start);
  if(Track) Track->SetFitTime(sec.count());
  if(Track) Track->SetFitFlag(nstep);

}

//_____________________________________________________________________________
Int_t
LocalTrackSearch(const std::vector<TPCClusterContainer>& ClCont,
		 std::vector<TPCLocalTrack*>& TrackCont,
		 std::vector<TPCLocalTrack*>& TrackContFailed,
		 Bool_t exclusive,
		 Int_t MinNumOfHits)
{

  // MaxHoughWindowY: max perp. dist [mm] to XZ line (2nd Hough gate) and to XZ/YZ lines (MakeLinearTrack)
  static const Double_t max_hough_window_y = gUser.GetParameter("MaxHoughWindowY");

  XZhough_x.clear();
  XZhough_y.clear();
  Yhough_x.clear();
  Yhough_y.clear();

  Bool_t prev_add = true;
  for(Int_t tracki=0; tracki<MaxNumOfTrackTPC; tracki++){
    if(!prev_add) continue;
    prev_add = false;

#if DebugDisp
    std::cout << FUNC_NAME + " tracki : " << tracki << std::endl;
#endif

    std::chrono::milliseconds sec;
    auto before_hough = std::chrono::high_resolution_clock::now();

    //Line Hough-transform on the XZ plane
    Double_t linear_par[4]; Int_t max_bin_xz[2];
    if(!tpc::HoughTransformLineXZ(ClCont, max_bin_xz, linear_par, MinNumOfHits)){
#if DebugDisp
      std::cout << FUNC_NAME + " No more track candiate! tracki : " << tracki << std::endl;
#endif
      break;
    }

    //Line Hough-transform on the YZ or YX plane
    Int_t max_bin_y[2];
    if(TMath::Abs(linear_par[2]) < 1.) tpc::HoughTransformLineYZ(ClCont, max_bin_y, linear_par, max_hough_window_y);
    else tpc::HoughTransformLineYX(ClCont, max_bin_y, linear_par, max_hough_window_y);

    //Make a track(HoughDistCheck)
    //The origin at the target center
    TPCLocalTrack *track = new TPCLocalTrack;
    track->SetParam(linear_par);

    //If two tracks are merged at the target, separate them and recalculate params.
    Bool_t is_valid_after_sep;
    prev_add = MakeLinearTrack(track, is_valid_after_sep, ClCont, linear_par, max_hough_window_y);
    if(!prev_add) break;  // memo: replaced 'continue' with 'break' since they behave the same here.
    if(!track->IsGoodForTracking() || !is_valid_after_sep){
      track->SetClustersHoughFlag(BadHoughTransform);
      TrackContFailed.push_back(track);
      continue;
    }

    //Check for duplicates
    Bool_t hough_flag = true;
    for(Int_t i=0; i<XZhough_x.size(); ++i){
      Int_t bindiff_xz = TMath::Abs(max_bin_xz[0] - XZhough_x[i]) + TMath::Abs(max_bin_xz[1] - XZhough_y[i]);
      Int_t bindiff_y = TMath::Abs(max_bin_y[0] - Yhough_x[i]) + TMath::Abs(max_bin_y[1] - Yhough_y[i]);
      if(bindiff_xz<=1 && bindiff_y<=1){
        hough_flag = false;
#if DebugDisp
        std::cout << "Previous hough bin on the XZ plane " << i << "th x: "
            << XZhough_x[i] << ", y: " << XZhough_y[i] << " on the vertical plane x: "
            << Yhough_x[i] << ", y: " << Yhough_y[i] << std::endl;
        std::cout << "Current hough bin on the XZ plane " << i << "th x: "
            << max_bin_xz[0] << ", y: " << max_bin_xz[1] << " on the vertical plane x: "
            << max_bin_y[0] << ", y: " << max_bin_y[1] << std::endl;
#endif
      }
    }
    XZhough_x.push_back(max_bin_xz[0]);
    XZhough_y.push_back(max_bin_xz[1]);
    Yhough_x.push_back(max_bin_y[0]);
    Yhough_y.push_back(max_bin_y[1]);

    if(!hough_flag){
#if DebugDisp
      std::cout << FUNC_NAME + " The same track is found by Hough-Transform : tracki : " << tracki << " hough cont size : " << XZhough_x.size() << std::endl;
#endif
      track->SetFitFlag(0);
      track->SetClustersHoughFlag(BadHoughTransform);
      TrackContFailed.push_back(track);
      continue;
    }

    auto after_hough = std::chrono::high_resolution_clock::now();
    sec = std::chrono::duration_cast<std::chrono::milliseconds>(after_hough - before_hough);
    track->SetSearchTime(sec.count());

    //Track fitting processes
    FitTrack(track, GoodForTracking, ClCont, TrackCont, TrackContFailed, MinNumOfHits);
  }// tracki
  ResetHoughFlag(ClCont);
  ResetHoughFlag(ClCont, BadHoughTransform);

#if DebugDisp
  std::cout << FUNC_NAME + " #track : " << TrackCont.size() << std::endl;
  std::cout << FUNC_NAME + " #failed track : " << TrackContFailed.size() << std::endl;
#endif

  CalcTracks(TrackCont);
  CalcTracks(TrackContFailed);
  // MarkingAccidentalTracks(TrackCont); // memo: no-op for DstTPCTracking (IsAccidental is not consumed)
  if(exclusive) ExclusiveTracking(TrackCont);
  return TrackCont.size();
}

//_____________________________________________________________________________
Bool_t
MakeLinearTrack(TPCLocalTrack *track, Bool_t &is_valid_after_sep,
                const std::vector<TPCClusterContainer>& ClCont,
                Double_t *linear_par, Double_t max_hough_window)
{
  Bool_t status = false;

  //Check Hough-distance and add hits
  for(Int_t layer=0; layer<NumOfLayersTPC; layer++){
    for(Int_t ci=0, n=ClCont[layer].size(); ci<n; ci++){
      auto cl = ClCont[layer][ci];
      TPCHit* hit = cl->GetMeanHit();
      if(!hit) continue;
      if(hit->GetHoughFlag()>0) continue;
      TVector3 pos = cl->GetPosition();
      pos -= TVector3(0., 0., tpc::Z_TARGET);
      Double_t dist_xz = TMath::Abs(linear_par[2]*pos.Z() - pos.X() + linear_par[0])
                         / TMath::Hypot(linear_par[2], 1.);
      Double_t dist_yz = TMath::Abs(linear_par[3]*pos.Z() - pos.Y() + linear_par[1])
                         / TMath::Hypot(linear_par[3], 1.);
      if(dist_xz < max_hough_window && dist_yz < max_hough_window){
        hit->SetHoughDist(dist_xz);
        hit->SetHoughDistY(dist_yz);
        track->AddTPCHit(new TPCLTrackHit(hit));
        status = true;
      }
    } //ci
  } //layer

  if(status){
    // Vtx in the target, need to check whether two tracks are merged or not
    track->SetClustersHoughFlag(Candidate);
    is_valid_after_sep = (track->SeparateClustersWithGap() || track->SeparateTracksAtTarget());
    if(is_valid_after_sep && AddClusters(track, ClCont)) track->SetClustersHoughFlag(Candidate);
  }

#if DebugDisp
  if(status) track->Print(FUNC_NAME+" Initial track after track finding");
#endif

  if(!status) delete track;
  return status;
}

//_____________________________________________________________________________
Bool_t
MakeHelixTrack(
  TPCLocalTrackHelix *Track, Bool_t &is_valid_after_sep,
  const std::vector<TPCClusterContainer>& ClCont,
  Double_t *HelixPar, Double_t max_hough_window,
  Double_t max_hough_window_y
){

  Bool_t status = false;

  //Check Hough-distance and add hits
  Int_t id = 0;
  for(Int_t layer=0; layer<NumOfLayersTPC; layer++){
    for(Int_t ci=0, n=ClCont[layer].size(); ci<n; ci++){
      auto cl = ClCont[layer][ci];
      TPCHit* hit = cl->GetMeanHit();
      if(!hit) continue;
      if(hit->GetHoughFlag()>0) continue;
      TVector3 pos = cl->GetPosition();
      Double_t tmpx = -pos.x();
      Double_t tmpy = pos.z() - tpc::Z_TARGET;
      Double_t tmpz = pos.y();
      Double_t r_cal = TMath::Hypot(tmpx - HelixPar[kHelixCx], tmpy - HelixPar[kHelixCy]);
      Double_t dist = TMath::Abs(r_cal - HelixPar[kHelixR]);
      if(dist < max_hough_window){
        //for the inital track, scanning theta within range (-pi, pi)
        // Y-theta space: x-axis ~ arc length (r*theta), y-axis ~ z
        Double_t theta       = TMath::ATan2(tmpy - HelixPar[kHelixCy], tmpx - HelixPar[kHelixCx]);
        Double_t arc_length  = HelixPar[kHelixR] * theta;            // r * theta
        Double_t denom       = TMath::Hypot(HelixPar[kHelixDz], 1.);  // distance denominator
        Double_t dist_y      = TMath::Abs(HelixPar[kHelixDz]*arc_length - tmpz + HelixPar[kHelixZ0]) / denom;
        Double_t dist_y_p2pi = TMath::Abs(HelixPar[kHelixDz]*(arc_length + 2.*TMath::Pi()*HelixPar[kHelixR]) - tmpz + HelixPar[kHelixZ0]) / denom;
        Double_t dist_y_m2pi = TMath::Abs(HelixPar[kHelixDz]*(arc_length - 2.*TMath::Pi()*HelixPar[kHelixR]) - tmpz + HelixPar[kHelixZ0]) / denom;
        if(dist_y < max_hough_window_y){
          //Add hit into the track
          hit->SetHoughDist(dist);
          hit->SetHoughDistY(dist_y);
          Track->AddTPCHit(new TPCLTrackHit(hit));

          id++;
          status = true;
        } //distY
        else if(dist_y_p2pi < max_hough_window_y){
          //Add hit into the track
          hit->SetHoughDist(dist);
          hit->SetHoughDistY(dist_y_p2pi);
          Track->AddTPCHit(new TPCLTrackHit(hit));

          id++;
          status = true;
        }
        else if(dist_y_m2pi < max_hough_window_y){
          //Add hit into the track
          hit->SetHoughDist(dist);
          hit->SetHoughDistY(dist_y_m2pi);
          Track->AddTPCHit(new TPCLTrackHit(hit));

          id++;
          status = true;
        }
      } //dist
    } //ci
  } //layer

  if(status){
    Track->SetClustersHoughFlag(Candidate);
    Track->CalcHelixTheta();

    //If track has very large gap, then spilt it.
    if(Track->SeparateClustersWithGap()) Track->CalcHelixTheta();

    // Check for merged tracks at target; is_valid_after_sep = separation + prefit ok.
    is_valid_after_sep = Track->SeparateTracksAtTarget();
    if(is_valid_after_sep && AddClusters(Track, ClCont)){
      Double_t par[5];
      Track->GetParam(par);
      is_valid_after_sep = Track->DoPreFit(par);
      Track->SetClustersHoughFlag(Candidate);
    }
  }

#if DebugDisp
  if(status) Track->Print(FUNC_NAME+" Initial track after track finding");
  //if(status) Track->Print(FUNC_NAME+" Initial track after track finding", true);
#endif

  if(!status) delete Track;
  return status;
}

//_____________________________________________________________________________
void
HelixTrackSearch(
  Int_t Trackflag, Int_t Houghflag,
  const std::vector<TPCClusterContainer>& ClCont,
  std::vector<TPCLocalTrackHelix*>& TrackCont,
  std::vector<TPCLocalTrackHelix*>& TrackContFailed,
  Int_t MinNumOfHits
){

  // MaxHoughWindow: max |r_hit - R_helix| [mm] for Y-theta Hough gate and helix cluster assignment
  static const Double_t max_hough_window  = gUser.GetParameter("MaxHoughWindow");
  // MaxHoughWindowY: max perp. dist [mm] from helix to Y line (MakeHelixTrack distY cut)
  static const Double_t max_hough_window_y = gUser.GetParameter("MaxHoughWindowY");

  Bool_t prev_add = true;
  for(Int_t tracki=0; tracki<MaxNumOfTrackTPC; tracki++){
    if(!prev_add) continue;
    prev_add = false;

#if DebugDisp
    std::cout << FUNC_NAME + " tracki : " << tracki << std::endl;
#endif

    std::chrono::milliseconds sec;
    auto before_hough = std::chrono::high_resolution_clock::now();

    //Circle Hough-transform
    Double_t HelixPar[5]; Int_t MaxBinXZ[3];
    if(!tpc::HoughTransformCircleXZ(ClCont, MaxBinXZ, HelixPar, MinNumOfHits)){
#if DebugDisp
      std::cout << FUNC_NAME + " No more circle candiate! tracki : " << tracki << std::endl;
#endif
      break;
    }

    //Linear Hough-transform
    Int_t MaxBinY[2];
    tpc::HoughTransformLineYTheta(ClCont, MaxBinY, HelixPar, max_hough_window);

    //Make a track(HoughDistCheck)
    //The origin at the target center
    TPCLocalTrackHelix *track = new TPCLocalTrackHelix();
    track->SetParam(HelixPar);
    track->SetFlag(Trackflag);

    //If two tracks are merged at the target, separate them and recalculate params.
    Bool_t is_valid_after_sep;
    prev_add = MakeHelixTrack(track, is_valid_after_sep, ClCont, HelixPar, max_hough_window, max_hough_window_y);
    if(!prev_add) continue;
    if(!track->IsGoodForTracking() || !is_valid_after_sep){
      track->SetClustersHoughFlag(BadHoughTransform);
      TrackContFailed.push_back(track);
      continue;
    }

    //Check for duplicates
    Bool_t hough_flag = true;
    for(Int_t i=0; i<XZhough_x.size(); ++i){
      Int_t bindiffXZ = TMath::Abs(MaxBinXZ[0] - XZhough_x[i]) + TMath::Abs(MaxBinXZ[1] - XZhough_y[i]) + TMath::Abs(MaxBinXZ[2] - XZhough_z[i]);
      Int_t bindiffY  = TMath::Abs(MaxBinY[0]  - Yhough_x[i])  + TMath::Abs(MaxBinY[1]  - Yhough_y[i]);
      if(bindiffXZ<=1 && bindiffY<=1){
        hough_flag = false;
#if DebugDisp
        std::cout << "Previous hough bin on the XZ plane " << i << "th x: "
          << XZhough_x[i] << ", y: " << XZhough_y[i] << ", z: " << XZhough_z[i] << " on the vertical plane x: "
          << Yhough_x[i] << ", y: " << Yhough_y[i] << std::endl;
        std::cout << "Current hough bin on the XZ plane " << i << "th x: "
          << MaxBinXZ[0] << ", y: " << MaxBinXZ[1] << ", z: " << MaxBinXZ[2] << " on the vertical plane x: "
          << MaxBinY[0] << ", y: " << MaxBinY[1] << std::endl;
#endif
      }
    }
    XZhough_x.push_back(MaxBinXZ[0]);
    XZhough_y.push_back(MaxBinXZ[1]);
    XZhough_z.push_back(MaxBinXZ[2]);
    Yhough_x.push_back(MaxBinY[0]);
    Yhough_y.push_back(MaxBinY[1]);

    if(!hough_flag){
#if DebugDisp
      std::cout << FUNC_NAME + " The same track is found by Hough-Transform : tracki : " << tracki << " hough cont size : " << XZhough_x.size() << std::endl;
#endif
      track->SetFitFlag(0);
      track->SetClustersHoughFlag(BadHoughTransform);
      TrackContFailed.push_back(track);
      continue;
    }

    auto after_hough = std::chrono::high_resolution_clock::now();
    sec = std::chrono::duration_cast<std::chrono::milliseconds>(after_hough - before_hough);
    track->SetSearchTime(sec.count());

    //Track fitting processes
    FitTrack(track, Houghflag, ClCont, TrackCont, TrackContFailed, MinNumOfHits);
  }//tracki
  ResetHoughFlag(ClCont);
  ResetHoughFlag(ClCont, BadHoughTransform);

#if DebugDisp
  std::cout << FUNC_NAME + " #track : " << TrackCont.size() << std::endl;
  std::cout << FUNC_NAME + " #failed track : " << TrackContFailed.size() << std::endl;
#endif

}

//_____________________________________________________________________________
void
K18TrackSearch(std::vector<std::vector<TVector3>> VPs,
	       const std::vector<TPCClusterContainer>& ClCont,
	       std::vector<TPCLocalTrackHelix*>& TrackCont,
	       std::vector<TPCLocalTrackHelix*>& TrackContVP,
	       Int_t MinNumOfHits /*=2*/)
{

  if(VPs.size()==0) return;
  for(Int_t nt=0; nt<VPs.size(); nt++){
#if DebugDisp
    std::cout << FUNC_NAME + " K18 Track " << nt << "/" << VPs.size() << std::endl;
#endif

    std::chrono::milliseconds sec;
    auto before_track_search = std::chrono::high_resolution_clock::now();

    TPCLocalTrackHelix *trackref = new TPCLocalTrackHelix();
    for(Int_t i=0; i<VPs[nt].size(); i++){
      TVector3 pos = VPs[nt][i];
      trackref->AddVPHit(pos);
#if DebugDisp
      std::cout << FUNC_NAME + " K18 RK " << i << "th pos : " << VPs[nt][i] << std::endl;
#endif
    } //i
    trackref->SetIsK18();
    trackref->SetIsBeam();
    trackref->DoVPFit();

#if DebugDisp
    std::cout << FUNC_NAME + " K18 VP Helix cx : " << trackref->Getcx() << " cy : " << trackref->Getcy() << " z0 : " << trackref->Getz0() << " r : " << trackref->Getr() << " dz : " << trackref->Getdz() << std::endl;
    std::cout << FUNC_NAME + " K18 VP Helix p : " << trackref->Getr()*tpc::C_LIGHT << std::endl;
#endif

    Int_t BeforeTGTHits = 0;
    Double_t sum_k18_residual = 0.;
    Double_t max_k18_residual = 0.;
    Double_t sum_k18_downstream_residual = 0.;
    Double_t max_k18_downstream_residual = 0.;
    Int_t n_k18_downstream_hits = 0;
    Int_t n_k18_matched_hits = 0;
    TPCLocalTrackHelix *track = new TPCLocalTrackHelix();
    //set min, max theta for checking a closest distance and residual
    track -> SetMint(trackref->GetMint());
    track -> SetMaxt(trackref->GetMaxt());

    trackref->DoVPFit();
    std::vector<TPCClusterContainer> ClContK18(NumOfLayersTPC);
    for(Int_t layer=0; layer<NumOfLayersTPC; ++layer){ // all layers: connect HS-matched beam fragments across target
      Double_t minresi = 1000.; Int_t id = -1;
      for(Int_t ci=0, n=ClCont[layer].size(); ci<n; ci++){
	auto cl = ClCont[layer][ci];
	TPCHit* hit = cl->GetMeanHit();
	if(hit->GetHoughFlag()>0) continue;
	TVector3 pos = cl->GetPosition();
	Double_t resi;
	if(trackref->ResidualCheck(pos, GetK18TagCuts().xz_window, GetK18TagCuts().y_window, resi)){
	  ClContK18[layer].push_back(cl);
	  if(minresi > resi){
	    minresi = resi;
	    id = ci;
	  }
	}
      } //ci
      if(minresi<100.){
	TPCHit* hit = ClCont[layer][id]->GetMeanHit();
	hit->SetHoughDist(qnan);
	track->AddTPCHit(new TPCLTrackHit(hit));
	sum_k18_residual += minresi;
	max_k18_residual = TMath::Max(max_k18_residual, minresi);
	++n_k18_matched_hits;
	if (hit->GetPosition().Z() < tpc::Z_TARGET - 10.) {
	  ++BeforeTGTHits;
	}
	else {
	  sum_k18_downstream_residual += minresi;
	  max_k18_downstream_residual = TMath::Max(max_k18_downstream_residual, minresi);
	  ++n_k18_downstream_hits;
	}
      }
    } //layer

    Double_t RKHelixParam[5];
    trackref->GetParam(RKHelixParam);
    trackref->SetNclBeforeTgt(BeforeTGTHits);
    TrackContVP.push_back(trackref);

#if DebugDisp
    std::cout << FUNC_NAME + " Clusters upstream of the target and within the window : " << BeforeTGTHits << std::endl;
    track->Print(FUNC_NAME+ " K18 track candidate");
#endif

    const Double_t mean_k18_residual
      = n_k18_matched_hits > 0 ? sum_k18_residual/n_k18_matched_hits
                               : std::numeric_limits<Double_t>::max();
    const Bool_t good_k18_association
      = mean_k18_residual < GetK18TagCuts().association_mean_residual
      && max_k18_residual < GetK18TagCuts().association_max_residual;

    const Double_t mean_k18_downstream_residual
      = n_k18_downstream_hits > 0
      ? sum_k18_downstream_residual/n_k18_downstream_hits
      : std::numeric_limits<Double_t>::max();

    const Bool_t good_downstream_dominant_k18
      = BeforeTGTHits <= GetK18TagCuts().downstream_max_upstream_hits
      && n_k18_downstream_hits >= GetK18TagCuts().downstream_min_hits
      && mean_k18_downstream_residual < GetK18TagCuts().downstream_residual_max
      && max_k18_downstream_residual < GetK18TagCuts().downstream_residual_max;

    if(!(good_k18_association || good_downstream_dominant_k18) ||
       (BeforeTGTHits <= GetK18TagCuts().downstream_max_upstream_hits && !good_downstream_dominant_k18)){
      delete track;
      continue;
    }

    Int_t Trackflag = 1*1 + 2*1 + 4*0 + 8*0; // isBeam, isK18, isKurama(legacy), isAccidental
    auto after_track_search = std::chrono::high_resolution_clock::now();
    sec = std::chrono::duration_cast<std::chrono::milliseconds>(after_track_search - before_track_search);
    track->SetSearchTime(sec.count());
    track->SetFlag(Trackflag);
    track->SetTrackID(nt); //Marking K18 track id

    //Track fitting processes
    auto fit_start = std::chrono::high_resolution_clock::now();
    if(track->DoFit(RKHelixParam, MinNumOfHits)){ //with constraints
      auto first_fit = std::chrono::high_resolution_clock::now();
      sec = std::chrono::duration_cast<std::chrono::milliseconds>(first_fit - fit_start);
      track->SetFitTime(sec.count());
      track->SetFitFlag(1);
      track->SetClustersHoughFlag(Candidate);

#if DebugDisp
      //track->Print(FUNC_NAME+" First fitting is succeeded");
      track->Print(FUNC_NAME+" First fitting is succeeded", true);
#endif

      TPCLocalTrackHelix *ExtendedTrack = new TPCLocalTrackHelix(track);
      Int_t n_upstream_extension_layers = 0;
      for (Int_t layer = 0; layer < NumOfLayersTPC; ++layer) {
        Double_t best_resi = std::numeric_limits<Double_t>::max();
        TPCHit *best_hit = nullptr;
        for (const auto& cl : ClCont[layer]) {
          TPCHit *hit = cl->GetMeanHit();
          if (hit->GetHoughFlag() > 0 || hit->GetPosition().Z() >= tpc::Z_TARGET) continue;
          Bool_t already_on_track = false;
          for (Int_t ihit = 0; ihit < track->GetNHit(); ++ihit)
            if (track->GetHitInOrder(ihit)->GetHit() == hit) { already_on_track = true; break; }
          if (already_on_track) continue;
          Double_t resi = 0.;
          if (track->IsGoodHitToAdd(hit, resi, true) && resi < best_resi) { best_resi = resi; best_hit = hit; }
        }
        if (best_hit) { ExtendedTrack->AddTPCHit(new TPCLTrackHit(best_hit)); ++n_upstream_extension_layers; }
      }
      //Residual check with other hits
      if(!AddClusters(ExtendedTrack, ClContK18) && n_upstream_extension_layers < 2){ //No more cluster to add
	delete ExtendedTrack;
	track->SetClustersHoughFlag(K18Tracks);
	TrackCont.push_back(track);
#if DebugDisp
	track->Print(FUNC_NAME+" No added cluster");
	//track->Print(FUNC_NAME+" No added cluster", true);
#endif
      }
      else{ //More clusters are added into the track
	auto hitadd = std::chrono::high_resolution_clock::now();
#if DebugDisp
	ExtendedTrack->Print(FUNC_NAME+" After cluster adding");
	//ExtendedTrack->Print(FUNC_NAME+" After cluster adding", true);
#endif
	if(ExtendedTrack->DoFit(RKHelixParam, MinNumOfHits)){ //2nd fitting success
	  delete track;
	  auto second_fit = std::chrono::high_resolution_clock::now();
	  sec = std::chrono::duration_cast<std::chrono::milliseconds>(second_fit - hitadd);
	  ExtendedTrack->SetFitTime(sec.count());
	  ExtendedTrack->SetFitFlag(2);
	  ExtendedTrack->SetClustersHoughFlag(K18Tracks);
	  TrackCont.push_back(ExtendedTrack);

#if DebugDisp
	  ExtendedTrack->Print(FUNC_NAME+" Fitting success after adding hits (residual check)");
	  //ExtendedTrack->Print(FUNC_NAME+" Fitting success after adding hits (residual check)", true);
#endif
	}
	else{ //2nd fitting failure
	  delete ExtendedTrack;
	  //push 1st fitting track
	  auto hitadd_fail = std::chrono::high_resolution_clock::now();
	  sec = std::chrono::duration_cast<std::chrono::milliseconds>(hitadd_fail - hitadd);
	  track->SetFitTime(sec.count());
	  track->SetFitFlag(3);
	  track->SetClustersHoughFlag(K18Tracks);
	  TrackCont.push_back(track);

#if DebugDisp
	  track->Print(FUNC_NAME+" 2nd fitting failure!");
	  //track->Print(FUNC_NAME+" 2nd fitting failure!", true);
#endif
	}
      }
    }
    else{ //First fitting is failed. Reset clusters' Hough flag
#if DebugDisp
      track->Print(FUNC_NAME+" Fitting is failed");
      //track->Print(FUNC_NAME+" Fitting is failed", true);
#endif
      delete track;
    }
    ResetHoughFlag(ClContK18);
  } //nt
}

//_____________________________________________________________________________
Int_t
LocalTrackSearchHelix(
  const std::vector<TPCClusterContainer>& ClCont,
  std::vector<TPCLocalTrackHelix*>& TrackCont,
  std::vector<TPCLocalTrackHelix*>& TrackContInvertedCharge,
  std::vector<TPCLocalTrackHelix*>& TrackContFailed,
  std::vector<TPCVertex*>& VertexCont,
  std::vector<TPCVertex*>& ClusteredVertexCont,
  Bool_t Exclusive,
  Int_t MinNumOfHits
){
  // BeamThroughTPC==1: skip accidental-track marking (beam-through mode)
  static const Bool_t BeamThroughTPC = (gUser.GetParameter("BeamThroughTPC") == 1.);

  XZhough_x.clear();
  XZhough_y.clear();
  XZhough_z.clear();
  Yhough_x.clear();
  Yhough_y.clear();

  //Scattered helix track searching
  HighMomHelixTrackSearch(ClCont, TrackCont, TrackContFailed, MinNumOfHits);
  HelixTrackSearch(0, GoodForTracking, ClCont, TrackCont, TrackContFailed, MinNumOfHits);

#if RemainingClustersTest
  ResetHoughFlag(ClCont, BadForTracking);
  HelixTrackSearch(0, GoodForTracking, ClCont, TrackCont, TrackContFailed, MinNumOfHits);
#endif
  CalcTracks(TrackCont); //before the VertexSearch() calculation should proceed.

  if(!BeamThroughTPC) MarkingBeamTracks(TrackCont);
  if(!BeamThroughTPC) MarkingAccidentalTracks(TrackCont);

  //Vertex finding with tracks in the TrackCont.
  VertexSearch(TrackCont, VertexCont);

#if FragmentedTrackTest
  //Merged fragmented tracks
  RestoreFragmentedTracks(ClCont, TrackCont, TrackContFailed, VertexCont, Exclusive, MinNumOfHits);
  // Classify accepted merged tracks only after the merged helix is final.
  if(!BeamThroughTPC) MarkingBeamTracks(TrackCont);
#endif

#if ReassignClusterTest
  ReassignClustersNearTheTarget(ClCont, TrackCont, TrackContFailed, VertexCont, Exclusive, MinNumOfHits);
#endif

  FindAccidentalCoincidenceTracks(TrackCont, VertexCont, ClusteredVertexCont);

#if ReassignClusterTest
  ReassignClustersVertex(ClCont, TrackCont, TrackContFailed, VertexCont, Exclusive, MinNumOfHits);
#endif

  TestingCharge(TrackCont, TrackContInvertedCharge, VertexCont, Exclusive);

  RestoreFragmentedAccidentalTracks(ClCont, TrackCont, TrackContFailed, VertexCont, Exclusive, MinNumOfHits);

#if DebugDisp
  std::cout << FUNC_NAME + " #track : " << TrackCont.size() << std::endl;
  std::cout << FUNC_NAME + " #failed track : " << TrackContFailed.size() << std::endl;
#endif

  DropFailedTracksBelowMinHits(TrackContFailed, MIN_HITS_FOR_FAILED_CALC);
  CalcTracks(TrackContFailed);
  if(Exclusive) ExclusiveTracking(TrackCont);
  return TrackCont.size();
}

//_____________________________________________________________________________
Int_t
LocalTrackSearchHelix(std::vector<std::vector<TVector3>> K18VPs,
		      const std::vector<TPCClusterContainer>& ClCont,
		      std::vector<TPCLocalTrackHelix*>& TrackCont,
		      std::vector<TPCLocalTrackHelix*>& TrackContInvertedCharge,
		      std::vector<TPCLocalTrackHelix*>& TrackContVP,
		      std::vector<TPCLocalTrackHelix*>& TrackContFailed,
		      std::vector<TPCVertex*>& VertexCont,
		      std::vector<TPCVertex*>& ClusteredVertexCont,
		      Bool_t Exclusive,
		      Int_t MinNumOfHits)
{
  // BeamThroughTPC==1: skip K18 track search and accidental-track marking
  static const Bool_t BeamThroughTPC = (gUser.GetParameter("BeamThroughTPC") == 1.);

  XZhough_x.clear();
  XZhough_y.clear();
  XZhough_z.clear();
  Yhough_x.clear();
  Yhough_y.clear();

  //Track finding and fitting
  //for K1.8 track searching
  if(!BeamThroughTPC) K18TrackSearch(K18VPs, ClCont, TrackCont, TrackContVP); //default NimNumOfHits = 2
  //Scattered helix track searching
  HighMomHelixTrackSearch(ClCont, TrackCont, TrackContFailed, MinNumOfHits);
  HelixTrackSearch(0, GoodForTracking, ClCont, TrackCont, TrackContFailed, MinNumOfHits);

#if RemainingClustersTest
  ResetHoughFlag(ClCont, BadForTracking);
  HelixTrackSearch(0, GoodForTracking, ClCont, TrackCont, TrackContFailed, MinNumOfHits);
#endif
  CalcTracks(TrackCont); //before the VertexSearch() calculation should proceed.

  if(!BeamThroughTPC) MarkingBeamTracks(TrackCont);
  if(!BeamThroughTPC) MarkingAccidentalTracks(TrackCont);

  //Vertex finding with tracks in the TrackCont.
  VertexSearch(TrackCont, VertexCont);

#if FragmentedTrackTest
  //Merged fragmented tracks
  RestoreFragmentedTracks(ClCont, TrackCont, TrackContFailed, VertexCont, Exclusive, MinNumOfHits);
  // Classify accepted merged tracks only after the merged helix is final.
  if(!BeamThroughTPC) MarkingBeamTracks(TrackCont);
#endif

#if ReassignClusterTest
  ReassignClustersNearTheTarget(ClCont, TrackCont, TrackContFailed, VertexCont, Exclusive, MinNumOfHits);
#endif

  RestoreFragmentedAccidentalTracks(ClCont, TrackCont, TrackContFailed, VertexCont, Exclusive, MinNumOfHits);

  FindAccidentalCoincidenceTracks(TrackCont, VertexCont, ClusteredVertexCont);

#if ReassignClusterTest
  ReassignClustersVertex(ClCont, TrackCont, TrackContFailed, VertexCont, Exclusive, MinNumOfHits);
#endif

  TestingCharge(TrackCont, TrackContInvertedCharge, VertexCont, Exclusive);

  if(!BeamThroughTPC) {
    RetagRestoredK18Tracks(K18VPs, TrackCont);
    if(MergeK18Fragments(K18VPs, TrackCont, MinNumOfHits)){
      del::ClearContainer(VertexCont);
      VertexSearch(TrackCont, VertexCont);
    }
    KeepBestK18TrackPerVP(K18VPs, TrackCont);
  }
  CalcTracks(TrackContVP);
  DropFailedTracksBelowMinHits(TrackContFailed, MIN_HITS_FOR_FAILED_CALC);
  CalcTracks(TrackContFailed); //Tracking failed cases
  if(Exclusive) ExclusiveTracking(TrackCont);
  return TrackCont.size();
}


//_____________________________________________________________________________
void
HoughTransformTest(const std::vector<TPCClusterContainer>& ClCont,
		   std::vector<TPCLocalTrack*>& TrackCont,
		   Int_t MinNumOfHits /*=8*/)
{
  // static const Bool_t BeamThroughTPC = (gUser.GetParameter("BeamThroughTPC") == 1);
  // MaxHoughWindowY: max perp. dist [mm] to XZ line (2nd Hough gate) and to XZ/YZ lines (MakeLinearTrack)
  static const Double_t max_hough_window_y = gUser.GetParameter("MaxHoughWindowY");

  XZhough_x.clear();
  XZhough_y.clear();
  Yhough_x.clear();
  Yhough_y.clear();

  Bool_t prev_add = true;
  for(Int_t tracki=0; tracki<MaxNumOfTrackTPC; tracki++){
    if(!prev_add) continue;
    prev_add = false;

#if DebugDisp
    std::cout << FUNC_NAME + " tracki : " << tracki << std::endl;
#endif

    std::chrono::milliseconds sec;
    auto before_hough = std::chrono::high_resolution_clock::now();

    //Line Hough-transform on the XZ plane
    Double_t linear_par[4]; Int_t max_bin_xz[2];
    if(!tpc::HoughTransformLineXZ(ClCont, max_bin_xz, linear_par, MinNumOfHits)){
#if DebugDisp
      std::cout << FUNC_NAME + " No more track candiate! tracki : " << tracki << std::endl;
#endif
      break;
    }

    //Line Hough-transform on the YZ or YX plane
    Int_t max_bin_y[2];
    if(TMath::Abs(linear_par[2]) < 1.) tpc::HoughTransformLineYZ(ClCont, max_bin_y, linear_par, max_hough_window_y);
    else tpc::HoughTransformLineYX(ClCont, max_bin_y, linear_par, max_hough_window_y);

    //Make a track(HoughDistCheck)
    //The origin at the target center
    TPCLocalTrack *track = new TPCLocalTrack;
    track->SetParam(linear_par);

    //If two tracks are merged at the target, separate them and recalculate params.
    Bool_t is_valid_after_sep;
    prev_add = MakeLinearTrack(track, is_valid_after_sep, ClCont, linear_par, max_hough_window_y);
    if(!prev_add) break;  // memo: replaced 'continue' with 'break' since they behave the same here.
    if(!track -> IsGoodForTracking() || !is_valid_after_sep){
      track->SetClustersHoughFlag(BadHoughTransform);
      delete track;
      continue;
    }

    //Check for duplicates
    Bool_t hough_flag = true;
    for(Int_t i=0; i<XZhough_x.size(); ++i){
      Int_t bindiff_xz = TMath::Abs(max_bin_xz[0] - XZhough_x[i]) + TMath::Abs(max_bin_xz[1] - XZhough_y[i]);
      Int_t bindiff_y = TMath::Abs(max_bin_y[0] - Yhough_x[i]) + TMath::Abs(max_bin_y[1] - Yhough_y[i]);
      if(bindiff_xz<=1 && bindiff_y<=1){
	hough_flag = false;
#if DebugDisp
	std::cout << "Previous hough bin on the XZ plane " << i << "th x: "
		 << XZhough_x[i] << ", y: " << XZhough_y[i] << " on the vertical plane x: "
		 << Yhough_x[i] << ", y: " << Yhough_y[i] << std::endl;
	std::cout << "Current hough bin on the XZ plane " << i << "th x: "
		 << max_bin_xz[0] << ", y: " << max_bin_xz[1] << " on the vertical plane x: "
		 << max_bin_y[0] << ", y: " << max_bin_y[1] << std::endl;
#endif
      }
    }
    XZhough_x.push_back(max_bin_xz[0]);
    XZhough_y.push_back(max_bin_xz[1]);
    Yhough_x.push_back(max_bin_y[0]);
    Yhough_y.push_back(max_bin_y[1]);

    if(!hough_flag){
#if DebugDisp
      std::cout << FUNC_NAME + " The same track is found by Hough-Transform : tracki : " << tracki << " hough cont size : " << XZhough_x.size() << std::endl;
#endif
      track->SetClustersHoughFlag(BadHoughTransform);
      delete track;
      continue;
    }

    auto after_hough = std::chrono::high_resolution_clock::now();
    sec = std::chrono::duration_cast<std::chrono::milliseconds>(after_hough - before_hough);
    track->SetClustersHoughFlag(tracki+1);
    track->SetSearchTime(sec.count());
    TrackCont.push_back(track);
  }// tracki

  CalcTracks(TrackCont);
  //if(!BeamThroughTPC) MarkingAccidentalTracks(TrackCont);
}

//_____________________________________________________________________________
void
HoughTransformTestHelix(const std::vector<TPCClusterContainer>& ClCont,
			std::vector<TPCLocalTrackHelix*>& TrackCont,
			Int_t MinNumOfHits /*=8*/)
{
  // static const Bool_t BeamThroughTPC = (gUser.GetParameter("BeamThroughTPC") == 1);

  // MaxHoughWindow: max |r_hit - R_helix| [mm] for Y-theta Hough gate and helix cluster assignment
  static const Double_t max_hough_window = gUser.GetParameter("MaxHoughWindow");
  // MaxHoughWindowY: max perp. dist [mm] from helix to Y line (MakeHelixTrack distY cut)
  static const Double_t max_hough_window_y = gUser.GetParameter("MaxHoughWindowY");

  XZhough_x.clear();
  XZhough_y.clear();
  XZhough_z.clear();
  Yhough_x.clear();
  Yhough_y.clear();

  Bool_t prev_add = true;
  for(Int_t tracki=0; tracki<MaxNumOfTrackTPC; tracki++){
    if(!prev_add) continue;
    prev_add = false;

#if DebugDisp
    std::cout << FUNC_NAME + " tracki : " << tracki << std::endl;
#endif

    //Circle Hough-transform
    std::chrono::milliseconds sec;
    auto before_hough = std::chrono::high_resolution_clock::now();
    Double_t HelixPar[5]; Int_t MaxBinXZ[3];
    if(!tpc::HoughTransformCircleXZ(ClCont, MaxBinXZ, HelixPar, MinNumOfHits)){
#if DebugDisp
      std::cout << FUNC_NAME + " No more circle candiate! tracki : " << tracki << std::endl;
#endif
      break;
    }

    //Linear Hough-transform
    Int_t MaxBinY[2];
    tpc::HoughTransformLineYTheta(ClCont, MaxBinY, HelixPar, max_hough_window);

    //Make a track(HoughDistCheck)
    //The origin at the target center
    TPCLocalTrackHelix *track = new TPCLocalTrackHelix();
    track->SetParam(HelixPar);

    //If two tracks are merged at the target, separate them and recalculate params.
    Bool_t is_valid_after_sep;
    prev_add = MakeHelixTrack(track, is_valid_after_sep, ClCont, HelixPar, max_hough_window, max_hough_window_y);
    if(!prev_add) continue;
    if(!track -> IsGoodForTracking() || !is_valid_after_sep){
      track->SetClustersHoughFlag(BadHoughTransform);
      delete track;
      continue;
    }

    //Check for duplicates
    Bool_t hough_flag = true;
    for(Int_t i=0; i<XZhough_x.size(); ++i){
      Int_t bindiffXZ = TMath::Abs(MaxBinXZ[0] - XZhough_x[i]) + TMath::Abs(MaxBinXZ[1] - XZhough_y[i]) + TMath::Abs(MaxBinXZ[2] - XZhough_z[i]);
      Int_t bindiffY = TMath::Abs(MaxBinY[0] - Yhough_x[i]) + TMath::Abs(MaxBinY[1] - Yhough_y[i]);
      if(bindiffXZ<=1 && bindiffY<=1){
	hough_flag = false;
#if DebugDisp
	std::cout << "Previous hough bin on the XZ plane " << i << "th x: "
		 << XZhough_x[i] << ", y: " << XZhough_y[i] << ", z: " << XZhough_z[i] << " on the vertical plane x: "
		 << Yhough_x[i] << ", y: " << Yhough_y[i] << std::endl;
	std::cout << "Current hough bin on the XZ plane " << i << "th x: "
		 << MaxBinXZ[0] << ", y: " << MaxBinXZ[1] << ", z: " << MaxBinXZ[2] << " on the vertical plane x: "
		 << MaxBinY[0] << ", y: " << MaxBinY[1] << std::endl;
#endif
      }
    }
    XZhough_x.push_back(MaxBinXZ[0]);
    XZhough_y.push_back(MaxBinXZ[1]);
    XZhough_z.push_back(MaxBinXZ[1]);
    Yhough_x.push_back(MaxBinY[0]);
    Yhough_y.push_back(MaxBinY[1]);

    if(!hough_flag){
#if DebugDisp
      std::cout << FUNC_NAME + " The same track is found by Hough-Transform : tracki : " << tracki << " hough cont size : " << XZhough_x.size() << std::endl;
#endif
      track->SetClustersHoughFlag(BadHoughTransform);
      delete track;
      continue;
    }

    auto after_hough = std::chrono::high_resolution_clock::now();
    sec = std::chrono::duration_cast<std::chrono::milliseconds>(after_hough - before_hough);

    track->SetClustersHoughFlag(tracki + 1);
    track->SetSearchTime(sec.count());
    TrackCont.push_back(track);
  }//tracki

  CalcTracks(TrackCont);
  //if(!BeamThroughTPC) MarkingAccidentalTracks(TrackCont);
}

//_____________________________________________________________________________
void
HighMomHelixTrackSearch(
  const std::vector<TPCClusterContainer>& ClCont,
  std::vector<TPCLocalTrackHelix*>& TrackCont,
  std::vector<TPCLocalTrackHelix*>& TrackContFailed,
  Int_t MinNumOfHits
){
  // MaxHoughWindowY: max perp. dist [mm] to XZ line (2nd Hough gate) and to XZ/YZ lines (MakeLinearTrack)
  static const Double_t max_hough_window_y = gUser.GetParameter("MaxHoughWindowY");

  std::vector<Double_t> temp_xz_hough_x;
  std::vector<Double_t> temp_xz_hough_y;
  std::vector<Double_t> temp_y_hough_x;
  std::vector<Double_t> temp_y_hough_y;

  Bool_t prev_add = true;
  for(Int_t tracki=0; tracki<MaxNumOfTrackTPC; tracki++){
    if(!prev_add) continue;
    prev_add = false;

#if DebugDisp
    std::cout << FUNC_NAME + " tracki : " << tracki << std::endl;
#endif

    std::chrono::milliseconds sec;
    auto before_hough = std::chrono::high_resolution_clock::now();

    //Line Hough-transform on the XZ plane
    Double_t linear_par[4]; Int_t max_bin_xz[2];
    if(!tpc::HoughTransformLineXZ(ClCont, max_bin_xz, linear_par, MinNumOfHits)){
#if DebugDisp
      std::cout << FUNC_NAME + " No more track candiate! tracki : " << tracki << std::endl;
#endif
      break;
    }

    //Line Hough-transform on the YZ or YX plane
    Int_t max_bin_y[2];
    if(TMath::Abs(linear_par[2]) < 1.) tpc::HoughTransformLineYZ(ClCont, max_bin_y, linear_par, max_hough_window_y);
    else tpc::HoughTransformLineYX(ClCont, max_bin_y, linear_par, max_hough_window_y);

    //Make a track(HoughDistCheck)
    //The origin at the target center
    TPCLocalTrack *track_temp = new TPCLocalTrack;
    track_temp->SetParam(linear_par);

    Bool_t is_valid_after_sep;
    prev_add = MakeLinearTrack(track_temp, is_valid_after_sep, ClCont, linear_par, max_hough_window_y);
    if(!prev_add) break;  // memo: replaced 'continue' with 'break' since they behave the same here.
    if(!track_temp -> IsGoodForTracking() || !is_valid_after_sep){
      track_temp->SetClustersHoughFlag(BadHoughTransform);
      delete track_temp;
      continue;
    }

    //Check for duplicates
    Bool_t hough_flag = true;
    for(Int_t i=0; i<temp_xz_hough_x.size(); ++i){
      Int_t bindiffXZ = TMath::Abs(max_bin_xz[0] - temp_xz_hough_x[i]) + TMath::Abs(max_bin_xz[1] - temp_xz_hough_y[i]);
      Int_t bindiffY  = TMath::Abs(max_bin_y[0]  - temp_y_hough_x[i])  + TMath::Abs(max_bin_y[1]  - temp_y_hough_y[i]);
      if(bindiffXZ<=1 && bindiffY<=1){
        hough_flag = false;
#if DebugDisp
        std::cout << "Previous hough bin on the XZ plane " << i << "th x: "
                  << temp_xz_hough_x[i] << ", y: " << temp_xz_hough_y[i] << " on the vertical plane x: "
                  << temp_y_hough_x[i] << ", y: " << temp_y_hough_y[i] << std::endl;
        std::cout << "Current hough bin on the XZ plane " << i << "th x: "
                  << max_bin_xz[0] << ", y: " << max_bin_xz[1] << " on the vertical plane x: "
                  << max_bin_y[0] << ", y: " << max_bin_y[1] << std::endl;
#endif
      }
    }
    temp_xz_hough_x.push_back(max_bin_xz[0]);
    temp_xz_hough_y.push_back(max_bin_xz[1]);
    temp_y_hough_x.push_back(max_bin_y[0]);
    temp_y_hough_y.push_back(max_bin_y[1]);

    if(!hough_flag){
#if DebugDisp
      std::cout << FUNC_NAME + " The same track is found by Hough-Transform : tracki : " << tracki << " hough cont size : " << temp_xz_hough_x.size() << std::endl;
#endif
      track_temp->SetClustersHoughFlag(BadHoughTransform);
      delete track_temp;
      continue;
    }

    //Convert the temporary straight line track into helix track
    TPCLocalTrackHelix *track = new TPCLocalTrackHelix;
    if(!ConvertTrack(track_temp, track)){
#if DebugDisp
      track->Print(FUNC_NAME+ " Track converting is failed");
#endif
      track->SetClustersHoughFlag(BadForTracking); //track w/ few clusters
      delete track;
      continue;
    }

#if DebugDisp
    track->Print(FUNC_NAME+ " Track converting is succeeded");
#endif

    auto after_hough = std::chrono::high_resolution_clock::now();
    sec = std::chrono::duration_cast<std::chrono::milliseconds>(after_hough - before_hough);
    track->SetSearchTime(sec.count());

    //Track fitting processes
    FitTrack(track, GoodForTracking, ClCont, TrackCont, TrackContFailed, MinNumOfHits);
  }// tracki
  ResetHoughFlag(ClCont);
  ResetHoughFlag(ClCont, BadHoughTransform);
  ResetHoughFlag(ClCont, BadForTracking);

#if DebugDisp
  std::cout << FUNC_NAME + " #track : " << TrackCont.size() << std::endl;
  std::cout << FUNC_NAME + " #failed track : " << TrackContFailed.size() << std::endl;
#endif

}

//_____________________________________________________________________________
template <typename T>
void
VertexSearch(std::vector<T*>& TrackCont,
	           std::vector<TPCVertex*>& VertexCont)
{
  //pair
  for(Int_t trackid1=0; trackid1<TrackCont.size(); trackid1++){
    T *track1 = TrackCont[trackid1];
    for(Int_t trackid2=trackid1+1; trackid2<TrackCont.size(); trackid2++){
      T *track2 = TrackCont[trackid2];
      TPCVertex *vertex = new TPCVertex(trackid1, trackid2);
      vertex->Calculate(track1, track2);

      Double_t closest_dist = vertex->GetClosestDist();
      if(closest_dist < VertexDistCut){
      	VertexCont.push_back(vertex);
#if DebugDisp
        vertex->Print(FUNC_NAME+" Vertex finding");
        //vertex->Print(FUNC_NAME+" Vertex finding", true);
#endif
      }
      else delete vertex;
    } //trackid2
  } //trackid1
}

//_____________________________________________________________________________
// Merge split helix pieces: Pass A (vertex) → B (retry) → C (target-side) → erase.
template <typename T>
void
RestoreFragmentedTracks(
  const std::vector<TPCClusterContainer>& ClCont,
  std::vector<T*>& TrackCont,
  std::vector<T*>& TrackContFailed,
  std::vector<TPCVertex*>& VertexCont,
  Bool_t Exclusive,
  Int_t MinNumOfHits
)
{
  std::vector<TPCVertex*> candidates_VertexCont;
  std::vector<Int_t> candidates;

  for (auto& vertex : VertexCont) {
    TryPassVertexMergeOne(vertex, ClCont, TrackCont, TrackContFailed,
                          candidates, candidates_VertexCont, Exclusive, MinNumOfHits);
  }
  for (auto& vertex : candidates_VertexCont) {
    TryPassVertexRetryOne(vertex, TrackCont, TrackContFailed,
                          candidates, Exclusive, MinNumOfHits);
  }
  PassRestoreFragmentTargetSidePairs(ClCont, TrackCont, TrackContFailed,
                                     candidates, Exclusive, MinNumOfHits);
  EraseCandidatesAndRefreshVertices(TrackCont, VertexCont, candidates);
}

//_____________________________________________________________________________
template <typename T>
void
RefreshVertexAndFlags(
  const std::vector<TPCClusterContainer>& ClCont,
  std::vector<T*>& TrackCont,
  std::vector<T*>& TrackContFailed,
  std::vector<TPCVertex*>& VertexCont,
  Bool_t Exclusive,
  Int_t MinNumOfHits,
  Bool_t BeamThroughTPC
)
{
  del::ClearContainer(VertexCont);
  VertexSearch(TrackCont, VertexCont);
#if FragmentedTrackTest
  RestoreFragmentedTracks(ClCont, TrackCont, TrackContFailed, VertexCont, Exclusive, MinNumOfHits);
#endif
  if (!BeamThroughTPC) MarkingBeamTracks(TrackCont);
  if (!BeamThroughTPC) MarkingAccidentalTracks(TrackCont);
}

//_____________________________________________________________________________
// After strip: try FitTrack extension on non-K18 trials (may grow hit count).
template <typename T>
Bool_t
ExtendTrialsWithFitTrack(
  const std::vector<TPCClusterContainer>& ClCont,
  std::vector<T*>& TrackCont,
  std::vector<T*>& TrackContFailed,
  Bool_t Exclusive,
  Int_t MinNumOfHits,
  Int_t k18id,
  const std::vector<Int_t>& candidates_trackid,
  std::vector<T*>& trial_tracks,
  std::vector<Int_t>& reassign_candidates
)
{
  Bool_t reassign = false;
  for (Int_t i = 0; i < (Int_t)trial_tracks.size(); ++i){
    const Int_t trackid = candidates_trackid[i];
    if (trackid == k18id) continue;

    T* trial = trial_tracks[i];
    T* extended = new T(trial);

    const Int_t n_tracks_before = TrackCont.size();
    // FitTrack always takes ownership of the seed (TrackCont / TrackContFailed) or deletes it.
    FitTrack(extended, GoodForTracking, ClCont, TrackCont, TrackContFailed, MinNumOfHits);
    const Int_t n_tracks_after = TrackCont.size();
    if (n_tracks_before + 1 != n_tracks_after) continue;

    extended = TrackCont[n_tracks_after - 1];
    if (Exclusive){
      extended->DoFitExclusive();
      extended->CalculateExclusive();
    }
    TrackCont.pop_back();

    if (extended->GetNHit() <= trial->GetNHit()){
      delete extended;
      continue;
    }

    reassign = true;
    reassign_candidates.push_back(trackid);
    trial_tracks[i] = extended;
    delete trial;
  }
  return reassign;
}

//_____________________________________________________________________________
template <typename T>
void
ReassignClustersNearTheTarget(
  const std::vector<TPCClusterContainer>& ClCont,
  std::vector<T*>& TrackCont,
  std::vector<T*>& TrackContFailed,
  std::vector<TPCVertex*>& VertexCont,
  Bool_t Exclusive,
  Int_t MinNumOfHits
)
{

  // BeamThroughTPC==1: skip accidental-track marking after cluster reassignment
  static const Bool_t BeamThroughTPC = (gUser.GetParameter("BeamThroughTPC") == 1.);

  Int_t k18id = -9999;
  std::vector<Int_t> candidates_trackid;
  std::vector<T*> trial_tracks;
  std::vector<TPCHit*> clusters;
  std::vector<Int_t> clusters_original_trackid;

  // 1) strip near target
  if (!StripNearTargetTrials(TrackCont, MinNumOfHits, k18id, candidates_trackid,
                            trial_tracks, clusters, clusters_original_trackid)){
    return;
  }

  // 2) extend stripped trials (FitTrack); clusters near target often worsen fit quality
  std::vector<Int_t> reassign_candidates;
  std::vector<std::pair<Int_t, Int_t>> reassign_edges;
  Bool_t reassign =
    ExtendTrialsWithFitTrack(ClCont, TrackCont, TrackContFailed, Exclusive, MinNumOfHits,
                             k18id, candidates_trackid, trial_tracks, reassign_candidates);

#if DebugDisp
  std::cout << FUNC_NAME + " Finding the best combination between tracks and clusters" << std::endl;
#endif

  // 3) assign stripped clusters (record move edges for connected components)
  if (AssignStrippedClustersToTrials(trial_tracks, candidates_trackid,
                                    clusters, clusters_original_trackid,
                                    reassign_candidates, &reassign_edges,
                                    false, kNearTargetAssignResidualInit)){
    reassign = true;
  }
  if (trial_tracks.size()!=candidates_trackid.size())
    std::cout << FUNC_NAME + " FATAL Error #of tracks is not matched" << std::endl;

  UniqueSortIds(reassign_candidates);

  Bool_t any_committed = false;
  if (!reassign){ //No change
    if (reassign_candidates.size()!=0) std::cout << FUNC_NAME + " FATAL Error #of tracks is not matched" << std::endl;
#if DebugDisp
    std::cout << FUNC_NAME + " No reassigning happened" << std::endl;
#endif
    del::ClearContainer(trial_tracks);
  }
  else{ //Reassigning happens
#if DebugDisp
    std::cout << FUNC_NAME + " Candidates for reassigning " << reassign_candidates.size() << std::endl;
#endif

    // 4) commit: connected components on move edges; all-or-nothing per component
    any_committed =
      CommitReassignComponents(TrackCont, trial_tracks, candidates_trackid,
                               reassign_candidates, reassign_edges,
                               Exclusive, MinNumOfHits, k18id);
  }
  ResetHoughFlag(ClCont);

  if (any_committed){
    RefreshVertexAndFlags(ClCont, TrackCont, TrackContFailed, VertexCont,
                          Exclusive, MinNumOfHits, BeamThroughTPC);
  }
}

//_____________________________________________________________________________
// Try strip→assign→commit for one vertex pair. true if committed (caller rescans).
template <typename T>
Bool_t
TryReassignOneVertex(
  TPCVertex* vertex,
  std::vector<T*>& TrackCont,
  std::vector<TPCVertex*>& VertexCont,
  Bool_t Exclusive,
  Int_t MinNumOfHits,
  Double_t vertex_closest_dist_max,
  Double_t cluster_dist_max,
  Double_t arc_margin_mm,
  std::vector<std::pair<Int_t, Int_t>>& candidate_pairs
)
{
  // candidate_pairs: track pairs already committed in this outer while (skip retries).
  const Int_t trackid0 = vertex->GetTrackId(0);
  const Int_t trackid1 = vertex->GetTrackId(1);
  const auto track_pair = std::make_pair(trackid0, trackid1);
  if (std::find(candidate_pairs.begin(), candidate_pairs.end(), track_pair)
     != candidate_pairs.end()) return false;

  T* tracks[2] = {TrackCont[trackid0], TrackCont[trackid1]};
  const Int_t trackids[2] = {trackid0, trackid1};
  auto restore_flags = [&](){
    tracks[0]->SetClustersHoughFlag(GoodForTracking);
    tracks[1]->SetClustersHoughFlag(GoodForTracking);
  };

  if (vertex->GetClosestDist() > vertex_closest_dist_max) return false;
  if (tracks[0]->GetIsAccidental() == 1 || tracks[1]->GetIsAccidental() == 1) return false;
  if (tracks[0]->GetIsK18() == 1 || tracks[1]->GetIsK18() == 1) return false;

  // GetTrackTheta: helix parameter at closest approach on each track (not cluster theta)
  for (Int_t itrack = 0; itrack < 2; ++itrack){
    const Double_t theta = vertex->GetTrackTheta(itrack);
    const Double_t margin_rad = arc_margin_mm / tracks[itrack]->Getr();
    if (theta < tracks[itrack]->GetMint() - margin_rad ||
       theta > tracks[itrack]->GetMaxt() + margin_rad){
      return false;
    }
  }

  // 1) collect close hits near vertex
  std::vector<Int_t> close_hit_orders[2];
  if (!CollectVertexCloseHitOrders(vertex, tracks, cluster_dist_max, close_hit_orders)){
    return false;
  }

  // 2) strip
  std::vector<T*> trial_tracks;
  std::vector<Int_t> candidates_trackid;
  std::vector<TPCHit*> clusters;
  std::vector<Int_t> clusters_original_trackid;
  if (!StripVertexPairTrials(tracks, trackids, close_hit_orders, MinNumOfHits,
                            trial_tracks, candidates_trackid,
                            clusters, clusters_original_trackid)){
    return false;
  }

  // 3) assign
  std::vector<Int_t> reassign_candidates;
  const Bool_t reassign =
    AssignStrippedClustersToTrials(trial_tracks, candidates_trackid, clusters,
                                   clusters_original_trackid, reassign_candidates,
                                   nullptr, true, kVertexAssignResidualInit);

  if (trial_tracks.size() != candidates_trackid.size()){
    std::cout << FUNC_NAME + " FATAL Error #of tracks is not matched" << std::endl;
  }
  UniqueSortIds(reassign_candidates);

  if (!reassign){
    del::ClearContainer(trial_tracks);
    restore_flags();
    return false;
  }

  // 4) commit
  std::vector<T*> group_trials;
  std::vector<Int_t> group_ids;
  if (!CollectTrialsForIds(trial_tracks, candidates_trackid, reassign_candidates,
                          group_trials, group_ids, true)){
    std::cout << FUNC_NAME + " FATAL Error missing trial for reassign track" << std::endl;
    del::ClearContainer(trial_tracks);
    restore_flags();
    return false;
  }

  if (!CommitTrialsAllOrNothing(TrackCont, group_trials, group_ids,
                               Exclusive, MinNumOfHits)){
    restore_flags();
    return false;
  }

  del::ClearContainer(VertexCont);
  VertexSearch(TrackCont, VertexCont);
  candidate_pairs.push_back(track_pair);
  return true;
}

//_____________________________________________________________________________
template <typename T>
void
ReassignClustersVertex(
  const std::vector<TPCClusterContainer>& ClCont,
  std::vector<T*>& TrackCont,
  std::vector<T*>& TrackContFailed,
  std::vector<TPCVertex*>& VertexCont,
  Bool_t Exclusive,
  Int_t MinNumOfHits
)
{
  // BeamThroughTPC==1: skip accidental-track marking after vertex reassignment
  static const Bool_t BeamThroughTPC = (gUser.GetParameter("BeamThroughTPC") == 1.);

  // strip -> assign -> commit -> VertexSearch; one reassignment per outer while pass
  const Double_t vertex_closest_dist_max = 10.;
  const Double_t cluster_dist_max = 20.;
  const Double_t arc_margin_mm = 0.5 * tpc::TARGET_RADIUS;

  std::vector<std::pair<Int_t, Int_t>> candidate_pairs;
  Bool_t reassign_pending = true;
  while (reassign_pending){
    reassign_pending = false;
    for (auto& vertex : VertexCont){
      if (!TryReassignOneVertex(vertex, TrackCont, VertexCont, Exclusive, MinNumOfHits,
                               vertex_closest_dist_max, cluster_dist_max, arc_margin_mm,
                               candidate_pairs)){
        continue;
      }
      reassign_pending = true;
      break;
    }
  }

  ResetHoughFlag(ClCont);
#if FragmentedTrackTest
  RestoreFragmentedTracks(ClCont, TrackCont, TrackContFailed, VertexCont, Exclusive, MinNumOfHits);
#endif
  if (!BeamThroughTPC) MarkingBeamTracks(TrackCont);
  if (!BeamThroughTPC) MarkingAccidentalTracks(TrackCont);
}

//_____________________________________________________________________________
template <typename T> void
FindAccidentalCoincidenceTracks(std::vector<T*>& TrackCont,
				std::vector<TPCVertex*>& VertexCont,
				std::vector<TPCVertex*>& ClusteredVertexCont)
{
  TVector3 tgt(0., 0., tpc::Z_TARGET);
  std::vector<std::vector<TPCVertex*>> clustered_vertices;
  std::vector<std::vector<Int_t>> clustered_tracks;
  std::vector<TVector3> accidental_vertices;

  std::vector<Int_t> candidates_trackids;

  const Int_t n_cluster_stages = 2;
  const Int_t ntracks = TrackCont.size();

  for(Int_t stage = 0; stage < n_cluster_stages; ++stage){
    // stage 0: beam track as seed — 1st pass
    // stage 1: non-beam seeds not yet in candidates — 2nd pass (tighter GetClosestDist cut)
    if(stage >= 1){
      std::sort(candidates_trackids.begin(), candidates_trackids.end());
      candidates_trackids.erase(
        std::unique(candidates_trackids.begin(), candidates_trackids.end()),
        candidates_trackids.end());
    }

    // empirical max GetClosestDist() [mm]; stage-specific, not shared with other cuts
    const Double_t max_vertex_closest_dist = (stage == 0) ? 20. : 15.;

    for(Int_t seed_trackid = 0; seed_trackid < ntracks; ++seed_trackid){
      T* seed_track = TrackCont[seed_trackid];
      if(seed_track->GetIsK18() == 1) continue;

      // seed track filters (depend on stage)
      if(stage == 0 && seed_track->GetIsBeam() != 1) continue;
      if(stage >= 1){
        if(std::find(candidates_trackids.begin(), candidates_trackids.end(), seed_trackid)
           != candidates_trackids.end()) continue;
        if(seed_track->GetIsBeam() == 1) continue;
        TVector3 seed_residual_tgt = seed_track->GetClosestPositionTgtXZ() - tgt;
        if(TMath::Hypot(seed_residual_tgt.x(), seed_residual_tgt.z()) > tpc::TARGET_RADIUS) continue;
      }

      std::vector<TPCVertex*> candidate_clustered_vertices;
      std::vector<Int_t> candidate_clustered_tracks;
      TVector3 vertex_point(0, 0, 0);

      // Include seed in the mean (denominator already counts seed via ncltrk).
      candidate_clustered_tracks.push_back(seed_trackid);
      vertex_point += seed_track->GetClosestPositionTgtXZ() - tgt;
      for(auto& vertex : VertexCont){
        // skip unless this vertex involves the seed track
        const Int_t trackid0 = vertex->GetTrackId(0);
        const Int_t trackid1 = vertex->GetTrackId(1);
        Int_t coin_trackid = -1;
        if(trackid0 == seed_trackid) coin_trackid = trackid1;
        else if(trackid1 == seed_trackid) coin_trackid = trackid0;
        else continue;

        if(vertex->GetClosestDist() > max_vertex_closest_dist) continue;
        TVector3 vtx = vertex->GetVertex() - tgt;
        if(TMath::Hypot(vtx.x(), vtx.z()) > tpc::TARGET_RADIUS) continue;

        T* coin_track = TrackCont[coin_trackid];
        if(coin_track->GetIsK18() == 1) continue;
        if(stage >= 1 && coin_track->GetIsBeam() == 1) continue;

        TVector3 coin_residual_tgt = coin_track->GetClosestPositionTgtXZ() - tgt;
        if(TMath::Hypot(coin_residual_tgt.x(), coin_residual_tgt.z()) > tpc::TARGET_RADIUS) continue;

        candidate_clustered_vertices.push_back(vertex);
        candidate_clustered_tracks.push_back(coin_trackid);
        vertex_point += coin_residual_tgt;
        candidates_trackids.push_back(coin_trackid);
      }

      if(candidate_clustered_tracks.size() < 2) continue;
      candidates_trackids.push_back(seed_trackid);

      const Double_t ncltrk = static_cast<Double_t>(candidate_clustered_tracks.size());
      clustered_vertices.push_back(candidate_clustered_vertices);
      clustered_tracks.push_back(candidate_clustered_tracks);
      accidental_vertices.push_back(
        TVector3(vertex_point.x()/ncltrk,
                 vertex_point.y()/ncltrk,
                 vertex_point.z()/ncltrk));
    }
  }

  for(Int_t id=0; id<accidental_vertices.size(); id++){
    if(TMath::Abs(accidental_vertices[id].y()) < tpc::TARGET_HALF_Y) continue;
    TPCVertex *clustered_vtx = new TPCVertex(accidental_vertices[id], clustered_tracks[id]);
    ClusteredVertexCont.push_back(clustered_vtx);
  }

  MarkingClusteredAccidentalTracks(TrackCont, ClusteredVertexCont);

}

//_____________________________________________________________________________
template <typename T> void
TestingCharge(std::vector<T*>& TrackCont,
	      std::vector<T*>& TrackContInvertedCharge,
	      std::vector<TPCVertex*>& VertexCont,
	      Bool_t Exclusive)
{

  // Try charge inversion per track: inclusive chi2, else Lambda rescue (ppi_distcut ~ 10 mm).
  // TrackContInvertedCharge[i] is set only for charge-tested tracks; else nullptr.
  // VertexSearch runs only if at least one track adopts the inverted charge.
  TrackContInvertedCharge.assign(TrackCont.size(), nullptr);
  Bool_t any_inverted = false;
  for(Int_t trackid=0; trackid<TrackCont.size(); trackid++){
    T *track = TrackCont[trackid];
    if(track->GetIsAccidental()==1 || track->GetIsK18()==1 ||
       track->GetIsBeam()==1) continue;

    T *InvertedTrack = new T(track);
    Bool_t test = InvertedTrack->TestInvertCharge();
    if(!test || (track->GetCharge() == InvertedTrack->GetCharge())){
      delete InvertedTrack;
      continue;
    }

    InvertedTrack->Calculate();
    if(Exclusive){
      InvertedTrack->DoFitExclusive();
      InvertedTrack->CalculateExclusive();
    }

    Bool_t invert = false;
    if(track->GetChiSquare() > InvertedTrack->GetChiSquare()) invert = true;
    else{
      for(Int_t i=0; i<VertexCont.size(); i++){
        TPCVertex *vertex = VertexCont[i];
        Double_t closedist = vertex->GetClosestDist();
        if(closedist < ppi_distcut){
          Int_t trackid1 = vertex->GetTrackId(0);
          Int_t trackid2 = vertex->GetTrackId(1);
          if(trackid1 != trackid && trackid2 != trackid) continue;

          T *track1 = TrackCont[trackid1];
          T *track2 = TrackCont[trackid2];
          if(trackid1 == trackid) track1 = InvertedTrack;
          else if(trackid2 == trackid) track2 = InvertedTrack;

          TPCVertex *newvertex = new TPCVertex(trackid1, trackid2);
          newvertex->Calculate(track1, track2);
          if(TPCReconstructor::HasLambdaCandidate(newvertex)){
            invert = true;
            delete newvertex;
            break;
          }
          delete newvertex;
        }
      }
    }

    if(invert){
      TrackCont[trackid] = InvertedTrack;
      TrackContInvertedCharge[trackid] = track;
      any_inverted = true;
    }
    else{
      TrackCont[trackid] = track;
      TrackContInvertedCharge[trackid] = InvertedTrack;
    }
  }

  if(any_inverted){
    del::ClearContainer(VertexCont);
    VertexSearch(TrackCont, VertexCont);
  }
}

//_____________________________________________________________________________
template <typename T> void
RestoreFragmentedAccidentalTracks(const std::vector<TPCClusterContainer>& ClCont,
				  std::vector<T*>& TrackCont,
				  std::vector<T*>& TrackContFailed,
				  std::vector<TPCVertex*>& VertexCont,
				  Bool_t Exclusive,
				  Int_t MinNumOfHits)
{

  Bool_t reassign = false;

  const auto& accidental_cuts = GetAccidentalExtensionCuts();

  // case 1: merge a short upstream fragment with its downstream parent track at a vertex
  std::vector<Int_t> erase_trackid;
  std::vector<Int_t> new_trackid;

  for(auto& vertex : VertexCont){
    Int_t id0 = vertex->GetTrackId(0);
    Int_t id1 = vertex->GetTrackId(1);

    if(std::find(erase_trackid.begin(), erase_trackid.end(), id0) != erase_trackid.end()) continue;
    if(std::find(erase_trackid.begin(), erase_trackid.end(), id1) != erase_trackid.end()) continue;
    if(std::find(new_trackid.begin(), new_trackid.end(), id0) != new_trackid.end()) continue;
    if(std::find(new_trackid.begin(), new_trackid.end(), id1) != new_trackid.end()) continue;

    T *track0 = TrackCont[id0];
    T *track1 = TrackCont[id1];

    // assign parent (longer) and fragment (shorter) by hit count
    if(track0->GetNHit() == track1->GetNHit()) continue;

    Int_t parent_id = (track0->GetNHit() > track1->GetNHit()) ? id0 : id1;
    Int_t fragment_id = (track0->GetNHit() > track1->GetNHit()) ? id1 : id0;
    T *parent = TrackCont[parent_id];
    T *fragment = TrackCont[fragment_id];

    // parent: downstream body candidate (slope + charge-dependent mom cuts)
    if(parent->GetIsAccidental()==1 || parent->GetIsBeam()==1 || parent->GetIsK18()==1) continue;
    if(TMath::Abs(parent->Getdz()) > GetAccidentalExtensionCuts().max_abs_dz) continue;

    Double_t helix_mom = parent->GetMom0().Mag();
    const Double_t min_mom = (parent->GetCharge() > 0) ? accidental_cuts.min_mom_positive : accidental_cuts.min_mom_negative;
    if(TMath::Abs(helix_mom) < min_mom) continue;

    // fragment: short upstream stub
    if(fragment->GetIsK18()==1) continue;
    if(fragment->GetNHit() > accidental_cuts.max_fragment_hits) continue;

    Bool_t cl_added = false;
    fragment->SetClustersHoughFlag(0);
    TPCLocalTrackHelix *merged_track = new TPCLocalTrackHelix(parent);
    for(Int_t hit_idx=0; hit_idx<fragment->GetNHit(); hit_idx++){
      TPCHit *cl = fragment->GetHitInOrder(hit_idx)->GetHit();
      Double_t resi = 0.;
      Bool_t no_limitation = true;
      if(merged_track->IsGoodHitToAdd(cl, resi, no_limitation)){
        merged_track->AddTPCHit(new TPCLTrackHit(cl));
        cl_added = true;
      }
    }

    // Check whether tracks belong to the same track or not
    if(!cl_added || (fragment->GetNHit() + parent->GetNHit() - merged_track->GetNHit() > 2)){
      fragment->SetClustersHoughFlag(GoodForTracking);
      delete merged_track;
      continue;
    }

    merged_track->SetIsAccidental(); // needed to turn off VertexAtTarget()

    Int_t n_tracks_before = TrackCont.size();
    FitTrack(merged_track, GoodForTracking, ClCont, TrackCont, TrackContFailed, MinNumOfHits);
    Int_t n_tracks_after = TrackCont.size();
    if(n_tracks_before + 1 == n_tracks_after){
      merged_track = TrackCont[n_tracks_after - 1];
      TrackCont.pop_back();
      merged_track->Calculate();
      merged_track->CheckIsAccidental();
      if(Exclusive){
        merged_track->DoFitExclusive();
        merged_track->CalculateExclusive();
      }

      if(merged_track->GetNHit() > parent->GetNHit() &&
         merged_track->GetIsAccidental()==1){
        TrackCont.push_back(merged_track);
        new_trackid.push_back(n_tracks_after - 1);
        erase_trackid.push_back(parent_id);
        erase_trackid.push_back(fragment_id);
        reassign = true;
      }
      else{
        parent->SetClustersHoughFlag(GoodForTracking);
        fragment->SetClustersHoughFlag(GoodForTracking);
        delete merged_track;
      }
    }
    else{ // Fitting is failed
      parent->SetClustersHoughFlag(GoodForTracking);
      fragment->SetClustersHoughFlag(GoodForTracking);
    }
  }

  std::sort(erase_trackid.begin(), erase_trackid.end(), std::greater<Int_t>());
  for(Int_t id : erase_trackid){
    T *track = TrackCont[id];
    TrackCont.erase(TrackCont.begin() + id);
    delete track;
  }

  // case 2: accidental track is divided into clusters on the upstream of the target and a track on the downstream of the target
  std::vector<TPCClusterContainer> candidate_cl_cont(NumOfLayersTPC);
  for(Int_t layer=0; layer<NumOfLayersTPC; ++layer){
    for(Int_t ci=0, n=ClCont[layer].size(); ci<n; ci++){
      auto cl = ClCont[layer][ci];
      TPCHit* hit = cl->GetMeanHit();
      if(hit->GetHoughFlag()==GoodForTracking ||
         hit->GetHoughFlag()==K18Tracks) continue;
      TVector3 pos = cl->GetPosition();
      // upstream orphan clusters: z gate + naive x-only transverse pre-filter
      if(pos.Z() > tpc::Z_TARGET) continue;
      candidate_cl_cont[layer].push_back(cl);
    } //ci
  } //layer

  for(Int_t trackid=0; trackid<TrackCont.size(); trackid++){
    T *parent = TrackCont[trackid];
    if(parent->GetIsBeam()==1 || parent->GetIsK18()==1) continue;
    if(TMath::Abs(parent->Getdz()) > GetAccidentalExtensionCuts().max_abs_dz) continue;

    Double_t helix_mom = parent->GetMom0().Mag();
    const Double_t min_mom = (parent->GetCharge() > 0) ? accidental_cuts.min_mom_positive : accidental_cuts.min_mom_negative;
    if(TMath::Abs(helix_mom) < min_mom) continue;

    T *merged_track = new T(parent);
    std::vector<TPCHit*> clusters_added;
    Int_t n_extension_layers = 0;
    Double_t sum_extension_residual = 0.;
    Double_t max_extension_residual = 0.;
    for(Int_t layer=0; layer<NumOfLayersTPC; ++layer){
      Double_t best_resi = std::numeric_limits<Double_t>::max();
      TPCHit *best_hit = nullptr;
      for(Int_t ci=0, n=candidate_cl_cont[layer].size(); ci<n; ++ci){
        TPCHit *hit = candidate_cl_cont[layer][ci]->GetMeanHit();
        Double_t resi = 0.;
        if(parent->IsGoodHitToAdd(hit, resi, true) && resi < best_resi){
          best_resi = resi;
          best_hit = hit;
        }
      }
      if(best_hit){
        merged_track->AddTPCHit(new TPCLTrackHit(best_hit));
        clusters_added.push_back(best_hit);
        sum_extension_residual += best_resi;
        max_extension_residual = TMath::Max(max_extension_residual, best_resi);
        ++n_extension_layers;
      }
    }

    if(n_extension_layers < 2 ||
       sum_extension_residual/n_extension_layers >= GetAccidentalExtensionCuts().mean_residual_max ||
       max_extension_residual >= GetAccidentalExtensionCuts().residual_max){
      delete merged_track;
      continue;
    }

    merged_track->SetIsAccidental(); // needed to turn off VertexAtTarget()

    Int_t n_tracks_before = TrackCont.size();
    FitTrack(merged_track, GoodForTracking, ClCont, TrackCont, TrackContFailed, MinNumOfHits);
    Int_t n_tracks_after = TrackCont.size();

    Bool_t accept = false;
    if(n_tracks_before + 1 == n_tracks_after){
      merged_track = TrackCont[n_tracks_after - 1];
      TrackCont.pop_back();
      if(Exclusive){
        merged_track->DoFitExclusive();
        merged_track->CalculateExclusive();
      }
      merged_track->Calculate();
      merged_track->CheckIsAccidental();
      if(merged_track->GetNHit() > parent->GetNHit() &&
         merged_track->GetIsAccidental()==1){
        accept = true;
      }
    }

    if(accept){
      TrackCont[trackid] = merged_track;
      delete parent;
      reassign = true;
    }
    else{
      for(TPCHit *cl : clusters_added) cl->SetHoughFlag(0);
      parent->SetClustersHoughFlag(GoodForTracking);
      if(n_tracks_before + 1 == n_tracks_after) delete merged_track;
    }
  }

  if(reassign){
    //Vertex finding again with new tracks
    del::ClearContainer(VertexCont);
    VertexSearch(TrackCont, VertexCont);
  } //reassigning process
}

} //namespace tpc
