// -*- C++ -*-

#include "TPCAnalyzer.hh"

#include <iostream>

#include <TMath.h>
#include <TVector3.h>

#include "DebugCounter.hh"
#include "DeleteUtility.hh"
#include "DetectorID.hh"
#include "FuncName.hh"
#include "TPCCluster.hh"
#include "TPCHit.hh"
#include "TPCLocalTrack.hh"
#include "TPCLocalTrackHelix.hh"
#include "TPCPadHelper.hh"
#include "TPCRawData.hh"
#include "TPCRawHit.hh"
#include "TPCTrackSearch.hh"
#include "TPCVertex.hh"
#include "UserParamMan.hh"

/* TPCTracking */
#define UseTpcCluster 1 // 1 : Common clustering method, 0 : Cluster size=1 no clustering

namespace
{
const auto& gUser   = UserParamMan::GetInstance();

// Center-to-plane distance [mm] for each HTOF face (azimuth i*45 deg).
// One entry per face, so that the faces can be placed independently.
constexpr Double_t dist_htof_mm[NumOfPlanesHTOF] = {
  348.6, 348.6, 348.6, 348.6,
  348.6, 348.6, 348.6, 348.6
};
}

//_____________________________________________________________________________
TPCAnalyzer::TPCAnalyzer()
  : m_is_decoded(n_type),
    m_TPCHitCont(NumOfLayersTPC+1),
    m_TPCClCont(NumOfLayersTPC)
{
  // Build eight HTOF planes: normals every 45 deg about Y, origin = L * normal.
  for (Int_t i = 0; i < NumOfPlanesHTOF; ++i) {
    const Double_t phi = static_cast<Double_t>(i) * 0.25 * TMath::Pi();
    const Double_t L = dist_htof_mm[i];
    m_htof_normal[i] = TVector3(-TMath::Sin(phi), 0., -TMath::Cos(phi));
    m_htof_origin[i] = L * m_htof_normal[i];
  }

  for(Int_t i=0; i<n_type; ++i){
    m_is_decoded[i] = false;
  }
  debug::ObjectCounter::increase(ClassName());
}

//_____________________________________________________________________________
TPCAnalyzer::~TPCAnalyzer()
{
  ClearTPCHits();
  ClearTPCClusters();
  ClearTPCTracks();
  ClearTPCVertices();
  ClearTPCK18Tracks();
  debug::ObjectCounter::decrease(ClassName());
}

//_____________________________________________________________________________
Bool_t
TPCAnalyzer::DecodeTPCHits(TPCRawData &TPCrawData,
			   const std::vector<Double_t> clock)
{
  if(m_is_decoded[kTPC]){
    hddaq::cout << FUNC_NAME << " "
                << "already decoded" << std::endl;
    return true;
  }

  ClearTPCHits();

  for(Int_t layer=0; layer<NumOfLayersTPC; ++layer){
    for(const auto& rhit: TPCrawData.GetTPCCorHitContainer(layer)){
      auto hit = new TPCHit(rhit);
      Int_t row  = hit -> GetRow();
      Int_t cobo_id = tpc::GetCoBoId(layer, row);
      if(cobo_id >= clock.size()){
        delete hit;
        return false; //No cobo input
      }

      if(hit->DoFit() && hit->Calculate(clock[cobo_id])){
        m_TPCHitCont[layer].push_back(hit);
      }else{
        delete hit;
      }
    }
  }

  m_is_decoded[kTPC] = true;
  return true;
}

//_____________________________________________________________________________
Bool_t
TPCAnalyzer::MakeUpTPCClusters(const TPCHitContainer& hit_cont,
			       TPCClusterContainer& cl_cont,
			       Double_t max_dy)
{
  static const Double_t min_cluster_de   = gUser.GetParameter("MinClusterDeTPC");
  static const Int_t    min_cluster_size = gUser.GetParameter("MinClusterSizeTPC");

  const auto nh = hit_cont.size();
  if(nh==0) return false;

  std::vector<Int_t> joined(nh, 0);
  for(Int_t i=0; i<nh; ++i){
    if(joined[i] > 0) continue;
    TPCHitContainer cand_cont;
    TPCHit* hit = hit_cont[i];
    if(!hit || !hit->IsGood()) continue;
    Int_t layer = hit->GetLayer();
    cand_cont.push_back(hit);
    joined[i]++;
    Double_t padlength = hit->GetPadLength();
    TVector3 dist2tgt = hit->GetPosition() - TVector3(0., 0., tpc::Z_TARGET);
    Double_t vertical_pathlength =
      padlength*dist2tgt.y()/TMath::Hypot(dist2tgt.x(), dist2tgt.z());
    // Widen only for this seed; do not leave the wider window on max_dy.
    const Double_t cluster_max_dy = TMath::Max(max_dy, vertical_pathlength);
#if UseTpcCluster
    for(Int_t j=0; j<nh; ++j){
      if(i==j || joined[j]>0) continue;
      TPCHit* thit = hit_cont[j];
      if(!thit || !thit->IsGood()) continue;
      Int_t row_id = thit->GetRow();
      for(const auto& c_hit: cand_cont){
        Int_t c_row_id = c_hit->GetRow();
        if(tpc::IsClusterable(layer, row_id, c_row_id)
           && TMath::Abs(thit->GetY() - c_hit->GetY()) < cluster_max_dy){
          cand_cont.push_back(thit);
          joined[j]++;
          break;
        }
      }
    }
#endif

    TPCCluster* cluster = new TPCCluster(layer, cand_cont);
    if(!cluster) continue;
    if(cluster->Calculate()
       && cluster->GetDe()>=min_cluster_de 
       && cluster->GetClusterSize()>=min_cluster_size
       && cluster->GetY()>=tpc::DRIFT_Y_MIN
       && cluster->GetY()<=tpc::DRIFT_Y_MAX)
    {
      cl_cont.push_back(cluster);
    }else{
      delete cluster;
    }
  }

  return true;
}

//_____________________________________________________________________________
Bool_t
TPCAnalyzer::ReCalcTPCHits(const Int_t nhits,
			   const std::vector<Int_t>& pad,
			   const std::vector<Double_t>& time,
			   const std::vector<Double_t>& de,
			   const std::vector<Double_t>& clock)
{
  if(m_is_decoded[kTPC]){
    hddaq::cerr << FUNC_NAME << " already decoded" << std::endl;
    return false;
  }

  // MinCDeTPC: minimum corrected dE for a hit before clustering
  static const Double_t min_cde = gUser.GetParameter("MinCDeTPC");

  ClearTPCHits();
  ClearTPCClusters();

  if(nhits != pad.size() || nhits != time.size() || nhits != de.size()){
    hddaq::cerr << FUNC_NAME << " vector size mismatch" << std::endl;
    return false;
  }

  static const Bool_t NoiseOff = gUser.Has("NoiseOffClusterTPC")
                              ? (gUser.GetParameter("NoiseOffClusterTPC") == 1.)
                              : false;
  
  for(Int_t ih=0; ih<nhits; ih++){
    const Int_t layer  = tpc::getLayerID(pad[ih]);
    const Double_t row = tpc::getRowID(pad[ih]);
    auto hit = new TPCHit(layer, row);
    hit->AddHit(de[ih], time[ih]);
    Int_t cobo_id = tpc::GetCoBoId(layer, row);
    if(cobo_id >= clock.size()){
      delete hit;
      return false; //No cobo input
    }

    // Remove Noise Pad (padAbnormalWaveform_E72)
    Bool_t noise_pad = false;
    if(NoiseOff){
      if(tpc::Noise(layer,row)){
      	noise_pad = true;
      }
    }
        
    if(hit->Calculate(clock[cobo_id]) && hit->GetCDe()>=min_cde && hit->IsGood() && !noise_pad){
      m_TPCHitCont[layer].push_back(hit);
    }else{
      delete hit;
    }
  }
  

#if 1
  // MaxYDifClusterTPC: max |dY| between hits merged into one cluster (per layer)
  static const Double_t max_y_dif = gUser.GetParameter("MaxYDifClusterTPC");
  for(Int_t layer=0; layer<NumOfLayersTPC; ++layer){
    MakeUpTPCClusters(m_TPCHitCont[layer], m_TPCClCont[layer], max_y_dif);
  }
#endif

  m_is_decoded[kTPC] = true;
  return true;
}

//_____________________________________________________________________________
// Geant4 version of ReCalcTPCHits:
//   - Y position is set directly from ytpc_pad (no clock-based drift calculation)
//   - dE is used as-is (no gain calibration assumed for Geant4)
Bool_t
TPCAnalyzer::ReCalcTPCHitsGeant4(const Int_t nhits,
                                  const std::vector<Int_t>& pad,
                                  const std::vector<Double_t>& de,
                                  const std::vector<Double_t>& ytpc_pad)
{
  if(m_is_decoded[kTPC]){
    hddaq::cerr << FUNC_NAME << " already decoded" << std::endl;
    return false;
  }

  static const Double_t min_cde = gUser.GetParameter("MinCDeTPC");

  ClearTPCHits();
  ClearTPCClusters();

  if(nhits != (Int_t)pad.size() || nhits != (Int_t)de.size() || nhits != (Int_t)ytpc_pad.size()){
    hddaq::cerr << FUNC_NAME << " vector size mismatch" << std::endl;
    return false;
  }

  for(Int_t ih = 0; ih < nhits; ih++){
    const Int_t layer = tpc::getLayerID(pad[ih]);
    const Int_t row   = tpc::getRowID(pad[ih]);
    auto hit = new TPCHit(layer, row);
    hit->AddHit(de[ih], 0.);      // time=0 (unused); appends to m_de/m_cde/m_position
    hit->SetDe(de[ih]);           // explicitly set m_cde[0] = de[ih]
    TVector3 pad_pos = tpc::GetPosition(pad[ih]);  // (x, 0, z) from geometry
    pad_pos.SetY(ytpc_pad[ih]);   // override Y with Geant4 drift position
    hit->SetPosition(pad_pos);

    if(hit->GetCDe() >= min_cde && hit->IsGood()){
      m_TPCHitCont[layer].push_back(hit);
    }else{
      delete hit;
    }
  }

  static const Double_t max_y_dif = gUser.GetParameter("MaxYDifClusterTPC");
  for(Int_t layer = 0; layer < NumOfLayersTPC; ++layer){
    MakeUpTPCClusters(m_TPCHitCont[layer], m_TPCClCont[layer], max_y_dif);
  }

  m_is_decoded[kTPC] = true;
  return true;
}

//_____________________________________________________________________________
// Geant4 cluster-level input: keep detector-response cluster positions intact
// and make a single-hit TPCCluster for each entry, so that the common helix
// tracker starts from m_TPCClCont without re-clustering.
Bool_t
TPCAnalyzer::ReCalcTPCHitsGeant4(const std::vector<Int_t>& pad,
                                 const std::vector<Double_t>& de,
                                 const std::vector<Double_t>& x,
                                 const std::vector<Double_t>& y,
                                 const std::vector<Double_t>& z)
{
  if (m_is_decoded[kTPC]) {
    hddaq::cerr << FUNC_NAME << " already decoded" << std::endl;
    return false;
  }
  const auto nhits = pad.size();
  if (de.size() != nhits || x.size() != nhits || y.size() != nhits || z.size() != nhits) {
    hddaq::cerr << FUNC_NAME << " vector size mismatch" << std::endl;
    return false;
  }

  ClearTPCHits();
  ClearTPCClusters();
  for (std::size_t ih = 0; ih < nhits; ++ih) {
    // Geant4 pad IDs are zero-based.  Ignore only rare edge entries that are
    // outside the active analyzer geometry before getLayerID can throw.
    if (pad[ih] < 0 || pad[ih] >= NumOfPadTPC) continue;
    const Int_t layer = tpc::getLayerID(pad[ih]);
    const Int_t row = tpc::getRowID(pad[ih]);
    if (layer < 0 || layer >= NumOfLayersTPC) continue;

    auto* hit = new TPCHit(layer, row);
    hit->AddHit(de[ih], 0.);
    hit->SetDe(de[ih]);
    hit->SetPad(pad[ih]);
    hit->SetPosition(TVector3(x[ih], y[ih], z[ih]));
    hit->SetIsGood(true);
    m_TPCHitCont[layer].push_back(hit);

    TPCHitContainer cluster_hits{hit};
    auto* cluster = new TPCCluster(layer, cluster_hits);
    if (cluster->Calculate()) {
      cluster->SetClusterSizeG4(1);
      m_TPCClCont[layer].push_back(cluster);
    } else {
      delete cluster;
    }
  }
  m_is_decoded[kTPC] = true;
  return true;
}

//_____________________________________________________________________________
//HS-OFF: Track searching
Bool_t
TPCAnalyzer::TrackSearchTPC(Bool_t exclusive)
{
  if(m_is_decoded[kTPCTracking]){
    hddaq::cout << FUNC_NAME << " "
                << "already decoded" << std::endl;
    return true;
  }

  // MinLayerTPC: min cluster count for Hough/fit (not number of TPC layers)
  static const Int_t min_num_of_hits = gUser.GetParameter("MinLayerTPC");

  tpc::LocalTrackSearch(m_TPCClCont, m_TPCTC, m_TPCTCFailed, exclusive, min_num_of_hits);

  m_is_decoded[kTPCTracking] = true;
  return true;
}

//_____________________________________________________________________________
//HS-On: Track Searching
Bool_t
TPCAnalyzer::TrackSearchTPCHelix(Bool_t exclusive, UInt_t reco_mode)
{
  if(m_is_decoded[kTPCTracking]){
    hddaq::cout << FUNC_NAME << " "
                << "already decoded" << std::endl;
    return true;
  }

  // MinLayerTPC: min cluster count for Hough/fit (not number of TPC layers)
  static const Int_t min_num_of_hits = gUser.GetParameter("MinLayerTPC");

  tpc::LocalTrackSearchHelix(m_TPCClCont, m_TPCTCHelix, m_TPCTCHelixInverted, m_TPCTCHelixFailed, m_TPCVC, m_TPCVCClustered, exclusive, min_num_of_hits);

  if (reco_mode != TPCReconstructor::kRecoNone) {
    TPCReconstructor reconstructor;
    reconstructor.Calculate(m_TPCVC, &m_TPCTCHelix, reco_mode);
  }

  m_is_decoded[kTPCTracking] = true;
  return true;
}

//_____________________________________________________________________________
//HS-On: Track Searching with BcOut Track
Bool_t
TPCAnalyzer::TrackSearchTPCHelix(std::vector<std::vector<TVector3>> K18VPs,
				 Bool_t exclusive)
{
  if(m_is_decoded[kTPCTracking]){
    hddaq::cout << FUNC_NAME << " "
                << "already decoded" << std::endl;
    return true;
  }

  // MinLayerTPC: min cluster count for Hough/fit (not number of TPC layers)
  static const Int_t min_num_of_hits = gUser.GetParameter("MinLayerTPC");
  
  tpc::LocalTrackSearchHelix(K18VPs, m_TPCClCont, m_TPCTCHelix, m_TPCTCHelixInverted, m_TPCTCVP, m_TPCTCHelixFailed, m_TPCVC, m_TPCVCClustered, exclusive, min_num_of_hits);

  m_is_decoded[kTPCTracking] = true;
  return true;
}

//_____________________________________________________________________________
TPCVertex*
TPCAnalyzer::FindVertexTPC(Int_t id1, Int_t id2) const
{
  TPCVertex* found_vertex = nullptr;
  Int_t n_matches = 0;
  for (const auto& vertex : m_TPCVC) {
    if (!vertex || vertex->GetNTracks() < 2)
      continue;
    const Int_t track_id1 = vertex->GetTrackId(0);
    const Int_t track_id2 = vertex->GetTrackId(1);
    if ((track_id1 == id1 && track_id2 == id2) ||
        (track_id1 == id2 && track_id2 == id1)) {
      if (!found_vertex)
        found_vertex = vertex;
      ++n_matches;
    }
  }
  if (n_matches > 1) {
    std::cerr << "#W " << FUNC_NAME
              << " duplicate vertices for pair=(" << id1 << "," << id2 << ")"
              << " n_matches=" << n_matches
              << " (return first match)" << std::endl;
  }
  return found_vertex;
}

//_____________________________________________________________________________
void
TPCAnalyzer::ClearTPCHits()
{
  del::ClearContainerAll(m_TPCHitCont);
}

//_____________________________________________________________________________
void
TPCAnalyzer::ClearTPCClusters()
{
  del::ClearContainerAll(m_TPCClCont);
}

//_____________________________________________________________________________
void
TPCAnalyzer::ClearTPCTracks()
{
  del::ClearContainer(m_TPCTC);
  del::ClearContainer(m_TPCTCFailed);
  del::ClearContainer(m_TPCTCHelix);
  del::ClearContainer(m_TPCTCHelixInverted);
  del::ClearContainer(m_TPCTCHelixFailed);
}

//_____________________________________________________________________________
void
TPCAnalyzer::ClearTPCVertices()
{
  del::ClearContainer(m_TPCVC);
  del::ClearContainer(m_TPCVCClustered);
}

//_____________________________________________________________________________
void
TPCAnalyzer::ClearTPCK18Tracks()
{
  del::ClearContainer(m_TPCK18TC);
}

//_____________________________________________________________________________
Bool_t
TPCAnalyzer::ExtrapolateToTarget(const TPCLocalTrackHelix* track,
                                 TVector3& pos, TVector3& mom,
                                 Double_t& len, Double_t& dist) const
{
  if (!track) return false;
  return track->ExtrapolateToTarget(pos, mom, len, dist);
}

//_____________________________________________________________________________
// Intersect helix with HTOF planes; assign segment IDs and accept in-fiducial hits.
Bool_t
TPCAnalyzer::ExtrapolateToHTOF(const TPCLocalTrackHelix* track,
                               std::vector<Int_t>& seg,
                               std::vector<TVector3>& pos,
                               std::vector<TVector3>& mom,
                               std::vector<Double_t>& tracklen,
                               std::vector<Int_t>& plane_id,
                               std::vector<Double_t>& horizontal,
                               std::vector<Double_t>& vertical) const
{
  seg.clear();
  pos.clear();
  mom.clear();
  tracklen.clear();
  plane_id.clear();
  horizontal.clear();
  vertical.clear();
  if (!track) return false;

  // HTOF segment geometry [mm], local to this function.
  // y_offset: vertical shift of the whole HTOF (survey).
  const Double_t y_offset = 4.0;
  const Double_t seg_height = 400.0;
  const Double_t seg_width = 70.0 + 1.0;           // ideal + clearance
  const Double_t beam_win_width = 2.0 * seg_width; // full X width
  const Double_t beam_win_height = 112.0;          // full Y size (ideal)
  const Int_t segs_per_plane = 4;

  for (Int_t i = 0; i < NumOfPlanesHTOF; ++i) {
    TVector3 pos0;
    TVector3 mom0;
    Double_t tracklen0 = 0.;
    if (!track->ExtrapolateToPlane(m_htof_origin[i], m_htof_normal[i],
                                   pos0, mom0, tracklen0))
      continue;

    const TVector3& center = m_htof_origin[i];
    const TVector3 diff = pos0 - center;
    const Double_t xzdist = TMath::Hypot(diff.x(), diff.z());
    const TVector3 cross = center.Cross(diff);

    // Fiducial: |Y-offset| within one seg_height; tangential within 2 seg_widths.
    if (TMath::Abs(pos0.y() - y_offset) > seg_height
        || xzdist > 2.0 * seg_width)
      continue;

    Int_t segmentID = -1;
    if (i == 0) {
      if (TMath::Abs(pos0.x()) < 0.5 * beam_win_width
          && TMath::Abs(pos0.y() - y_offset) < 0.5 * beam_win_height)
        continue; // beam window
      else if (cross.y() < 0) {
        if (xzdist >= seg_width) segmentID = 0;
        else if (pos0.y() < y_offset) segmentID = 2;
        else segmentID = 1;
      } else {
        if (xzdist >= seg_width) segmentID = 5;
        else if (pos0.y() < y_offset) segmentID = 4;
        else segmentID = 3;
      }
    } else { // i != 0
      if (cross.y() < 0) {
        if (xzdist >= seg_width) segmentID = 2 + segs_per_plane * i;
        else segmentID = 3 + segs_per_plane * i;
      } else {
        if (xzdist < seg_width) segmentID = 4 + segs_per_plane * i;
        else segmentID = 5 + segs_per_plane * i;
      }
    }

    // In-plane hit on this HTOF face: horizontal (signed tangential), vertical (Y - offset).
    horizontal.push_back((cross.y() >= 0. ? 1. : -1.) * xzdist);
    seg.push_back(segmentID);
    pos.push_back(pos0);
    mom.push_back(mom0);
    tracklen.push_back(tracklen0);
    plane_id.push_back(i);
    vertical.push_back(pos0.y() - y_offset);
  }

  return !seg.empty();
}

//_____________________________________________________________________________
Int_t
TPCAnalyzer::MatchHtofCluster(Double_t extrap_seg,
                              const std::vector<Double_t>& cl_seg)
{
  Int_t best = -1;
  Double_t best_d = 1.e9;
  for (std::size_t i = 0; i < cl_seg.size(); ++i) {
    if (TMath::IsNaN(cl_seg[i])) continue;
    const Double_t d = TMath::Abs(extrap_seg - cl_seg[i]);
    if (d > 1.0) continue;
    if (d < best_d) {
      best_d = d;
      best = static_cast<Int_t>(i);
    }
  }
  return best;
}

//_____________________________________________________________________________
Int_t
TPCAnalyzer::MatchHtofCluster(Double_t extrap_seg,
                              const std::vector<Double_t>& cl_seg,
                              const std::vector<Double_t>& cl_time,
                              Double_t time0)
{
  Int_t best = -1;
  Double_t best_d = 1.e9;
  Double_t best_dt = 1.e9;
  for (std::size_t i = 0; i < cl_seg.size(); ++i) {
    if (TMath::IsNaN(cl_seg[i])) continue;
    const Double_t d = TMath::Abs(extrap_seg - cl_seg[i]);
    if (d > 1.0) continue;
    Double_t dt = 1.e9; // unknown time: ranked after any cluster with a time
    if (i < cl_time.size() && TMath::Finite(cl_time[i]) && TMath::Finite(time0))
      dt = TMath::Abs(cl_time[i] - time0);
    if (d < best_d - 1e-9 || (TMath::Abs(d - best_d) <= 1e-9 && dt < best_dt)) {
      best_d = d;
      best_dt = dt;
      best = static_cast<Int_t>(i);
    }
  }
  return best;
}

//_____________________________________________________________________________
Int_t
TPCAnalyzer::MatchHtofBySeg(Double_t cl_seg,
                            const std::vector<Double_t>& seg_list)
{
  Int_t best = -1;
  Double_t best_d = 1.e9;
  for (std::size_t i = 0; i < seg_list.size(); ++i) {
    if (TMath::IsNaN(seg_list[i])) continue;
    const Double_t d = TMath::Abs(cl_seg - seg_list[i]);
    if (d < best_d) {
      best_d = d;
      best = static_cast<Int_t>(i);
    }
  }
  return best;
}

//_____________________________________________________________________________
Double_t
TPCAnalyzer::HtofPlaneDistance(Int_t plane_id)
{
  if (plane_id < 0 || plane_id >= NumOfPlanesHTOF)
    return TMath::QuietNaN();
  return dist_htof_mm[plane_id];
}

//_____________________________________________________________________________
TVector3
TPCAnalyzer::HtofPlaneNormal(Int_t plane_id) const
{
  if (plane_id < 0 || plane_id >= NumOfPlanesHTOF)
    return TVector3(TMath::QuietNaN(), TMath::QuietNaN(), TMath::QuietNaN());
  return m_htof_normal[plane_id];
}

//_____________________________________________________________________________
Bool_t
TPCAnalyzer::HtofMatchResidual(Int_t plane_id, const TVector3& pos,
                               Double_t& plane_dist, Double_t& radial_offset) const
{
  if (plane_id < 0 || plane_id >= NumOfPlanesHTOF) return false;
  const TVector3& plane_orig = m_htof_origin[plane_id];
  const TVector3& plane_norm = m_htof_normal[plane_id];
  // plane_dist: distance to the plane (≈0 after ExtrapolateToPlane).
  // radial_offset: |ρ_XZ - L|; grows away from the face center
  // (on-face coords are horizontal/vertical).
  plane_dist = TMath::Abs((pos - plane_orig).Dot(plane_norm));
  const Double_t L = plane_orig.Mag(); // origin = L * unit normal
  radial_offset = TMath::Abs(TMath::Hypot(pos.X(), pos.Z()) - L);
  return true;
}
