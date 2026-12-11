// -*- C++ -*-

#include "EventAnalyzer.hh"

#include <iostream>
#include <map>
#include <string>
#include <vector>

#include <TMath.h>
#include <TString.h>

#include "BH2Hit.hh"
#include "CherenkovHit.hh"
#include "DCAnalyzer.hh"
#include "DCExclusivePull.hh"
#include "DCHit.hh"
#include "DCLocalTrack.hh"
#include "DCLTrackHit.hh"
#include "DCRawHit.hh"
#include "DetectorID.hh"
#include "D5Track.hh"
#include "FiberCluster.hh"
#include "FiberHit.hh"
#include "HodoAnalyzer.hh"
#include "HodoCluster.hh"
#include "HodoParamMan.hh"
#include "HodoRawHit.hh"
#include "RawData.hh"
#include "RootHelper.hh"
#include "UserParamMan.hh"

#include <DAQNode.hh>
#include <Unpacker.hh>
#include <UnpackerConfig.hh>
#include <UnpackerManager.hh>
#include <UnpackerXMLReadDigit.hh>
#include <std_ostream.hh>

#define UNIQUEBHT  0
#define BH2PHCWINDOW  1

namespace
{
const auto& gUnpacker = hddaq::unpacker::GUnpacker::get_instance();
const auto& gUConf = hddaq::unpacker::GConfig::get_instance();
const auto& gUser = UserParamMan::GetInstance();
const auto& gHodo = HodoParamMan::GetInstance();
using root::HF1;
using root::HF2;

#if UNIQUEBHT || BH2PHCWINDOW
enum class HodoEntryWindowStatus { kBoth, kNotBoth, kUnknown };

//_____________________________________________________________________________
HodoEntryWindowStatus
HodoEntryWindowStatusOf(const HodoHit* hit, Int_t j, const Char_t* tdc_key)
{
  const auto* raw = hit->GetRawHit();
  if (!raw) return HodoEntryWindowStatus::kUnknown;
  const Int_t id = raw->DetectorId();
  const Int_t plane = raw->PlaneId();
  const Int_t seg = raw->SegmentId();
  for (const auto ch : {HodoRawHit::kUp, HodoRawHit::kDown}) {
    const Double_t time = hit->GetT(ch, j);
    if (!TMath::Finite(time)) return HodoEntryWindowStatus::kUnknown;
    Bool_t found = false;
    Bool_t in_range = false;
    for (const auto& tdc : raw->GetArrayTdcLeading(ch)) {
      Double_t t = TMath::QuietNaN();
      if (!gHodo.GetTime(id, plane, seg, ch, tdc, t)) continue;
      if (t != time) continue;
      found = true;
      in_range = gUser.IsInRange(tdc_key, tdc);
      break;
    }
    if (!found) return HodoEntryWindowStatus::kUnknown;
    if (!in_range) return HodoEntryWindowStatus::kNotBoth;
  }
  return HodoEntryWindowStatus::kBoth;
}
#endif

#if BH2PHCWINDOW
struct Bh2PhcPairStats {
  Long64_t accepted = 0;
  Long64_t rejected = 0;
  ~Bh2PhcPairStats()
  {
    if (accepted + rejected == 0) return;
    hddaq::cerr << "#I BH2PHCWINDOW BTOF pairs"
                << " accepted=" << accepted
                << " rejected=" << rejected
                << std::endl;
  }
};

//_____________________________________________________________________________
Bh2PhcPairStats&
Bh2PhcPairStatsRef()
{
  static Bh2PhcPairStats stats;
  return stats;
}
#endif
}

//_____________________________________________________________________________
EventAnalyzer::EventAnalyzer()
{
}

//_____________________________________________________________________________
EventAnalyzer::~EventAnalyzer()
{
}

//_____________________________________________________________________________
beam::EBeamFlag
EventAnalyzer::BeamFlag(const RawData& rawData)
{
  Bool_t bac_hit = false;
  {
    static const Char_t* name = "BAC";
    const auto& cont = rawData.GetHodoRawHC(name);
    for(Int_t i=0, n=cont.size(); i<n; ++i){
      auto raw = cont[i];
      if(!raw) continue;
      for(Int_t j=0, m=raw->GetSizeTdcUp(); j<m; ++j){
      	auto t = raw->GetTdcUp(j);
        if(gUser.IsInRange(Form("%s_TDC", name), t)){
          bac_hit = true; break;
        }
      }
    }
  }
  Bool_t btof_pi = false;
  Bool_t btof_k = false;
  // BHT
  {
    static const Char_t* name = "BHT";
    for(const auto& hit: rawData.GetHodoRawHC(name)){
      for(Int_t ud=0; ud<2; ++ud){
        for(Int_t i=0, n=hit->GetSizeTdcLeading(ud); i<n; ++i){
          auto t = hit->GetTdc(ud, i);
          if(gUser.IsInRange(Form("%s_TDC_Pi", name), t))
            btof_pi = true;
          if(gUser.IsInRange(Form("%s_TDC_K", name), t))
            btof_k = true;
        }
      }
    }
  }
  beam::EBeamFlag flag;
  if(bac_hit && btof_pi)
    flag = beam::kPion;
  else if(!bac_hit && btof_k)
    flag = beam::kKaon;
  else
    flag = beam::kUnknown;
  HF1("BeamFlag", beam::kAll);
  HF1("BeamFlag", flag);
  return flag;
}

//_____________________________________________________________________________
void
EventAnalyzer::HodoRawHit(const RawData& rawData, beam::EBeamFlag beam_flag)
{
  if(beam_flag == beam::kUnknown) return;
  const Char_t* b = beam::BeamFlagList.at(beam_flag).Data();
  // BHT
  {
    static const Char_t* name = "BHT";
    Int_t multi_or = 0;
    Int_t multi_and = 0;
    for(const auto& hit: rawData.GetHodoRawHC(name)){
      auto seg = hit->SegmentId();
      Int_t ud_good = 0;
      for(Int_t ud=0; ud<2; ++ud){
        for(Int_t i=0, n=hit->GetSizeTdcLeading(ud); i<n; ++i){
          auto t = hit->GetTdc(ud, i);
          if(gUser.IsInRange(Form("%s_TDC", name), t))
            ++ud_good;
          HF1(Form("%s_TDC_seg%d%s%s", name, seg, UorD[ud], b), t);
        }
        for(Int_t i=0, n=hit->GetSizeTdcTrailing(ud); i<n; ++i){
          auto t = hit->GetTdcTrailing(ud, i);
          HF1(Form("%s_Trailing_seg%d%s%s", name, seg, UorD[ud], b), t);
          if(n == hit->GetSizeTdcLeading(ud)){
            auto l = hit->GetTdc(ud, i);
            if(gUser.IsInRange(Form("%s_TDC", name), l)){
              HF1(Form("%s_TOT_seg%d%s%s", name, seg, UorD[ud], b), l - t);
            }
          }
        }
      }
      if(ud_good >= 1){
        HF1(Form("%s_HitPat_OR%s", name, b), seg);
        ++multi_or;
      }
      if(ud_good == 2){
        HF1(Form("%s_HitPat_AND%s", name, b), seg);
        ++multi_and;
      }
    }
    HF1(Form("%s_Multi_OR%s", name, b), multi_or);
    HF1(Form("%s_Multi_AND%s", name, b), multi_and);
  }

  // BAC
  {
    static const Char_t* name = "BAC";
    Int_t multi = 0;
    Bool_t is_good = false;
    for(const auto& hit: rawData.GetHodoRawHC(name)){
      auto seg = hit->SegmentId();
      for(const auto& t: hit->GetArrayTdcLeading()){
        if(gUser.IsInRange(Form("%s_TDC", name), t))
          is_good = true;
        HF1(Form("%s_TDC_seg%d%s", name, seg, b), t);
      }
      if(is_good && seg == 0){
        HF1(Form("%s_HitPat%s", name, b), seg);
        ++multi;
      }
      auto a = hit->GetAdc();
      HF1(Form("%s_ADC_seg%d%s", name, seg, b), a);
      if(is_good)
        HF1(Form("%s_AwT_seg%d%s", name, seg, b), a);
      else
        HF1(Form("%s_AwoT_seg%d%s", name, seg, b), a);
    }
    HF1(Form("%s_Multi%s", name, b), multi);
  }

  ///// BHT-BAC
  {
    for(const auto& bht_hit: rawData.GetHodoRawHC("BHT")){
      // auto bht_seg = bht_hit->SegmentId();
      if (bht_hit->GetSizeTdcLeading(0) == 1 &&
          bht_hit->GetSizeTdcLeading(1) == 1 ){
        auto bht_tdc = 0.5*(bht_hit->GetTdc(0) + bht_hit->GetTdc(1));
        for(const auto& bac_hit: rawData.GetHodoRawHC("BAC")){
          auto bac_adc = bac_hit->GetAdc();
          HF2(Form("BAC_ADC_vs_BHT_TDC%s", b), bht_tdc, bac_adc);
        }
      }
    }
  }

  // Hodoscope
  for(Int_t ihodo=kBH2; ihodo<kNumHodo;++ihodo){
    if (ihodo == kKVC || ihodo == kCOBO) continue;
    const Char_t* name = NameHodo[ihodo];
    Int_t multi_or = 0;
    Int_t multi_and = 0;
    Bool_t is_one_side = HasHodoGroup(HodoGroupMask[ihodo], HodoGroup::OneSideReadout);
    for(const auto& hit: rawData.GetHodoRawHC(name)){
      auto seg = hit->SegmentId();
      Int_t ud_good = 0;
      for(Int_t ud=0; ud<2; ++ud){
        if (is_one_side && ud == 1) continue;
        Bool_t is_good = false;
        const auto ud_str = UorD[ud];
        for(const auto& t: hit->GetArrayTdc(ud)){
          if(gUser.IsInRange(Form("%s_TDC", name), t))
            is_good = true;
          HF1(Form("%s_TDC_seg%d%s%s", name, seg, ud_str, b), t);
        }
        for(const auto& a: hit->GetArrayAdc(ud)){
          HF1(Form("%s_ADC_seg%d%s%s", name, seg, ud_str, b), a);
          if(is_good)
            HF1(Form("%s_AwT_seg%d%s%s", name, seg, ud_str, b), a);
          else
            HF1(Form("%s_AwoT_seg%d%s%s", name, seg, ud_str, b), a);
        }
        ud_good += is_good;
      }
      if(ud_good >= 1){
        HF1(Form("%s_HitPat_OR%s", name, b), seg);
        ++multi_or;
      }
      if(!is_one_side && ud_good == 2){
        HF1(Form("%s_HitPat_AND%s", name, b), seg);
        ++multi_and;
      }
    }
    HF1(Form("%s_Multi_OR%s", name, b), multi_or);
    if (!is_one_side)
      HF1(Form("%s_Multi_AND%s", name, b), multi_and);
  }

  { // HTOF Sum (raw, kExtra)
    const Char_t* name = "HTOF";
    Int_t multi_ht = 0;
    for(const auto& hit: rawData.GetHodoRawHC(name)){
      auto seg = hit->SegmentId();
      Bool_t is_good = false;
      const Char_t* ud_str = "S";
      for(const auto& t: hit->GetArrayTdcExtra()){
        if(gUser.IsInRange(Form("%s_TDC", name), t))
          is_good = true;
        HF1(Form("%s_TDC_seg%d%s%s", name, seg, ud_str, b), t);
        }
      for(const auto& a: hit->GetArrayAdcExtra()){
        HF1(Form("%s_ADC_seg%d%s%s", name, seg, ud_str, b), a);
        if(is_good)
          HF1(Form("%s_AwT_seg%d%s%s", name, seg, ud_str, b), a);
        else
          HF1(Form("%s_AwoT_seg%d%s%s", name, seg, ud_str, b), a);
      }
      if(is_good){
        HF1(Form("%s_HitPat_HT%s", name, b), seg);
        ++multi_ht;
      }
    }
    HF1(Form("%s_Multi_HT%s", name, b), multi_ht);
  }

  { ///// KVC
    const Char_t* name = "KVC";
    Int_t multi_or = 0;
    Int_t multi_and = 0;
    for(const auto& hit: rawData.GetHodoRawHC(name)){
      auto seg = hit->SegmentId();
      Int_t ud_good = 0;
      const std::vector<TString> ud_str{"a", "b", "c", "d", "S"};
      Bool_t is_good = false;
      for(Int_t ud=ud_str.size()-1; ud>=0; --ud){
        const auto abcd = ud_str[ud].Data();
        for(const auto& t: hit->GetArrayTdc(ud)){
          if(gUser.IsInRange(Form("%s_TDC", name), t))
            is_good = true;
          HF1(Form("%s_TDC_seg%d%s%s", name, seg, abcd, b), t);
        }
        for(const auto& a: hit->GetArrayAdc(ud)){
          HF1(Form("%s_ADC_seg%d%s%s", name, seg, abcd, b), a);
          if(is_good)
            HF1(Form("%s_AwT_seg%d%s%s", name, seg, abcd, b), a);
          else
            HF1(Form("%s_AwoT_seg%d%s%s", name, seg, abcd, b), a);
        }
        ud_good += is_good;
      }
      if(ud_good >= 1){
        HF1(Form("%s_HitPat_OR%s", name, b), seg);
        ++multi_or;
      }
      if(ud_good == 2){
        HF1(Form("%s_HitPat_AND%s", name, b), seg);
        ++multi_and;
      }
    }
    HF1(Form("%s_Multi_OR%s", name, b), multi_or);
    HF1(Form("%s_Multi_AND%s", name, b), multi_and);
  }

  { // COBO
    const Char_t* name = "COBO";
    for(const auto& hit: rawData.GetHodoRawHC(name)){
      auto seg = hit->SegmentId();
      Int_t ud = 0;
      const auto ud_str = UorD[ud];
      for(const auto& t: hit->GetArrayTdc(ud)){
      	HF1(Form("%s_TDC_seg%d%s%s", name, seg, ud_str, b), t);
      }
    }      
      { //SCH: MHTDC, one-side (U only)
	const Char_t* name = "SCH";
	Int_t multi_or = 0;
	for(const auto& hit: rawData.GetHodoRawHC(name)){
	  auto seg = hit->SegmentId();
	  Bool_t is_good = false;
	  //leading (TDC)
	  for(Int_t i=0, n=hit->GetSizeTdcLeading(0); i<n; ++i){
	    auto l = hit->GetTdc(0, i);
	    if(gUser.IsInRange(Form("%s_TDC", name), l))
	      is_good = true;
	    HF1(Form("%s_TDC_seg%dU%s", name, seg, b), l);
	  }
	  // trailing + TOT
	  for(Int_t i=0, n=hit->GetSizeTdcTrailing(0); i<n; ++i){
	    auto t = hit->GetTdcTrailing(0, i);
	    HF1(Form("%s_Trailing_seg%dU%s", name, seg, b), t);
	    if(n == hit->GetSizeTdcLeading(0)){
	      auto l =hit->GetTdc(0, i);
	      if(gUser.IsInRange(Form("%s_TDC", name), l))
		HF1(Form("%s_TOT_seg%dU%s", name, seg, b), l - t);
	    }
	  }
	  if(is_good){
	    HF1(Form("%s_HitPat_OR%s", name, b), seg);
	    ++multi_or;
	  }
	}
	HF1(Form("%s_Multi_OR%s", name, b), multi_or);
      }
    }
  }


//_____________________________________________________________________________
void
EventAnalyzer::HodoHit(const HodoAnalyzer& hodoAna, beam::EBeamFlag beam_flag)
{
  if(beam_flag == beam::kUnknown) return;
  const Char_t* b = beam::BeamFlagList.at(beam_flag).Data();

  // BHT
  {
    static const Char_t* name = "BHT";
    Int_t multi = 0;
    for(Int_t i=0, n=hodoAna.GetNHits(name); i<n; ++i){
      const auto& hit = hodoAna.GetHit<FiberHit>(name, i);
      auto seg = hit->SegmentId();
      Bool_t is_good = false;
      for(Int_t j=0, m=hit->GetEntries(); j<m; ++j){
        for(Int_t ud=0; ud<2; ++ud){
          auto time = hit->GetTimeLeading(ud, j);
          auto ctime = hit->GetTimeLeading(ud, j);
          // auto t = hit->GetTimeTrailing(ud, j);
          auto tot = hit->TOT(ud, j);
          auto de = hit->GetDeltaEHighGain(ud, j);
          HF1(Form("%s_Hit_Time_seg%d%s%s", name, seg, UorD[ud], b), time);
          HF1(Form("%s_Hit_CTime_seg%d%s%s", name, seg, UorD[ud], b), ctime);
          HF1(Form("%s_Hit_TOT_seg%d%s%s", name, seg, UorD[ud], b), tot);
          HF1(Form("%s_Hit_DeltaE_seg%d%s%s", name, seg, UorD[ud], b), de);
        }
        auto mt = hit->MeanTime(j);
        auto cmt = hit->CMeanTime(j);
        auto mtot = hit->MeanTOT(j);
        auto de = hit->DeltaE(j);
        HF1(Form("%s_Hit_MeanTime_seg%d%s", name, seg, b), mt);
        HF1(Form("%s_Hit_CMeanTime_seg%d%s", name, seg, b), cmt);
        HF1(Form("%s_Hit_MeanTOT_seg%d%s", name, seg, b), mtot);
        HF1(Form("%s_Hit_DeltaE_seg%d%s", name, seg, b), de);
        HF1(Form("%s_Hit_MeanTime%s", name, b), mt);
        HF1(Form("%s_Hit_CMeanTime%s", name, b), cmt);
        HF1(Form("%s_Hit_MeanTOT%s", name, b), mtot);
        HF1(Form("%s_Hit_DeltaE%s", name, b), de);
        HF2(Form("%s_Hit_MeanTime_vs_HitPat%s", name, b), seg, mt);
        HF2(Form("%s_Hit_CMeanTime_vs_HitPat%s", name, b), seg, cmt);
        HF2(Form("%s_Hit_MeanTOT_vs_HitPat%s", name, b), seg, mtot);
        HF2(Form("%s_Hit_DeltaE_vs_HitPat%s", name, b), seg, de);
        is_good = true;
      }
      if(is_good){
        HF1(Form("%s_Hit_HitPat%s", name, b), seg);
        ++multi;
      }
    }
    HF1(Form("%s_Hit_Multi%s", name, b), multi);
  }

  // Hodoscope
  for(Int_t ihodo=kBH2; ihodo<kNumHodo;++ihodo){
    if(ihodo == kBAC || ihodo == kKVC) continue;
    const Char_t* name = NameHodo[ihodo];
    Int_t multi = 0;
    Bool_t is_cherenkov = HasHodoGroup(HodoGroupMask[ihodo], HodoGroup::Cherenkov);
    for(Int_t i=0, n=hodoAna.GetNHits(name); i<n; ++i){
      const auto& hit = hodoAna.GetHit(name, i);
      auto n_ch = hit->NumOfChannel();
      auto seg  = hit->SegmentId();
      if (!HasHodoGroup(HodoGroupMask[ihodo], HodoGroup::NoADC)) {
        auto val  = hit->DeltaE();   // Npe for CherenkovHit, dE otherwise
        auto uval = hit->UDeltaE();
        const Char_t* dex = is_cherenkov ? "Npe" : "DeltaE";
        HF1(Form("%s_Hit_%s_seg%dU%s", name, dex, seg, b), uval);
        HF1(Form("%s_Hit_%s_seg%d%s", name, dex, seg, b), val);
        HF2(Form("%s_Hit_%s_vs_HitPat%s", name, dex, b), seg, val);
        if (n_ch > 1) {
          auto dval = hit->DDeltaE();
          HF1(Form("%s_Hit_%s_seg%dD%s", name, dex, seg, b), dval);
        }
      }
      Bool_t is_good = false;
      for(Int_t j=0, m=hit->GetEntries(); j<m; ++j){
        auto tu  = hit->GetTUp(j);
        auto ctu = hit->GetCTUp(j);
        auto mt  = hit->MeanTime(j),cmt = hit->CMeanTime(j);
        HF1(Form("%s_Hit_Time_seg%dU%s", name, seg, b), tu);
        HF1(Form("%s_Hit_CTime_seg%dU%s", name, seg, b), ctu);
        HF1(Form("%s_Hit_MeanTime_seg%d%s", name, seg, b), mt);
        HF1(Form("%s_Hit_CMeanTime_seg%d%s", name, seg, b), cmt);
        HF1(Form("%s_Hit_MeanTime%s", name, b), mt);
        HF1(Form("%s_Hit_CMeanTime%s", name, b), cmt);
        HF2(Form("%s_Hit_MeanTime_vs_HitPat%s", name, b), seg, mt);
        HF2(Form("%s_Hit_CMeanTime_vs_HitPat%s", name, b), seg, cmt);
        if (n_ch > 1) {
          auto td = hit->GetTDown(j);
          auto ctd = hit->GetCTDown(j);
          HF1(Form("%s_Hit_Time_seg%dD%s", name, seg, b), td);
          HF1(Form("%s_Hit_CTime_seg%dD%s", name, seg, b), ctd);
        }
        is_good = true;
      }
      if(is_good){
        HF1(Form("%s_Hit_HitPat%s", name, b), seg);
        ++multi;
      }
    }
    HF1(Form("%s_Hit_Multi%s", name, b), multi);
  }

  // BAC Sum (seg4): NpeSum=online (ADC index 0, once per hit); offline filled above.
  {
    static const Char_t* name = "BAC";
    auto offsum_npe = hodoAna.GetOfflineNpe(name);
    Bool_t offline_awt_filled = false;
    if(!offsum_npe.empty()) HF1(Form("BAC_Hit_Npe_offline_sum%s", b), offsum_npe[0]);
    Int_t multi = 0;
    for(Int_t i=0, n=hodoAna.GetNHits(name); i<n; ++i){
      const auto* hit = hodoAna.GetHit<CherenkovHit>(name, i);
      if(!hit) continue;
      auto seg = hit->SegmentId();
      if(seg != 4) continue;  // online only for segment 4
      Bool_t is_good = false;
      Bool_t in_window = false;
      const auto* raw = hit->GetRawHit();
      if(raw){
        for(const auto& t: raw->GetArrayTdcLeading(HodoRawHit::kUp)){
          if(gUser.IsInRange(Form("%s_TDC", name), t))
            in_window = true;
        }
      }
      for(Int_t j=0, m=hit->GetEntries(HodoRawHit::kUp); j<m; ++j){
        HF1(Form("%s_Hit_Time_seg%dS%s", name, seg, b), hit->GetTUp(j));
        HF1(Form("%s_Hit_CTime_seg%dS%s", name, seg, b), hit->GetCTUp(j));
        is_good = true;
      }
      if(is_good){
        // NPE from ADC entry 0 only (not TDC multiplicity).
        const Double_t npe_online = hit->NpeSum(0);
        if(TMath::Finite(npe_online)){
          HF1(Form("%s_Hit_Npe_seg%dS_online%s", name, seg, b), npe_online);
          if(in_window)
            HF1(Form("%s_Hit_Npe_seg%dS_online_AwT%s", name, seg, b), npe_online);
        }
        if(in_window && !offline_awt_filled && !offsum_npe.empty()
           && TMath::Finite(offsum_npe[0])){
          HF1(Form("BAC_Hit_Npe_offline_sum_AwT%s", b), offsum_npe[0]);
          offline_awt_filled = true;
        }
        HF1(Form("%sSum_Hit_HitPat%s", name, b), seg);
        ++multi;
      }
    }
    HF1(Form("%sSum_Hit_Multi%s", name, b), multi);
  }

  // HTOF Sum (kExtra): ExDeltaE, Time/CTime, HitPat/Multi.
  {
    static const Char_t* name = "HTOF";
    Int_t multi = 0;
    for(Int_t i=0, n=hodoAna.GetNHits(name); i<n; ++i){
      const auto* hit = hodoAna.GetHit(name, i);
      if(!hit) continue;
      auto seg = hit->SegmentId();
      HF1(Form("%s_Hit_DeltaE_seg%dS%s", name, seg, b), hit->ExDeltaE());
      Bool_t is_good = false;
      for(Int_t j=0, m=hit->GetEntries(HodoRawHit::kExtra); j<m; ++j){
        HF1(Form("%s_Hit_Time_seg%dS%s", name, seg, b), hit->GetTExtra(j));
        HF1(Form("%s_Hit_CTime_seg%dS%s", name, seg, b), hit->GetCTExtra(j));
        is_good = true;
      }
      if(is_good){
        HF1(Form("%sSum_Hit_HitPat%s", name, b), seg);
        ++multi;
      }
    }
    HF1(Form("%sSum_Hit_Multi%s", name, b), multi);
  }

  // KVC Sum: offline per seg; online NpeSum(kSUM), GetNpe(kA..kD).
  // NPE uses ADC entry 0 once per hit (not TDC multiplicity).
  {
    static const Char_t* name = "KVC";
    auto offsum_npe = hodoAna.GetOfflineNpe(name);
    Bool_t t1_hit = (hodoAna.GetNHits("T1") > 0);
    Int_t multi = 0;
    for(Int_t i=0, n=hodoAna.GetNHits(name); i<n; ++i){
      const auto* hit = hodoAna.GetHit<CherenkovHit>(name, i);
      if(!hit) continue;
      auto seg = hit->SegmentId();
      Bool_t is_good = false;
      Bool_t in_window = false;
      const auto* raw = hit->GetRawHit();
      if(raw){
        for(const auto& t: raw->GetArrayTdc(HodoRawHit::EChannelKVC::kSUM)){
          if(gUser.IsInRange(Form("%s_TDC", name), t))
            in_window = true;
        }
      }
      for(Int_t j=0, m=hit->GetEntries(HodoRawHit::kExtra); j<m; ++j){
        HF1(Form("%s_Hit_Time_seg%dS%s", name, seg, b), hit->GetTExtra(j));
        HF1(Form("%s_Hit_CTime_seg%dS%s", name, seg, b), hit->GetCTExtra(j));
        is_good = true;
      }
      if(is_good){
        const Double_t npe_online = hit->NpeSum(0);
        const Double_t npe_a = hit->GetNpe(0, 0);
        const Double_t npe_b = hit->GetNpe(1, 0);
        const Double_t npe_c = hit->GetNpe(2, 0);
        const Double_t npe_d = hit->GetNpe(3, 0);
        const Bool_t offline_ok = (seg >= 0 && seg < (Int_t)offsum_npe.size()
                                   && TMath::Finite(offsum_npe[seg]));
        if(TMath::Finite(npe_online)){
          HF1(Form("%s_Hit_Npe_seg%dS_online%s", name, seg, b), npe_online);
          if(in_window)
            HF1(Form("%s_Hit_Npe_seg%dS_online_AwT%s", name, seg, b), npe_online);
        }
        if(offline_ok){
          HF1(Form("%s_Hit_Npe_seg%dS_offline%s", name, seg, b), offsum_npe[seg]);
          if(in_window)
            HF1(Form("%s_Hit_Npe_seg%dS_offline_AwT%s", name, seg, b), offsum_npe[seg]);
        }
        if(TMath::Finite(npe_a)){
          HF1(Form("%s_Hit_Npe_seg%da%s", name, seg, b), npe_a);
          if(in_window)
            HF1(Form("%s_Hit_Npe_seg%da_AwT%s", name, seg, b), npe_a);
        }
        if(TMath::Finite(npe_b)){
          HF1(Form("%s_Hit_Npe_seg%db%s", name, seg, b), npe_b);
          if(in_window)
            HF1(Form("%s_Hit_Npe_seg%db_AwT%s", name, seg, b), npe_b);
        }
        if(TMath::Finite(npe_c)){
          HF1(Form("%s_Hit_Npe_seg%dc%s", name, seg, b), npe_c);
          if(in_window)
            HF1(Form("%s_Hit_Npe_seg%dc_AwT%s", name, seg, b), npe_c);
        }
        if(TMath::Finite(npe_d)){
          HF1(Form("%s_Hit_Npe_seg%dd%s", name, seg, b), npe_d);
          if(in_window)
            HF1(Form("%s_Hit_Npe_seg%dd_AwT%s", name, seg, b), npe_d);
        }
        // T1: presence of a T1 hit only (not a time-coincidence cut).
        if(t1_hit && offline_ok){
          if(TMath::Finite(npe_online)){
            HF1(Form("%s_Hit_Npe_seg%dS_online_T1%s", name, seg, b), npe_online);
            if(in_window)
              HF1(Form("%s_Hit_Npe_seg%dS_online_T1_AwT%s", name, seg, b), npe_online);
          }
          HF1(Form("%s_Hit_Npe_seg%dS_offline_T1%s", name, seg, b), offsum_npe[seg]);
          if(in_window)
            HF1(Form("%s_Hit_Npe_seg%dS_offline_T1_AwT%s", name, seg, b), offsum_npe[seg]);
        }
        HF1(Form("%sSum_Hit_HitPat%s", name, b), seg);
        ++multi;
      }
    }
    HF1(Form("%sSum_Hit_Multi%s", name, b), multi);
  }

  // TOF
  {
    for(Int_t i2=0, n2=hodoAna.GetNHits("BH2"); i2<n2; ++i2){
      const auto& hit2 = hodoAna.GetHit<BH2Hit>("BH2", i2);
      // auto seg2 = hit2->SegmentId();
      for(Int_t j2=0, m2=hit2->GetEntries(); j2<m2; ++j2){
        // auto t0 = hit2->Time0(j2);
        auto ct0 = hit2->CTime0(j2);
        // auto tofs = hit2->TimeOffset();
        // name, isOneSide
        for(const auto& det : std::vector<std::pair<TString, Bool_t>>{ {"HTOF", kFALSE}, {"T1", kTRUE} }){
          TString name = det.first;
          Bool_t isOneSide = det.second;
          const Char_t* n = name.Data();

          for(Int_t i1=0, n1=hodoAna.GetNHits(name); i1<n1; ++i1){
            const auto& hit1 = hodoAna.GetHit(name, i1);
            auto seg1 = hit1->SegmentId();
            auto au1 = hit1->GetAUp(), a1 = hit1->DeltaE();
            
            for(Int_t j1=0, m1=hit1->GetEntries(); j1<m1; ++j1){
              auto tu1 = hit1->GetTUp(j1);
              auto mt1 = hit1->MeanTime(j1), cmt1 = hit1->CMeanTime(j1);
              auto ctof = ct0-cmt1;

              HF2(Form("%s_seg%dU_TOF_vs_DeltaE%s", n, seg1, b), au1, ct0-tu1);
              HF2(Form("%s_seg%dU_CTOF_vs_DeltaE%s", n, seg1, b), au1, ctof);

              if(!isOneSide){
                auto ad1 = hit1->GetADown();
                auto td1 = hit1->GetTDown(j1);
                HF2(Form("%s_seg%dD_TOF_vs_DeltaE%s", n, seg1, b), ad1, ct0-td1);
                HF2(Form("%s_seg%dD_CTOF_vs_DeltaE%s", n, seg1, b), ad1, ctof);
              }

              HF2(Form("%s_TOF_vs_DeltaE%s", n, b), a1, ct0-mt1);
              HF2(Form("%s_CTOF_vs_DeltaE%s", n, b), a1, ctof);
            }
          }
        }
      }
    }
  }

  // BTOF / FTOF
  {
#if UNIQUEBHT
    // seg → accepted paired entry index when exactly one BHT_TDC hit.
    std::map<Int_t, Int_t> unique_bht_entry;
    {
      std::map<Int_t, std::vector<Int_t>> in_window;
      std::map<Int_t, Bool_t> unknown_seg;
      for (Int_t i1 = 0, n1 = hodoAna.GetNHits("BHT"); i1 < n1; ++i1) {
        const auto& hit1 = hodoAna.GetHit("BHT", i1);
        const Int_t seg1 = hit1->SegmentId();
        for (Int_t j1 = 0, m1 = hit1->GetEntries(); j1 < m1; ++j1) {
          const auto status =
            HodoEntryWindowStatusOf(hit1, j1, "BHT_TDC");
          if (status == HodoEntryWindowStatus::kUnknown) {
            unknown_seg[seg1] = true;
            break;
          }
          if (status == HodoEntryWindowStatus::kBoth)
            in_window[seg1].push_back(j1);
        }
      }
      for (const auto& kv : in_window) {
        if (unknown_seg[kv.first]) continue;
        if (kv.second.size() == 1)
          unique_bht_entry[kv.first] = kv.second.front();
      }
    }
#endif
    for(Int_t i2=0, n2=hodoAna.GetNHits("BH2"); i2<n2; ++i2){
      const auto& hit2 = hodoAna.GetHit<BH2Hit>("BH2", i2);
      auto seg2 = hit2->SegmentId();
      auto au2 = hit2->GetAUp(), ad2 = hit2->GetADown(), a2 = hit2->DeltaE();
      for(Int_t j2=0, m2=hit2->GetEntries(); j2<m2; ++j2){
        auto tu2 = hit2->GetTUp(j2), td2 = hit2->GetTDown(j2);
        // auto ctu2 = hit2->GetCTUp(j2), ctd2 = hit2->GetCTDown(j2);
        auto mt2 = hit2->MeanTime(j2); //, cmt2 = hit2->CMeanTime(j2);
        auto t0 = hit2->Time0(j2), ct0 = hit2->CTime0(j2);
        auto tofs = hit2->TimeOffset();
        for(const auto& name: std::vector<TString>{"BHT", "CVC"}){
          const Char_t* n = name.Data();
          const Char_t* key = (name == "BHT") ? "BTOF" : "FTOF";
          for(Int_t i1=0, n1=hodoAna.GetNHits(name); i1<n1; ++i1){
            const auto& hit1 = hodoAna.GetHit(name, i1);
            auto seg1 = hit1->SegmentId();
            // CVC (single ADC): amplitude is entry 0 for all times.
            // BHT (FiberHit): amplitude is per leading; taken inside j1.
            Double_t au1 = hit1->GetAUp();
            Double_t ad1 = hit1->GetADown();
            Double_t a1 = hit1->DeltaE();
            for(Int_t j1=0, m1=hit1->GetEntries(); j1<m1; ++j1){
              auto tu1 = hit1->GetTUp(j1), td1 = hit1->GetTDown(j1);
              // auto ctu1 = hit1->GetCTUp(j1), ctd1 = hit1->GetCTDown(j1);
              auto mt1 = hit1->MeanTime(j1), cmt1 = hit1->CMeanTime(j1);
              auto cbtof = ct0 - cmt1;
              if(name == "BHT"){
                au1 = hit1->GetAUp(j1);
                ad1 = hit1->GetADown(j1);
                a1 = hit1->DeltaE(j1);
              }
              if(name == "BHT" && TMath::Abs(seg1 - NumOfSegBHT/2) < 2) // center seg
                HF1(Form("T0_seg%d_TimeOffset%s", seg2, b), mt2 - mt1);
              if(name == "CVC" && !gUser.IsInRange("CVC_TimeDiff", hit1->TimeDiff(j1)))
                 continue;
#if BH2PHCWINDOW
              // Skip PHC BTOF fills when BH2 entry is outside BH2_TDC;
              // keep T0_TimeOffset and CVC/FTOF above/elsewhere.
              if (name == "BHT") {
                const auto bh2_status =
                  HodoEntryWindowStatusOf(hit2, j2, "BH2_TDC");
                if (bh2_status != HodoEntryWindowStatus::kBoth) {
                  ++Bh2PhcPairStatsRef().rejected;
                  continue;
                }
                ++Bh2PhcPairStatsRef().accepted;
              }
#endif
#if UNIQUEBHT
              // Skip PHC fills for non-unique BHT segments; keep T0_TimeOffset above.
              if (name == "BHT") {
                const auto it = unique_bht_entry.find(seg1);
                if (it == unique_bht_entry.end() || it->second != j1)
                  continue;
              }
#endif
              HF2(Form("%s_seg%dU_%s_vs_DeltaE%s", n, seg1, key, b), au1, ct0-tu1);
              HF2(Form("%s_seg%dD_%s_vs_DeltaE%s", n, seg1, key, b), ad1, ct0-td1);
              HF2(Form("%s_seg%dU_C%s_vs_DeltaE%s", n, seg1, key, b), au1, cbtof);
              HF2(Form("%s_seg%dD_C%s_vs_DeltaE%s", n, seg1, key, b), ad1, cbtof);
              HF2(Form("%s_%s_vs_DeltaE%s", n, key, b), a1, ct0-mt1);
              HF2(Form("%s_C%s_vs_DeltaE%s", n, key, b), a1, cbtof);
              HF2(Form("T0_seg%dU_%s_vs_DeltaE%s", seg2, key, b), au2, cmt1-tofs-tu2);
              HF2(Form("T0_seg%dD_%s_vs_DeltaE%s", seg2, key, b), ad2, cmt1-tofs-td2);
              HF2(Form("T0_seg%dU_C%s_vs_DeltaE%s", seg2, key, b), au2, cbtof);
              HF2(Form("T0_seg%dD_C%s_vs_DeltaE%s", seg2, key, b), ad2, cbtof);
              HF2(Form("T0_%s_vs_DeltaE%s", key, b), a2, cmt1-t0);
              HF2(Form("T0_C%s_vs_DeltaE%s", key, b), a2, cbtof);
              // HF2(Form("CTime0%s", b), ct0);
              // HF2(Form("CBtof0%s", b), cbtof);
            }
          }
        }
      }
    }
  }

}

//_____________________________________________________________________________
void
EventAnalyzer::HodoCluster(const HodoAnalyzer& hodoAna,
                           beam::EBeamFlag beam_flag)
{
  if(beam_flag == beam::kUnknown) return;
  const Char_t* b = beam::BeamFlagList.at(beam_flag).Data();
  // Hodoscope
  for(Int_t ihodo=kBHT; ihodo<kNumHodo;++ihodo){
    if (HasHodoGroup(HodoGroupMask[ihodo], HodoGroup::NoCluster)) continue;
    const Char_t* name = NameHodo[ihodo];
    Int_t multi = 0;
    for(Int_t i=0, n=hodoAna.GetNClusters(name); i<n; ++i){
      const auto& cl = hodoAna.GetCluster(name, i);
      auto seg = cl->MeanSeg();
      // auto pos = cl->MeanPosition();
      HF2(Form("%s_Cl_MeanTime_vs_HitPat%s", name, b), seg, cl->MeanTime());
      HF2(Form("%s_Cl_CMeanTime_vs_HitPat%s", name, b), seg, cl->CMeanTime());
      HF2(Form("%s_Cl_TimeDiff_vs_HitPat%s", name, b), seg, cl->TimeDiff());
      if(HasHodoGroup(HodoGroupMask[ihodo], HodoGroup::Cherenkov))
        HF2(Form("%s_Cl_Npe_vs_HitPat%s", name, b), seg, cl->DeltaE());
      else
        HF2(Form("%s_Cl_DeltaE_vs_HitPat%s", name, b), seg, cl->DeltaE());
      HF1(Form("%s_Cl_HitPat%s", name, b), seg);
      HF1(Form("%s_Cl_Size%s", name, b), cl->ClusterSize());
      ++multi;
    }
    HF1(Form("%s_Cl_Multi%s", name, b), multi);
  }

  // BTOF / FTOF
  {
    auto time0 = hodoAna.Time0();
    auto btof0 = hodoAna.Btof0();
    auto ftof0 = hodoAna.Ftof0();
    HF1(Form("CTime0%s", b), time0);
    HF1(Form("CBtof0%s", b), btof0);
    HF1(Form("CFtof0%s", b), ftof0);
    const auto& cl_time0 = hodoAna.GetTime0Cluster();
    const auto& cl_btof0 = hodoAna.GetBtof0Cluster();
    const auto& cl_ftof0 = hodoAna.GetFtof0Cluster();
    if(cl_time0){
      HF2(Form("CBtof0_vs_deT0Seg%s", b), cl_time0->DeltaE(), btof0);
      HF2(Form("CFtof0_vs_deT0Seg%s", b), cl_time0->DeltaE(), ftof0);
    }
    if(cl_btof0)
      HF2(Form("CBtof0_vs_deBtof0Seg%s", b), cl_btof0->DeltaE(), btof0);
    if(cl_ftof0)
      HF2(Form("CFtof0_vs_deFtof0Seg%s", b), cl_ftof0->DeltaE(), ftof0);
  }
}

//_____________________________________________________________________________
void
EventAnalyzer::DCRawHit(const TString& dcname, const RawData& rawData,
                        beam::EBeamFlag beam_flag)
{
  static const auto& digit_info = gUConf.get_digit_info();
  if(beam_flag == beam::kUnknown) return;
  const Char_t* b = beam::BeamFlagList.at(beam_flag).Data();
  for (const auto& name_str : DCNameList.at(dcname)) {
    const auto name = name_str.Data();
    Int_t detector_id = digit_info.get_device_id(name);
    Int_t nplane = digit_info.get_n_plane(detector_id);
    for(Int_t plane=0; plane<nplane; ++plane){
      Int_t wire1,wire2;
      if(plane%2 == 0){
	wire1 = -99;
	wire2 = -99;
      }
      const auto& cont = rawData.GetDCRawHC(detector_id, plane);
      // hist::H1(Form("%s_Mul_plane%d",name,plane),nh,mulbins);
      Int_t multi = 0;
      Int_t cmulti = 0;
      for(Int_t i=0, n=cont.size(); i<n; ++i){
        auto hit = cont[i];
        if(!hit) continue;
        auto wire = hit->WireId();
	if(plane%2==0)wire1 = wire;
	else {wire2 = wire;}
        Bool_t is_good = false;
        for(Int_t j=0, m=hit->GetTdcSize(); j<m; ++j){
          if(m != hit->GetTrailingSize()) break;
          auto l = hit->GetTdc(j);
          auto t = hit->GetTrailing(j);
          auto tot = l - t;
          if(gUser.IsInRange(Form("%s_TOT", name), tot) &&
             gUser.IsInRange(Form("%s_TDC", name), l))
            is_good = true;
          for(const auto& totcut: std::vector<TString>{"", "C"}){
            if(totcut == "C" && !gUser.IsInRange(Form("%s_TOT", name), tot))
              continue;
            auto c = totcut.Data();
            HF1(Form("%s_%sTDC_plane%d%s", name, c, plane, b), l);
            HF1(Form("%s_%sTrailing_plane%d%s", name, c, plane, b), t);
            HF1(Form("%s_%sTOT_plane%d%s", name, c, plane, b), tot);
            HF2(Form("%s_%sTOT_vs_TDC_plane%d%s", name, c, plane, b), l, tot);
            HF2(Form("%s_%sTDC_vs_HitPat_plane%d%s", name, c, plane, b), wire, l);
            HF2(Form("%s_%sTrailing_vs_HitPat_plane%d%s", name, c, plane, b), wire, t);
            HF2(Form("%s_%sTOT_vs_HitPat_plane%d%s", name, c, plane, b), wire, tot);
            if(j == 0){
              HF1(Form("%s_%sTDC1st_plane%d%s", name, c, plane, b), l);
              HF1(Form("%s_%sTrailing1st_plane%d%s", name, c, plane, b), t);
              HF1(Form("%s_%sTOT1st_plane%d%s", name, c, plane, b), tot);
              HF2(Form("%s_%sTDC1st_vs_HitPat_plane%d%s", name, c, plane, b), wire, l);
              HF2(Form("%s_%sTrailing1st_vs_HitPat_plane%d%s", name, c, plane, b), wire, t);
              HF2(Form("%s_%sTOT1st_vs_HitPat_plane%d%s", name, c, plane, b), wire, tot);
            }
          }
        }
        if(hit->GetTdcSize() > 0){
          HF1(Form("%s_HitPat_plane%d%s", name, plane, b), wire);
          ++multi;
        }
        if(is_good){
          HF1(Form("%s_CHitPat_plane%d%s", name, plane, b), wire);
          ++cmulti;
        }
	if(plane % 2 == 1 && wire1 != -99 && wire2 != -99){
	  HF2(Form("%s_Raw_HitPat_Pairplane%d%d%s",name,plane-1,plane,b), wire1, wire2);
	}
      }
      HF1(Form("%s_Multi_plane%d%s", name, plane, b), multi);
      HF1(Form("%s_CMulti_plane%d%s", name, plane, b), cmulti);
    }
  }
}

//_____________________________________________________________________________
void
EventAnalyzer::DCHit(const TString& dcname, const DCAnalyzer& dcAna,
                     beam::EBeamFlag beam_flag)
{
  static const auto& digit_info = gUConf.get_digit_info();
  if(beam_flag == beam::kUnknown) return;
  const Char_t* b = beam::BeamFlagList.at(beam_flag).Data();
  // DC
  for (const auto& name_str : DCNameList.at(dcname)) {
    const auto name = name_str.Data();
    auto detector_id = digit_info.get_device_id(name);
    Int_t nplane = digit_info.get_n_plane(detector_id);
    for(Int_t plane=0; plane<nplane; ++plane){
      Int_t plane_idx = plane;
      if (detector_id == DetIdBLC1b || detector_id == DetIdBLC2b) plane_idx = plane + nplane; 
      auto hc1 = dcname == "BcIn" ?
                 dcAna.GetBcInHC(plane_idx) : dcAna.GetBcOutHC(plane_idx);
      Int_t multi = 0;
      if(plane%2 == 0) { //pair plane hit pattern start
        Int_t wire1, wire2;
        for(const auto &hit1: hc1){
          wire1 = hit1->GetWire();
          auto hc2 = dcname == "BcIn" ?
                     dcAna.GetBcInHC(plane_idx+1) : dcAna.GetBcOutHC(plane_idx+1);
          for(const auto &hit2: hc2){
            wire2 = hit2->GetWire();
            HF2(Form("%s_Hit_HitPat_Pairplane%d%d%s", name, plane, plane+1, b), wire1, wire2);
            HF1(Form("%s_Hit_HitPat_PP_Sub%d%d%s", name, plane, plane+1, b), wire1 - wire2);
          }
        }
      } //pair plane hit pattern end

      for(const auto& hit: hc1){
        auto wire = hit->GetWire();	
        Bool_t is_good = false;
        for(Int_t j=0, m=hit->GetDriftTimeSize(); j<m; ++j){
          if(!hit->IsGood(j)) continue;
          auto dt  = hit->GetDriftTime(j);
          auto dl  = hit->GetDriftLength(j);
          auto tot = hit->GetTot(j);
          HF1(Form("%s_Hit_DriftTime_plane%d%s", name, plane, b), dt);
          HF1(Form("%s_Hit_DriftLength_plane%d%s", name, plane, b), dl);
          HF2(Form("%s_Hit_TOT_vs_DriftTime_plane%d%s", name, plane, b), dt, tot);
          HF2(Form("%s_Hit_DriftTime_vs_HitPat_plane%d%s", name, plane, b), wire, dt);
          HF2(Form("%s_Hit_DriftLength_vs_HitPat_plane%d%s", name, plane, b), wire, dl);
          is_good = true;
        }
        if(is_good){
          HF1(Form("%s_Hit_HitPat_plane%d%s", name, plane, b), wire);
          ++multi;
        }
      }
      HF1(Form("%s_Hit_Multi_plane%d%s", name, plane, b), multi);
    }
  }
}

//_____________________________________________________________________________
void
EventAnalyzer::BcInTracking(DCAnalyzer& dcAna, beam::EBeamFlag beam_flag)
{
  // static const auto& digit_info = gUConf.get_digit_info();
  if(beam_flag == beam::kUnknown) return;
  const Char_t* b = beam::BeamFlagList.at(beam_flag).Data();
  for (const auto& track : dcAna.GetBcInTrackContainer()) {
    Int_t nh = track->GetNHit();
    Double_t chisqr = track->GetChiSquare();
    Double_t x0 = track->GetX0();
    Double_t y0 = track->GetY0();
    Double_t u0 = track->GetU0();
    Double_t v0 = track->GetV0();
    // Double_t theta = track->GetTheta();
    HF1(Form("BcInTrack_NHit%s", b), nh);
    HF1(Form("BcInTrack_ChiSquare%s", b), chisqr);
    HF1(Form("BcInTrack_X0%s", b), x0);
    HF1(Form("BcInTrack_Y0%s", b), y0);
    HF1(Form("BcInTrack_U0%s", b), u0);
    HF1(Form("BcInTrack_V0%s", b), v0);

    for (const auto& lthit : track->GetHitArray()) {
      const auto hit  = lthit->GetHit();
      const auto name = hit->GetRawHit()->DetectorName().Data();
      auto plane      = hit->PlaneId();
      auto wire       = lthit->GetWire();
      auto dt         = lthit->DriftTime();
      auto dl         = lthit->DriftLength();
      HF1(Form("%s_Track_DriftTime_plane%d%s", name, plane, b), dt);
      HF1(Form("%s_Track_DriftLength_plane%d%s", name, plane, b), dl);
      HF2(Form("%s_Track_DriftTime_vs_HitPat_plane%d%s", name, plane, b), wire, dt);
      HF2(Form("%s_Track_DriftLength_vs_HitPat_plane%d%s", name, plane, b), wire, dl);
      HF1(Form("%s_Track_HitPat_plane%d%s", name, plane, b), wire);
      auto res  = lthit->GetResidual();
      auto wp   = lthit->GetWirePosition();
      auto pos  = lthit->GetLocalHitPos();
      auto sign = (pos - wp > 0.) ? 1 : -1;
      HF1(Form("%s_Track_Residual_plane%d%s", name, plane, b), res);
      HF2(Form("%s_Track_Residual_vs_DriftLength_plane%d%s", name, plane, b), sign*dl, res);
    }
  }
}

//_____________________________________________________________________________
void
EventAnalyzer::BcInPullExclusive(DCAnalyzer& dcAna, beam::EBeamFlag beam_flag)
{
  if(beam_flag == beam::kUnknown) return;
  const Char_t* b = beam::BeamFlagList.at(beam_flag).Data();
  for(const auto& track : dcAna.GetBcInTrackContainer()){
    const Int_t nh = track->GetNHit();
    for(Int_t ih = 0; ih < nh; ++ih){
      const auto* lthit = track->GetHit(ih);
      if(!lthit) continue;
      const Double_t pull = DCExclusivePull::Pull(*track, ih);
      if(!TMath::Finite(pull)) continue;
      const auto* hit = lthit->GetHit();
      if(!hit || !hit->GetRawHit()) continue;
      const auto name = hit->GetRawHit()->DetectorName().Data();
      const auto plane = hit->PlaneId();
      HF1(Form("%s_Track_Pull_plane%d%s", name, plane, b), pull);
    }
  }
}

//_____________________________________________________________________________
void
EventAnalyzer::BcOutTracking(DCAnalyzer& dcAna, beam::EBeamFlag beam_flag)
{
  // static const auto& digit_info = gUConf.get_digit_info();
  if(beam_flag == beam::kUnknown) return;
  const Char_t* b = beam::BeamFlagList.at(beam_flag).Data();
  for (const auto& track : dcAna.GetBcOutTrackContainer()) {
    Int_t nh = track->GetNHit();
    Double_t chisqr = track->GetChiSquare();
    Double_t x0 = track->GetX0();
    Double_t y0 = track->GetY0();
    Double_t u0 = track->GetU0();
    Double_t v0 = track->GetV0();
    // Double_t theta = track->GetTheta();
    HF1(Form("BcOutTrack_NHit%s", b), nh);
    HF1(Form("BcOutTrack_ChiSquare%s", b), chisqr);
    HF1(Form("BcOutTrack_X0%s", b), x0);
    HF1(Form("BcOutTrack_Y0%s", b), y0);
    HF1(Form("BcOutTrack_U0%s", b), u0);
    HF1(Form("BcOutTrack_V0%s", b), v0);

    for (const auto& lthit : track->GetHitArray()) {
      const auto hit  = lthit->GetHit();
      const auto name = hit->GetRawHit()->DetectorName().Data();
      auto plane      = hit->PlaneId();
      auto wire       = lthit->GetWire();
      auto dt         = lthit->DriftTime();
      auto dl         = lthit->DriftLength();
      HF1(Form("%s_Track_DriftTime_plane%d%s", name, plane, b), dt);
      HF1(Form("%s_Track_DriftLength_plane%d%s", name, plane, b), dl);
      HF2(Form("%s_Track_DriftTime_vs_HitPat_plane%d%s", name, plane, b), wire, dt);
      HF2(Form("%s_Track_DriftLength_vs_HitPat_plane%d%s", name, plane, b), wire, dl);
      HF1(Form("%s_Track_HitPat_plane%d%s", name, plane, b), wire);
      auto res  = lthit->GetResidual();
      auto wp   = lthit->GetWirePosition();
      auto pos  = lthit->GetLocalHitPos();
      auto sign = (pos - wp > 0.) ? 1 : -1;
      HF1(Form("%s_Track_Residual_plane%d%s", name, plane, b), res);
      HF2(Form("%s_Track_Residual_vs_DriftLength_plane%d%s", name, plane, b), sign*dl, res);
    }
  }
}

//_____________________________________________________________________________
void
EventAnalyzer::BcOutPullExclusive(DCAnalyzer& dcAna, beam::EBeamFlag beam_flag)
{
  if(beam_flag == beam::kUnknown) return;
  const Char_t* b = beam::BeamFlagList.at(beam_flag).Data();
  for(const auto& track : dcAna.GetBcOutTrackContainer()){
    const Int_t nh = track->GetNHit();
    for(Int_t ih = 0; ih < nh; ++ih){
      const auto* lthit = track->GetHit(ih);
      if(!lthit) continue;
      const Double_t pull = DCExclusivePull::Pull(*track, ih);
      if(!TMath::Finite(pull)) continue;
      const auto* hit = lthit->GetHit();
      if(!hit || !hit->GetRawHit()) continue;
      const auto name = hit->GetRawHit()->DetectorName().Data();
      const auto plane = hit->PlaneId();
      HF1(Form("%s_Track_Pull_plane%d%s", name, plane, b), pull);
    }
  }
}

//_____________________________________________________________________________
void
EventAnalyzer::TriggerFlag(const RawData& rawData)
{
  static const Char_t* name = "TriggerFlag";
  for(const auto& hit: rawData.GetHodoRawHC(name)){
    auto seg = hit->SegmentId();
    if(seg > NumOfSegTrigFlag)
      continue;
    Bool_t is_hit = false;
    for(const auto& tdc: hit->GetArrayTdcUp()){
      HF1(Form("%s_TDC_seg%d", name, seg), tdc);
      is_hit = true;
    }
    if(is_hit){
      HF1(Form("%s_HitPat", name), seg);
    }
  }
}

//_____________________________________________________________________________
void
EventAnalyzer::DAQ(const RawData& rawData)
{
  static const auto k_data_size = hddaq::unpacker::DAQNode::k_data_size;
  Int_t vme_index = 0;
  Int_t hul_index = 0;
  Int_t vea0c_index = 0;
  for(auto&& c : gUnpacker.get_root()->get_child_list()){
    if (!c.second) continue;
    TString name = c.second->get_name();
    auto node_id = c.second->get_id();
    auto data_size = gUnpacker.get_node_header(node_id, k_data_size);
    if(name.Contains("vme")){
      root::HF2("FE_VME_DataSize", vme_index++, data_size);
    }
    if(name.Contains("hul")){
      root::HF2("FE_HUL_DataSize", hul_index++, data_size);
    }
    if(name.Contains("veasiroc")){
      root::HF2("FE_VEASIROC_DataSize", vea0c_index++, data_size);
    }
  }
  auto node_id = gUnpacker.get_fe_id("k18breb");
  auto data_size = gUnpacker.get_node_header(node_id, k_data_size);
  HF1("EB_DataSize", data_size);
}

//_____________________________________________________________________________
void
EventAnalyzer::D5WireResiduals(D5Track& d5tr, Double_t z_out, beam::EBeamFlag beam_flag,
                               Bool_t exclusive)
{
  const auto* blc1 = d5tr.GetTrkBlc1();
  const auto* blc2 = d5tr.GetTrkBlc2();
  if (!blc1 || !blc2) return;

  // fill the all-beam set and, for pi / K, the set of that beam particle
  std::vector<TString> sets = { beam::BeamFlagList.at(beam::kAll) };
  if (beam_flag != beam::kAll && beam_flag != beam::kUnknown)
    sets.push_back(beam::BeamFlagList.at(beam_flag));
  auto fill1 = [&sets](const TString& name, Double_t x) {
    for (const auto& b : sets) HF1(name + b, x);
  };
  auto fill2 = [&sets](const TString& name, Double_t x, Double_t y) {
    for (const auto& b : sets) HF2(name + b, x, y);
  };

  // LocalFit: same as BcIn/BcOutTracking (GetResidual)
  for (const auto* track : {blc1, blc2}) {
    for (const auto& lthit : track->GetHitArray()) {
      const auto* dchit = lthit->GetHit();
      if (!dchit || !dchit->GetRawHit()) continue;
      const char* det = dchit->GetRawHit()->DetectorName().Data();
      const Int_t plane = dchit->PlaneId();
      const Double_t resi = lthit->GetResidual();
      fill1(Form("D5WireResi_%s_LocalFit_plane%d", det, plane), resi);
      fill2(Form("D5WireResi_%s_LocalFit_vs_plane", det), plane, resi);
    }
  }

  // D5Fit: same residual as D5Track::CalcChi2 / DoFit
  //   scal = x_pred*cos(tilt) + y_pred*sin(tilt)
  //   resi = LocalHitPos - scal
  const Double_t fx0 = d5tr.GetFitX0();
  const Double_t fu0 = d5tr.GetFitU0();
  const Double_t fy0 = d5tr.GetFitY0();
  const Double_t fv0 = d5tr.GetFitV0();
  const Double_t mx = d5tr.GetMtxoutX();
  const Double_t mu = d5tr.GetMtxoutU();
  const Double_t my = d5tr.GetMtxoutY();
  const Double_t mv = d5tr.GetMtxoutV();
  for (const Bool_t is_blc2 : {false, true}) {
    const auto* track = is_blc2 ? blc2 : blc1;
    const Int_t nhit = track->GetNHit();
    for (Int_t ih = 0; ih < nhit; ++ih) {
      const auto* lthit = track->GetHit(ih);
      const auto* dchit = lthit ? lthit->GetHit() : nullptr;
      if (!dchit || !dchit->GetRawHit()) continue;
      const char* det = dchit->GetRawHit()->DetectorName().Data();
      const Int_t plane = dchit->PlaneId();
      const Double_t z = lthit->GetZ();
      const Double_t dz = is_blc2 ? z - z_out : z;
      const Double_t x_pred = is_blc2 ? mx + mu * dz : fx0 + fu0 * dz;
      const Double_t y_pred = is_blc2 ? my + mv * dz : fy0 + fv0 * dz;
      const Double_t a = lthit->GetTiltAngle() * TMath::DegToRad();
      const Double_t scal =
        x_pred * TMath::Cos(a) + y_pred * TMath::Sin(a);
      const Double_t resi = lthit->GetLocalHitPos() - scal;
      const Double_t s_para = scal;
      const Double_t s_perp =
        -x_pred * TMath::Sin(a) + y_pred * TMath::Cos(a);
      fill1(Form("D5WireResi_%s_D5Fit_plane%d", det, plane), resi);
      fill2(Form("D5WireResi_%s_D5Fit_vs_plane", det), plane, resi);
      fill2(Form("D5WireResi_%s_D5Fit_plane%d_vs_sperp", det, plane), s_perp, resi);
      fill2(Form("D5WireResi_%s_D5Fit_plane%d_vs_spara", det, plane), s_para, resi);

      // exclusive: refit without this hit
      if (!exclusive) continue;
      Double_t excl = 0.0, pull = 0.0;
      if (!d5tr.CalcExclusiveResidual(is_blc2, ih, excl, pull)) {
        HF1("D5WireResi_ExclStatus", 1);
        continue;
      }
      HF1("D5WireResi_ExclStatus", 0);
      fill1(Form("D5WireResi_%s_D5Excl_plane%d", det, plane), excl);
      fill2(Form("D5WireResi_%s_D5Excl_vs_plane", det), plane, excl);
      fill1(Form("D5WireResi_%s_D5Pull_plane%d", det, plane), pull);
      fill2(Form("D5WireResi_%s_D5Pull_vs_plane", det), plane, pull);
    }
  }
}

//_____________________________________________________________________________
void
EventAnalyzer::D5Tracking(const D5Track& d5tr, beam::EBeamFlag /*beam_flag*/)
{
  const Char_t* b = beam::BeamFlagList.at(beam::kAll).Data();
  HF1(Form("D5Track_Delta%s", b), d5tr.GetDelta());
  HF1(Form("D5Track_Momentum%s", b), d5tr.GetMomentum());
  HF1(Form("D5Track_D5Chi2%s", b), d5tr.GetD5Chi2());
  HF1(Form("D5Track_D5Chi2NDF%s", b), d5tr.GetD5Chi2Ndf());
  HF1(Form("D5Track_ResidualX%s", b), d5tr.GetResidualX());
  HF1(Form("D5Track_ResidualY%s", b), d5tr.GetResidualY());
  HF2(Form("D5Track_ResidualXY%s", b), d5tr.GetResidualX(), d5tr.GetResidualY());
  HF1(Form("D5Track_MtxoutX%s", b), d5tr.GetMtxoutX());
  HF1(Form("D5Track_MtxoutY%s", b), d5tr.GetMtxoutY());
  HF1(Form("D5Track_FitX0%s", b), d5tr.GetFitX0());
  HF1(Form("D5Track_FitY0%s", b), d5tr.GetFitY0());
  const auto* blc1 = d5tr.GetTrkBlc1();
  if (blc1) {
    HF2(Form("D5Track_FitY0VsBLC1y%s", b), blc1->GetY0(), d5tr.GetFitY0());
    HF2(Form("D5Track_FitX0VsBLC1x%s", b), blc1->GetX0(), d5tr.GetFitX0());
  }
}
