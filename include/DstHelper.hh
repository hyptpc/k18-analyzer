// -*- C++ -*-

#ifndef DST_HELPER_HH
#define DST_HELPER_HH

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <type_traits>
#include <vector>

#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include "DCAnalyzer.hh"
#include "UserParamMan.hh"

#include <filesystem_util.hh>
#include <spdlog/spdlog.h>

// if event number mismatch is found, exit process.
#define CheckEventNumberMismatch 1

//______________________________________________________________________________
namespace dst
{
// implemented in each dst
extern std::vector<TString> ArgName;
extern std::vector<TString> TreeName;
extern std::vector<TFile*>  TFileCont;
extern std::vector<TTree*>  TTreeCont;
extern std::vector<TTreeReader*> TTreeReaderCont;
Bool_t InitializeEvent();
Bool_t DstOpen(std::vector<std::string> arg);
Bool_t DstRead();
Bool_t DstRead(Long64_t ievent);
Bool_t DstRead(Long64_t ievent, DCAnalyzer *DCAna);
// Int_t overloads kept so that older Dst*.cc copies (defining DstRead(Int_t)) still compile.
Bool_t DstRead(Int_t ievent);
Bool_t DstRead(Int_t ievent, DCAnalyzer *DCAna);
Bool_t DstClose();

//______________________________________________________________________________
inline Bool_t
CheckArg(const std::vector<std::string>& arg)
{
  const Int_t n = arg.size();
  Bool_t status = (n == ArgName.size() && n == TreeName.size());

  if(!status){
    std::string usage = "Usage : " + std::string(hddaq::basename(arg[0]));
    for(Int_t i=1; i<ArgName.size(); ++i){
      usage += " " + std::string(ArgName[i]);
    }
    spdlog::info(usage);
    spdlog::error("Argument count mismatch: provided = {}, expected = {} (ArgName.size() = {}, TreeName.size() = {})",
                  n, ArgName.size(), ArgName.size(), TreeName.size());
    return false;
  }

  for(Int_t i=0; i<n; ++i){
    spdlog::info("key = {:<18} arg[{}] = {}", ArgName[i].Data(), i, arg[i]);
  }

  TFileCont.resize(n); TTreeCont.resize(n); TTreeReaderCont.resize(n);
  return (ArgName.size()==TreeName.size());
}

//______________________________________________________________________________
inline Bool_t
OpenFile(TFile*& file, const TString& name)
{
  file = new TFile(name);
  if(!file || file->IsZombie()){
    spdlog::error("failed to open TFile : {}", name.Data());
    return false;
  }
  return true;
}

//______________________________________________________________________________
inline Bool_t
OpenTree(TFile* file, TTree*& tree, const TString& name)
{
  if(!file || !file->IsOpen()) return false;
  tree = (TTree*)file->Get(name);
  if(!tree){
    spdlog::error("failed to open TTree : {}", name.Data());
    return false;
  }
  return true;
}

//______________________________________________________________________________
inline Bool_t
CheckEntries(const std::vector<TTree*>& TTreeCont)
{
  const Int_t n = TTreeCont.size();
  Bool_t status = true;
  std::vector<Long64_t> entries(n, -1);
  for(Int_t i=0; i<n; ++i){
    if(!TTreeCont[i]) continue;
    entries[i] = TTreeCont[i]->GetEntries();
    if(i>0 && entries[i]!=entries[i-1] && entries[i-1]!=-1){
      status = false;
    }
  }
  if(!status){
#if CheckEventNumberMismatch
    spdlog::error("Entries Mismatch");
#else
    spdlog::warn("Entries Mismatch");
#endif
    for(Int_t i=0; i<n; ++i){
      if(!TTreeCont[i]) continue;
#if CheckEventNumberMismatch
      spdlog::error("   {:8} {}", TTreeCont[i]->GetName(), entries[i]);
#else
      spdlog::warn("   {:8} {}", TTreeCont[i]->GetName(), entries[i]);
#endif
    }
  }
#if CheckEventNumberMismatch
  return status;
#else
  return true;
#endif
}

//______________________________________________________________________________
inline Long64_t
GetEntries(const std::vector<TTree*>& TTreeCont)
{
  std::vector<Long64_t> nevent;
  for (Int_t i = 0, n = TTreeCont.size(); i < n; ++i) {
    if (TTreeCont[i]) {
#if CheckEventNumberMismatch
      return TTreeCont[i]->GetEntries();
#else
      nevent.push_back(TTreeCont[i]->GetEntries());
#endif
    }
  }
#if CheckEventNumberMismatch
  return 0;
#else
  return *std::min_element(nevent.begin(), nevent.end());
#endif
}

//______________________________________________________________________________
// GetEntry I/O failure. Cleared at each GetEntry().
inline Bool_t&
LastGetEntryFailedFlag()
{
  static Bool_t failed = false;
  return failed;
}

inline Bool_t
LastGetEntryFailed()
{
  return LastGetEntryFailedFlag();
}

//______________________________________________________________________________
// Run/event sync failure. Cleared by ResetRunNumberCheck().
inline Bool_t&
LastSyncFailedFlag()
{
  static Bool_t failed = false;
  return failed;
}

inline Bool_t
LastSyncFailed()
{
  return LastSyncFailedFlag();
}

inline Bool_t&
RunNumberCheckedFlag()
{
  static Bool_t checked = false;
  return checked;
}

inline void
ResetRunNumberCheck()
{
  RunNumberCheckedFlag() = false;
  LastSyncFailedFlag() = false;
}

// Once per job: all runnums must match (size>=2).
inline Bool_t
EnsureRunNumbersMatch(const std::vector<UInt_t>& runnums,
                      Long64_t ievent = -1,
                      const std::vector<TString>& tree_names = {})
{
  if (RunNumberCheckedFlag())
    return true;
  if (runnums.size() < 2)
    return true;

  const UInt_t ref_run = runnums[0];
  for (size_t i = 1; i < runnums.size(); ++i) {
    if (runnums[i] != ref_run) {
      std::string msg = "Run number mismatch";
      if (ievent >= 0)
        msg += " at entry " + std::to_string(ievent) + ":";
      else
        msg += ":";
      if (!tree_names.empty() && tree_names.size() == runnums.size()) {
        for (size_t j = 0; j < runnums.size(); ++j) {
          msg += " " + std::string(tree_names[j].Data()) + ".run="
            + std::to_string(runnums[j]);
        }
      } else {
        for (size_t j = 0; j < runnums.size(); ++j) {
          msg += " [" + std::to_string(j) + "].run=" + std::to_string(runnums[j]);
        }
      }
      spdlog::error(msg);
      LastSyncFailedFlag() = true;
      return false;
    }
  }
  RunNumberCheckedFlag() = true;
  return true;
}

//______________________________________________________________________________
inline Bool_t
GetEntry(Long64_t ievent)
{
  LastGetEntryFailedFlag() = false;
  for (Int_t i = 0, n = TTreeCont.size(); i < n; ++i) {
    if (!TTreeCont[i])
      continue;
    const Long64_t nent = TTreeCont[i]->GetEntries();
    if (ievent < 0 || ievent >= nent) {
      spdlog::error("GetEntry: entry {} out of range (entries={}) tree={}",
                    ievent, nent, TTreeCont[i]->GetName());
      LastGetEntryFailedFlag() = true;
      return false;
    }
    const Int_t nbytes = TTreeCont[i]->GetEntry(ievent);
    if (TTreeReaderCont[i]) {
      const auto status = TTreeReaderCont[i]->SetEntry(ievent);
      if (status != TTreeReader::kEntryValid) {
        spdlog::error("GetEntry: TTreeReader::SetEntry({}) status={} tree={}",
                      ievent, static_cast<int>(status), TTreeCont[i]->GetName());
        LastGetEntryFailedFlag() = true;
        return false;
      }
    } else if (nbytes <= 0) {
      spdlog::error("GetEntry: TTree::GetEntry({}) returned {} tree={}",
                    ievent, nbytes, TTreeCont[i]->GetName());
      LastGetEntryFailedFlag() = true;
      return false;
    }
  }
  return true;
}

//______________________________________________________________________________
// Require matching event numbers across inputs (size>=2).
inline Bool_t
CheckEventNumbers(const std::vector<UInt_t>& evnums,
                  Long64_t ievent = -1,
                  const std::vector<TString>& tree_names = {})
{
  if(evnums.size() < 2) return true;
  
  const UInt_t ref_evnum = evnums[0];
  for(size_t i = 1; i < evnums.size(); ++i){
    if(evnums[i] != ref_evnum){
      if(ievent >= 0){
        std::string msg = "Event number mismatch";
        if(!tree_names.empty() && tree_names.size() == evnums.size()){
          msg += " at entry " + std::to_string(ievent) + ":";
          for(size_t j = 0; j < evnums.size(); ++j){
            msg += " " + std::string(tree_names[j].Data()) + "=" + std::to_string(evnums[j]);
          }
        } else {
          msg += " at entry " + std::to_string(ievent) + ":";
          for(size_t j = 0; j < evnums.size(); ++j){
            msg += " [" + std::to_string(j) + "]=" + std::to_string(evnums[j]);
          }
        }
        spdlog::warn(msg);
      }
      return false;
    }
  }
  return true;
}

//______________________________________________________________________________
template <class... Vecs>
inline void clear_all(Vecs&... vecs) {
  (vecs.clear(), ...);
}

//______________________________________________________________________________
template <class SizeT, class... Vecs>
inline void resize_all(SizeT n, Vecs&... vecs) {
  (vecs.resize(n), ...);
}

//______________________________________________________________________________
inline Bool_t
SetupReader(Int_t index, const std::string& label)
{
  if (!TFileCont[index] || TFileCont[index]->IsZombie()) {
    spdlog::error("Failed to open TFileCont[{}] (Null or Zombie).", label);
    return false;
  }
  TTreeReaderCont[index] = new TTreeReader(TreeName[index], TFileCont[index]);
  return true;
}

//______________________________________________________________________________
// SetBranch tracks allocations so ReleaseAllBranches can free them without each
// Dst listing input pointers. Call ReleaseTreeReaders before deleting TFiles.
struct BranchReleaseSlot
{
  void* address; // T** of the caller's TTreeReaderValue*<T>
  void (*release)(void* address);
};

inline std::vector<BranchReleaseSlot>&
BranchReleaseSlots()
{
  static std::vector<BranchReleaseSlot> slots;
  return slots;
}

//______________________________________________________________________________
template <class T>
inline void SetBranch(TTreeReader* reader, const Char_t* name, T*& ptr)
{
  using ValueType = typename std::decay<decltype(**ptr)>::type;
  ptr = new TTreeReaderValue<ValueType>(*reader, name);
  BranchReleaseSlots().push_back({
    &ptr,
    [](void* address) {
      auto** p = static_cast<T**>(address);
      delete *p;
      *p = nullptr;
    }
  });
}

//______________________________________________________________________________
inline void
ReleaseAllBranches()
{
  auto& slots = BranchReleaseSlots();
  for (auto it = slots.rbegin(); it != slots.rend(); ++it) {
    if (it->address && it->release)
      it->release(it->address);
  }
  slots.clear();
}

//______________________________________________________________________________
inline void
ReleaseTreeReaders()
{
  ReleaseAllBranches();
  for (auto*& reader : TTreeReaderCont) {
    delete reader;
    reader = nullptr;
  }
}

// USER param: "Key" (presence only) or "Key-N" (at least N values in USER file).
inline void
ParseUserParam(const TString& param, TString& key, Int_t& min_size)
{
  key = param;
  min_size = 0;
  const Ssiz_t pos = param.Last('-');
  if (pos <= 0 || pos >= param.Length() - 1)
    return;

  const TString suffix = param(pos + 1, param.Length() - pos - 1);
  if (suffix.IsNull())
    return;

  for (Ssiz_t i = 0; i < suffix.Length(); ++i) {
    const Char_t c = suffix[i];
    if (c < '0' || c > '9')
      return;
  }

  min_size = suffix.Atoi();
  if (min_size <= 0)
    return;

  key = param(0, pos);
}

//______________________________________________________________________________
inline Bool_t
ValidateUserParams(const UserParamMan& user,
                   const std::vector<TString>& params)
{
  Bool_t status = true;

  for (const auto& param : params) {
    TString key;
    Int_t min_size = 0;
    ParseUserParam(param, key, min_size);

    if (!user.Has(key)) {
      if (param == key) {
        spdlog::error("missing USER key: {}", key.Data());
      } else {
        spdlog::error("missing USER key: {} (param: {})",
                      key.Data(), param.Data());
      }
      status = false;
      continue;
    }
    if (min_size > 0 && user.GetSize(key) < min_size) {
      if (param == key) {
        spdlog::error("USER key {} needs at least {} values (got {})",
                      key.Data(), min_size, user.GetSize(key));
      } else {
        spdlog::error("USER key {} needs at least {} values (got {}) (param: {})",
                      key.Data(), min_size, user.GetSize(key), param.Data());
      }
      status = false;
    }
  }

  return status;
}

} // namespace dst

#endif
