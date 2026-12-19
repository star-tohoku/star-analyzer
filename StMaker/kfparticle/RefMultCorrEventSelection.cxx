#include "RefMultCorrEventSelection.h"

#include "CentralityHelper.h"
#include "ConfigManager.h"
#include "HistManager.h"
#include "KfEventSelection.h"
#include "cuts/CentralityCutConfig.h"
#include "cuts/KfParticleCutConfig.h"

#include "StPicoEvent/StPicoDst.h"
#include "StPicoEvent/StPicoEvent.h"

#include "TH1.h"
#include "TString.h"
#include "TVector3.h"

#include <iostream>
#include <sstream>

namespace {
const Int_t kNCounts = 7;
const char* const kCountLabels[kNCounts] = {"read events", "bad run", "event cuts", "pileup",
                                            "invalid centrality", "cent bin rejected", "accepted"};

class RefMultCorrEventSelection : public FemtoEventSelector {
public:
  RefMultCorrEventSelection() : mHist(0), mCentrality(0), mFxtMult(false) {
    for (Int_t i = 0; i < kNCounts; ++i) mCounts[i] = 0;
  }
  virtual ~RefMultCorrEventSelection() { delete mCentrality; }

  virtual const char* Name() const { return "refmultcorr_femto"; }

  virtual Bool_t Init(const char* mainConfigPath, HistManager* hist) {
    mHist = hist;
    const KfParticleCutConfig& k = ConfigManager::GetInstance().GetKfParticleCuts();
    if (k.officialEventSelection || k.refMultCorrEventPolicy.empty()) {
      std::cerr << "ERROR: RefMultCorrEventSelection requires officialEventSelection: false and refMultCorrEventPolicy "
                   "(lambda_imp5_compat or mode_vertex) in the kf YAML" << std::endl;
      return kFALSE;
    }
    const CentralityCutConfig& centrality = ConfigManager::GetInstance().GetCentralityCuts();
    if (!centrality.enabled) {
      std::cerr << "ERROR: RefMultCorrEventSelection requires an enabled centrality YAML (cent9 is needed)" << std::endl;
      return kFALSE;
    }
    TString mode(centrality.mode.c_str());
    mode.ToLower();
    mFxtMult = mode == "fxtmult";
    std::ostringstream errors;
    if (!mEventSelection.Load(mainConfigPath, ConfigManager::GetInstance().GetEventCuts(), centrality.mode,
                              centrality.enabled, errors, k.refMultCorrEventPolicy == "lambda_imp5_compat")) {
      std::cerr << "ERROR: RefMultCorrEventSelection event YAML: " << errors.str() << std::endl;
      return kFALSE;
    }
    mEventSelection.Dump(std::cout);
    mCentrality = new CentralityHelper();
    if (!mCentrality->Init(centrality)) {
      std::cerr << "ERROR: RefMultCorrEventSelection: CentralityHelper init failed" << std::endl;
      return kFALSE;
    }
    if (mHist) {
      TH1* h = mHist->Get("hRefMultCorrEventSelection");
      if (h && h->GetNbinsX() == kNCounts)
        for (Int_t i = 0; i < kNCounts; ++i) h->GetXaxis()->SetBinLabel(i + 1, kCountLabels[i]);
    }
    std::cout << "[RefMultCorrEventSelection] policy " << k.refMultCorrEventPolicy << ", centrality mode "
              << centrality.mode << std::endl;
    return kTRUE;
  }

  virtual Bool_t Accept(StPicoDst* picoDst, Int_t& cent9) {
    cent9 = -1;
    StPicoEvent* event = picoDst ? picoDst->event() : 0;
    if (!event || !mCentrality) return kFALSE;
    ++mCounts[0];
    CentralityRejectReason reason = kCentralityOk;
    if (!mCentrality->CheckBadRun(event->runId(), reason)) { ++mCounts[1]; return kFALSE; }
    if (mEventSelection.Check(*event, picoDst->numberOfTracks()) != KfEventSelection::kAccepted) {
      ++mCounts[2];
      return kFALSE;
    }
    const TVector3 pv = event->primaryVertex();
    const Int_t rawMult = mFxtMult ? event->fxtMult() : event->refMult();
    if (!mCentrality->CheckPileup(rawMult, event->nBTOFMatch(), pv.Z(), reason)) { ++mCounts[3]; return kFALSE; }
    Int_t c9 = -1, c16 = -1;
    Double_t refMultCorr = -1., weight = 1.;
    if (!mCentrality->ComputeBins(event, rawMult, pv.Z(), c9, c16, refMultCorr, weight, reason)) {
      ++mCounts[4];
      return kFALSE;
    }
    if (!mCentrality->AcceptCentBin(c9, refMultCorr, reason) || c9 < 0 || c9 > 8) { ++mCounts[5]; return kFALSE; }
    ++mCounts[6];
    cent9 = c9;
    return kTRUE;
  }

  virtual void Finish() {
    if (mHist) {
      TH1* h = mHist->Get("hRefMultCorrEventSelection");
      if (h) for (Int_t i = 0; i < kNCounts && i < h->GetNbinsX(); ++i) h->SetBinContent(i + 1, mCounts[i]);
    }
    std::cout << "[RefMultCorrEventSelection]";
    for (Int_t i = 0; i < kNCounts; ++i) std::cout << " " << kCountLabels[i] << "=" << mCounts[i];
    std::cout << std::endl;
  }

  virtual std::string Describe() const {
    std::ostringstream s;
    mEventSelection.Dump(s);
    s << "StRefMultCorr bad run / pileup / centrality (CentralityHelper, centrality YAML)\n";
    return s.str();
  }

private:
  HistManager* mHist;
  CentralityHelper* mCentrality;
  KfEventSelection mEventSelection;
  bool mFxtMult;
  Long64_t mCounts[kNCounts];
};
}  // namespace

FemtoEventSelector* createRefMultCorrEventSelection() { return new RefMultCorrEventSelection(); }
