// HypernucleusPeak.C - selection, invariant-mass peaks and (for three-body decays) m(p pi-) and k*(nucleus, p pi-)
// of the KFParticle hypernucleus candidates in the candidate trees of StCandidateFemtoMaker.
//
// Inputs (all arguments): the candidate-tree file (<output>.tree.root of a writeCandidateTrees job), a mainconf with
//   candidateFemto:   the Maker YAML of that job (mass axes, signal windows, sidebands, daughter masses, Lambda pdgMass)
//   hypernucleusPeak: the selection YAML (config/cuts/hypernucleus/, every key required, unknown keys rejected)
// and an output prefix: <prefix>.root (histograms) and <prefix>.pdf (one page per species).
//
// Per species of selectedSpecies: cut flow, mass before and after the selection. Three-body species (he4l, he5l)
// in addition, for the signal window and each sideband: m(p pi-), k* with the measured m(p pi-) and with m(p pi-)
// set to the Lambda pdgMass, and m vs m(p pi-). Background subtraction and peak fits are not done here.
#include "CandidateFemtoConfig.h"
#include "FlatYamlConfig.h"

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLorentzVector.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TTree.h"
#include "TVector3.h"

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace {

struct PeakCuts {
  PeakCuts()
      : maxChi2Ndf(0.), maxTopoChi2Ndf(0.), minDecayLengthSignificance(0.), minNucleusChi2Prim(0.), minPionChi2Prim(0.),
        minProtonChi2Prim(0.), maxNucleusPionDistance(0.), maxProtonV0Distance(0.), maxAbsNucleusPidPull(0.),
        maxAbsPionPidPull(0.), maxAbsProtonPidPull(0.), minCosPointing(0.) {}
  double maxChi2Ndf, maxTopoChi2Ndf, minDecayLengthSignificance, minNucleusChi2Prim, minPionChi2Prim, minProtonChi2Prim;
  double maxNucleusPionDistance, maxProtonV0Distance, maxAbsNucleusPidPull, maxAbsPionPidPull, maxAbsProtonPidPull;
  double minCosPointing;
};

// Tree branches used here (all Float_t in the candidate trees).
struct Candidate {
  Float_t mass, chi2Ndf, topoChi2Ndf, decayLengthSignificance, cosPointing;
  Float_t nucleusPionDistance, protonV0Distance, protonPionMass;
  Float_t nucleusPx, nucleusPy, nucleusPz, protonPx, protonPy, protonPz, pionPx, pionPy, pionPz;
  Float_t nucleusChi2Prim, protonChi2Prim, pionChi2Prim, nucleusPidPull, protonPidPull, pionPidPull;
};

const char* kCutNames[] = {"all", "chi2Ndf", "topoChi2Ndf", "L/dL", "chi2Prim", "DCA", "PID", "cosPointing"};
const int kNCuts = 8;

bool IsThreeBody(const std::string& key) { return key == "he4l" || key == "he5l"; }

bool ReadAxis(FlatYamlConfig& c, const std::string& key, CandidateFemtoAxis& axis) {
  const std::vector<std::string> v = c.RequireList(key);
  if (v.size() != 3) { c.Fail(key + ": expected nBins, min, max"); return false; }
  bool ok1 = true, ok2 = true, ok3 = true;
  axis.nBins = static_cast<Int_t>(FlatYamlConfig::ParseDouble(v[0], ok1));
  axis.min = FlatYamlConfig::ParseDouble(v[1], ok2);
  axis.max = FlatYamlConfig::ParseDouble(v[2], ok3);
  if (!ok1 || !ok2 || !ok3 || axis.nBins <= 0 || axis.max <= axis.min) { c.Fail(key + ": invalid axis"); return false; }
  return true;
}

// k* = momentum of either particle in the pair rest frame.
double Kstar(const TLorentzVector& a, const TLorentzVector& b) {
  TLorentzVector sum = a + b;
  TLorentzVector a2 = a;
  a2.Boost(-sum.BoostVector());
  return a2.P();
}

// Cut index at which the candidate fails (kNCuts if it passes).
int FirstFailedCut(const Candidate& c, const PeakCuts& k, bool threeBody) {
  if (!(c.chi2Ndf < k.maxChi2Ndf)) return 1;
  if (!(c.topoChi2Ndf < k.maxTopoChi2Ndf)) return 2;
  if (!(c.decayLengthSignificance > k.minDecayLengthSignificance)) return 3;
  if (!(c.nucleusChi2Prim >= k.minNucleusChi2Prim && c.pionChi2Prim > k.minPionChi2Prim)) return 4;
  if (threeBody && !(c.protonChi2Prim > k.minProtonChi2Prim)) return 4;
  if (!(c.nucleusPionDistance < k.maxNucleusPionDistance)) return 5;
  if (threeBody && !(c.protonV0Distance < k.maxProtonV0Distance)) return 5;
  if (!(std::fabs(c.nucleusPidPull) < k.maxAbsNucleusPidPull && std::fabs(c.pionPidPull) < k.maxAbsPionPidPull)) return 6;
  if (threeBody && !(std::fabs(c.protonPidPull) < k.maxAbsProtonPidPull)) return 6;
  if (!(c.cosPointing > k.minCosPointing)) return 7;
  return kNCuts;
}

}  // namespace

int HypernucleusPeak(const char* treeFile, const char* mainconf, const char* outPrefix) {
  CandidateFemtoConfig femto;
  if (!femto.LoadFromMainConfig(mainconf)) {
    std::cerr << "ERROR: cannot load the candidateFemto YAML of " << mainconf << std::endl;
    return 1;
  }
  std::string cutsPath;
  if (!FlatYamlConfig::ResolveMainConfigReference(mainconf, "hypernucleusPeak", cutsPath)) return 1;
  FlatYamlConfig cfg;
  if (!cfg.Load(cutsPath)) return 1;
  const std::vector<std::string> selected = cfg.RequireList("selectedSpecies");
  CandidateFemtoAxis kstarAxis, pPiAxis;
  ReadAxis(cfg, "kstarAxis", kstarAxis);
  ReadAxis(cfg, "protonPionMassAxis", pPiAxis);
  std::vector<PeakCuts> cuts(selected.size());
  for (size_t i = 0; i < selected.size(); ++i) {
    const std::string p = selected[i] + "_";
    PeakCuts& k = cuts[i];
    k.maxChi2Ndf = cfg.RequireDouble(p + "maxChi2Ndf");
    k.maxTopoChi2Ndf = cfg.RequireDouble(p + "maxTopoChi2Ndf");
    k.minDecayLengthSignificance = cfg.RequireDouble(p + "minDecayLengthSignificance");
    k.minNucleusChi2Prim = cfg.RequireDouble(p + "minNucleusChi2Prim");
    k.minPionChi2Prim = cfg.RequireDouble(p + "minPionChi2Prim");
    k.maxNucleusPionDistance = cfg.RequireDouble(p + "maxNucleusPionDistance");
    k.maxAbsNucleusPidPull = cfg.RequireDouble(p + "maxAbsNucleusPidPull");
    k.maxAbsPionPidPull = cfg.RequireDouble(p + "maxAbsPionPidPull");
    k.minCosPointing = cfg.RequireDouble(p + "minCosPointing");
    if (IsThreeBody(selected[i])) {
      k.minProtonChi2Prim = cfg.RequireDouble(p + "minProtonChi2Prim");
      k.maxProtonV0Distance = cfg.RequireDouble(p + "maxProtonV0Distance");
      k.maxAbsProtonPidPull = cfg.RequireDouble(p + "maxAbsProtonPidPull");
    }
    if (femto.SpeciesIndex(selected[i]) < 0) cfg.Fail("selectedSpecies: '" + selected[i] + "' is not a species of " + femto.path);
  }
  cfg.RejectUnused();
  const Int_t lambdaIndex = femto.SpeciesIndex("lambda");
  if (lambdaIndex < 0) cfg.Fail("the candidateFemto YAML has no species 'lambda' (its pdgMass fixes m(p pi-) for k*)");
  if (!cfg.Ok()) return 1;
  const double lambdaMass = femto.species[lambdaIndex].pdgMass;

  TFile input(treeFile, "READ");
  if (input.IsZombie()) { std::cerr << "ERROR: cannot open " << treeFile << std::endl; return 1; }
  const std::string outRoot = std::string(outPrefix) + ".root";
  const std::string outPdf = std::string(outPrefix) + ".pdf";
  TFile output(outRoot.c_str(), "RECREATE");
  if (output.IsZombie()) { std::cerr << "ERROR: cannot write " << outRoot << std::endl; return 1; }
  gStyle->SetOptStat(0);
  TCanvas canvas("cHypernucleusPeak", "", 1200, 900);
  canvas.Print((outPdf + "[").c_str());

  const char* classNames[] = {"", "Signal", "LeftSB", "RightSB"};
  for (size_t i = 0; i < selected.size(); ++i) {
    const std::string key = selected[i];
    const CandidateFemtoSpecies& s = femto.species[femto.SpeciesIndex(key)];
    const bool threeBody = IsThreeBody(key);
    if (s.daughterMasses.empty()) { std::cerr << "ERROR: species " << key << " has no daughterMasses" << std::endl; return 1; }
    const double nucleusMass = s.daughterMasses[0];
    TTree* tree = dynamic_cast<TTree*>(input.Get(("candidates_" + key).c_str()));
    if (!tree) { std::cerr << "ERROR: no tree candidates_" << key << " in " << treeFile << std::endl; return 1; }
    Candidate c;
    struct Branch { const char* name; Float_t* address; };
    const Branch branches[] = {
        {"mass", &c.mass}, {"chi2Ndf", &c.chi2Ndf}, {"topoChi2Ndf", &c.topoChi2Ndf},
        {"decayLengthSignificance", &c.decayLengthSignificance}, {"cosPointing", &c.cosPointing},
        {"nucleusPionDistance", &c.nucleusPionDistance}, {"protonV0Distance", &c.protonV0Distance},
        {"protonPionMass", &c.protonPionMass}, {"nucleusPx", &c.nucleusPx}, {"nucleusPy", &c.nucleusPy},
        {"nucleusPz", &c.nucleusPz}, {"protonPx", &c.protonPx}, {"protonPy", &c.protonPy}, {"protonPz", &c.protonPz},
        {"pionPx", &c.pionPx}, {"pionPy", &c.pionPy}, {"pionPz", &c.pionPz}, {"nucleusChi2Prim", &c.nucleusChi2Prim},
        {"protonChi2Prim", &c.protonChi2Prim}, {"pionChi2Prim", &c.pionChi2Prim}, {"nucleusPidPull", &c.nucleusPidPull},
        {"protonPidPull", &c.protonPidPull}, {"pionPidPull", &c.pionPidPull}};
    for (size_t b = 0; b < sizeof(branches) / sizeof(branches[0]); ++b) {
      if (!tree->GetBranch(branches[b].name)) {
        std::cerr << "ERROR: candidates_" << key << " has no branch " << branches[b].name << std::endl;
        return 1;
      }
      tree->SetBranchAddress(branches[b].name, branches[b].address);
    }

    output.cd();
    const CandidateFemtoAxis& m = s.massAxis;
    TH1D* hCutFlow = new TH1D(("hCutFlow_" + key).c_str(), (key + " cut flow;;candidates").c_str(), kNCuts, 0, kNCuts);
    for (int b = 0; b < kNCuts; ++b) hCutFlow->GetXaxis()->SetBinLabel(b + 1, kCutNames[b]);
    TH1D* hMassAll = new TH1D(("hMassAll_" + key).c_str(), (key + " before selection;M [GeV/c^{2}];candidates").c_str(),
                              m.nBins, m.min, m.max);
    TH1D* hMass = new TH1D(("hMass_" + key).c_str(), (key + " selected;M [GeV/c^{2}];candidates").c_str(), m.nBins, m.min, m.max);
    TH1D *hPPi[4] = {0, 0, 0, 0}, *hKstarMeas[4] = {0, 0, 0, 0}, *hKstarLambda[4] = {0, 0, 0, 0};
    TH2D* hMassVsPPi = 0;
    if (threeBody) {
      for (int k = 1; k <= 3; ++k) {
        const std::string tag = key + "_" + classNames[k];
        hPPi[k] = new TH1D(("hProtonPionMass_" + tag).c_str(), (tag + ";M(p#pi^{-}) [GeV/c^{2}];candidates").c_str(),
                           pPiAxis.nBins, pPiAxis.min, pPiAxis.max);
        hKstarMeas[k] = new TH1D(("hKstarMeasured_" + tag).c_str(),
                                 (tag + ";k* (measured M(p#pi^{-})) [GeV/c];candidates").c_str(), kstarAxis.nBins,
                                 kstarAxis.min, kstarAxis.max);
        hKstarLambda[k] = new TH1D(("hKstarLambdaMass_" + tag).c_str(),
                                   (tag + ";k* (M(p#pi^{-}) = M_{#Lambda}) [GeV/c];candidates").c_str(), kstarAxis.nBins,
                                   kstarAxis.min, kstarAxis.max);
      }
      hMassVsPPi = new TH2D(("hMassVsProtonPionMass_" + key).c_str(),
                            (key + " selected;M [GeV/c^{2}];M(p#pi^{-}) [GeV/c^{2}]").c_str(), m.nBins, m.min, m.max,
                            pPiAxis.nBins, pPiAxis.min, pPiAxis.max);
    }

    const Long64_t n = tree->GetEntries();
    for (Long64_t e = 0; e < n; ++e) {
      tree->GetEntry(e);
      hMassAll->Fill(c.mass);
      const int failed = FirstFailedCut(c, cuts[i], threeBody);
      for (int b = 0; b < failed; ++b) hCutFlow->Fill(b);
      if (failed < kNCuts) continue;
      hMass->Fill(c.mass);
      if (!threeBody) continue;
      hMassVsPPi->Fill(c.mass, c.protonPionMass);
      const int massClass = s.MassClass(c.mass);
      if (massClass == 0) continue;
      const TVector3 pNucleus(c.nucleusPx, c.nucleusPy, c.nucleusPz);
      const TVector3 pPair = TVector3(c.protonPx, c.protonPy, c.protonPz) + TVector3(c.pionPx, c.pionPy, c.pionPz);
      TLorentzVector nucleus, pairMeasured, pairLambda;
      nucleus.SetVectM(pNucleus, nucleusMass);
      pairMeasured.SetVectM(pPair, c.protonPionMass);
      pairLambda.SetVectM(pPair, lambdaMass);
      hPPi[massClass]->Fill(c.protonPionMass);
      hKstarMeas[massClass]->Fill(Kstar(nucleus, pairMeasured));
      hKstarLambda[massClass]->Fill(Kstar(nucleus, pairLambda));
    }
    std::cout << "[HypernucleusPeak] " << key << ": candidates=" << n << " selected=" << hMass->GetEntries()
              << " inSignal=" << hMass->Integral(hMass->FindBin(s.signal.min), hMass->FindBin(s.signal.max)) << std::endl;

    canvas.Clear();
    canvas.Divide(threeBody ? 3 : 2, threeBody ? 2 : 1);
    canvas.cd(1); hCutFlow->Draw("hist text0");
    canvas.cd(2); hMassAll->SetLineColor(kGray + 1); hMassAll->Draw("hist"); hMass->Draw("hist same");
    if (threeBody) {
      canvas.cd(3); hMass->Draw("e");
      canvas.cd(4); hMassVsPPi->Draw("colz");
      const int colors[] = {0, kBlack, kBlue, kRed};
      for (int panel = 0; panel < 2; ++panel) {
        canvas.cd(5 + panel);
        TH1D** h = panel == 0 ? hPPi : hKstarLambda;
        for (int k = 1; k <= 3; ++k) {
          h[k]->SetLineColor(colors[k]);
          h[k]->Draw(k == 1 ? "hist" : "hist same");
        }
      }
    }
    canvas.Print(outPdf.c_str());
  }
  canvas.Print((outPdf + "]").c_str());
  output.Write();
  output.Close();
  std::cout << "[HypernucleusPeak] wrote " << outRoot << " and " << outPdf << std::endl;
  return 0;
}
