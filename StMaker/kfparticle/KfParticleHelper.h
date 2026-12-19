#ifndef KF_PARTICLE_HELPER_H
#define KF_PARTICLE_HELPER_H

#include "Rtypes.h"

namespace star_analyzer_kfp { class KFPTrack; }
class KfParticleCutConfig;
class StPicoDst;

// Plain output only: no upstream KF types or ROOT dictionary are exposed.
// Mass and chi2Ndf are from the mass-unconstrained Finder candidate.
struct KfLambdaCandidate {
  KfLambdaCandidate();
  Float_t x, y, z, px, py, pz;
  Float_t mass, massError, chi2Ndf, topoChi2Ndf;
  Float_t daughterDistance, distanceToPv;
  Float_t decayLength, decayLengthError, decayLengthSignificance;
  Float_t vertexLineLength, vertexLineLengthError, vertexLineLengthSignificance;
  Float_t cosPointing;
  // Daughter-to-PV deviation (KFParticle GetDeviationFromVertex) and distance
  // (KFParticle GetDistanceFromVertex), computed for every profile. Not to be
  // confused with the Imp5-only protonDcaToPv/pionDcaToPv below.
  Float_t protonChi2Prim, pionChi2Prim;
  Float_t protonDistanceToPv, pionDistanceToPv;
  Float_t protonPidPull, pionPidPull;
  Float_t protonTofPull, pionTofPull, protonTofM2, pionTofM2;
  // Imp5-only diagnostics, zero/false for the default reference profile.
  Double_t protonDcaToPv, pionDcaToPv;
  Double_t protonHelixPathLength, pionHelixPathLength;
  Bool_t imp5PathValid;
  Bool_t protonHasTof, pionHasTof;
  Int_t protonId, pionId, protonIndex, pionIndex, pdg;
};

// Cascade Ξ → Λπ. Kinematics follow the parent Ξ; IDs recover Λ daughters + bachelor.
struct KfXiCandidate {
  KfXiCandidate();
  Float_t x, y, z, px, py, pz;
  Float_t mass, massError, chi2Ndf, topoChi2Ndf;
  // daughterDistance = DCA(Λ, bachelor); distanceToPv = Ξ DCA to PV
  Float_t daughterDistance, distanceToPv;
  Float_t decayLength, decayLengthError, decayLengthSignificance;
  Float_t vertexLineLength, vertexLineLengthError, vertexLineLengthSignificance;
  Float_t cosPointing;
  Float_t lambdaMass, lambdaMassError;
  Float_t lambdaDecayLength, lambdaDecayLengthSignificance;
  Float_t lambdaDaughterDistance;  // DCA(p, π) inside Λ
  // Daughter-to-PV deviation (KFParticle GetDeviationFromVertex) and distance
  // (KFParticle GetDistanceFromVertex) for each of the three final-state tracks, for a
  // fake-Lambda / fake-Xi veto analogous to K0short's daughter chi2prim/DCA cuts.
  // Defaults are -1 (not computed / daughter recovery unavailable).
  Float_t protonChi2Prim, pionChi2Prim, bachelorChi2Prim;
  Float_t protonDistanceToPv, pionDistanceToPv, bachelorDistanceToPv;
  Float_t protonPidPull, pionPidPull, bachelorPidPull;
  Float_t protonTofPull, pionTofPull, bachelorTofPull;
  Float_t protonTofM2, pionTofM2, bachelorTofM2;
  Bool_t protonHasTof, pionHasTof, bachelorHasTof;
  Int_t protonId, pionId, bachelorId;
  Int_t protonIndex, pionIndex, bachelorIndex;
  Int_t lambdaPdg, pdg;
};

// Hypernucleus from the Finder (kf YAML reconstructHypernuclei / hypernucleusPdgs). 2-body: 3004 (3LambdaH -> 3He pi-),
// 3005 (4LambdaH -> 4He pi-); 3-body: 3006 (4LambdaHe -> 3He p pi-), 3007 (5LambdaHe -> 4He p pi-), built by the Finder
// as a (nucleus pi-) V0 plus a proton. Proton fields stay at their defaults (-1 / 0) for a 2-body decay. The nucleus
// enters the Finder with charge 2 and twice the Pico rigidity, so every nucleus momentum here is the true momentum.
// Mass and chi2Ndf are from the mass-unconstrained Finder candidate.
struct KfHypernucleusCandidate {
  KfHypernucleusCandidate();
  Int_t pdg, nDaughters;
  Float_t x, y, z, px, py, pz;
  Float_t mass, massError, chi2Ndf, topoChi2Ndf;
  Float_t distanceToPv, decayLength, decayLengthError, decayLengthSignificance;
  Float_t vertexLineLength, vertexLineLengthError, vertexLineLengthSignificance, cosPointing;
  // (nucleus pi-) V0 of the Finder: its mass, chi2/NDF and DCA(nucleus, pi-); 3-body only: DCA(proton, V0).
  Float_t nucleusPionMass, nucleusPionChi2Ndf, nucleusPionDistance, protonV0Distance;
  // 3-body only: p pi- invariant mass from the daughter momenta at the decay vertex.
  Float_t protonPionMass;
  // Daughter momenta at the decay vertex (KF transport to the candidate vertex).
  Float_t nucleusPx, nucleusPy, nucleusPz, protonPx, protonPy, protonPz, pionPx, pionPy, pionPz;
  // Daughter-to-PV deviation (GetDeviationFromVertex) and distance (GetDistanceFromVertex).
  Float_t nucleusChi2Prim, protonChi2Prim, pionChi2Prim;
  Float_t nucleusDistanceToPv, protonDistanceToPv, pionDistanceToPv;
  // dE/dx pulls: nucleus = charge-2 pull of its species, proton / pion = the kf YAML PID pull.
  Float_t nucleusPidPull, protonPidPull, pionPidPull;
  Int_t nucleusId, protonId, pionId, nucleusIndex, protonIndex, pionIndex;
};

// A track given a 3He (1000020030) or 4He (1000020040) hypothesis for the Finder (kf YAML nSigmaHe3 / nSigmaHe4).
// Momentum = 2 x Pico global momentum at the DCA to the PV; pull = charge-2 dE/dx pull of that species.
struct KfNuclearTrack {
  KfNuclearTrack();
  Int_t pdg, id, index;
  Float_t px, py, pz, pidPull, chi2Prim, dcaToPv;
};

class KfParticleHelper {
public:
  explicit KfParticleHelper(const KfParticleCutConfig& cuts);
  Bool_t BuildTrack(StPicoDst* picoDst, Int_t trackIndex,
                    star_analyzer_kfp::KFPTrack& output) const;
  // Original-pair numerical path guard only; never replaces the KF fit/mass.
  Bool_t FillImp5PathLengths(StPicoDst* picoDst, KfLambdaCandidate& candidate) const;
private:
  const KfParticleCutConfig& mCuts;
};

#endif
