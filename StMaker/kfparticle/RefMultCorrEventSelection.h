#ifndef REF_MULT_CORR_EVENT_SELECTION_H
#define REF_MULT_CORR_EVENT_SELECTION_H

#include "CandidateSource.h"

// The StFemtoMaker (Lambda-nucleus) event selection as a FemtoEventSelector part (see include/CandidateSource.h), in
// its order: StRefMultCorr bad run (CentralityHelper), vertex/event cuts (KfEventSelection, event YAML, policy
// refMultCorrEventPolicy of the kf YAML), StRefMultCorr pileup, centrality bins, accepted cent9 bins (centrality YAML).
// The same mainconf event / centrality YAML therefore gives the same events as the StFemtoMaker analysis.
// Used by anaCandidateFemto.C when the kf YAML has officialEventSelection: false. It does not use KFParticle itself
// and lives in libStKfParticleCommon only because KfEventSelection does.
FemtoEventSelector* createRefMultCorrEventSelection();

#endif
