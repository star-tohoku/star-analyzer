// run_hypernucleusPeak.C - load libStarAnaConfig, compile common/macro/hypernucleus_kf/HypernucleusPeak.C+ in a
// per-process build directory, and call it.
// Usage: root4star -b -q 'run_hypernucleusPeak.C("candidates.tree.root","mainconf.yaml","out/prefix")' (all arguments required)
#include "TROOT.h"
#include "TSystem.h"
#include "TString.h"
#include "TInterpreter.h"
#include <iostream>

void run_hypernucleusPeak(const Char_t* treeFile, const Char_t* mainconfPath, const Char_t* outPrefix) {
  const TString pwd = gSystem->WorkingDirectory();
  if (gSystem->Load(pwd + "/lib/libStarAnaConfig.so") < 0) {
    std::cerr << "ERROR: failed to load libStarAnaConfig.so" << std::endl;
    gSystem->Exit(1); return;
  }
  gInterpreter->AddIncludePath(pwd.Data());
  gInterpreter->AddIncludePath((pwd + "/include").Data());
  gInterpreter->AddIncludePath((pwd + "/StMaker/StCandidateFemtoMaker").Data());
  gSystem->AddLinkedLibs(TString::Format("-L%s/lib -lStarAnaConfig -Wl,-rpath,%s/lib", pwd.Data(), pwd.Data()));
  const TString buildDir = TString::Format("%s/tmp/aclic-hypernucleus/%s-%d", pwd.Data(), gSystem->HostName(), gSystem->GetPid());
  gSystem->mkdir(buildDir, kTRUE);
  gSystem->SetBuildDir(buildDir, kTRUE);
  if (!gSystem->CompileMacro((pwd + "/common/macro/hypernucleus_kf/HypernucleusPeak.C").Data(), "kf")) {
    std::cerr << "ERROR: compiling HypernucleusPeak.C" << std::endl;
    gSystem->Exec(TString::Format("rm -rf %s", buildDir.Data()));
    gSystem->Exit(1); return;
  }
  Int_t error = 0;
  // Separate declaration and assignment (see StMaker/kfparticle/README.md, ROOT 5 CINT const-initializer regression).
  Long_t result = 0;
  result = gROOT->ProcessLine(
      TString::Format("HypernucleusPeak(\"%s\",\"%s\",\"%s\")", treeFile, mainconfPath, outPrefix), &error);
  gSystem->Exec(TString::Format("rm -rf %s", buildDir.Data()));
  if (error || result != 0) {
    std::cerr << "ERROR: HypernucleusPeak failed (status " << result << ")" << std::endl;
    gSystem->Exit(1);
  }
}
