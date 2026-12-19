# Makefile for StarAnaConfig, StRefMultCorr, StCommon, and St*Maker libraries
# Requires: STAR environment sourced via script/setup.sh or script/setup.csh
# Usage: source ./script/setup.sh config/mainconf/main_<anaName>.yaml && make
# On AL9 (no sl7): ./script/singularity_make.sh config/mainconf/main_<anaName>.yaml [--no-clean]
#
# Maker convention (auto-discovered; no Makefile edit needed for new makers):
#   StMaker/StXxxMaker/StXxxMaker.cxx + StXxxMaker.h -> lib/libStXxxMaker.so
# Shared helpers under StMaker/common/*.cxx -> lib/libStCommon.so

ifeq ($(STAR),)
  $(error STAR environment variable not set. Source script/setup.sh or script/setup.csh first)
endif

# Compiler and ROOT flags must come from the current sourced environment.
ROOT_CONFIG := $(shell command -v root-config 2>/dev/null)
ifeq ($(ROOT_CONFIG),)
  $(error root-config not found. Source script/setup.sh or script/setup.csh first)
endif

ROOTCFLAGS_RAW := $(shell $(ROOT_CONFIG) --cflags)
ROOTLDFLAGS_RAW := $(shell $(ROOT_CONFIG) --ldflags)
ROOTLIBS := $(shell $(ROOT_CONFIG) --libs)
ROOT_LIB_DIR := $(shell $(ROOT_CONFIG) --libdir)
ROOT_PREFIX := $(shell $(ROOT_CONFIG) --prefix)
ROOT_ARCH_FLAG := $(filter -m32 -m64,$(ROOTCFLAGS_RAW))

# Build architecture: auto/32/64 (pass e.g. make BUILD_BITS=64)
BUILD_BITS ?= auto
ifeq ($(BUILD_BITS),32)
  ARCH_FLAGS := -m32
else ifeq ($(BUILD_BITS),64)
  ARCH_FLAGS := -m64
else ifeq ($(BUILD_BITS),auto)
  ARCH_FLAGS := $(ROOT_ARCH_FLAG)
else
  $(error Unknown BUILD_BITS='$(BUILD_BITS)' (expected auto, 32, or 64))
endif

# Prefer $STAR/.$STAR_HOST_SYS when that tree exists. Host starver on AL9
# exports STAR_HOST_SYS=al96_* even when this libraryTag was not built for it;
# then fall back the same way as script/setup.sh (sl73/sl74).
STAR_OBJ :=
ifneq ($(STAR_HOST_SYS),)
  ifneq ($(wildcard $(STAR)/.$(STAR_HOST_SYS)),)
    STAR_OBJ := $(STAR)/.$(STAR_HOST_SYS)
  else
    $(warning STAR_HOST_SYS='$(STAR_HOST_SYS)' is not present under $(STAR); falling back to sl73/sl74. On AL9 use ./script/singularity_make.sh <mainconf> [--no-clean] instead of host make.)
  endif
endif

ifeq ($(STAR_OBJ),)
  ifeq ($(ARCH_FLAGS),-m32)
    STAR_OBJ := $(STAR)/.sl74_gcc485
    ifeq ($(wildcard $(STAR_OBJ)),)
      STAR_OBJ := $(STAR)/.sl73_gcc485
    endif
    ifeq ($(wildcard $(STAR_OBJ)),)
      STAR_OBJ := $(STAR)/.sl74_x8664_gcc485
    endif
    ifeq ($(wildcard $(STAR_OBJ)),)
      STAR_OBJ := $(STAR)/.sl73_x8664_gcc485
    endif
  else
    # Default to x86_64 when STAR_HOST_SYS is unset or its tree is missing.
    STAR_OBJ := $(STAR)/.sl74_x8664_gcc485
    ifeq ($(wildcard $(STAR_OBJ)),)
      STAR_OBJ := $(STAR)/.sl73_x8664_gcc485
    endif
    ifeq ($(wildcard $(STAR_OBJ)),)
      STAR_OBJ := $(STAR)/.sl74_gcc485
    endif
    ifeq ($(wildcard $(STAR_OBJ)),)
      STAR_OBJ := $(STAR)/.sl73_gcc485
    endif
  endif
endif

ifeq ($(wildcard $(STAR_OBJ)),)
  $(error Could not resolve STAR object directory under $(STAR); check STAR/STAR_HOST_SYS)
endif

ifneq ($(ROOT_ARCH_FLAG),)
  ifneq ($(ARCH_FLAGS),)
    ifneq ($(ROOT_ARCH_FLAG),$(ARCH_FLAGS))
      $(error BUILD_BITS=$(BUILD_BITS) conflicts with root-config flags '$(ROOTCFLAGS_RAW)'; verify 'which root-config' and 'root-config --cflags')
    endif
  endif
endif

ifneq ($(findstring x8664,$(STAR_HOST_SYS)),)
  ifeq ($(ROOT_ARCH_FLAG),-m32)
    $(error STAR_HOST_SYS='$(STAR_HOST_SYS)' is 64-bit but root-config is 32-bit ($(ROOT_CONFIG)); fix PATH or source the setup script again)
  endif
else ifeq ($(ROOT_ARCH_FLAG),-m64)
  $(error STAR_HOST_SYS='$(STAR_HOST_SYS)' is 32-bit but root-config is 64-bit ($(ROOT_CONFIG)); source setup again so STAR_HOST_SYS resolves to an x8664 tree)
endif
STAR_INC_DIR := $(STAR_OBJ)/include
STAR_LIB_DIR := $(STAR_OBJ)/lib

COMMON_DIR := StMaker/common
RMC_DIR := StRoot/StRefMultCorr
KFP_DIR := StRoot/KFParticle
KF_HELPER_DIR := StMaker/kfparticle
LIB_DIR := lib
YAML_CPP_DIR := src/third_party/yaml-cpp
YAML_CPP_BUILD := $(YAML_CPP_DIR)/build

# Compiler and flags
CXX := g++
ROOTCFLAGS := $(filter-out -m32 -m64,$(ROOTCFLAGS_RAW))
ROOTLDFLAGS := $(filter-out -m32 -m64,$(ROOTLDFLAGS_RAW))

# STAR include and link - need both obj/include and StRoot for headers
STAR_INC := -I$(STAR_INC_DIR) -I$(STAR)/StRoot -I$(STAR)/StRoot/StPicoDstMaker -I$(STAR)/StRoot/StPicoEvent -I$(STAR)/StRoot/StMaker -I$(STAR)/StRoot/StarClassLibrary -I$(STAR)/StRoot/StBTofUtil
STAR_LDFLAGS := -L$(STAR_LIB_DIR) \
                -lStPicoDstMaker -lStPicoEvent \
                -lStarClassLibrary -lSt_base -lStChain -lStUtilities

# --- libStarAnaConfig (ConfigManager + YamlParser + cut configs) ---
STAR_ANA_CONFIG_SRCS := src/ConfigManager.cpp src/YamlParser.cpp src/HistManager.cpp src/kinematics.cpp \
  src/cuts/EventCutConfig.cpp src/cuts/TrackCutConfig.cpp src/cuts/PIDCutConfig.cpp \
  src/cuts/V0CutConfig.cpp src/cuts/PhiCutConfig.cpp src/cuts/LambdaCutConfig.cpp \
  src/cuts/Lambda1520CutConfig.cpp src/cuts/Sigma1385CutConfig.cpp src/cuts/NuclearIdCutConfig.cpp src/cuts/MixingConfig.cpp \
  src/cuts/CentralityCutConfig.cpp src/cuts/FemtoConfig.cpp src/cuts/PhiMesicNucleusConfig.cpp src/cuts/KfParticleCutConfig.cpp
STAR_ANA_CONFIG_OBJS := $(addprefix $(LIB_DIR)/,$(notdir $(STAR_ANA_CONFIG_SRCS:.cpp=.o)))
CXXFLAGS_CONFIG := $(ARCH_FLAGS) -O2 -Wall -fPIC -std=c++11 $(ROOTCFLAGS) -Iinclude -I$(YAML_CPP_DIR)/include
LDFLAGS_CONFIG := $(ARCH_FLAGS) $(ROOTLDFLAGS) -shared -Wl,--whole-archive -L$(YAML_CPP_BUILD) -lyaml-cpp -Wl,--no-whole-archive

# --- libStRefMultCorr (vendored, no STAR link beyond headers) ---
LIB_RMC_NAME := libStRefMultCorr.so
RMC_OBJS := $(LIB_DIR)/StRefMultCorr.o $(LIB_DIR)/CentralityMaker.o $(LIB_DIR)/Param.o
CXXFLAGS_RMC := $(ARCH_FLAGS) -O2 -Wall -fPIC -std=c++11 $(ROOTCFLAGS) -IStRoot -I$(RMC_DIR)
LDFLAGS_RMC := $(ARCH_FLAGS) $(ROOTLDFLAGS) -shared

# --- coherent full KFParticle core, isolated in star_analyzer_kfp ---
# Do not apply these ABI/STAR/SIMD flags to the existing core analyses.
KFP_NAMES := KFParticle KFPTrack KFPVertex KFParticleDatabase KFVertex \
  KFPTrackVector KFPEmcCluster KFParticleSIMD KFParticlePVReconstructor \
  KFParticleFinder KFParticleTopoReconstructor
KFP_SRCS := $(addprefix $(KFP_DIR)/,$(addsuffix .cxx,$(KFP_NAMES)))
KFP_OBJS := $(patsubst $(KFP_DIR)/%.cxx,$(LIB_DIR)/kfp_%.o,$(KFP_SRCS))
KFP_HEADERS := $(wildcard $(KFP_DIR)/*.h $(KFP_DIR)/KFPSimd/*.h $(KFP_DIR)/KFPSimd/*/*.h)
KFP_ABI_FLAGS := -std=c++11 -msse4.1 -D__ROOT__ -DKFParticleStandalone -DHomogeneousField=
KFP_STAR_INC := -I$(STAR)/StRoot/StarRoot -I$(STAR)/StRoot/StBichsel
CXXFLAGS_KFP := $(ARCH_FLAGS) -O2 -Wall -fPIC $(ROOTCFLAGS) -I$(KFP_DIR) $(KFP_STAR_INC) $(STAR_INC) $(KFP_ABI_FLAGS)
LDFLAGS_KFP := $(ARCH_FLAGS) $(ROOTLDFLAGS) -shared -Wl,--no-undefined -Wl,-rpath,$(STAR_LIB_DIR)
# StarRoot does not encode these ROOT dependencies in DT_NEEDED; match rootlogon.C.
KFP_ROOT_EXTRA_LIBS := -lTable -lGeom -lEG
KF_HELPER_SRCS := $(wildcard $(KF_HELPER_DIR)/*.cxx)
KF_HELPER_OBJS := $(patsubst $(KF_HELPER_DIR)/%.cxx,$(LIB_DIR)/kfhelper_%.o,$(KF_HELPER_SRCS))
KF_HELPER_HEADERS := $(wildcard $(KF_HELPER_DIR)/*.h)

# --- Maker / common flags ---
CXXFLAGS_MAKER := $(ARCH_FLAGS) -O2 -Wall -fPIC $(ROOTCFLAGS) -Iinclude -IStRoot -I$(COMMON_DIR) -I$(RMC_DIR) $(STAR_INC)
LDFLAGS_MAKER := $(ARCH_FLAGS) $(ROOTLDFLAGS) -shared -Wl,-rpath,$(STAR_LIB_DIR)
CXXFLAGS_KF_HELPER := -I$(KFP_DIR) -I$(KF_HELPER_DIR) -I$(YAML_CPP_DIR)/include $(KFP_STAR_INC) $(CXXFLAGS_MAKER) $(KFP_ABI_FLAGS)

# --- libStCommon (StMaker/common helpers) ---
COMMON_SRCS := $(wildcard $(COMMON_DIR)/*.cxx)
COMMON_OBJS := $(patsubst $(COMMON_DIR)/%.cxx,$(LIB_DIR)/common_%.o,$(COMMON_SRCS))
TREE_VECTOR_DICT_OBJ := $(LIB_DIR)/FemtoLambdaTreeDict.o
LIB_COMMON_NAME := libStCommon.so

# --- Auto-discover StMaker/St*Maker -> lib/libSt*Maker.so ---
# Naming rule: directories matching St*KFParticleMaker are KF analysis makers.
# Adding StFooKFParticleMaker/ requires no Makefile edit (same EXTRA flags for all).
MAKER_DIRS := $(wildcard StMaker/St*Maker)
MAKER_NAMES := $(notdir $(MAKER_DIRS))
MAKER_LIBS := $(patsubst %,$(LIB_DIR)/lib%.so,$(MAKER_NAMES))
KF_MAKER_NAMES := $(filter %KFParticleMaker,$(MAKER_NAMES))
KF_MAKER_LIBS := $(patsubst %,$(LIB_DIR)/lib%.so,$(KF_MAKER_NAMES))
CORE_MAKER_NAMES := $(filter-out %KFParticleMaker,$(MAKER_NAMES))
CORE_MAKER_LIBS := $(patsubst %,$(LIB_DIR)/lib%.so,$(CORE_MAKER_NAMES))

# Shared KF link/compile extras for every auto-discovered *KFParticleMaker.
$(foreach _kf,$(KF_MAKER_NAMES),$(eval MAKER_EXTRA_DEPS_$(_kf) := $(LIB_DIR)/libKFParticle.so $(LIB_DIR)/libStKfParticleCommon.so))
$(foreach _kf,$(KF_MAKER_NAMES),$(eval MAKER_EXTRA_CXXFLAGS_$(_kf) := -I$(KFP_DIR) -I$(KF_HELPER_DIR) $(KFP_STAR_INC) $(KFP_ABI_FLAGS) -MMD -MP))
$(foreach _kf,$(KF_MAKER_NAMES),$(eval MAKER_EXTRA_LDLIBS_$(_kf) := -lStKfParticleCommon -lKFParticle))

# --- Auto-discover standalone tests/test_*.cpp programs ---
# tests/test_foo_bar.cpp becomes lib/test_foo_bar and make test-foo-bar.
TEST_SRCS := $(wildcard tests/test_*.cpp)
TEST_NAMES := $(patsubst tests/test_%.cpp,%,$(TEST_SRCS))
TEST_BINS := $(addprefix $(LIB_DIR)/test_,$(TEST_NAMES))
TEST_DEPS := $(addsuffix .d,$(TEST_BINS))
TEST_TARGETS := $(foreach name,$(TEST_NAMES),test-$(subst _,-,$(name)))
TEST_KFP_FULL_CHAIN := $(LIB_DIR)/test_kfparticle_full_chain.so
TEST_KFP_PICO_ADAPTER := $(LIB_DIR)/test_kfparticle_pico_adapter.so
TEST_FEMTO_LAMBDA_PROVIDER := $(LIB_DIR)/test_femto_lambda_provider.so
FEMTO_LAMBDA_TEST_MAINCONF ?=
KF_TEST_CUTS ?= config/cuts/kf/kf_auau19_anaLambda_KFParticle.yaml
# singularity_make selects the compiler/ROOT binary but does not source the
# complete run environment. Resolve the same ROOT's loader path for tests only.
KF_TEST_RUNTIME = env ROOTSYS="$(ROOT_PREFIX)" LD_LIBRARY_PATH="$(abspath $(LIB_DIR)):$(STAR_LIB_DIR):$(ROOT_LIB_DIR):$${KF_TEST_RUNTIME_LIBRARY_PATH:-$${LD_LIBRARY_PATH:-}}"

.PHONY: all base-libs core kfparticle-analysis clean test $(TEST_TARGETS) test-kfparticle-full-chain test-kfparticle-pico-adapter test-femto-lambda-provider

all: core kfparticle-analysis

base-libs: $(LIB_DIR)/libStarAnaConfig.so $(LIB_DIR)/$(LIB_RMC_NAME) $(LIB_DIR)/$(LIB_COMMON_NAME)

core: base-libs $(CORE_MAKER_LIBS)

kfparticle-analysis: base-libs $(LIB_DIR)/libKFParticle.so $(LIB_DIR)/libStKfParticleCommon.so $(KF_MAKER_LIBS)
test: $(TEST_TARGETS)

define TEST_RULE
test-$(subst _,-,$(1)): $(LIB_DIR)/test_$(1)
	$$(LIB_DIR)/test_$(1)

$(LIB_DIR)/test_$(1): tests/test_$(1).cpp | $(LIB_DIR)
	$$(CXX) $$(ARCH_FLAGS) -O2 -Wall -std=c++11 $$(ROOTCFLAGS) -Iinclude -MMD -MP $$< -o $$@ $$(ROOTLIBS)
endef

$(foreach test_name,$(TEST_NAMES),$(eval $(call TEST_RULE,$(test_name))))
-include $(TEST_DEPS)

# A genuine Topo/Finder test, not the retired scalar pair helper.
test-kfparticle-full-chain: $(TEST_KFP_FULL_CHAIN)
	$(KF_TEST_RUNTIME) root4star -b -q 'tests/bootstrap_kfparticle_tests.C("full-chain")'

$(TEST_KFP_FULL_CHAIN): tests/kfparticle_full_chain.cxx $(LIB_DIR)/libKFParticle.so $(KFP_HEADERS) Makefile | $(LIB_DIR)
	$(CXX) $(CXXFLAGS_KFP) -DSTAR_ANALYZER_KFP_ROOT_TEST -shared -Wl,--no-undefined $< -o $@ -L$(LIB_DIR) -lKFParticle -L$(STAR_LIB_DIR) -lStarRoot $(KFP_ROOT_EXTRA_LIBS) -Wl,-rpath,$(abspath $(LIB_DIR)) -Wl,-rpath,$(STAR_LIB_DIR) $(ROOTLIBS)

# Actual SL24y Pico event/track/covariance/TOF fixtures through the adapter.
test-kfparticle-pico-adapter: $(TEST_KFP_PICO_ADAPTER)
	$(KF_TEST_RUNTIME) root4star -b -q 'tests/bootstrap_kfparticle_tests.C("pico-adapter","$(KF_TEST_CUTS)")'

$(TEST_KFP_PICO_ADAPTER): tests/kfparticle_pico_adapter.cxx tests/kfparticle_event_selection.h $(LIB_DIR)/libStKfParticleCommon.so $(LIB_DIR)/libStarAnaConfig.so $(LIB_DIR)/libKFParticle.so $(KFP_HEADERS) $(KF_HELPER_HEADERS) include/cuts/KfParticleCutConfig.h Makefile | $(LIB_DIR)
	$(CXX) $(CXXFLAGS_KF_HELPER) -DSTAR_ANALYZER_KFP_ROOT_TEST -shared -Wl,--no-undefined $< -o $@ -L$(LIB_DIR) -lStKfParticleCommon -lStarAnaConfig -lKFParticle $(STAR_LDFLAGS) -lStEvent -lStarRoot -lStBichsel $(KFP_ROOT_EXTRA_LIBS) -Wl,-rpath,$(abspath $(LIB_DIR)) -Wl,-rpath,$(STAR_LIB_DIR) $(ROOTLIBS)

# Optional Lambda provider; no test or KF link dependency is added to make core.
test-femto-lambda-provider: $(TEST_FEMTO_LAMBDA_PROVIDER)
	@test -n "$(FEMTO_LAMBDA_TEST_MAINCONF)" || { echo "FEMTO_LAMBDA_TEST_MAINCONF is required" >&2; exit 1; }
	$(KF_TEST_RUNTIME) root4star -b -q 'tests/bootstrap_kfparticle_tests.C("femto-lambda-provider","$(FEMTO_LAMBDA_TEST_MAINCONF)")'

$(TEST_FEMTO_LAMBDA_PROVIDER): tests/femto_lambda_provider.cxx include/FemtoLambdaProvider.h include/FemtoCandidate.h $(LIB_DIR)/libStKfParticleCommon.so $(LIB_DIR)/libStarAnaConfig.so $(LIB_DIR)/libKFParticle.so $(KF_HELPER_HEADERS) include/cuts/KfParticleCutConfig.h Makefile | $(LIB_DIR)
	$(CXX) $(CXXFLAGS_KF_HELPER) -shared -Wl,--no-undefined $< -o $@ -L$(LIB_DIR) -lStKfParticleCommon -lStarAnaConfig -lKFParticle $(STAR_LDFLAGS) -lStEvent -lStarRoot -lStBichsel $(KFP_ROOT_EXTRA_LIBS) -Wl,-rpath,$(abspath $(LIB_DIR)) -Wl,-rpath,$(STAR_LIB_DIR) $(ROOTLIBS)

# Build yaml-cpp via CMake (static lib, must match STAR/ROOT bitness)
$(YAML_CPP_BUILD)/libyaml-cpp.a:
	@mkdir -p $(YAML_CPP_BUILD)
	@cd $(YAML_CPP_BUILD) && cmake .. -DYAML_CPP_BUILD_CONTRIB=OFF -DYAML_CPP_BUILD_TOOLS=OFF -DYAML_CPP_BUILD_TESTS=OFF -DYAML_BUILD_SHARED_LIBS=OFF -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DCMAKE_CXX_FLAGS="$(ARCH_FLAGS) $(ROOTCFLAGS)" && $(MAKE) yaml-cpp

$(LIB_DIR):
	mkdir -p $(LIB_DIR)

# libStarAnaConfig.so (depends on yaml-cpp)
$(LIB_DIR)/libStarAnaConfig.so: $(LIB_DIR) $(YAML_CPP_BUILD)/libyaml-cpp.a $(STAR_ANA_CONFIG_OBJS)
	$(CXX) $(LDFLAGS_CONFIG) -o $@ $(STAR_ANA_CONFIG_OBJS) $(ROOTLIBS)

$(LIB_DIR)/ConfigManager.o: src/ConfigManager.cpp include/ConfigManager.h include/cuts/KfParticleCutConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/ConfigManager.cpp -o $@
$(LIB_DIR)/YamlParser.o: src/YamlParser.cpp include/YamlParser.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/YamlParser.cpp -o $@
$(LIB_DIR)/EventCutConfig.o: src/cuts/EventCutConfig.cpp include/cuts/EventCutConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/EventCutConfig.cpp -o $@
$(LIB_DIR)/TrackCutConfig.o: src/cuts/TrackCutConfig.cpp include/cuts/TrackCutConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/TrackCutConfig.cpp -o $@
$(LIB_DIR)/PIDCutConfig.o: src/cuts/PIDCutConfig.cpp include/cuts/PIDCutConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/PIDCutConfig.cpp -o $@
$(LIB_DIR)/V0CutConfig.o: src/cuts/V0CutConfig.cpp include/cuts/V0CutConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/V0CutConfig.cpp -o $@
$(LIB_DIR)/PhiCutConfig.o: src/cuts/PhiCutConfig.cpp include/cuts/PhiCutConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/PhiCutConfig.cpp -o $@
$(LIB_DIR)/LambdaCutConfig.o: src/cuts/LambdaCutConfig.cpp include/cuts/LambdaCutConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/LambdaCutConfig.cpp -o $@
$(LIB_DIR)/Lambda1520CutConfig.o: src/cuts/Lambda1520CutConfig.cpp include/cuts/Lambda1520CutConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/Lambda1520CutConfig.cpp -o $@
$(LIB_DIR)/Sigma1385CutConfig.o: src/cuts/Sigma1385CutConfig.cpp include/cuts/Sigma1385CutConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/Sigma1385CutConfig.cpp -o $@
$(LIB_DIR)/NuclearIdCutConfig.o: src/cuts/NuclearIdCutConfig.cpp include/cuts/NuclearIdCutConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/NuclearIdCutConfig.cpp -o $@
$(LIB_DIR)/MixingConfig.o: src/cuts/MixingConfig.cpp include/cuts/MixingConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/MixingConfig.cpp -o $@
$(LIB_DIR)/CentralityCutConfig.o: src/cuts/CentralityCutConfig.cpp include/cuts/CentralityCutConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/CentralityCutConfig.cpp -o $@
$(LIB_DIR)/FemtoConfig.o: src/cuts/FemtoConfig.cpp include/cuts/FemtoConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/FemtoConfig.cpp -o $@
$(LIB_DIR)/PhiMesicNucleusConfig.o: src/cuts/PhiMesicNucleusConfig.cpp include/cuts/PhiMesicNucleusConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/PhiMesicNucleusConfig.cpp -o $@
$(LIB_DIR)/KfParticleCutConfig.o: src/cuts/KfParticleCutConfig.cpp include/cuts/KfParticleCutConfig.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/cuts/KfParticleCutConfig.cpp -o $@

# libKFParticle.so (all 11 reconstruction units; no global KFParticle exports)
$(LIB_DIR)/libKFParticle.so: $(KFP_OBJS) | $(LIB_DIR)
	$(CXX) $(LDFLAGS_KFP) -o $@ $(KFP_OBJS) -L$(STAR_LIB_DIR) -lStarRoot $(KFP_ROOT_EXTRA_LIBS) $(ROOTLIBS)

$(LIB_DIR)/kfp_%.o: $(KFP_DIR)/%.cxx $(KFP_HEADERS) Makefile | $(LIB_DIR)
	$(CXX) $(CXXFLAGS_KFP) -MMD -MP -c $< -o $@

# libStRefMultCorr.so (no rootcint dict; used from compiled Makers only)
$(LIB_DIR)/$(LIB_RMC_NAME): $(LIB_DIR) $(RMC_OBJS)
	$(CXX) $(LDFLAGS_RMC) -o $@ $(RMC_OBJS) $(ROOTLIBS)

$(LIB_DIR)/StRefMultCorr.o: $(RMC_DIR)/StRefMultCorr.cxx $(RMC_DIR)/StRefMultCorr.h
	$(CXX) $(CXXFLAGS_RMC) -c $(RMC_DIR)/StRefMultCorr.cxx -o $@
$(LIB_DIR)/CentralityMaker.o: $(RMC_DIR)/CentralityMaker.cxx $(RMC_DIR)/CentralityMaker.h
	$(CXX) $(CXXFLAGS_RMC) -c $(RMC_DIR)/CentralityMaker.cxx -o $@
$(LIB_DIR)/Param.o: $(RMC_DIR)/Param.cxx $(RMC_DIR)/Param.h
	$(CXX) $(CXXFLAGS_RMC) -c $(RMC_DIR)/Param.cxx -o $@
$(LIB_DIR)/HistManager.o: src/HistManager.cpp include/HistManager.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/HistManager.cpp -o $@
$(LIB_DIR)/kinematics.o: src/kinematics.cpp include/kinematics.h
	$(CXX) $(CXXFLAGS_CONFIG) -c src/kinematics.cpp -o $@

# libStCommon.so (helper classes: CentralityHelper, StPhiKKReconstruction, StNuclearIdHelper, ...)
$(LIB_DIR)/$(LIB_COMMON_NAME): $(LIB_DIR) $(COMMON_OBJS) $(TREE_VECTOR_DICT_OBJ) $(LIB_DIR)/libStarAnaConfig.so $(LIB_DIR)/$(LIB_RMC_NAME)
	$(CXX) $(LDFLAGS_MAKER) -o $@ $(COMMON_OBJS) $(TREE_VECTOR_DICT_OBJ) -L$(LIB_DIR) -lStarAnaConfig -lStRefMultCorr -Wl,-rpath,$(abspath $(LIB_DIR)) $(STAR_LDFLAGS) -lStEpdUtil $(ROOTLIBS)

$(LIB_DIR)/FemtoLambdaTreeDict.cxx: include/FemtoLambdaTreeTypes.h include/FemtoLambdaTreeLinkDef.h Makefile | $(LIB_DIR)
	rootcint -f $@ -c -Iinclude include/FemtoLambdaTreeTypes.h include/FemtoLambdaTreeLinkDef.h

$(TREE_VECTOR_DICT_OBJ): $(LIB_DIR)/FemtoLambdaTreeDict.cxx
	$(CXX) $(CXXFLAGS_MAKER) -I. -c $< -o $@

$(LIB_DIR)/common_%.o: $(COMMON_DIR)/%.cxx $(COMMON_DIR)/%.h | $(LIB_DIR)
	$(CXX) $(CXXFLAGS_MAKER) -c $< -o $@

# The EPD helper exposes its public interface from include/, rather than from
# the common implementation directory used by the generic rule above.
$(LIB_DIR)/common_FemtoEpdEventPlane.o: $(COMMON_DIR)/FemtoEpdEventPlane.cxx include/FemtoEpdEventPlane.h Makefile | $(LIB_DIR)
	$(CXX) $(CXXFLAGS_MAKER) -Isrc/third_party/yaml-cpp/include -c $< -o $@

# Lambda's strict YAML validation stays in compiled core objects. No KF flags/link dependency.
$(LIB_DIR)/StFemtoMaker.o $(LIB_DIR)/common_FemtoLambdaLegacy.o $(LIB_DIR)/common_FemtoNuclearDedxCalibration.o $(LIB_DIR)/common_FemtoNuclearPairPidSparse.o: CXXFLAGS_MAKER += -Isrc/third_party/yaml-cpp/include
$(LIB_DIR)/StFemtoMaker.o: include/FemtoLambdaProvider.h StMaker/common/FemtoLambdaLegacy.h include/FemtoLambdaPairGeometry.h include/FemtoNuclearPidPairQaCandidate.h include/FemtoCandidateEventStore.h include/FemtoCandidateEventStoreConfig.h include/FemtoLambdaReducedTree.h include/FemtoLambdaReducedTreeConfig.h include/FemtoEpdEventPlane.h StMaker/StFemtoMaker/StFemtoMaker.h
$(LIB_DIR)/common_FemtoLambdaLegacy.o: include/FemtoLambdaProvider.h include/FemtoLambdaPairGeometry.h $(COMMON_DIR)/NuclearIdDeDxVsMom.h $(COMMON_DIR)/FemtoNuclearDedxCalibration.h $(COMMON_DIR)/FemtoNuclearPairPidSparse.h include/FemtoNuclearPidPairQaCandidate.h
$(LIB_DIR)/common_FemtoNuclearDedxCalibration.o: $(COMMON_DIR)/NuclearIdDeDxVsMom.h

# Extra header-only dependency for nuclear ID calibration tables
$(LIB_DIR)/common_StNuclearIdHelper.o: $(COMMON_DIR)/NuclearIdDeDxVsMom.h

# KF-only PicoDst adapter; intentionally excluded from libStCommon.so
$(LIB_DIR)/kfhelper_%.o: $(KF_HELPER_DIR)/%.cxx $(KF_HELPER_HEADERS) $(KFP_HEADERS) include/cuts/KfParticleCutConfig.h Makefile | $(LIB_DIR)
	$(CXX) $(CXXFLAGS_KF_HELPER) -MMD -MP -c $< -o $@

# libStCommon / libStRefMultCorr: CentralityHelper of RefMultCorrEventSelection.
$(LIB_DIR)/libStKfParticleCommon.so: $(KF_HELPER_OBJS) $(LIB_DIR)/libKFParticle.so $(LIB_DIR)/libStarAnaConfig.so $(LIB_DIR)/$(LIB_COMMON_NAME)
	$(CXX) $(LDFLAGS_MAKER) -Wl,--no-undefined -o $@ $(KF_HELPER_OBJS) -L$(LIB_DIR) -lKFParticle -lStCommon -lStRefMultCorr -lStarAnaConfig -Wl,-rpath,$(abspath $(LIB_DIR)) $(STAR_LDFLAGS) -lStEvent -lStarRoot -lStBichsel $(ROOTLIBS)

# Per-maker compile + link (directory name == class name == lib basename)
define MAKER_RULE
$(LIB_DIR)/$(1).o: StMaker/$(1)/$(1).cxx StMaker/$(1)/$(1).h | $(LIB_DIR)
	$$(CXX) $$(MAKER_EXTRA_CXXFLAGS_$(1)) $$(CXXFLAGS_MAKER) -c $$< -o $$@

$(LIB_DIR)/lib$(1).so: $(LIB_DIR)/$(1).o $(LIB_DIR)/$(LIB_COMMON_NAME) $(LIB_DIR)/libStarAnaConfig.so $(LIB_DIR)/$(LIB_RMC_NAME) $$(MAKER_EXTRA_DEPS_$(1))
	$$(CXX) $$(LDFLAGS_MAKER) -o $$@ $$< -L$$(LIB_DIR) -lStarAnaConfig -lStRefMultCorr -lStCommon $$(MAKER_EXTRA_LDLIBS_$(1)) -Wl,-rpath,$$(abspath $$(LIB_DIR)) $$(STAR_LDFLAGS) $$(ROOTLIBS)
endef

$(foreach maker,$(MAKER_NAMES),$(eval $(call MAKER_RULE,$(maker))))

# Rebuild every auto-discovered KF Maker together after local header/flag changes.
$(foreach _kf,$(KF_MAKER_NAMES),$(eval $(LIB_DIR)/$(_kf).o: $(KFP_HEADERS) $(KF_HELPER_HEADERS) include/cuts/KfParticleCutConfig.h Makefile))
-include $(KFP_OBJS:.o=.d) $(KF_HELPER_OBJS:.o=.d) $(patsubst %,$(LIB_DIR)/%.d,$(KF_MAKER_NAMES))

clean:
	rm -f $(LIB_DIR)/*.o $(LIB_DIR)/*.so $(LIB_DIR)/kfp_*.d $(LIB_DIR)/kfhelper_*.d $(patsubst %,$(LIB_DIR)/%.d,$(KF_MAKER_NAMES))
	rm -f $(TEST_BINS) $(TEST_DEPS) $(TEST_KFP_FULL_CHAIN) $(TEST_KFP_PICO_ADAPTER) $(TEST_FEMTO_LAMBDA_PROVIDER)
	rm -rf $(YAML_CPP_BUILD)
