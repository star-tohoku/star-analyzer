# hypernucleus_kf: selection and peaks of KFParticle hypernuclei, outside the Maker

The candidates come from `StCandidateFemtoMaker` with `KfParticleCandidateSource` and `reconstructHypernuclei: true`
in the kf YAML (see `StMaker/kfparticle/README.md`, "Opt-in hypernuclei"). The Maker keeps every valid Finder
candidate in the candidate trees `candidates_h3l`, `candidates_h4l`, `candidates_he4l`, `candidates_he5l` (with the Pico
track indices of the daughters; the `_trees` job also writes `candidates_lambda`, `candidates_he3`, `candidates_he4`).
All selections are made here.

| File | Content |
|---|---|
| `HypernucleusPeak.C` | selection (cut flow), mass before and after it; for the three-body species (⁴ΛHe → ³He p π⁻, ⁵ΛHe → ⁴He p π⁻) m(pπ⁻), k*(nucleus, pπ⁻) with the measured m(pπ⁻) and with m(pπ⁻) = M_Λ, and M vs m(pπ⁻), in the signal window and both sidebands |

Configuration, all from the mainconf of the tree job (`main_auau3p85_anaCandidateFemto_hypernucleusKF_production.yaml`:
one pass, hypernucleus trees only; or `_trees.yaml`: pair stage on the stores of `_candidateStore.yaml`):

| mainconf key | Content |
|---|---|
| `candidateFemto` | the Maker YAML of the tree job: mass axes, signal windows, sidebands, daughter masses (first = nucleus), Λ `pdgMass` |
| `hypernucleusPeak` | `config/cuts/hypernucleus/`: `selectedSpecies`, `kstarAxis`, `protonPionMassAxis`, and per species the cuts (every key required, unknown keys rejected; the file documents them) |

```bash
bash script/singularity_root_batch.sh <mainconf> root4star -b -q -l \
  'analysis/run_hypernucleusPeak.C("<job>.tree.root","<absolute mainconf>","<out/prefix>")'
```
Output: `<prefix>.root` (histograms) and `<prefix>.pdf` (one page per species). No fit and no background subtraction
yet.

Planned: matching of the ⁵ΛHe (p, π⁻, ⁴He) tracks to the Λ–⁴He pairs of the CF
reduced trees by (runId, eventId, Pico track index); the contribution to the CF at the lowest k*; a toy of the
⁵ΛHe → ⁴He p π⁻ kinematics.
