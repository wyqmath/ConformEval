# ConformEval: Benchmarking Conformational Plasticity in Protein Language Models

ConformEval evaluates 16 pretrained models on local flexibility and disorder, protein knots, fold switching, and folding stability. The command-line tools extract representations, train predictors, and score the three tasks in the original data archive. The [analysis module](src/analysis.py) provides additional readouts for the study. Some analyses require externally generated representations or coordinates.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23449438.svg)](https://doi.org/10.5281/zenodo.23449438)

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/wyqmath/ConformEval/blob/main/examples/notebooks/ConformEval_tutorial.ipynb)

## Quick start

Use Python 3.9 or later to run the synthetic scoring example:

```bash
git clone -c core.autocrlf=false https://github.com/wyqmath/ConformEval.git
cd ConformEval
python -m pip install .
conformeval-evaluate --example --output-dir runs/knot-example
```

The score is written to `runs/knot-example/metrics.json`. The [ConformEval tutorial](examples/notebooks/ConformEval_tutorial.ipynb) covers data download, representation extraction, predictor training, and scoring, using [ESM-2 8M](https://github.com/facebookresearch/esm) as an example model.

## Tasks

| Task | Input | Samples | Metric |
|---|---|---:|---|
| Knot presence | Protein sequence | 734 | AUROC ↑ |
| Fold-switch ranking (legacy) | Confirmed cases and unlabeled background sequences | See archive | Mean positive rank percentile ↓ |
| Residue disorder | Protein sequence and residue labels | 1,279 records | Mean protein AP ↑ |

Knot presence includes 112 knotted and 622 unknotted samples. Disorder includes 391,718 labeled residues: 73,766 experimental disorder labels, 35 direct ordered labels, and 317,917 positions observed in experimental PDB structures. Unknown positions remain masked.

The legacy ranking task scores sequences against an unlabeled background. Figure 4 examines switching regions and structural contacts in a cohort of 96 candidate pairs. The ranking command cannot reproduce those analyses.

## Models

The [model list](configs/models/readouts.tsv) gives the inputs and readouts for the 16 checkpoints in Table S9. The table below lists the built-in adapters. The ProtT5 example uses a different checkpoint from ProstT5 in Table S9.

| Model | Configuration | Dimensions | Small three-task example | Tests on archived datasets |
|---|---|---:|---|---|
| [ESM-2 8M](https://github.com/facebookresearch/esm) | [esm2_8m.json](configs/models/esm2_8m.json) | 320 | Tested | All three tasks |
| [ESM-2 650M](https://github.com/facebookresearch/esm) | [esm2_650m.json](configs/models/esm2_650m.json) | 1,280 | Tested | Refitting with the new adapter: Not tested |
| [ProtT5 XL encoder](https://github.com/agemagician/ProtTrans) | [prott5.json](configs/models/prott5.json) | 1,024 | Tested | Not tested |

Install the inference dependencies for your model:

```bash
python -m pip install '.[esm2]'
# For ProtT5:
python -m pip install '.[prott5]'
```

Model configurations select the checkpoint revision, layers, pooling, precision, and sequence window settings. Inference uses CPU float32 by default. The default window contains up to 1,022 residues with a 128-residue overlap. Overlapping residue vectors are averaged at their sequence coordinates before pooling; special and padding tokens are excluded. Set `long_sequence.policy` to `reject` to reject sequences longer than the configured window.

For another encoder, follow [representation_archive.py](examples/representation_archive.py) to supply an external feature archive. Each archive contains one NPZ file per sequence and a JSON index recording sequence IDs, lengths, model revision, layers, dimensions, pooling, extraction settings, and filenames. New archives include SHA-256 hashes for each sequence and NPZ file. Residue vectors use one-based sequence coordinates. The tutorial uses [training.json](configs/training.json).

## Data

[Download ConformEval-data.zip](https://zenodo.org/records/23449438/files/ConformEval-data.zip?download=1) (3.85 MB) from [Zenodo](https://zenodo.org/records/23449438).

```bash
curl --fail --location 'https://zenodo.org/records/23449438/files/ConformEval-data.zip?download=1' --output ConformEval-data.zip
unzip -q ConformEval-data.zip -d datasets
```

The archive extracts into `datasets/ConformEval-data/` with `knot_presence/`, `fold_switching/`, and `disorder/` directories. Each task includes `sequences.fasta`, `samples.tsv`, `test_splits.tsv`, and `validation_splits.tsv`; disorder also includes `labels.tsv`. The source register is `sources.tsv`.

The evaluator reads these task directories directly. Pass a task directory to `--data-dir` for input preparation and training, or the `ConformEval-data` directory to score both sequence-level tasks. Disorder scoring uses `--task-dir datasets/ConformEval-data/disorder`.

Tables use tab-separated UTF-8 text. Residue coordinates are one-based positions in the declared sequence. The [example inputs](examples/) use the same table formats, with one shared FASTA file for their synthetic sequences. Their sample tables mark `data_kind` as `synthetic` and require `--example`. Benchmark tables omit this column or use `benchmark`.

## Evaluation

Knot detection uses AUROC over chain-level predictions. Fold-switch ranking measures each held-out confirmed case's rank percentile within its test pool; the background is unlabeled and has no verified negative labels. Disorder scores known reference positions, calculates average precision for each protein record, and averages across records. The reported SD describes AP across the evaluated records and uses `ddof=0`.

Knot and disorder tasks use five outer folds. Legacy ranking uses ten. In each outer training set, three inner folds guide parameter selection. Preprocessing uses training data only. The scorers evaluate held-out predictions in TSV format. See [predictions/](examples/predictions/) for examples and model metadata.

For the whole-chain and residue classifiers in Figure 3, choose the representation layer before fitting. With an ESM-2 650M archive, for example, pass `--layer 33` and the appropriate `--config` to `conformeval-fit-readers`. Both configurations use class-balanced logistic regression and select C by inner validation.

| Task | Configuration | C values (powers of ten) | Sequence baselines |
|---|---|---|---|
| Knot presence | [training_knot.json](configs/training_knot.json) | 10⁻⁴ to 1 | Global 22D |
| Residue disorder | [training_disorder.json](configs/training_disorder.json) | 10⁻⁴ to 10² | Local 41D, AA-context 44D |

The two configurations cover the full cohorts. The SPOUT exclusion, knot-core perturbations and matched structure comparisons require additional inputs. The ESM-2 8M tutorial retains its own layer search and two-value C grid.

The scorers check sample identities, prediction coverage, folds, coordinates, and label masks. Confidence intervals resample groups from the saved predictions and exclude uncertainty from model refitting or dataset selection. The current splits support retrospective grouped-development evaluation. Complete biological-family independence has not been established; the source group audit has 37 unresolved PDB-key gaps.

For the additional analyses, import `conformeval.analysis`. The [tests](tests/test_analysis.py) illustrate the array inputs, masks and coordinate conventions.

| Analysis | Functions |
|---|---|
| Flexibility and thermal response | `ridge_probe`, `thermal_response`, `rank_correlation` |
| Knot-core occlusion | `occlusion_shift` |
| Fold switching | `attention_entropy`, `localization_auc`, `shared_preference`, `fixed_tm`, `ensemble_recovery` |
| Single-protein perturbations | `mutagenesis`, `patch_message` |
| Stability, environmental shifts and site transfer | `within_site`, `codnas_probe`, `site_transfer` |

The [Global 21D example](examples/benchmark_baselines.py) fits the mdCATH Δcoil and CoDNaS baselines. It takes a task directory with `sequences.fasta` and `samples.tsv` containing the targets and fixed folds. These two directories are outside the original three-task archive.

## Repository layout

```text
ConformEval/
├── README.md
├── LICENSE
├── pyproject.toml
├── src/
├── tests/
├── configs/
│   ├── models/
│   │   ├── esm2_8m.json
│   │   ├── esm2_650m.json
│   │   ├── prott5.json
│   │   └── readouts.tsv
│   ├── training.json
│   ├── training_knot.json
│   ├── training_disorder.json
│   └── scoring.json
└── examples/
    ├── sequences.fasta
    ├── knot_presence/
    ├── fold_switching/
    ├── disorder/
    ├── predictions/
    ├── benchmark_baselines.py
    ├── representation_archive.py
    └── notebooks/
        └── ConformEval_tutorial.ipynb
```

The examples contain 30 synthetic sequences, 20 knot samples, 20 ranking items, and 554 labeled residue positions. Their scores demonstrate the software interface. The [external-model example](examples/representation_archive.py) generates NumPy features in the format accepted by the trainer.

## Sources and license

Sequences and annotations come from [UniProt](https://www.uniprot.org/), [DisProt](https://disprot.org/), [RCSB PDB/SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/), and KnotProt-derived annotations. Fold-switch cases follow [Porter and Looger (2018)](https://doi.org/10.1073/pnas.1800168115). The downloaded dataset's `sources.tsv` records references, source versions, and reuse terms. KnotProt redistribution terms and the original scored-label source snapshot remain unresolved.

[MIT](LICENSE) covers the software. Source-specific data reuse terms are recorded in `ConformEval-data/sources.tsv` inside the [dataset ZIP](https://zenodo.org/records/23449438/files/ConformEval-data.zip?download=1).
