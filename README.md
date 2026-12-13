# ConformEval: Benchmarking Conformational Plasticity in Protein Language Models

ConformEval benchmarks protein conformational plasticity across 16 pretrained models spanning sequence encoders, structure-conditioned encoders, and ensemble generators. The command-line tools extract representations, train predictors, and score predictions. The [analysis module](src/analysis.py) provides functions for the assays below. Some require external representations, attention maps, or generated structures.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25128405.svg)](https://doi.org/10.5281/zenodo.25128405)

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
| Equilibrium flexibility (Fig. 2A–B) | ATLAS residue RMSF | 1,415 training and 215 test proteins | Median within-protein Spearman ρ, raw and adjusted for secondary structure and solvent accessibility |
| Thermal response (Fig. 2C–D) | mdCATH 320 K RMSF for training, ΔRMSF at 348–450 K for evaluation | 4,347 training and 509 test domains<br>3Di subset: 4,243 training and 505 test domains | Median within-domain partial ρ and paired gain over Local 41D |
| Thermal unfolding (Fig. 2E–F) | mdCATH change in coil fraction from 320 to 450 K | 2,064 training and 509 test domains | Across-domain Spearman ρ and gain over Global 21D |
| Residue disorder (Fig. 3A–C) | DisProt residue labels | 1,279 proteins, 391,718 labeled residues | Mean per-protein average precision (AP) and paired AP gain over AA-context 44D |
| Knot classification (Fig. 3D–F) | KnotProt and unknotted PDB chains | 734 chains, 710 after excluding SPOUT | Chain-level AUROC |
| Knot-core occlusion (Fig. 3G–H) | Core and equal-length flank windows omitted after encoding | 106 knotted chains | Mean flank-occluded knot probability minus core-occluded probability |
| Fold-switch localization (Fig. 4B–C) | Long-range attention entropy or structural embedding shifts | 96 candidate pairs | Per-pair switch-region AUROC |
| Shared-contact preference (Fig. 4D–F, I) | Shared and state-specific contacts | 78/96 full-length pairs, 66/96 for gap matching | Mean shared score minus the average of the two state-specific means |
| Fold coverage (Fig. 4G) | 32 frames per sequence from both endpoint sequences | BioEmu2 96/96 pairs, AlphaFlow 94/96 | Best fixed-alignment TM-score per fold |
| Unique-contact recovery (Fig. 4H) | Each state's own sequence ensemble | BioEmu2 83/96 pairs, AlphaFlow 82/96 | Best single-frame fraction of state-specific contacts recovered |
| Single-protein perturbations (Fig. 5) | Attention-message patching in RNase A, PYP, and BPTI, plus masked mutagenesis in PYP | 486 PDB entries, 92 PYP ¹H NMR sites, 399 directed BPTI residue pairs | Raw and distance-adjusted rank correlations with displacements, chemical shifts, or dynamics |
| Within-site stability (Fig. 6A) | Masked log odds and signed unfolding ΔΔG for substitutions at the same site | 188 Tsuboyama domains and 22 condition-matched ProThermDB proteins | Ordering concordance for pairs differing by more than 0.50 kcal/mol |
| Environmental shifts (Fig. 6B–C) | CoDNaS structures with identical sequences across ligand, temperature, or pH conditions | 196 proteins | Raw and length-adjusted Spearman ρ with maximum RMSD (Fig. 6C) |
| Mutational tolerance (Fig. 6D) | DisProt predictions and ProteinGym site scores | 23 proteins, 5,564 sites | Raw and geometry-stratified rank correlations |
| Pathogenicity and allostery (Fig. 6E–F) | DisProt predictions and ClinVar or ASD annotations | ClinVar 433 proteins, 5,451 sites<br>ASD 21 proteins, 7,758 sites | Site fractions by disorder quartile and crude and geometry-stratified odds ratios |

Figure 2C controls for independent 320 K RMSF and averages both replicate splits within each domain before taking the median. Figure 2D weights homology groups equally when averaging gains over Local 41D.

Figure 4B includes all 96 pairs. Two required cropped inputs for sequence-only scores. In Figure 4C, the evaluable counts out of 96 for DSSP change, Cα displacement ≥3 Å, Cα displacement ≥4 Å, and the joint criterion were 94, 72, 80, and 59 for full-length ESM-2 and 96, 74, 82, and 61 for ESM-3, respectively. Figure 4I compares the same 66 pairs before and after exact sequence-gap matching.

## Models

The [model list](configs/models/readouts.tsv) gives the inputs and readouts for the 16 checkpoints in Table S9. The table below lists the built-in adapters. The ProtT5 example uses a different checkpoint from ProstT5 in Table S9.

| Model | Configuration | Dimensions | Synthetic examples | Tests on the original archive |
|---|---|---:|---|---|
| [ESM-2 8M](https://github.com/facebookresearch/esm) | [esm2_8m.json](configs/models/esm2_8m.json) | 320 | Tested | All three original tasks |
| [ESM-2 650M](https://github.com/facebookresearch/esm) | [esm2_650m.json](configs/models/esm2_650m.json) | 1,280 | Tested | Refitting with the new adapter: Not tested |
| [ProtT5 XL encoder](https://github.com/agemagician/ProtTrans) | [prott5.json](configs/models/prott5.json) | 1,024 | Tested | Not tested |

Install the inference dependencies for ESM-2 or ProtT5. Choose the command for your model.

```bash
python -m pip install '.[esm2]'
python -m pip install '.[prott5]'
```

Model configurations select the checkpoint revision, layers, pooling, precision, and sequence window settings. Inference uses CPU float32 by default. The default window contains up to 1,022 residues with a 128-residue overlap. Overlapping residue vectors are averaged at their sequence coordinates before pooling; special and padding tokens are excluded. Set `long_sequence.policy` to `reject` to reject sequences longer than the configured window.

For another encoder, follow [representation_archive.py](examples/representation_archive.py) to supply an external feature archive. Each archive contains one NPZ file per sequence and a JSON index recording sequence IDs, lengths, model revision, layers, dimensions, pooling, extraction settings, and filenames. New archives include SHA-256 hashes for each sequence and NPZ file. Residue vectors use one-based sequence coordinates. The tutorial uses [training.json](configs/training.json).

## Data

[Download ConformEval-data.zip](https://zenodo.org/records/25128405/files/ConformEval-data.zip?download=1) (23.11 MB) from [Zenodo](https://zenodo.org/records/25128405).

```bash
curl --fail --location 'https://zenodo.org/records/25128405/files/ConformEval-data.zip?download=1' --output ConformEval-data.zip
unzip -q ConformEval-data.zip -d datasets
```

The archive contains nine task directories under `datasets/ConformEval-data/`. Its `README.md` describes the labels and splits. The `fold_switching/` directory contains the 96 candidate pairs for Figure 4.

Pass the `knot_presence/` or `disorder/` directory to `--data-dir` for input preparation and training. For knot scoring, specify `--task KNOT-PRESENCE`. Disorder scoring uses `--task-dir datasets/ConformEval-data/disorder`.

The Colab tutorial downloads the [original three-task archive](https://doi.org/10.5281/zenodo.23449438) (3.85 MB) automatically. Use that archive for legacy fold-switch ranking. Extract the two archives into separate directories.

The [synthetic examples](examples/) share one FASTA file. Their tab-separated sample tables mark `data_kind` as `synthetic` and require `--example`.

## Evaluation

Figure 3 uses five outer folds by homology group and three inner folds for parameter selection. Preprocessing is fitted on training data only. Disorder evaluation masks unannotated residues. The paired structure comparison in Table S2 uses 1,202 proteins with matched structures. The knot cohort includes 112 knotted chains and 622 unknotted controls. Excluding 24 SPOUT-linked chains leaves 88 knotted chains and the same controls.

The scorers evaluate held-out predictions in TSV format. See [predictions/](examples/predictions/) for examples and model metadata.

For the whole-chain and residue classifiers in Figure 3, choose the representation layer before fitting. With an ESM-2 650M archive, for example, pass `--layer 33` and the appropriate `--config` to `conformeval-fit-readers`. Both configurations use class-balanced logistic regression and select C by inner validation.

| Task | Configuration | C values (powers of ten) | Sequence baselines |
|---|---|---|---|
| Knot presence | [training_knot.json](configs/training_knot.json) | 10⁻⁴ to 1 | Global 22D |
| Residue disorder | [training_disorder.json](configs/training_disorder.json) | 10⁻⁴ to 10² | Local 41D, AA-context 44D |

The two configurations cover the full cohorts. The SPOUT exclusion, knot-core perturbations and matched structure comparisons require additional inputs. The ESM-2 8M tutorial retains its own layer search and two-value C grid.

The scorers check sample identities, prediction coverage, folds, coordinates, and label masks. Confidence intervals resample groups from the saved predictions and exclude uncertainty from model refitting or dataset selection. The current splits support retrospective grouped-development evaluation. Complete biological-family independence has not been established. The source group audit has 37 unresolved PDB-key gaps.

For the additional analyses, import `conformeval.analysis`.

| Analysis | Functions |
|---|---|
| Flexibility and thermal response | `ridge_probe`, `thermal_response`, `rank_correlation` |
| Knot-core occlusion | `occlusion_shift` |
| Fold switching | `attention_entropy`, `localization_auc`, `shared_preference`, `fixed_tm`, `ensemble_recovery` |
| Single-protein perturbations | `mutagenesis`, `patch_message` |
| Stability, environmental shifts and site transfer | `within_site`, `codnas_probe`, `site_transfer` |

The [Global 21D example](examples/benchmark_baselines.py) fits baselines using `mdcath/` and `codnas/` from the 2026.12.12 archive. The example reports CoDNaS prediction error (RMSE). The CoDNaS probes predict 1 − minimum pairwise TM-score using grouped five-fold cross-validation on 6,776 sequences. The study compares out-of-fold predictions with median and maximum RMSD in 196 proteins. Figure 6C shows maximum RMSD.

For Figure 6D–F, the study transfers out-of-fold DisProt predictions without refitting. Figure 6F compares the top within-protein disorder quartile with the lower three using unadjusted Fisher odds ratios and geometry-stratified Cochran–Mantel–Haenszel odds ratios.

## Repository layout

```text
ConformEval/
├── README.md
├── LICENSE
├── pyproject.toml
├── src/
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

The synthetic examples illustrate the software interface. The [external-model example](examples/representation_archive.py) generates NumPy features in the format accepted by the trainer.

## Sources and license

Sources of sequences and annotations include [UniProt](https://www.uniprot.org/), [DisProt](https://disprot.org/), [RCSB PDB/SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/), and KnotProt-derived annotations. Fold-switch cases follow [Porter and Looger (2018)](https://doi.org/10.1073/pnas.1800168115). The downloaded dataset's `sources.tsv` records references, source versions, and reuse terms. KnotProt redistribution terms and the original scored-label source snapshot remain unresolved.

[MIT](LICENSE) covers the software. Source-specific data reuse terms are recorded in `ConformEval-data/sources.tsv` inside the [dataset ZIP](https://zenodo.org/records/25128405/files/ConformEval-data.zip?download=1).
