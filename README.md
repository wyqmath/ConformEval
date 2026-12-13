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
| Equilibrium flexibility | ATLAS residue RMSF | 1,415 training and 215 test proteins | Median within-protein Spearman ρ, raw and adjusted for secondary structure and solvent accessibility |
| Thermal response | mdCATH 320 K RMSF for training, ΔRMSF at 348–450 K for evaluation | 4,347 training and 509 test domains<br>3Di subset: 4,243 training and 505 test domains | Median within-domain partial ρ and paired gain over Local 41D |
| Thermal unfolding | mdCATH change in coil fraction from 320 to 450 K | 2,064 training and 509 test domains | Across-domain Spearman ρ and gain over Global 21D |
| Residue disorder | DisProt residue labels | 1,279 proteins, 391,718 labeled residues | Mean per-protein average precision (AP) and paired AP gain over AA-context 44D |
| Knot classification | KnotProt and unknotted PDB chains | 734 chains, 710 after excluding SPOUT | Chain-level AUROC |
| Knot-core occlusion | Core and equal-length flank windows omitted after encoding | 106 knotted chains | Mean flank-occluded knot probability minus core-occluded probability |
| Fold-switch localization | Long-range attention entropy or structural embedding shifts | 96 candidate pairs | Per-pair switch-region AUROC |
| Shared-contact preference | Shared and state-specific contacts | 78/96 full-length pairs, 66/96 for gap matching | Mean shared score minus the average of the two state-specific means |
| Fold coverage | 32 frames per sequence from both endpoint sequences | BioEmu2 96/96 pairs, AlphaFlow 94/96 | Best fixed-alignment TM-score per fold |
| Unique-contact recovery | Each state's own sequence ensemble | BioEmu2 83/96 pairs, AlphaFlow 82/96 | Best single-frame fraction of state-specific contacts recovered |
| Single-protein perturbations | Attention-message patching in RNase A, PYP, and BPTI, plus masked mutagenesis in PYP | 486 PDB entries, 92 PYP ¹H NMR sites, 399 directed BPTI residue pairs | Raw and distance-adjusted rank correlations with displacements, chemical shifts, or dynamics |
| Within-site stability | Masked log odds and signed unfolding ΔΔG for substitutions at the same site | 188 Tsuboyama domains and 22 condition-matched ProThermDB proteins | Ordering concordance for pairs differing by more than 0.50 kcal/mol |
| Environmental shifts | CoDNaS structures with identical sequences across ligand, temperature, or pH conditions | 196 proteins | Raw and length-adjusted Spearman ρ with median and maximum RMSD |
| Mutational tolerance | DisProt predictions and ProteinGym site scores | 23 proteins, 5,564 sites | Raw and geometry-stratified rank correlations |
| Pathogenicity and allostery | DisProt predictions and ClinVar or ASD annotations | ClinVar 433 proteins, 5,451 sites<br>ASD 21 proteins, 7,758 sites | Site fractions by disorder quartile and crude and geometry-stratified odds ratios |

**Sequence baselines** ([feature definitions](src/readers.py))

- **Local 41D** uses 20 one-hot indicators for the central residue, its normalized sequence position, and 20 amino acid frequencies in a centered 15-residue window clipped at the sequence ends.
- **AA-context 44D** extends Local 41D with an indicator for a nonstandard central residue, the fraction of nonstandard residues in the window, and the normalized distance to the nearer terminus.
- **Global 21D** combines the whole-chain frequencies of the 20 standard amino acids with `ln(1 + L)`, where `L` is the sequence length. The mdCATH Δcoil task uses `L` directly.
- **Global 22D** adds the whole-chain fraction of nonstandard residues to Global 21D with log-transformed length.

The thermal response analysis controls for independent 320 K RMSF and averages both replicate splits within each domain before taking the median. Gains over Local 41D give equal weight to each homology group.

Fold-switch localization covers all 96 pairs. Two required cropped inputs for sequence-only scores. With full-length ESM-2 inputs, 94, 72, 80, and 59 pairs were evaluable for DSSP change, Cα displacement ≥3 Å, Cα displacement ≥4 Å, and the joint criterion, respectively. The corresponding ESM-3 counts were 96, 74, 82, and 61. The joint criterion compares residues with a DSSP change and displacement ≥3 Å against residues with unchanged DSSP and displacement <2 Å. The shared-contact analysis compares the same 66 pairs before and after exact sequence-gap matching.

## Models

### Benchmark models

ConformEval evaluates 16 checkpoints. M and B denote millions and billions of parameters. See [readouts.tsv](configs/models/readouts.tsv) for software interfaces and attention-message patching layers.

| Model or checkpoint | Parameters | Input | Checkpoint and readout |
|---|---:|---|---|
| ESM-2 8M | 8M | Sequence | Layer 6 |
| ESM-2 35M | 35M | Sequence | Layer 12 |
| ESM-2 150M | 150M | Sequence | Layer 30 |
| ESM-2 650M | 650M | Sequence | Layer 33 |
| ESM-2 3B | 3B | Sequence | Layer 36 |
| ESMC 600M | 600M | Sequence | Layer 36 |
| ESMC 6B | 6.35B | Sequence | Final encoder state |
| ProteinGLM 3B | 2.83B | Sequence | Masked language model, layer 36 |
| LucaOne 5M6 | 1.58B | Protein sequence | 5.6 million training steps, protein stream layer 20 |
| ProGen3 762M | 762.9M | Sequence | Autoregressive model, hidden state 17 for probes. Attention entropy averages forward and reversed passes. |
| SaProt 650M | 650M | Amino acids paired with `#` or 3Di tokens | AF2 checkpoint, final encoder state |
| SaProt-T 760M | 760M | Amino acids paired with `#` or 3Di tokens and the fixed prompt `A protein` | Pinal structure-aware component, layer 33 |
| ProstT5 | 1.21B | Amino acids (`AA2fold`) or 3Di tokens (`fold2AA`) | Encoder only, final hidden state in FP16 |
| ESM-3 open small | 1.4B | Sequence with optional coordinates | Open small v1, residue embeddings |
| BioEmu2 | 512M | Sequence and UniRef30 alignment | Preview with EMA weights, 32 frames per sequence |
| AlphaFlow | 95M | Sequence and UniRef30 alignment | PDB base, 32 frames per sequence |

For SaProt and SaProt-T, `#` marks unknown structure in sequence-only mode. Structure-conditioned runs use Foldseek 3Di tokens.

### Built-in configurations

ESM-2 8M and ESM-2 650M share the ESM-2 adapter. The other 14 benchmark models require externally generated outputs. The third configuration is an example for ProtT5 XL, a different checkpoint from the ProstT5 encoder used in the benchmark.

| Model | Configuration | Dimensions |
|---|---|---:|
| [ESM-2 8M](https://github.com/facebookresearch/esm) | [esm2_8m.json](configs/models/esm2_8m.json) | 320 |
| [ESM-2 650M](https://github.com/facebookresearch/esm) | [esm2_650m.json](configs/models/esm2_650m.json) | 1,280 |
| [ProtT5 XL encoder](https://github.com/agemagician/ProtTrans) | [prott5.json](configs/models/prott5.json) | 1,024 |

Install the inference dependencies for ESM-2 or ProtT5. Choose the command for your model.

```bash
python -m pip install '.[esm2]'
python -m pip install '.[prott5]'
```

Model configurations select the checkpoint revision, layers, pooling, precision, and sequence window settings. Inference uses CPU float32 by default. The default window contains up to 1,022 residues with a 128-residue overlap. Overlapping residue vectors are averaged at their sequence coordinates before pooling; special and padding tokens are excluded. Set `long_sequence.policy` to `reject` to reject sequences longer than the configured window.

For another encoder, follow [representation_archive.py](examples/representation_archive.py) to supply an external feature archive. Each archive contains one NPZ file per sequence and a JSON index recording sequence IDs, lengths, model revision, layers, dimensions, pooling, extraction settings, and filenames. New archives include SHA-256 hashes for each sequence and NPZ file. Residue vectors use one-based sequence coordinates. The introductory example uses [training.json](configs/training.json).

## Data

[Download ConformEval-data.zip](https://zenodo.org/records/25128405/files/ConformEval-data.zip?download=1) (23.11 MB) from [Zenodo](https://zenodo.org/records/25128405).

```bash
curl --fail --location 'https://zenodo.org/records/25128405/files/ConformEval-data.zip?download=1' --output ConformEval-data.zip
unzip -q ConformEval-data.zip -d datasets
```

The archive contains nine task directories under `datasets/ConformEval-data/`. Its `README.md` describes the labels and splits. The 96 candidate pairs in `fold_switching/` support switch-region localization and contact analysis with [conformeval.analysis](src/analysis.py).

Pass the `knot_presence/` or `disorder/` directory to `--data-dir` for input preparation and training. With this archive, `conformeval-evaluate` defaults to `KNOT-PRESENCE`. Disorder scoring uses `--task-dir datasets/ConformEval-data/disorder`.

The Colab tutorial downloads the same dataset and runs both knot controls by default. Set `FULL_BENCHMARK=False` for a 20-chain synthetic example without the controls.

For legacy fold-switch ranking, use `--task FS-L2-grouped-PU-ranking` with the [original archive](https://doi.org/10.5281/zenodo.23449438) (3.85 MB). Keep the two archives in separate directories.

The [synthetic examples](examples/) share one FASTA file. Their tab-separated sample tables mark `data_kind` as `synthetic` and require `--example`.

## Evaluation

Knot classification and disorder prediction use five outer folds by homology group and three inner folds for parameter selection. Preprocessing is fitted on training data only. Disorder evaluation masks unannotated residues. For 1,202 DisProt proteins with matched AlphaFold DB v6 structures, we compared sequence-only and structure-based inputs for SaProt 650M, ProstT5, and ESM-3 open small. The knot cohort includes 112 knotted chains and 622 unknotted controls. Excluding 24 SPOUT-linked chains leaves 88 knotted chains and the same controls.

The scorers evaluate held-out predictions in TSV format. See [predictions/](examples/predictions/) for examples and model metadata.

For the knot and disorder classifiers, choose the representation layer before fitting. With an ESM-2 650M archive, for example, pass `--layer 33` and the appropriate `--config` to `conformeval-fit-readers`. Both configurations use class-balanced logistic regression and select C by inner validation.

| Task | Configuration | C values (powers of ten) | Sequence baselines |
|---|---|---|---|
| Knot presence | [training_knot.json](configs/training_knot.json) | 10⁻⁴ to 1 | Global 22D |
| Residue disorder | [training_disorder.json](configs/training_disorder.json) | 10⁻⁴ to 10² | Local 41D, AA-context 44D |

The tutorial first searches layers 3 and 6 with two C values. For the knot controls, it fixes ESM-2 8M at layer 6 and uses the knot configuration above. It refits classifiers on 734 and 710 chains and compares core and flank occlusion on 106 chains using the full cohort’s held-out predictions and classifiers. The 8M scores illustrate the procedure. Matched structure comparisons require external structural inputs.

The scorers check sample identities, prediction coverage, folds, coordinates, and label masks. Confidence intervals resample groups from the saved predictions and exclude uncertainty from model refitting or dataset selection. The knot and disorder evaluations use retrospective grouped cross-validation.

An earlier audit of the broader source collection found 37 incomplete PDB chain identifiers. Fourteen listed only a PDB entry, and 23 listed only a chain name from a multi-chain record. In the released knot and disorder datasets, we found no overlap in group IDs or exact sequences across outer folds or across inner folds within each training set. Related proteins from the same family may still occur in different folds.

[`conformeval.analysis`](src/analysis.py) takes prepared inputs. Use `conformeval-extract` for embeddings from the [built-in configurations](#built-in-configurations). **External** marks inputs that require other tools or direct model access.

| Analysis | Zenodo inputs | Compute or supply separately | Functions |
|---|---|---|---|
| Flexibility and thermal response | `atlas/` and `mdcath/` sequences, RMSF, Δcoil, groups and splits | Residue features for RMSF, domain features for Δcoil and 320 K predictions for thermal transfer. For ATLAS, use all residues for raw RMSF correlations and only residues with both `ss3` (H and E indicators) and `rsa` for adjusted correlations. **External** 3Di tokens and embeddings for structure-conditioned runs only. | `ridge_probe`, `thermal_response`, `rank_correlation` |
| Knot-core occlusion | `knot_presence/` sequences, folds and `windows.tsv` | Residue embeddings and a probability function from the classifier trained without the chain’s group, as in Colab. | `occlusion_shift` |
| Fold-switch localization | `fold_switching/` paired sequences and `labels.tsv` | **External** attention maps or structure–sequence embedding shifts. Align scores from both endpoints to the labeled positions. | `attention_entropy`, `localization_auc` |
| Shared-contact preference | `fold_switching/contacts.tsv.gz` positions and classes | **External** contact or attention scores and reference structures. Compute distances and sequence gaps in both states. | `shared_preference` |
| Ensemble recovery | `fold_switching/` pair IDs and state-specific contacts | **External** reference structures and BioEmu2 or AlphaFlow frames. Supply aligned Cα coordinates, full reference length and per-frame distances for unique contacts. | `fixed_tm`, `ensemble_recovery` |
| Single-protein perturbations | `single_protein/` PDB IDs and measurements | **External** masked log probabilities and wild-type indices for mutagenesis, clean and corrupted attention messages and the corrupted output for patching. | `mutagenesis`, `patch_message` |
| Within-site stability | `stability/` sequences, substitution pairs and groups | **External** masked log odds by sample, one-based position and alternate amino acid. | `within_site` |
| Environmental shifts | `codnas/` sequences, targets, folds and RMSD contrasts | Whole-chain features or pooled embeddings. For each accession and condition contrast in `codnas/contrasts.tsv`, take the median out-of-fold prediction and median sequence length across the listed `sample_ids`. Correlate these median predictions with RMSD separately for each contrast. | `codnas_probe`, `rank_correlation` |
| Site transfer | `disorder/` folds and `site_transfer/` labels and geometry strata | Within each protein, divide each out-of-fold disorder score’s rank (average ties) by the number of scored sites. Then match by accession, position and wild-type residue. | `site_transfer` |

The [Global 21D example](examples/benchmark_baselines.py) fits baselines using `mdcath/` and `codnas/` from the 2026.12.12 archive. The example reports CoDNaS prediction error (RMSE). The CoDNaS probes predict 1 − minimum pairwise TM-score using grouped five-fold cross-validation on 6,776 sequences. The study compares out-of-fold predictions with median and maximum RMSD in 196 proteins.

We transferred out-of-fold DisProt predictions to ProteinGym, ClinVar, and ASD without refitting. For ClinVar and ASD, we compared the top within-protein disorder quartile with the lower three using unadjusted Fisher odds ratios and geometry-stratified Cochran–Mantel–Haenszel odds ratios.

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
