import argparse
import hashlib
from pathlib import Path
import warnings

import numpy as np
from conformeval.analysis import ALPHAS, codnas_probe, rank_correlation, ridge_probe
from conformeval.datasets import parse_fasta, read_table, write_tsv
from conformeval.readers import global_features
from conformeval.runtime import RunRecord, file_sha256, json_write


def run(task, directory, record):
    record.track(Path(__file__))
    for name in ("sequences.fasta", "samples.tsv"):
        record.track(directory / name)
    sequences = parse_fasta(directory / "sequences.fasta")
    samples = read_table(directory / "samples.tsv")
    ids = [r["sample_id"] for r in samples]
    if set(ids) != set(sequences) or len(set(ids)) != len(ids) or "" in ids:
        raise ValueError("sample and sequence identities differ")
    record.data["sequence_sha256"] = {
        i: hashlib.sha256(sequences[i].encode()).hexdigest() for i in ids
    }
    if task == "mdcath":
        samples = [r for r in samples if r["delta_coil"] != ""]
    groups = np.array([r["group_id"] for r in samples])
    X = np.stack(
        [
            global_features(sequences[r["sample_id"]], raw_length=(task == "mdcath"))
            for r in samples
        ]
    )
    if len(
        set((sequences[r["sample_id"]], r["group_id"].strip()) for r in samples)
    ) != len(set(sequences[r["sample_id"]] for r in samples)):
        raise ValueError("identical sequence assigned to multiple groups")
    if task == "mdcath":
        if {r["split"] for r in samples} != {"train", "test"}:
            raise ValueError("expected train and test splits")
        train = np.array([r["split"] == "train" for r in samples])
        y = np.array([float(r["delta_coil"]) for r in samples])
        val = [int(r["coil_validation_fold"]) for r in samples if r["split"] == "train"]
        pred, model, losses = ridge_probe(
            X[train], y[train], groups[train], X[~train], groups[~train], val
        )
        models = {"train": model}
        test = [r for r in samples if r["split"] == "test"]
        metrics = {
            "spearman": rank_correlation(pred, y[~train]),
            "validation_mse": losses,
        }
        record.data["excluded_missing_coil"] = len(ids) - len(samples)
    else:
        test = samples
        y = np.array([float(r["one_minus_min_tm"]) for r in samples])
        folds = [int(r["test_fold"]) for r in samples]
        val = [[int(r[f"validation_{k}"]) for k in range(5)] for r in samples]
        pred, models = codnas_probe(X, y, groups, folds, val)
        metrics = {"oof_rmse": float(np.sqrt(np.mean((pred - y) ** 2)))}
    metrics["n"] = len(test)
    metrics["selected_alpha"] = {str(k): m[-1].alpha for k, m in models.items()}
    for k, m in models.items():
        np.savez_compressed(
            record.output / f"fit_{k}.npz",
            coef=m[-1].coef_,
            intercept=m[-1].intercept_,
            mean=m[0].mean_,
            scale=m[0].scale_,
            alpha=m[-1].alpha,
        )
    write_tsv(
        record.output / "predictions.tsv",
        ["sample_id", "score"],
        [dict(sample_id=r["sample_id"], score=float(s)) for r, s in zip(test, pred)],
    )
    for path, digest in record.data["input_sha256"].items():
        if file_sha256(Path(path)) != digest:
            raise ValueError("input changed during training")
    json_write(record.output / "metrics.json", metrics)
    print(metrics)


if __name__ == "__main__":
    p = argparse.ArgumentParser(
        description="Fit the two Global 21D baselines from samples.tsv and sequences.fasta."
    )
    p.add_argument("--task", choices=["mdcath", "codnas"], required=True)
    p.add_argument(
        "--data-dir",
        type=Path,
        required=True,
        help="Task directory with split and label columns",
    )
    p.add_argument("--output-dir", type=Path, required=True)
    args = p.parse_args()
    with RunRecord(
        args.output_dir.resolve(),
        dict(
            task=args.task,
            alpha_grid=ALPHAS,
            baseline="Global 21D",
            selection="validation MSE",
        ),
    ) as record:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                run(args.task, args.data_dir, record)
            finally:
                record.data["warnings"] = [
                    {"type": w.category.__name__, "message": str(w.message)}
                    for w in caught
                ]
