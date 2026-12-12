"""Numerical readouts for aligned inputs. Remove padding and special tokens first."""

from collections import defaultdict

import numpy as np
from scipy.stats import rankdata
from sklearn.linear_model import Ridge
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ALPHAS = (0.1, 1, 10, 100, 1000, 10000, 100000)


def _array(values, ndim):
    a = np.asarray(values, dtype=float)
    if a.ndim != ndim or not a.size or not np.isfinite(a).all():
        raise ValueError(f"expected a finite nonempty {ndim}D array")
    return a


def _columns(*arrays):
    values = [_array(x, 1) for x in arrays]
    if len({len(a) for a in values}) != 1:
        raise ValueError("unmatched coordinates")
    return values


def rank_correlation(score, target, *controls):
    """Spearman or partial Spearman on one complete set of mapped positions.

    Pass RSA and binary helix and strand indicators for ATLAS, chain length
    for CoDNaS, or reference distance for single-protein comparisons.
    """
    x, y, *cov = [rankdata(a) for a in _columns(score, target, *controls)]
    design = np.column_stack([np.ones(len(x)), *cov])
    if len(x) - np.linalg.matrix_rank(design) < 2:
        raise ValueError("insufficient residual degrees of freedom")
    both = np.column_stack((x, y))
    residual = both - design @ np.linalg.lstsq(design, both, rcond=None)[0]
    if np.min(np.linalg.norm(residual, axis=0)) < 1e-10:
        raise ValueError("constant residual ranks")
    return float(np.corrcoef(residual.T)[0, 1])


def _groups(labels):
    values = np.asarray(labels, dtype=object)
    if values.ndim != 1:
        raise ValueError("expected one group ID per observation")
    result = np.array([str(i).strip() for i in values])
    if any(v.lower() in {"", "none", "nan"} for v in result):
        raise ValueError("missing group ID")
    return result


def ridge_probe(train_x, train_y, train_groups, test_x, test_groups, validation=None):
    """Fit ATLAS at alpha 100 or use five supplied mdCATH validation folds.

    Expand group and fold IDs to rows before fitting residue-level probes.
    Returns held-out predictions, fitted pipeline and mean validation MSE by alpha.
    """
    x, t = _array(train_x, 2), _array(test_x, 2)
    y = _array(train_y, 1)
    g, h = _groups(train_groups), _groups(test_groups)
    if (
        g.shape != (len(x),)
        or h.shape != (len(t),)
        or len(y) != len(x)
        or x.shape[1] != t.shape[1]
    ):
        raise ValueError("feature, target or group shape mismatch")
    if set(g) & set(h):
        raise ValueError("invalid or overlapping train/test groups")

    def fit(ix, alpha):
        return make_pipeline(StandardScaler(), Ridge(alpha=alpha)).fit(x[ix], y[ix])

    losses = {}
    alpha = 100
    if validation is not None:
        folds = np.asarray(validation)
        if (
            folds.shape != g.shape
            or set(folds) != set(range(5))
            or len(set(zip(g, folds))) != len(set(g))
        ):
            raise ValueError(
                "validation must partition training groups into five folds"
            )
        for a in ALPHAS:
            errors = []
            for i in range(5):
                keep = folds == i
                pred = fit(~keep, a).predict(x[keep])
                errors.append(np.mean((pred - y[keep]) ** 2))
            losses[a] = float(np.mean(errors))
        alpha = min(losses, key=losses.get)
    model = fit(slice(None), alpha)
    return model.predict(t), model, losses


def thermal_response(predicted, baseline_01, baseline_234, heated_01, heated_234):
    """Mean of the two partial rank correlations with disjoint 320 K controls."""
    pred, a, b, c, d = _columns(
        predicted, baseline_01, baseline_234, heated_01, heated_234
    )
    return (rank_correlation(pred, d - b, a) + rank_correlation(pred, c - a, b)) / 2


def occlusion_shift(residues, windows, probability):
    """Score one held-out chain using a fixed probability function of its mean.

    windows maps 'core' and one or both of 'N', 'C' to inclusive 1-based spans.
    """
    x = _array(residues, 2)
    if (
        "core" not in windows
        or len(windows) < 2
        or not set(windows) <= {"core", "N", "C"}
    ):
        raise ValueError("need a core and at least one matched flank")
    scores = {}
    width = None
    for name, (a, b) in windows.items():
        if not (1 <= a <= b <= len(x)) or b - a + 1 == len(x):
            raise ValueError("window outside sequence or no residues left")
        if width is None:
            width = b - a + 1
        if (
            width != b - a + 1
            or (name == "N" and b >= windows["core"][0])
            or (name == "C" and a <= windows["core"][1])
        ):
            raise ValueError("unmatched or overlapping windows")
        kept = np.concatenate((x[: a - 1], x[b:]))
        p = float(probability(kept.mean(axis=0)))
        if not 0 <= p <= 1:
            raise ValueError("invalid probability")
        scores[name] = p
    core = scores.pop("core")
    return float(np.mean(list(scores.values())) - core)


def attention_entropy(heads, active_only=False):
    """Equation 4. Supply all heads from the final six layers, one L x L matrix at a time."""
    total = None
    count = 0
    for matrix in heads:
        a = _array(matrix, 2)
        n = len(a)
        if a.shape != (n, n) or np.any(a < 0):
            raise ValueError("invalid attention matrix")
        if total is None:
            total = np.zeros_like(a)
            active = np.zeros(n)
            keep = np.abs(np.arange(n)[:, None] - np.arange(n)) >= 12
        if a.shape != total.shape:
            raise ValueError("attention lengths differ")
        s = a + a.T
        z = np.maximum(0, s - np.outer(s.sum(1), s.sum(0)) / max(s.sum(), 1e-12)) * keep
        mass = z.sum(1)
        active += mass > 0
        total += z / np.maximum(mass[:, None], 1e-12)
        count += 1
    if not count:
        raise ValueError("no attention heads")
    p = total / (np.maximum(active[:, None], 1) if active_only else count)
    return -(p * np.log(np.maximum(p, 1e-12))).sum(1) / np.log(
        np.maximum(2, keep.sum(1))
    )


def localization_auc(labels, endpoint_a, endpoint_b, *, structural=False):
    """One pair, one criterion, aligned positions. Return None if either class is absent.

    Sequence mode averages endpoint AUROCs. For structural mode pass the
    two per-position embedding distances. Mask unknown labels with -1.
    """
    y = np.asarray(labels)
    a, b = np.asarray(endpoint_a, float), np.asarray(endpoint_b, float)
    if (
        y.ndim != 1
        or y.shape != a.shape
        or y.shape != b.shape
        or not np.isin(y, [-1, 0, 1]).all()
    ):
        raise ValueError("invalid alignment or label mask")

    def auc(x):
        valid = (y != -1) & np.isfinite(x)
        if np.unique(y[valid]).size != 2:
            return None
        return float(roc_auc_score(y[valid], x[valid]))

    if structural:
        return auc((a + b) / 2)
    scores = (auc(a), auc(b))
    return None if None in scores else sum(scores) / 2


def shared_preference(scores, distance_a, distance_b, gap_a, gap_b, *, matched=False):
    """Equation 5 for one aligned pair. Distances are in angstroms."""
    p, a, b, i, j = _columns(scores, distance_a, distance_b, gap_a, gap_b)
    if any((v < 0).any() for v in (a, b, i, j)) or np.any(i % 1) or np.any(j % 1):
        raise ValueError("invalid distance or sequence gap")
    keep = (i >= 6) & (j >= 6)
    classes = [
        keep & (a <= 8) & (b <= 8),
        keep & (a <= 8) & (b > 12),
        keep & (b <= 8) & (a > 12),
    ]
    if not all(c.any() for c in classes):
        return None
    if matched:
        gaps = list(zip(i, j))
        counts = [defaultdict(int) for _ in classes]
        for c, hist in zip(classes, counts):
            for k in np.flatnonzero(c):
                hist[gaps[k]] += 1
        shared = set.intersection(*(set(h) for h in counts))
        if not shared:
            return None
        weight = {k: min(h[k] for h in counts) for k in shared}
        means = []
        for c, hist in zip(classes, counts):
            ix = [k for k in np.flatnonzero(c) if gaps[k] in shared]
            means.append(
                np.average(p[ix], weights=[weight[gaps[k]] / hist[gaps[k]] for k in ix])
            )
    else:
        means = [p[c].mean() for c in classes]
    return float(means[0] - (means[1] + means[2]) / 2)


def ensemble_recovery(unique_distances):
    """Best fraction of mapped state-specific contacts recovered by any one frame."""
    d = _array(unique_distances, 2)
    if np.any(d < 0):
        raise ValueError("negative distance")
    return float((d < 8).mean(1).max())


def fixed_tm(mobile, reference, reference_length):
    """Kabsch fit and TM score on a single fixed alignment of C-alpha positions in angstroms."""
    a, b = _array(mobile, 2), _array(reference, 2)
    if a.shape != b.shape or a.shape[1] != 3 or len(a) < 3:
        raise ValueError("need at least three paired points")
    a, b = a - a.mean(0), b - b.mean(0)
    u, _, vt = np.linalg.svd(a.T @ b)
    u[:, -1] *= np.sign(np.linalg.det(u @ vt))
    if not isinstance(reference_length, (int, np.integer)) or reference_length < len(a):
        raise ValueError("use full reference length including unaligned residues")
    d0 = max(0.5, 1.24 * np.cbrt(reference_length - 15) - 1.8)
    return float(
        np.sum(1 / (1 + np.sum((a @ u @ vt - b) ** 2, axis=1) / d0**2))
        / reference_length
    )


def mutagenesis(log_probabilities, wt_index):
    """One masked position, 20 amino acids. Return log odds and mean absolute change."""
    p = _array(log_probabilities, 1)
    if (
        p.shape != (20,)
        or not isinstance(wt_index, (int, np.integer))
        or not 0 <= wt_index < 20
    ):
        raise ValueError("invalid wild type or amino acid vocabulary")
    delta = p - p[wt_index]
    return delta, float(np.abs(delta).sum() / 19)


def patch_message(corrupt_output, clean_message, corrupt_message):
    """Equation 7 at a receiver. Inputs are already projected through the output matrix."""
    y, clean, corrupt = _columns(corrupt_output, clean_message, corrupt_message)
    return y + clean - corrupt


def within_site(pairs, scores, groups, threshold=0.5, regime=None):
    """Score one cohort. Map (sample_id, position, alt) to masked log odds.

    Pass rows from pairs.tsv.gz and a sample_id to group_id mapping. Restrict
    the iterator to a single cohort and desired eligibility subset first.
    """
    if threshold not in (0.25, 0.5, 1.0) or regime not in (
        None,
        "destabilizing_only",
        "stabilizing_only",
        "mixed_sign",
    ):
        raise ValueError("invalid threshold or regime")
    sites = defaultdict(list)
    seen = set()
    for r in pairs:
        largest = float(r["largest_threshold"])
        if largest not in (0.25, 0.5, 1.0):
            raise ValueError("invalid largest threshold")
        if largest < threshold or (regime and r["regime"] != regime):
            continue
        s, j = r["sample_id"], int(r["position_1based"])
        a, b = r["alt_a"], r["alt_b"]
        key = (s, j, *sorted((a, b)))
        label = int(r["a_more_stable"])
        if key in seen or j < 1 or a == b or label not in (0, 1) or not groups[s]:
            raise ValueError("duplicate or invalid substitution pair")
        seen.add(key)
        delta = float(scores[s, j, a]) - float(scores[s, j, b])
        if not np.isfinite(delta):
            raise ValueError("invalid substitution score")
        sites[s, j].append((1 + (2 * label - 1) * np.sign(delta)) / 2)
    if not sites:
        raise ValueError("no eligible pairs")
    proteins = defaultdict(list)
    clusters = defaultdict(list)
    for (s, _), values in sites.items():
        proteins[s].append(np.mean(values))
    for s, values in proteins.items():
        clusters[groups[s]].append(np.mean(values))
    return float(np.mean([np.mean(v) for v in clusters.values()]))


def site_transfer(ranks, labels, strata, *, continuous=False):
    """Within-stratum rank correlation or Mantel-Haenszel odds ratio.

    Compute disorder rank fractions over all scored sites per accession before
    joining external labels. Each stratum is (accession, radius_high, density_high).
    """
    x, y = _columns(ranks, labels)
    if (
        len(x) != len(strata)
        or np.any((x <= 0) | (x > 1))
        or (not continuous and not np.isin(y, [0, 1]).all())
    ):
        raise ValueError("invalid site labels, ranks or strata")
    by = defaultdict(list)
    for i, k in enumerate(strata):
        by[k].append(i)
    if continuous:
        blocks = []
        for ix in by.values():
            if len(ix) >= 3 and np.ptp(x[ix]) > 0 and np.ptp(y[ix]) > 0:
                blocks.append([rankdata(t[ix]) / (len(ix) + 1) - 0.5 for t in (x, y)])
        if not blocks:
            raise ValueError("no informative strata")
        return float(np.corrcoef(np.hstack(blocks))[0, 1])
    numerator = denominator = 0.0
    for ix in by.values():
        high, positive = x[ix] >= 0.75, y[ix] == 1
        a, b, c, d = (
            np.sum(u & v)
            for u, v in (
                (high, positive),
                (high, ~positive),
                (~high, positive),
                (~high, ~positive),
            )
        )
        numerator += a * d / len(ix)
        denominator += b * c / len(ix)
    if denominator == 0:
        raise ValueError("undefined or infinite adjusted odds ratio")
    return float(numerator / denominator)


def codnas_probe(features, targets, groups, test_folds, validation):
    """Fixed outer folds, first split of inner GroupKFold(3) for MSE selection.

    Supply a binary N x 5 validation mask in sample order. Column k marks
    the groups used to select alpha when test fold k is held out.
    Returns out-of-fold predictions and fitted
    standardized ridge pipelines indexed by outer fold.
    """
    x, y = _array(features, 2), _array(targets, 1)
    g, f = _groups(groups), np.asarray(test_folds)
    if (
        len(x) != len(y)
        or g.shape != y.shape
        or f.shape != y.shape
        or set(f) != set(range(5))
    ):
        raise ValueError("incomplete sample, group or outer fold coverage")
    if len(set(zip(g, f))) != len(set(g)):
        raise ValueError("group crosses outer folds")
    validation = np.asarray(validation)
    if validation.shape != (len(y), 5) or not np.isin(validation, [0, 1]).all():
        raise ValueError("expected binary validation assignments")
    if np.any(validation[np.arange(len(y)), f.astype(int)]):
        raise ValueError("outer test sample in validation")
    for v in validation.T:
        if len(set(zip(g, v))) != len(set(g)):
            raise ValueError("group crosses validation folds")
    results = np.empty(len(y))
    models = {}

    def fit(ix, a):
        return make_pipeline(StandardScaler(), Ridge(alpha=a)).fit(x[ix], y[ix])

    for k in range(5):
        tr = np.flatnonzero(f != k)
        valid = validation[tr, k].astype(bool)
        if not valid.any() or valid.all():
            raise ValueError("empty training or validation partition")
        it, iv = ~valid, valid

        def mse(alpha):
            pred = fit(tr[it], alpha).predict(x[tr[iv]])
            return np.mean((pred - y[tr[iv]]) ** 2)

        models[k] = fit(tr, min(ALPHAS, key=mse))
        results[f == k] = models[k].predict(x[f == k])
    return results, models
