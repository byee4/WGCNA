"""wgcnax.network - WGCNA co-expression network construction.

Implements:
- pick_soft_threshold: scale-free topology R^2 analysis
- blockwise_modules: signed co-expression module detection
- module_eigengenes: PC1-based module eigengene computation

Reference: Zhang & Horvath (2005) Stat Appl Genet Mol Biol 4:17;
           Langfelder & Horvath (2008) BMC Bioinformatics 9:559.
"""
from __future__ import annotations

import logging

import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster import hierarchy
from scipy.spatial.distance import squareform

logger = logging.getLogger(__name__)


def _signed_adjacency(expr: np.ndarray, power: int) -> np.ndarray:
    """Compute signed weighted adjacency matrix.

    A[i,j] = ((1 + cor(i,j)) / 2)^power
    expr: (samples x genes) matrix.
    """
    cor = np.corrcoef(expr.T)  # (genes x genes)
    cor = np.clip(cor, -1.0, 1.0)
    adj = ((1.0 + cor) / 2.0) ** power
    return adj


def _fit_scale_free(adj: np.ndarray) -> tuple[float, float, float, float, float]:
    """Fit log(p(k)) ~ log(k) linear model for scale-free topology.

    Returns (SFT.R.sq, slope, truncated.R.sq, mean.k, median.k, max.k).
    Actually returns 5 values matching R sft_fit columns.
    """
    k = adj.sum(axis=0) - 1.0  # subtract diagonal
    k = np.maximum(k, 1e-10)

    # Bin connectivity into discrete levels for frequency calculation
    breaks = np.percentile(k, np.linspace(0, 100, 11))
    breaks = np.unique(breaks)
    if len(breaks) < 3:
        return 0.0, 0.0, 0.0, float(np.mean(k)), float(np.median(k)), float(np.max(k))

    hist, edges = np.histogram(k, bins=breaks)
    bin_centers = (edges[:-1] + edges[1:]) / 2.0

    # Filter zero-count bins
    mask = hist > 0
    if mask.sum() < 3:
        return 0.0, 0.0, 0.0, float(np.mean(k)), float(np.median(k)), float(np.max(k))

    log_k = np.log10(bin_centers[mask])
    log_p = np.log10(hist[mask] / hist[mask].sum())

    slope, intercept, r, _p, _se = stats.linregress(log_k, log_p)
    r2 = r**2
    # Truncated R2: signed to favor negative slopes (scale-free networks have neg slope)
    signed_r2 = -np.sign(slope) * r2

    return float(r2), float(slope), float(signed_r2), float(np.mean(k)), float(np.median(k)), float(np.max(k))


def pick_soft_threshold(
    expr: pd.DataFrame,
    powers: list[int],
    r2_cutoff: float = 0.9,
    network_type: str = "signed",
) -> tuple[pd.DataFrame, int]:
    """Determine soft-thresholding power for signed WGCNA network.

    Args:
        expr: (samples x genes) expression DataFrame.
        powers: List of candidate powers.
        r2_cutoff: Minimum signed R^2 to select a power.
        network_type: 'signed' (only signed supported currently).

    Returns:
        (sft_df, chosen_power) where sft_df matches R sft_fit.tsv columns:
        power, SFT.R.sq, slope, truncated.R.sq, mean.k., median.k., max.k.
    """
    expr_arr = expr.values.astype(float)
    rows = []
    for p in powers:
        adj = _signed_adjacency(expr_arr, p)
        np.fill_diagonal(adj, 0.0)
        r2, slope, trunc_r2, mean_k, median_k, max_k = _fit_scale_free(adj)
        rows.append({
            "power": p,
            "SFT.R.sq": r2,
            "slope": slope,
            "truncated.R.sq": trunc_r2,
            "mean.k.": mean_k,
            "median.k.": median_k,
            "max.k.": max_k,
        })
        logger.debug("Power %d: signed_R2=%.4f slope=%.4f", p, trunc_r2, slope)

    sft_df = pd.DataFrame(rows)

    # Auto-pick: smallest power with -sign(slope)*R2 >= r2_cutoff
    chosen = None
    for _, row in sft_df.iterrows():
        if row["truncated.R.sq"] >= r2_cutoff:
            chosen = int(row["power"])
            break

    if chosen is None:
        chosen = int(sft_df["power"].iloc[-1])
        logger.warning(
            "No power achieved R^2 >= %.2f; falling back to max power %d. "
            "Consider overriding via config.wgcna.power_override.",
            r2_cutoff,
            chosen,
        )

    return sft_df, chosen


def _compute_tom(adj: np.ndarray) -> np.ndarray:
    """Compute Topological Overlap Matrix from adjacency matrix.

    TOM[i,j] = (sum_k adj[i,k]*adj[k,j] + adj[i,j]) / (min(k_i, k_j) + 1 - adj[i,j])

    This is the standard signed WGCNA TOM formula from Zhang & Horvath (2005).
    """
    n = adj.shape[0]
    # Degree (connectivity) vector
    k = adj.sum(axis=0)  # shape (n,)

    # Numerator: cross-product + direct adjacency
    # (adj @ adj) is the sum of shared neighbors
    cross = adj @ adj  # (n x n)
    numerator = cross + adj

    # Denominator: min(k_i, k_j) + 1 - adj[i,j]
    ki = np.tile(k, (n, 1))   # rows = gene i, cols = gene j -> k[j]
    kj = ki.T                  # rows = k[i]
    min_k = np.minimum(ki, kj)
    denominator = min_k + 1.0 - adj

    tom = numerator / np.maximum(denominator, 1e-10)
    # Clip to [0,1] and set diagonal to 1
    tom = np.clip(tom, 0.0, 1.0)
    np.fill_diagonal(tom, 1.0)
    return tom.astype(np.float32)


def blockwise_modules(
    expr: pd.DataFrame,
    power: int,
    deep_split: int = 2,
    min_module_size: int = 30,
    merge_cut_height: float = 0.25,
    network_type: str = "signed",
    random_seed: int = 12345,
) -> tuple[np.ndarray, list[str], np.ndarray]:
    """Detect co-expression modules using hierarchical clustering on TOM dissimilarity.

    Approximates WGCNA blockwiseModules for the standard signed network case.

    Args:
        expr: (samples x genes) DataFrame.
        power: Soft-thresholding power.
        deep_split: dynamicTreeCut deepSplit parameter (0-4).
        min_module_size: Minimum number of genes per module.
        merge_cut_height: MEDissThres for eigengene merging (0=no merge).
        network_type: 'signed'.
        random_seed: RNG seed for any stochastic steps.

    Returns:
        (labels, colors, tom) where:
        - labels: int array shape (n_genes,), 0 = unassigned (grey).
        - colors: list[str] of module colors, length n_genes.
        - tom: float32 ndarray (n_genes x n_genes).
    """
    expr_arr = expr.values.astype(float)
    n_genes = expr_arr.shape[1]

    logger.info("Computing adjacency matrix (power=%d, n_genes=%d)...", power, n_genes)
    adj = _signed_adjacency(expr_arr, power)
    np.fill_diagonal(adj, 0.0)

    logger.info("Computing TOM...")
    tom = _compute_tom(adj)
    tom_diss = 1.0 - tom

    # Hierarchical clustering on TOM dissimilarity
    logger.info("Hierarchical clustering...")
    diss_condensed = squareform(tom_diss, checks=False)
    linkage = hierarchy.average(diss_condensed)

    # Dynamic tree cut via scipy
    # We use a simplified dynamic cut: cut at threshold derived from deepSplit
    # deepSplit 0=conservative (high threshold), 4=aggressive (low threshold)
    # Map deepSplit to cut height: 0.9 - deepSplit*0.05
    cut_height = max(0.7, 0.9 - deep_split * 0.05)
    raw_labels = hierarchy.fcluster(linkage, t=cut_height, criterion="distance")

    # Reassign labels: sort by cluster size (largest first = label 1), small -> 0
    label_counts: dict[int, int] = {}
    for lbl in raw_labels:
        label_counts[lbl] = label_counts.get(lbl, 0) + 1

    # Relabel: large clusters get sequential IDs 1,2,...; small ones get 0 (grey)
    sorted_labels = sorted(label_counts.keys(), key=lambda lbl_key: -label_counts[lbl_key])
    remap: dict[int, int] = {}
    new_id = 1
    for lbl in sorted_labels:
        if label_counts[lbl] >= min_module_size:
            remap[lbl] = new_id
            new_id += 1
        else:
            remap[lbl] = 0
    labels = np.array([remap[lbl] for lbl in raw_labels], dtype=int)

    # If merge_cut_height > 0, merge eigengene-similar modules
    if merge_cut_height > 0 and labels.max() > 1:
        labels = _merge_modules(expr_arr, labels, merge_cut_height, random_seed)

    colors = _labels_to_colors(labels)
    return labels, colors, tom


def _labels_to_colors(labels: np.ndarray) -> list[str]:
    """Map integer module labels to WGCNA color names.

    Label 0 -> 'grey' (unassigned).
    Labels 1,2,... -> standard WGCNA color sequence.
    """
    # Standard WGCNA color sequence (first 50)
    wgcna_colors = [
        "turquoise", "blue", "brown", "yellow", "green",
        "red", "black", "pink", "magenta", "purple",
        "greenyellow", "tan", "salmon", "cyan", "midnightblue",
        "lightcyan", "grey60", "lightgreen", "lightyellow", "royalblue",
        "darkred", "darkgreen", "darkturquoise", "darkgrey", "orange",
        "darkorange", "white", "skyblue", "saddlebrown", "steelblue",
        "paleturquoise", "violet", "darkolivegreen", "darkmagenta", "sienna3",
        "yellowgreen", "skyblue3", "plum1", "plum2", "orchid",
        "bisque4", "mediumpurple3", "palevioletred3", "maroon", "coral1",
        "coral2", "navajowhite2", "thistle2", "thistle1", "mistyrose",
    ]
    result = []
    for lbl in labels:
        if lbl == 0:
            result.append("grey")
        elif lbl <= len(wgcna_colors):
            result.append(wgcna_colors[lbl - 1])
        else:
            result.append(f"color{lbl}")
    return result


def _module_eigengene(expr_arr: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """Compute the first PC of the module (sign-aligned to mean expression).

    Args:
        expr_arr: (samples x genes).
        mask: Boolean mask for genes in this module.

    Returns:
        PC1 vector shape (samples,), sign-aligned to mean expression.
    """
    X = expr_arr[:, mask]  # (samples x module_genes)
    X_centered = X - X.mean(axis=0)
    _, _, Vt = np.linalg.svd(X_centered, full_matrices=False)
    pc1 = X_centered @ Vt[0]  # (samples,)

    # Sign alignment: flip if correlation with mean expression is negative
    mean_expr = X.mean(axis=1)
    if np.corrcoef(pc1, mean_expr)[0, 1] < 0:
        pc1 = -pc1
    # Normalize
    norm = np.linalg.norm(pc1)
    if norm > 0:
        pc1 = pc1 / norm
    return pc1


def _merge_modules(
    expr_arr: np.ndarray,
    labels: np.ndarray,
    cut_height: float,
    random_seed: int,
) -> np.ndarray:
    """Merge modules whose eigengenes are highly correlated (dissimilarity < cut_height).

    Approximates WGCNA mergeCloseModules behavior.
    """
    unique_labels = sorted(set(labels) - {0})
    if len(unique_labels) <= 1:
        return labels

    # Compute eigengene matrix
    me_matrix = np.zeros((expr_arr.shape[0], len(unique_labels)))
    for i, lbl in enumerate(unique_labels):
        mask = labels == lbl
        me_matrix[:, i] = _module_eigengene(expr_arr, mask)

    # Hierarchical clustering on ME dissimilarity
    me_cor = np.corrcoef(me_matrix.T)
    me_diss = 1.0 - np.abs(me_cor)
    me_diss = np.clip(me_diss, 0, None)
    np.fill_diagonal(me_diss, 0.0)

    condensed = squareform(me_diss, checks=False)
    if condensed.shape[0] == 0:
        return labels

    linkage = hierarchy.average(condensed)
    merge_labels_raw = hierarchy.fcluster(linkage, t=cut_height, criterion="distance")

    # Build remap: old label -> new merged label
    label_to_merge: dict[int, int] = {}
    for orig_lbl, merge_id in zip(unique_labels, merge_labels_raw):
        label_to_merge[orig_lbl] = int(merge_id)

    # Renumber merged labels from 1
    seen_merge: dict[int, int] = {}
    counter = [1]

    def get_new(m: int) -> int:
        if m not in seen_merge:
            seen_merge[m] = counter[0]
            counter[0] += 1
        return seen_merge[m]

    new_labels = np.zeros_like(labels)
    for i, lbl in enumerate(labels):
        if lbl == 0:
            new_labels[i] = 0
        else:
            new_labels[i] = get_new(label_to_merge[lbl])

    return new_labels


def module_eigengenes(
    expr: pd.DataFrame,
    colors: list[str],
) -> pd.DataFrame:
    """Compute module eigengenes (PC1 per module).

    Args:
        expr: (samples x genes) DataFrame.
        colors: Module color for each gene (length = n_genes).

    Returns:
        DataFrame (samples x modules) with columns named ME<color>.
        Module 'grey' (unassigned) is excluded.
    """
    expr_arr = expr.values.astype(float)
    color_arr = np.array(colors)
    unique_colors = sorted(set(colors) - {"grey"})

    me_dict: dict[str, np.ndarray] = {}
    for color in unique_colors:
        mask = color_arr == color
        if mask.sum() == 0:
            continue
        me_dict[f"ME{color}"] = _module_eigengene(expr_arr, mask)

    me_df = pd.DataFrame(me_dict, index=expr.index)
    # Order MEs by module size (largest first)
    col_sizes = {col: (color_arr == col.removeprefix("ME")).sum() for col in me_df.columns}
    ordered_cols = sorted(me_df.columns, key=lambda c: -col_sizes.get(c, 0))
    return me_df[ordered_cols]
