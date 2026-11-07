#!/usr/bin/env python3
"""EE180 Fall Homework 2 - Question 1: gray-level image enhancement.

Reads data/q1/moon_development.png, applies gamma transformations, percentile
contrast stretching, and global histogram equalization, then writes figures to
image/ and the 256-bin statistics to results/q1_metrics.json.

Run:  python codes/q1_enhance.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
IMG_DIR = ROOT / "image"
RES_DIR = ROOT / "results"
IMG_DIR.mkdir(exist_ok=True)
RES_DIR.mkdir(exist_ok=True)

# Two representative 128 x 128 regions: the crater at upper left and the
# textured highland/terminator area near the bottom center.
CROPS = [(75, 85), (340, 175)]
CROP_SIZE = 128


def to8(x: np.ndarray) -> np.ndarray:
    """Quantize a [0,1] float image to 8-bit with rounding and clipping."""
    return np.clip(np.rint(np.asarray(x) * 255.0), 0, 255).astype(np.uint8)


def gamma_transform(r: np.ndarray, gamma: float) -> np.ndarray:
    return np.clip(r**gamma, 0.0, 1.0)


def percentile_stretch(r: np.ndarray, lo: float, hi: float) -> np.ndarray:
    a, b = np.percentile(r, [lo, hi])
    return np.clip((r - a) / (b - a), 0.0, 1.0)


def histogram_equalization(r: np.ndarray) -> np.ndarray:
    """Full-range global HE on the 256-bin 8-bit histogram (cdf_min removed)."""
    q = to8(r)
    hist = np.bincount(q.ravel(), minlength=256).astype(np.float64)
    cdf = np.cumsum(hist)
    cdf_min = cdf[hist > 0][0]
    lut = np.clip((cdf - cdf_min) / (q.size - cdf_min), 0.0, 1.0)
    return lut[q]


def metrics(r: np.ndarray) -> dict:
    """Statistics of the 8-bit version, reported with intensities in [0,1]."""
    q = to8(r)
    p = np.bincount(q.ravel(), minlength=256) / q.size
    x = q.astype(np.float64) / 255.0
    nz = p[p > 0]
    return {
        "mean": float(x.mean()),
        "rms_contrast": float(x.std()),
        "p90_p10": float(np.percentile(x, 90) - np.percentile(x, 10)),
        "saturated_fraction": float(((q == 0) | (q == 255)).mean()),
        "occupied_levels": int((p > 0).sum()),
        "entropy": float(-(nz * np.log2(nz)).sum()),
        "percentiles_8bit": [float(v) for v in np.percentile(q, [1, 5, 10, 50, 90, 95, 99])],
    }


def main() -> None:
    r = np.asarray(Image.open(ROOT / "data/q1/moon_development.png"), dtype=np.float64) / 255.0
    assert r.ndim == 2 and r.max() <= 1.0

    methods: dict[str, np.ndarray] = {
        "Original": r,
        "Gamma 0.4": gamma_transform(r, 0.4),
        "Gamma 0.7": gamma_transform(r, 0.7),
        "Gamma 1.4": gamma_transform(r, 1.4),
        "Stretch P1-P99": percentile_stretch(r, 1, 99),
        "Stretch P5-P95": percentile_stretch(r, 5, 95),
        "Histogram equalization": histogram_equalization(r),
    }

    results = {name: metrics(img) for name, img in methods.items()}
    (RES_DIR / "q1_metrics.json").write_text(
        json.dumps(results, indent=2), encoding="utf-8"
    )

    # --- Figure 1: original and the six enhanced images ---------------------
    fig, axes = plt.subplots(2, 4, figsize=(12, 6.4), constrained_layout=True)
    for ax, (name, img) in zip(axes.ravel(), methods.items()):
        ax.imshow(img, cmap="gray", vmin=0, vmax=1, interpolation="nearest")
        ax.set_title(name, fontsize=11)
        ax.axis("off")
    axes.ravel()[-1].axis("off")
    fig.suptitle("Q1: original and enhanced images (display range 0-1)", fontsize=13)
    fig.savefig(IMG_DIR / "q1_comparison.png", dpi=200)
    plt.close(fig)

    # --- Figure 2: 256-bin histograms on common axes -----------------------
    qs = {name: to8(img) for name, img in methods.items()}
    probs = {
        name: np.bincount(q.ravel(), minlength=256) / q.size
        for name, q in qs.items()
    }
    ymax = max(p.max() for p in probs.values())
    fig, axes = plt.subplots(2, 4, figsize=(13, 6), sharex=True, sharey=True,
                             constrained_layout=True)
    centers = np.arange(256) / 255.0
    for ax, (name, p) in zip(axes.ravel(), probs.items()):
        ax.bar(centers, p, width=1 / 255, color="0.25")
        ax.set_yscale("log")
        ax.set_xlim(0, 1)
        ax.set_ylim(1e-6, ymax * 2)
        ax.set_title(name, fontsize=10)
        ax.grid(alpha=0.25)
    axes.ravel()[-1].axis("off")
    for ax in axes[:, 0]:
        ax.set_ylabel("probability (log)")
    for ax in axes[-1, :]:
        ax.set_xlabel("8-bit gray level / 255")
    fig.suptitle("Q1: 256-bin histograms (common axes)", fontsize=13)
    fig.savefig(IMG_DIR / "q1_histograms.png", dpi=200)
    plt.close(fig)

    # --- Figure 3: matched details of two representative regions -----------
    fig, axes = plt.subplots(len(CROPS), len(methods),
                             figsize=(2.0 * len(methods), 2.15 * len(CROPS)),
                             constrained_layout=True)
    for row, (r0, c0) in enumerate(CROPS):
        for col, (name, img) in enumerate(methods.items()):
            ax = axes[row, col]
            ax.imshow(img[r0:r0 + CROP_SIZE, c0:c0 + CROP_SIZE],
                      cmap="gray", vmin=0, vmax=1, interpolation="nearest")
            ax.axis("off")
            if row == 0:
                ax.set_title(name, fontsize=9)
        axes[row, 0].text(-0.08, 0.5, f"crop\n({r0},{c0})", transform=axes[row, 0].transAxes,
                          rotation=90, va="center", ha="center", fontsize=9)
    fig.suptitle("Q1: matched 128 x 128 details (same display range)", fontsize=13)
    fig.savefig(IMG_DIR / "q1_details.png", dpi=200)
    plt.close(fig)

    # --- Console table ------------------------------------------------------
    keys = ["mean", "rms_contrast", "p90_p10", "saturated_fraction",
            "occupied_levels", "entropy"]
    print(f"{'method':26s}" + "".join(f"{k:>18s}" for k in keys))
    for name, m in results.items():
        print(f"{name:26s}" + "".join(
            f"{m[k]:18.4f}" if isinstance(m[k], float) else f"{m[k]:18d}"
            for k in keys))


if __name__ == "__main__":
    main()
