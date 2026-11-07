#!/usr/bin/env python3
"""EE180 Fall Homework 2 - Question 2: interpolation and blending.

Maps the 128 x 128 observation to 512 x 512 with nearest-neighbor and bilinear
interpolation, evaluates the alpha blends against the reference, and derives
and verifies the continuous optimum. Writes figures to image/ and numbers to
results/q2_metrics.json.

Run:  python codes/q2_interp.py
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

SCALE = 4
ALPHAS = [0.0, 0.25, 0.5, 0.75, 1.0]


def source_coordinates(n_out: int, n_in: int, scale: int = SCALE) -> np.ndarray:
    """u = (x + 0.5) / scale - 0.5 for zero-based output x."""
    x = np.arange(n_out, dtype=np.float64)
    return (x + 0.5) / scale - 0.5


def nearest_upsample(lr: np.ndarray, size: int) -> np.ndarray:
    u = source_coordinates(size, lr.shape[0])
    idx = np.clip(np.floor(u + 0.5).astype(np.int64), 0, lr.shape[0] - 1)
    return lr[np.ix_(idx, idx)]


def bilinear_upsample(lr: np.ndarray, size: int) -> np.ndarray:
    u = source_coordinates(size, lr.shape[0])
    i0f = np.floor(u).astype(np.int64)
    w = u - i0f
    i0 = np.clip(i0f, 0, lr.shape[0] - 1)
    i1 = np.clip(i0f + 1, 0, lr.shape[0] - 1)  # edge replication
    wy = w[:, None, None]
    wx = w[None, :, None]
    top = (1 - wx) * lr[np.ix_(i0, i0)] + wx * lr[np.ix_(i0, i1)]
    bottom = (1 - wx) * lr[np.ix_(i1, i0)] + wx * lr[np.ix_(i1, i1)]
    return (1 - wy) * top + wy * bottom


def mse(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.mean((a - b) ** 2))


def main() -> None:
    ref = np.asarray(Image.open(ROOT / "data/q2/reference.png"), dtype=np.float64) / 255.0
    lr = np.asarray(Image.open(ROOT / "data/q2/low_resolution.png"), dtype=np.float64) / 255.0
    assert ref.shape == (512, 512, 3) and lr.shape == (128, 128, 3)

    inn = nearest_upsample(lr, 512)
    ibl = bilinear_upsample(lr, 512)

    # Sanity checks: constants survive, alpha=1 equals NN, and bilinear
    # reproduces a linear ramp under the specified coordinate mapping.
    const = np.full((128, 128, 3), 0.37)
    assert np.allclose(nearest_upsample(const, 512), 0.37)
    assert np.allclose(bilinear_upsample(const, 512), 0.37)
    ramp = np.broadcast_to(np.arange(128.0)[None, :, None], (128, 128, 3))
    u = np.clip(source_coordinates(512, 128), 0, 127)
    assert np.allclose(bilinear_upsample(ramp, 512)[..., 0], np.broadcast_to(u, (512, 512)),
                       atol=1e-9)

    blends = {a: a * inn + (1 - a) * ibl for a in ALPHAS}

    a_nn, b_bl, c_cross = mse(inn, ref), mse(ibl, ref), float(np.mean((inn - ref) * (ibl - ref)))
    denom = a_nn + b_bl - 2 * c_cross
    alpha_opt = float(np.clip((b_bl - c_cross) / denom, 0.0, 1.0))
    i_opt = alpha_opt * inn + (1 - alpha_opt) * ibl
    mse_opt = mse(i_opt, ref)
    mse_formula_opt = (a_nn * alpha_opt**2 + b_bl * (1 - alpha_opt) ** 2
                       + 2 * alpha_opt * (1 - alpha_opt) * c_cross)
    predicted = {str(a): a**2 * a_nn + (1 - a) ** 2 * b_bl + 2 * a * (1 - a) * c_cross
                 for a in ALPHAS}
    best_endpoint = min(a_nn, b_bl)

    results = {
        "A_mse_nn": a_nn,
        "B_mse_bilinear": b_bl,
        "C_cross": c_cross,
        "denominator": denom,
        "alpha_opt": alpha_opt,
        "mse_opt": mse_opt,
        "mse_opt_formula": mse_formula_opt,
        "blend_beats_both": bool(c_cross < best_endpoint and 0 < alpha_opt < 1),
        "gain_over_best_endpoint": best_endpoint - mse_opt,
        "gain_percent": 100.0 * (best_endpoint - mse_opt) / best_endpoint,
        "mse_sampled": {str(a): mse(img, ref) for a, img in blends.items()},
        "mse_predicted": predicted,
        "psnr_nn_db": float(10 * np.log10(1.0 / a_nn)),
        "psnr_bilinear_db": float(10 * np.log10(1.0 / b_bl)),
        "psnr_opt_db": float(10 * np.log10(1.0 / mse_opt)),
    }
    (RES_DIR / "q2_metrics.json").write_text(json.dumps(results, indent=2), encoding="utf-8")

    # --- Figure 1: reference, observation, and five blends ----------------
    panels = [("Reference 512x512", ref), ("Observation 128x128", lr)]
    panels += [(f"alpha = {a:.2f}" + (" (NN)" if a == 1 else " (BL)" if a == 0 else ""),
                blends[a]) for a in ALPHAS]
    fig, axes = plt.subplots(2, 4, figsize=(13, 6.8), constrained_layout=True)
    for ax, (title, img) in zip(axes.ravel(), panels):
        ax.imshow(img, interpolation="nearest")
        ax.set_title(title, fontsize=10)
        ax.axis("off")
    axes.ravel()[-1].axis("off")
    fig.suptitle(r"Q2: $I_\alpha = \alpha I_{NN} + (1-\alpha) I_{BL}$", fontsize=13)
    fig.savefig(IMG_DIR / "q2_comparison.png", dpi=200)
    plt.close(fig)

    # --- Figure 2: MSE(alpha), sampled points, and continuous optimum -----
    aa = np.linspace(0, 1, 501)
    curve = aa**2 * a_nn + (1 - aa) ** 2 * b_bl + 2 * aa * (1 - aa) * c_cross
    fig, ax = plt.subplots(figsize=(7.2, 4.6), constrained_layout=True)
    ax.plot(aa, curve, label="MSE(alpha) = a^2 A + (1-a)^2 B + 2a(1-a) C")
    ax.plot(ALPHAS, [results["mse_sampled"][str(a)] for a in ALPHAS], "o",
            color="tab:red", label="sampled blends")
    ax.axhline(a_nn, color="0.6", ls=":", lw=1)
    ax.axhline(b_bl, color="0.6", ls="--", lw=1)
    ax.axvline(alpha_opt, color="tab:green", ls="-.", lw=1.2)
    ax.plot([alpha_opt], [mse_opt], "*", ms=14, color="tab:green",
            label=f"optimum alpha={alpha_opt:.4f}, MSE={mse_opt:.5f}")
    ax.set_xlabel("blending weight alpha  (0 = bilinear, 1 = nearest)")
    ax.set_ylabel("MSE")
    ax.set_title("Q2: MSE versus blend weight")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.savefig(IMG_DIR / "q2_mse.png", dpi=200)
    plt.close(fig)

    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
