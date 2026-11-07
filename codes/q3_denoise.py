#!/usr/bin/env python3
"""EE180 Fall Homework 2 - Question 3: thyroid ultrasound denoising.

Prepares the three image/mask pairs in a 256 x 256 zero-padded canvas, applies
Gaussian, bilateral, and SRAD filtering, and evaluates ENL, CNR, and boundary
beta with the protocol regions. Writes figures to image/ and numbers to
results/q3_metrics.json.

Run:  python codes/q3_denoise.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy import ndimage as ndi

from q3_srad import srad

ROOT = Path(__file__).resolve().parents[1]
IMG_DIR = ROOT / "image"
RES_DIR = ROOT / "results"
IMG_DIR.mkdir(exist_ok=True)
RES_DIR.mkdir(exist_ok=True)

CASES = ["case01", "case02", "case03"]
ENL_ROI = {  # zero-based, half-open [row, column] ranges from the protocol
    "case01": (slice(108, 123), slice(154, 169)),
    "case02": (slice(77, 92), slice(119, 134)),
    "case03": (slice(98, 113), slice(142, 157)),
}
METHODS = ["Original", "Gaussian", "Bilateral", "SRAD"]
LAPLACIAN = np.array([[0.0, 1.0, 0.0], [1.0, -4.0, 1.0], [0.0, 1.0, 0.0]])


def disk(radius: int) -> np.ndarray:
    y, x = np.mgrid[-radius:radius + 1, -radius:radius + 1]
    return (x * x + y * y) <= radius * radius


def prepare(stem: str) -> tuple[np.ndarray, np.ndarray]:
    """Fit the pair in 256 x 256 with zero padding; bilinear image, nearest mask."""
    im = Image.open(ROOT / f"data/q3/images/{stem}_image.png").convert("L")
    ma = Image.open(ROOT / f"data/q3/masks/{stem}_mask.png").convert("L")
    assert im.size == ma.size
    w, h = im.size
    scale = 256.0 / max(w, h)
    nw, nh = max(1, round(w * scale)), max(1, round(h * scale))
    # Resize in floating point: quantizing the bilinear result back to 8-bit
    # would be an unnecessary intermediate quantization.
    image_float = np.asarray(im, dtype=np.float64) / 255.0
    image = np.asarray(
        Image.fromarray(image_float.astype(np.float32), mode="F").resize(
            (nw, nh), Image.BILINEAR
        ),
        dtype=np.float64,
    )
    mask = np.asarray(ma.resize((nw, nh), Image.NEAREST)) > 0
    canvas = np.zeros((256, 256), dtype=np.float64)
    tmask = np.zeros((256, 256), dtype=bool)
    r0, c0 = (256 - nh) // 2, (256 - nw) // 2
    canvas[r0:r0 + nh, c0:c0 + nw] = image
    tmask[r0:r0 + nh, c0:c0 + nw] = mask
    return canvas, tmask


def gaussian_filter(img: np.ndarray, sigma: float = 0.75) -> np.ndarray:
    return ndi.gaussian_filter(img, sigma=sigma, mode="nearest")


def bilateral_filter(img: np.ndarray, sigma_color: float = 0.03,
                     sigma_spatial: float = 3.0) -> np.ndarray:
    """Standard normalized bilateral filter on [0,1] intensities.

    Window radius = ceil(3*sigma_spatial) = 9, Gaussian spatial and range
    weights, replicate padding.
    """
    radius = int(np.ceil(3.0 * sigma_spatial))
    pad = np.pad(img, radius, mode="edge")
    acc = np.zeros_like(img)
    wsum = np.zeros_like(img)
    for dy in range(-radius, radius + 1):
        for dx in range(-radius, radius + 1):
            ws = np.exp(-(dy * dy + dx * dx) / (2.0 * sigma_spatial**2))
            neighbor = pad[radius + dy:radius + dy + img.shape[0],
                           radius + dx:radius + dx + img.shape[1]]
            wr = np.exp(-((neighbor - img) ** 2) / (2.0 * sigma_color**2))
            w = ws * wr
            acc += w * neighbor
            wsum += w
    return acc / wsum


def measurements(img: np.ndarray, gland: np.ndarray, valid: np.ndarray,
                 case: str) -> dict:
    rr, cc = ENL_ROI[case]
    roi = img[rr, cc]
    enl = float(roi.mean() ** 2 / roi.var())

    d_gland = ndi.distance_transform_edt(gland)
    d_background = ndi.distance_transform_edt(~gland)
    r_in = gland & valid & (d_gland >= 3) & (d_gland <= 8)
    r_out = (~gland) & valid & (d_background >= 3) & (d_background <= 8)
    cnr = float(abs(img[r_in].mean() - img[r_out].mean())
                / np.sqrt(img[r_in].var() + img[r_out].var()))
    band = (ndi.binary_dilation(gland, disk(2))
            ^ ndi.binary_erosion(gland, disk(2))) & valid
    return {"enl": enl, "cnr": cnr, "n_in": int(r_in.sum()),
            "n_out": int(r_out.sum()), "n_band": int(band.sum()),
            "r_in": r_in, "r_out": r_out, "band": band}


def boundary_beta(original: np.ndarray, filtered: np.ndarray, band: np.ndarray) -> float:
    """Cosine similarity of 4-neighbor Laplacians inside the boundary band."""
    lo = ndi.convolve(original, LAPLACIAN, mode="reflect")
    lf = ndi.convolve(filtered, LAPLACIAN, mode="reflect")
    a, b = lo[band], lf[band]
    return float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b)))


def main() -> None:
    prepared = {case: prepare(case) for case in CASES}
    results: dict[str, dict] = {}

    for case in CASES:
        original, gland = prepared[case]
        valid = original > 0
        assert np.all(gland[~valid] == 0)
        filtered = {
            "Original": original,
            "Gaussian": gaussian_filter(original),
            "Bilateral": bilateral_filter(original),
            "SRAD": srad(original, iterations=10, q0=0.10, time_step=0.20, valid=valid),
        }
        case_res = {}
        for method, img in filtered.items():
            m = measurements(img, gland, valid, case)
            beta = 1.0 if method == "Original" else boundary_beta(original, img, m["band"])
            case_res[method] = {
                "enl": m["enl"], "cnr": m["cnr"], "beta": beta,
                "n_in": m["n_in"], "n_out": m["n_out"], "n_band": m["n_band"],
            }
        results[case] = case_res

        # --- Figure: full-image comparison with metric annotations --------
        fig, axes = plt.subplots(1, 4, figsize=(14, 3.9), constrained_layout=True)
        for ax, method in zip(axes, METHODS):
            ax.imshow(filtered[method], cmap="gray", vmin=0, vmax=1, interpolation="nearest")
            ax.set_title(
                f"{method}\nENL={case_res[method]['enl']:.2f}  "
                f"CNR={case_res[method]['cnr']:.3f}  beta={case_res[method]['beta']:.3f}",
                fontsize=8.5)
            ax.axis("off")
        fig.suptitle(f"Q3 {case}: original and denoised images (display range 0-1)", fontsize=12)
        fig.savefig(IMG_DIR / f"q3_{case}_comparison.png", dpi=200)
        plt.close(fig)

    # --- Evaluation-region figure for all cases --------------------------
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.2), constrained_layout=True)
    for ax, case in zip(axes, CASES):
        img, gland = prepared[case]
        valid = img > 0
        m = measurements(img, gland, valid, case)
        rgb = np.repeat(img[..., None], 3, axis=2) * 0.75
        rgb[m["r_in"]] = [1.0, 0.25, 0.25]
        rgb[m["r_out"]] = [0.25, 0.55, 1.0]
        rgb[m["band"]] = [0.2, 1.0, 0.2]
        rr, cc = ENL_ROI[case]
        rgb[rr, cc] = np.maximum(rgb[rr, cc], [1.0, 1.0, 0.0])
        ax.imshow(np.clip(rgb, 0, 1), interpolation="nearest")
        ax.set_title(f"{case}: red R_in, blue R_out, green B, yellow R_ENL", fontsize=8)
        ax.axis("off")
    fig.suptitle("Q3: protocol evaluation regions on the prepared 256 x 256 canvas", fontsize=12)
    fig.savefig(IMG_DIR / "q3_regions.png", dpi=200)
    plt.close(fig)

    # --- Representative case: matched crops and residual maps -------------
    case = "case01"
    original, gland = prepared[case]
    valid = original > 0
    # Fixed left-lobe window of case01: contains the curved capsule boundary,
    # homogeneous tissue, and surrounding background.
    r0, r1, c0, c1 = 55, 155, 30, 130
    filtered = {
        "Gaussian": gaussian_filter(original),
        "Bilateral": bilateral_filter(original),
        "SRAD": srad(original, iterations=10, q0=0.10, time_step=0.20, valid=valid),
    }
    residuals = {m: np.abs(original - f) for m, f in filtered.items()}
    vmax = max(float(np.percentile(r[r0:r1, c0:c1], 99.5)) for r in residuals.values())

    fig, axes = plt.subplots(2, 4, figsize=(11, 5.8), constrained_layout=True)
    axes[0, 0].imshow(original[r0:r1, c0:c1], cmap="gray", vmin=0, vmax=1,
                      interpolation="nearest")
    axes[0, 0].set_title("Original crop", fontsize=9)
    axes[1, 0].axis("off")
    for col, (method, f) in enumerate(filtered.items(), start=1):
        axes[0, col].imshow(f[r0:r1, c0:c1], cmap="gray", vmin=0, vmax=1,
                            interpolation="nearest")
        axes[0, col].set_title(f"{method} crop", fontsize=9)
        im = axes[1, col].imshow(residuals[method][r0:r1, c0:c1], cmap="magma",
                                 vmin=0, vmax=vmax, interpolation="nearest")
        axes[1, col].set_title(f"|I - I_f|, {method}", fontsize=9)
    fig.colorbar(im, ax=list(axes[1, 1:]), fraction=0.03, pad=0.02,
                 label="absolute residual")
    for ax in axes.ravel():
        ax.axis("off")
    fig.suptitle(f"Q3 {case}: left-lobe crops (rows {r0}:{r1}, columns {c0}:{c1}) "
                 f"and absolute residual maps (scale 0-{vmax:.3f})", fontsize=11)
    fig.savefig(IMG_DIR / f"q3_{case}_detail.png", dpi=200)
    plt.close(fig)

    # --- Across-case means and JSON output --------------------------------
    summary = {
        method: {k: float(np.mean([results[c][method][k] for c in CASES]))
                 for k in ("enl", "cnr", "beta")}
        for method in METHODS
    }
    results["mean"] = summary
    (RES_DIR / "q3_metrics.json").write_text(json.dumps(results, indent=2), encoding="utf-8")

    for case in CASES:
        for method in METHODS:
            r = results[case][method]
            print(f"{case} {method:10s} ENL={r['enl']:8.3f} CNR={r['cnr']:7.4f} beta={r['beta']:7.4f}")
    print("means")
    for method in METHODS:
        r = summary[method]
        print(f"       {method:10s} ENL={r['enl']:8.3f} CNR={r['cnr']:7.4f} beta={r['beta']:7.4f}")


if __name__ == "__main__":
    main()
