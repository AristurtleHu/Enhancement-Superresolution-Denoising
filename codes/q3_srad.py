"""Reference SRAD implementation for EE180 Homework 2, Question 3.

The update follows Yu and Acton, IEEE Transactions on Image Processing, 2002.
The homework uses a fixed reference coefficient of variation q0 so that every
submission compares the same method-parameter configuration.
"""

from __future__ import annotations

import numpy as np


def srad(
    image: np.ndarray,
    iterations: int = 10,
    q0: float = 0.10,
    time_step: float = 0.20,
    valid: np.ndarray | None = None,
) -> np.ndarray:
    """Apply speckle-reducing anisotropic diffusion to a 2D image in [0, 1].

    Edge padding approximates a zero-flux image boundary. If ``valid`` is
    supplied, pixels outside that Boolean scan-field mask are restored to zero
    after every update.
    """

    current = np.asarray(image, dtype=np.float64).copy()
    if current.ndim != 2:
        raise ValueError("image must be a 2D grayscale array")
    if valid is None:
        valid = np.ones_like(current, dtype=bool)
    else:
        valid = np.asarray(valid, dtype=bool)
        if valid.shape != current.shape:
            raise ValueError("valid mask must have the same shape as image")

    eps = 1e-8
    q0_squared = float(q0) ** 2

    for _ in range(int(iterations)):
        padded = np.pad(current, 1, mode="edge")
        center = padded[1:-1, 1:-1]
        north = padded[:-2, 1:-1] - center
        south = padded[2:, 1:-1] - center
        west = padded[1:-1, :-2] - center
        east = padded[1:-1, 2:] - center

        gradient_squared = (
            north**2 + south**2 + west**2 + east**2
        ) / (center**2 + eps)
        laplacian_ratio = (north + south + west + east) / (center + eps)
        numerator = 0.5 * gradient_squared - laplacian_ratio**2 / 16.0
        denominator = (1.0 + laplacian_ratio / 4.0) ** 2 + eps
        instantaneous_q_squared = numerator / denominator

        diffusion = 1.0 / (
            1.0
            + (instantaneous_q_squared - q0_squared)
            / (q0_squared * (1.0 + q0_squared) + eps)
        )
        diffusion = np.clip(diffusion, 0.0, 1.0)

        padded_c = np.pad(diffusion, 1, mode="edge")
        c_north = diffusion
        c_south = padded_c[2:, 1:-1]
        c_west = diffusion
        c_east = padded_c[1:-1, 2:]
        divergence = (
            c_north * north
            + c_south * south
            + c_west * west
            + c_east * east
        )

        current = np.clip(
            current + (float(time_step) / 4.0) * divergence, 0.0, 1.0
        )
        current[~valid] = 0.0

    return current
