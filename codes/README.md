# EE180 Fall Homework 2 - code

Run from the repository root (Python 3.10+ with NumPy, SciPy, Matplotlib, and
Pillow; the supplied `q3_srad.py` needs nothing else):

```bash
python codes/q1_enhance.py    # Q1: figures image/q1_*.png, results/q1_metrics.json
python codes/q2_interp.py     # Q2: figures image/q2_*.png, results/q2_metrics.json
python codes/q3_denoise.py    # Q3: figures image/q3_*.png, results/q3_metrics.json
```

All paths are relative to the repository root. Each script prints its metric
table and writes a JSON file with full-precision values. `q3_srad.py` is the
provided reference implementation and is used unchanged.

Key conventions: Q1 applies all transforms in floating point and quantizes
to 8-bit for the histogram statistics and the 256-bin HE CDF; Q2 uses the specified
`u = (x + 0.5) / 4 - 0.5` mapping with edge replication and no intermediate
quantization; Q3 uses floating-point bilinear image resizing, nearest-neighbor mask resizing,
zero padding, a radius-9 bilateral filter with `sigma_spatial=3` and
`sigma_color=0.03`, and a four-neighbor Laplacian with reflect boundaries.
