"""Reconstruct the three test fixtures with the paper's original NumPy seeds."""
from pathlib import Path
import gzip
import numpy as np
for name, seed, shape in [
    ("full3", [318201, 0, 3], (9999, 180)),
    ("full5", [318201, 0, 5], (9999, 180)),
    ("roll5", [318201, 10, 80, 0, 5], (1999, 80))]:
    signs = np.random.default_rng(seed).choice([-1., 1.], size=shape)
    data = np.where(signs > 0., ord('1'), ord('0')).astype('u1')
    output = Path(__file__).resolve().with_name(name + ".txt.gz")
    with output.open("wb") as f:
        f.write(gzip.compress(b"\n".join(row.tobytes() for row in data) + b"\n",mtime=0))
