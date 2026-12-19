import h5py
import numpy as np
from pathlib import Path

base = Path("PBMCpedia")

source = base / "data/pbmcpedia-v20250925-complete.h5ad"
results = base / "results/cell_selection"

indices = np.loadtxt(
    results / "selected_cell_indices.txt",
    dtype=np.int64
) - 1

assert len(indices) == 10000
assert np.all(np.diff(indices) > 0)

cell_ids = []

with h5py.File(source, "r") as f:

    dataset = f["obs/barcode_sample"].asstr()

    for start in range(0, len(indices), 256):

        batch = indices[start:start + 256]

        cell_ids.extend(dataset[batch].tolist())

assert len(cell_ids) == 10000
assert len(set(cell_ids)) == 10000

with open(results / "selected_cell_ids.txt", "w") as f:
    for cell_id in cell_ids:
        f.write(cell_id + "\n")

print("Successfully extracted 10000 cell identifiers")