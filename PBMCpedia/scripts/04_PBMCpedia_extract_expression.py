
import h5py
import numpy as np
import csv
from pathlib import Path

base = Path("PBMCpedia")

source = base / "data/pbmcpedia-v20250925-complete.h5ad"

selection = (
    base / "results/cell_selection/PBMCpedia_selected_cells.csv"
)

mapping_dir = base / "results/gene_availability"

output = base / "data/PBMCpedia_10000_cells.h5"

results = base / "results/reduced_gene_availability"
results.mkdir(parents=True, exist_ok=True)

# 1. Load selected cells

with open(selection) as f:
    cells = list(csv.DictReader(f))

cells.sort(key=lambda x: int(x["Cell_index"]))

# Convert R indices to Python indices
rows = np.array(
    [int(c["Cell_index"]) - 1 for c in cells],
    dtype=np.int64
)

assert len(rows) == 10000
assert len(np.unique(rows)) == 10000

cell_ids = [c["Cell_ID"] for c in cells]

# 2. Extract selected cells from the sparse matrix

with h5py.File(source, "r") as f:

    raw = f["raw/X"]

    assert raw.attrs["encoding-type"] == "csr_matrix"

    genes = f["raw/var/gene_symbols"].asstr()[:]

    # Read sparse matrix pointers, not the full matrix
    pointers = raw["indptr"][:].astype(np.int64)

    sizes = pointers[rows + 1] - pointers[rows]

    new_pointers = np.concatenate(
        ([0], np.cumsum(sizes, dtype=np.int64))
    )

    total = int(new_pointers[-1])

    values = np.empty(total, dtype=raw["data"].dtype)
    indices = np.empty(total, dtype=np.int32)

    detected = np.zeros(len(genes), dtype=np.int64)

    for i, row in enumerate(rows):

        start = int(pointers[row])
        end = int(pointers[row + 1])

        a = int(new_pointers[i])
        b = int(new_pointers[i + 1])

        x = raw["data"][start:end]
        idx = raw["indices"][start:end]

        values[a:b] = x
        indices[a:b] = idx

        # Number of cells with nonzero gene expression
        active = np.unique(idx[x != 0])

        detected[active] += 1

        if (i + 1) % 1000 == 0:
            print("Extracted cells:", i + 1, flush=True)

assert np.all(np.isfinite(values))

# 3. Save reduced sparse expression matrix

with h5py.File(output, "w") as f:

    f.create_dataset("data", data=values)
    f.create_dataset("indices", data=indices)
    f.create_dataset("indptr", data=new_pointers)

    string_type = h5py.string_dtype("utf-8")

    f.create_dataset(
        "gene_ids",
        data=np.asarray(genes, dtype=object),
        dtype=string_type
    )

    f.create_dataset(
        "cell_ids",
        data=np.asarray(cell_ids, dtype=object),
        dtype=string_type
    )

    f.attrs["shape"] = [len(cells), len(genes)]
    f.attrs["encoding-type"] = "csr_matrix"

# 4. Load previously established gene mapping

with open(
    mapping_dir / "PBMCpedia_ensembl_to_symbol.csv"
) as f:

    mapping = {
        row["Gene_symbol"]: row["Original_ID"]
        for row in csv.DictReader(f)
        if row["Mapping_status"] == "Mapped"
    }

gene_detection = dict(zip(genes, detected))

# 5. Check all 327 original module genes

with open(
    mapping_dir / "WuImmune_PBMCpedia_gene_comparison.csv"
) as f:
    original_genes = [
        row["Gene"] for row in csv.DictReader(f)
    ]

report = []

for gene in original_genes:

    ensembl = mapping.get(gene)

    count = (
        int(gene_detection[ensembl])
        if ensembl in gene_detection
        else None
    )

    if count is None:
        status = "Mapping_unavailable"
    elif count == 0:
        status = "Zero_expression"
    else:
        status = "Detected"

    report.append({
        "Gene": gene,
        "Ensembl_ID": ensembl,
        "Expressing_cells": count,
        "Status": status
    })

# 6. Save gene detection results

with open(
    results / "Module_gene_detection.csv", "w"
) as f:

    writer = csv.DictWriter(
        f, fieldnames=report[0].keys()
    )

    writer.writeheader()
    writer.writerows(report)

# 7. Print final summary

available = sum(
    r["Status"] == "Detected" for r in report
)

print("\n===== REDUCED DATASET SUMMARY =====")
print("Cells:", len(cells))
print("Gene features:", len(genes))
print("Detected gene features:", np.count_nonzero(detected))
print("Original module genes:", len(original_genes))
print("Detected module genes:", available)
print("Detected module gene coverage:",
      round(100 * available / len(original_genes), 2), "%")

print("\n===== UNAVAILABLE MODULE GENES =====")

for row in report:
    if row["Status"] != "Detected":
        print(row)

print("\nReduced dataset saved:", output)

print("Negative expression values:",
      np.sum(values < 0))

print("Non-integer expression values:",
      np.sum(np.abs(values - np.round(values)) > 1e-6))

print("\nEXTRACTION COMPLETED")
