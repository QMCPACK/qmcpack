#!/usr/bin/env python3
"""Check that optional observables are produced without changing batched VMC scalars."""
import argparse
from pathlib import Path

import h5py
import numpy as np


def read_scalars(path):
    with path.open(encoding="utf-8") as stream:
        header = stream.readline().split()
        required = {"index", "LocalEnergy", "BlockWeight", "BlockCPU", "AcceptRatio"}
        if not header or header[0] != "#" or not required.issubset(header[1:]):
            raise SystemExit(f"{path}: missing required scalar columns")
        columns = header[1:]
        values = np.loadtxt(stream, ndmin=2)
        if values.shape[0] < 2 or values.shape[1] != len(columns):
            raise SystemExit(f"{path}: expected at least two blocks with {len(columns)} columns")
    return columns, values


def check_scalars(reference, observed, energy_rtol):
    columns, expected = read_scalars(Path(f"{reference}.scalar.dat"))
    observed_columns, actual = read_scalars(Path(f"{observed}.scalar.dat"))
    if columns != observed_columns or expected.shape != actual.shape:
        raise SystemExit(f"{observed}: scalar columns or block count differ from {reference}")
    for i, name in enumerate(columns):
        if name == "BlockCPU":
            continue
        if not np.isfinite(expected[:, i]).all() or not np.isfinite(actual[:, i]).all():
            raise SystemExit(f"{reference} or {observed}: non-finite {name} data")
        message = f"{observed}: {name} differs from {reference}"
        if energy_rtol and name in {"Kinetic", "LocalEnergy", "LocalEnergy_sq"}:
            np.testing.assert_allclose(actual[:, i], expected[:, i], rtol=energy_rtol, atol=0, err_msg=message)
        else:
            np.testing.assert_array_equal(actual[:, i], expected[:, i], err_msg=message)
    return len(expected)


def check_observables(reference, observed, datasets, particle_log):
    with h5py.File(f"{reference}.stat.h5", "r") as off, h5py.File(f"{observed}.stat.h5", "r") as on:
        for name in datasets:
            if name in off:
                raise SystemExit(f"{off.filename}: unexpected dataset {name}")
            dataset = on.get(name)
            if not isinstance(dataset, h5py.Dataset) or not dataset.size or not np.isfinite(dataset[...]).all():
                raise SystemExit(f"{on.filename}: expected a nonempty finite dataset at {name}")
    if particle_log:
        off_log = reference.parent / particle_log
        on_log = observed.parent / particle_log
        if off_log.exists():
            raise SystemExit(f"{off_log}: unexpected per-particle log")
        if " walker:" not in on_log.read_text(encoding="utf-8"):
            raise SystemExit(f"{on_log}: no per-particle samples")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="Estimator-off output stem including series")
    parser.add_argument("observed", type=Path, help="Estimator-on output stem including series")
    parser.add_argument("--dataset", nargs="+", required=True, help="Expected datasets in the estimator-on output")
    parser.add_argument("--particle-log", help="Expected per-particle log file in the estimator-on directory")
    parser.add_argument("--energy-rtol", type=float, default=0, help="Relative tolerance for kinetic and local energy")
    args = parser.parse_args()

    blocks = check_scalars(args.reference, args.observed, args.energy_rtol)
    check_observables(args.reference, args.observed, args.dataset, args.particle_log)
    print(f"{args.observed}: scalars match for all {blocks} blocks; estimator output verified")


if __name__ == "__main__":
    main()
