#!/usr/bin/env python3
#//////////////////////////////////////////////////////////////////////////////////////
#// This file is distributed under the University of Illinois/NCSA Open Source License.
#// See LICENSE file in top directory for details.
#//////////////////////////////////////////////////////////////////////////////////////
"""Check that the real-checkpoint smoke test produced finite scalar data."""
import math
import pathlib
import sys


def check_scalar_dat(workdir):
    """Check the scalar output in workdir, exiting with status 1 on invalid data."""
    workdir = pathlib.Path(workdir)
    files = list(workdir.glob("*.scalar.dat"))
    if len(files) != 1:
        print(f"expected one scalar.dat output in {workdir}, found {len(files)}", file=sys.stderr)
        sys.exit(1)
    contents = files[0].read_text().splitlines()
    header_index = next((i for i, line in enumerate(contents) if "LocalEnergy" in line), None)
    if header_index is None:
        print("scalar output header lacks LocalEnergy", file=sys.stderr)
        sys.exit(1)
    header = contents[header_index].lstrip("# ").split()
    rows = [line.split() for line in contents[header_index + 1:] if line.strip() and not line.lstrip().startswith("#")]
    if len(rows) != 2:
        print(f"expected exactly two data rows, found {len(rows)}", file=sys.stderr)
        sys.exit(1)
    for row in rows:
        if len(row) != len(header):
            print("scalar output row width does not match header", file=sys.stderr)
            sys.exit(1)
        try:
            values = [float(value) for value in row]
        except ValueError as error:
            error.add_note(f"nonnumeric scalar output")
            raise

        if not all(math.isfinite(value) for value in values):
            print("scalar output contains a non-finite value", file=sys.stderr)
            sys.exit(1)


if __name__ == "__main__":
    check_scalar_dat(sys.argv[1])
