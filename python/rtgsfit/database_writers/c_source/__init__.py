"""Compile the preshot into C: `c/src/preshot_sizes.h` and `c/src/preshot_data.c`.

The C files are written by the C generator `c/tools/write_preshot.c`, which `make` runs. It reads the
preshot either from MDSplus (`make SHOT=<pulse> RUN_NAME=<run>`, which is what the PCS uses, so no
Python is needed there) or from a preshot file written by `write_preshot_file`, which is how a
preshot that is only in Python (analytic, FreeGSNKE, ...) gets into C.

The version 2 preshot file is binary: `RTGSFIT PRESHOT 2` and `N_COIL_SIGNAL <count>` lines, then
every solver node followed by the capture metadata nodes. Numeric values are raw little-endian bytes;
strings are UTF-8 values prefixed by their 32-bit little-endian byte lengths. The file ends with `END`.
"""

from __future__ import annotations

import zlib
from collections.abc import Iterator
from itertools import chain
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from rtgsfit import data_dictionary as dd
from rtgsfit.database_writers import DatabaseWriter
from rtgsfit.preshot import Preshot
from rtgsfit.settings import Settings

if TYPE_CHECKING:
    from rtgsfit.results import Results

PRESHOT_FILE_VERSION = 2


def _c_values(preshot: Preshot) -> Iterator[tuple[dd.Node, np.ndarray]]:
    """Every value compiled into C, in the order of `data_dictionary.C_NODES`, as little-endian arrays."""
    for node in dd.C_NODES:
        _, group, name = node.path
        dtype = np.dtype(node.dtype).newbyteorder("<")
        yield node, np.ascontiguousarray(preshot[f"{group}:{name}"], dtype=dtype)


def _capture_values(preshot: Preshot) -> Iterator[tuple[dd.Node, np.ndarray]]:
    """Capture metadata compiled into C, in data-dictionary order."""
    for node in dd.CAPTURE_NODES:
        _, group, name = node.path
        value = preshot[f"{group}:{name}"]
        if node.dtype == "str":
            yield node, np.asarray(value, dtype=object).reshape(-1)
        else:
            dtype = np.dtype(node.dtype).newbyteorder("<")
            yield node, np.ascontiguousarray(value, dtype=dtype)


def preshot_checksum(preshot: Preshot) -> int:
    """The CRC-32 of the values compiled into C; `rtgsfit_get_preshot_checksum()` returns the same."""
    checksum = 0
    for _, values in _c_values(preshot):
        checksum = zlib.crc32(values.tobytes(), checksum)
    return checksum


def write_preshot_file(preshot: Preshot, path: str | Path) -> Path:
    """Write the values compiled into C to `path`, for `make PRESHOT_FILE=<path>`."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as file:
        file.write(f"RTGSFIT PRESHOT {PRESHOT_FILE_VERSION}\n".encode())
        file.write(f"N_COIL_SIGNAL {len(preshot['COIL:COIL_SIGNALS'])}\n".encode())
        for node, values in chain(_c_values(preshot), _capture_values(preshot)):
            file.write(f"{node.path[1]}:{node.path[2]} {node.dtype} {values.size}\n".encode())
            if node.dtype == "str":
                for value in values:
                    encoded = str(value).encode("utf-8")
                    file.write(len(encoded).to_bytes(4, "little"))
                    file.write(encoded)
            else:
                file.write(values.tobytes())
        file.write(b"END\n")
    return path


def write_c_source(preshot: Preshot, verbose: bool = False) -> Path:
    """Generate `preshot_sizes.h` and `preshot_data.c` in `c/src` (without compiling); returns `c/src`.

    The files are rewritten only when their content changes, so `make` recompiles only what changed.
    """
    from rtgsfit.library import PRESHOT_FILE
    from rtgsfit.library import build_directory
    from rtgsfit.library import c_directory
    from rtgsfit.library import run_make

    preshot_file = write_preshot_file(preshot, build_directory() / PRESHOT_FILE)
    run_make(["preshot", f"PRESHOT_FILE={preshot_file}"], verbose=verbose)
    return c_directory() / "src"


class CSourceWriter(DatabaseWriter):
    """Makes the preshot the active one in `c/src`, ready for `make` (see `write_c_source`)."""

    def write_preshot(self, preshot: Preshot, settings: Settings) -> None:
        print(f"Wrote the C preshot to {write_c_source(preshot)}")

    def write_results(self, results: Results, settings: Settings) -> None:
        raise NotImplementedError("the c_source writer only writes the preshot")
