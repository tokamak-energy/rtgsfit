"""Build librtgsfit.so for a preshot and call it through ctypes.

The preshot is compiled into the library. `build_library` writes it to `c/build/preshot.bin` and runs
`make`, which generates `c/src/preshot_sizes.h` and `c/src/preshot_data.c` with the C generator
`c/tools/write_preshot.c` and compiles `c/build/librtgsfit.so`. Make recompiles only what changed, so
building the same preshot again is quick. There is one build, of the last preshot built, so build from
one process at a time, or give each process its own copy of the C sources with `isolated_build()`.
`c/` is the checkout's; a normal install builds from a copy of its packaged sources (`c_directory()`).
"""

from __future__ import annotations

import _ctypes
import ctypes
import hashlib
import os
import shutil
import stat
import subprocess
import tempfile
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import numpy.typing as npt

from rtgsfit import data_dictionary as dd
from rtgsfit.database_writers.c_source import preshot_checksum
from rtgsfit.database_writers.c_source import write_preshot_file
from rtgsfit.preshot import Preshot

FloatArray = npt.NDArray[np.float64]
IntArray = npt.NDArray[np.int32]

TIMING_SECTIONS = (
    "CONSTRAINTS", "BASIS", "FIT_MATRIX", "LEAST_SQUARES", "CURRENT", "RESIDUAL", "POISSON",
    "EXTERNAL_PSI", "NULLS", "BOUNDARY", "FLOOD_FILL", "NORMALISE", "TOTAL",
)  # fmt: skip
"""Order of `enum rtgsfit_timer` in c/src/rtgsfit.h."""

STATUS_FLAGS = {
    1: "AXIS_EQUALS_BOUNDARY",
    2: "NO_AXIS",
    4: "TOO_MANY_XPTS",
    8: "TOO_MANY_OPTS",
    16: "AXIS_OUTSIDE_CORE",
    32: "BOUNDARY_ABOVE_AXIS",
    64: "ARGUMENT_SIZE",
    128: "LAPACK",
    256: "FIT_INVALID_ARGUMENT",
    512: "FIT_NO_CONVERGENCE",
    1024: "FIT_NONFINITE_INPUT",
    2048: "FIT_RESOURCE_FAILURE",
    4096: "IP_BELOW_MIN",
}
"""`enum rtgsfit_status` in c/src/rtgsfit.h."""


def describe_status(status: int) -> str:
    if status == 0:
        return "OK"
    names = [name for bit, name in STATUS_FLAGS.items() if status & bit]
    unknown = status & ~sum(STATUS_FLAGS)
    if unknown:
        names.append(f"UNKNOWN_BITS({unknown:#x})")
    return " | ".join(names)


def _checkout_c_directory() -> Path | None:
    """`c/` beside the Python sources, as in a checkout or an editable install."""
    path = Path(__file__).resolve().parents[2] / "c"
    return path if (path / "Makefile").is_file() else None


PACKAGED_C_DIRECTORY = Path(__file__).resolve().parent / "_c"
"""The C sources in a non-editable install (see hatch_build.py). `make` writes into its C directory and
the installation may be read-only or shared, so they are built from a copy (`c_directory`)."""


def user_cache_directory() -> Path:
    """`$XDG_CACHE_HOME/rtgsfit`, by default `~/.cache/rtgsfit`, where an installed package builds and writes."""
    base = os.environ.get("XDG_CACHE_HOME")
    return (Path(base) if base else Path.home() / ".cache") / "rtgsfit"


def _writable_copy(packaged: Path) -> Path:
    """A copy of `packaged` under `user_cache_directory()`, named by a hash of its contents, so that
    every installed version builds from its own sources. Concurrent processes may create it at once."""
    digest = hashlib.sha256()
    for path in sorted(path for path in packaged.rglob("*") if path.is_file()):
        digest.update(path.relative_to(packaged).as_posix().encode() + b"\0" + path.read_bytes() + b"\0")
    target = user_cache_directory() / f"c-{digest.hexdigest()[:16]}"
    if (target / "Makefile").is_file():
        return target
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f"{target.name}.", dir=target.parent))
    shutil.copytree(packaged, staging, dirs_exist_ok=True)
    for path in [staging, *staging.rglob("*")]:  # the installation may be read-only
        path.chmod(path.stat().st_mode | stat.S_IWUSR)
    try:
        staging.rename(target)
    except OSError:
        shutil.rmtree(staging)
        if not (target / "Makefile").is_file():
            raise
    return target


def c_directory() -> Path:
    """The `c/` directory holding the Makefile and sources, where `make` builds.

    `$RTGSFIT_C_DIR` if set; otherwise the checkout's `c/` (also for editable installs); otherwise, for a
    normal install, a copy of the packaged C sources under `user_cache_directory()`.
    """
    if "RTGSFIT_C_DIR" in os.environ:
        return Path(os.environ["RTGSFIT_C_DIR"])
    checkout = _checkout_c_directory()
    if checkout is not None:
        return checkout
    if (PACKAGED_C_DIRECTORY / "Makefile").is_file():
        return _writable_copy(PACKAGED_C_DIRECTORY)
    raise FileNotFoundError(f"cannot find the C sources in a checkout or at {PACKAGED_C_DIRECTORY}; set RTGSFIT_C_DIR")


def cache_directory() -> Path:
    """Where relative local-writer paths go, independent of the working directory: `$RTGSFIT_CACHE_DIR` if
    set; `c/cache` beside the C sources of a checkout or `$RTGSFIT_C_DIR`; otherwise, for a normal
    install, `user_cache_directory()/outputs`, which outlives upgrades."""
    if "RTGSFIT_CACHE_DIR" in os.environ:
        return Path(os.environ["RTGSFIT_CACHE_DIR"])
    if "RTGSFIT_C_DIR" in os.environ or _checkout_c_directory() is not None:
        return c_directory().resolve() / "cache"
    return user_cache_directory() / "outputs"


def build_directory() -> Path:
    """`c/build`, which holds the library, its objects and the preshot file (`make clean` removes it)."""
    return c_directory().resolve() / "build"


PRESHOT_FILE = "preshot.bin"
"""The preshot file that `build_library` writes into `build_directory()` for `make`."""
LIBRARY = "librtgsfit.so"
GENERATED_SOURCES = ("preshot_sizes.h", "preshot_data.c")
"""Written into `c/src/` by `make` for the active preshot; not version-controlled."""


@dataclass(frozen=True)
class BuildOptions:
    timing: bool = False
    arch_flags: str = "-march=native"
    debug: bool = False

    @classmethod
    def from_settings(cls, settings: dict[str, Any]) -> BuildOptions:
        build = settings.get("build", {})
        return cls(
            timing=bool(build.get("timing", False)),
            arch_flags=str(build.get("arch_flags", "-march=native")),
            debug=bool(build.get("debug", False)),
        )


DEFAULT_BUILD_OPTIONS = BuildOptions()


def run_make(arguments: list[str], verbose: bool = False) -> None:
    """Run `make -C c <arguments>`; raise with make's error output if it fails."""
    command = ["make", "-C", str(c_directory()), *arguments]
    result = subprocess.run(command, capture_output=True, text=True)
    if verbose:
        print(result.stdout, result.stderr, sep="\n")
    if result.returncode != 0:
        raise RuntimeError(f"{' '.join(command)} failed:\n{result.stderr[-4000:]}")


def build_library(preshot: Preshot, options: BuildOptions = DEFAULT_BUILD_OPTIONS, verbose: bool = False) -> Path:
    """Compile `c/build/librtgsfit.so` for `preshot` and return its path."""
    preshot_file = write_preshot_file(preshot, build_directory() / PRESHOT_FILE)
    run_make(
        [
            f"PRESHOT_FILE={preshot_file}", f"TIMING={int(options.timing)}", f"DEBUG={int(options.debug)}",
            f"ARCH_FLAGS={options.arch_flags}",
        ],
        verbose=verbose,
    )  # fmt: skip
    return build_directory() / LIBRARY


@dataclass
class _LoadedLibrary:
    file_id: tuple[int, ...]
    cdll: ctypes.CDLL
    unloaded: bool = False


_LOADED: dict[Path, _LoadedLibrary] = {}


def _load_library(path: Path) -> _LoadedLibrary:
    """Load `path`, or reuse it if it is loaded and unchanged.

    The dynamic loader returns the library already loaded from a path even if the file has been rebuilt
    since, so a rebuilt library is first unloaded. `Rtgsfit` objects that still use it then raise.
    """
    path = path.resolve()
    status = path.stat()
    file_id = (status.st_dev, status.st_ino, status.st_size, status.st_mtime_ns)
    loaded = _LOADED.get(path)
    if loaded is not None and loaded.file_id == file_id:
        return loaded
    if loaded is not None:
        loaded.unloaded = True
        _ctypes.dlclose(loaded.cdll._handle)
    _LOADED[path] = _LoadedLibrary(file_id, ctypes.CDLL(str(path), mode=ctypes.RTLD_LOCAL))
    return _LOADED[path]


def _unload_libraries(directory: Path) -> None:
    """Unload every library loaded from under `directory`; `Rtgsfit` objects that use one then raise."""
    for path in [path for path in _LOADED if path.is_relative_to(directory)]:
        loaded = _LOADED.pop(path)
        loaded.unloaded = True
        _ctypes.dlclose(loaded.cdll._handle)


@contextmanager
def isolated_build() -> Iterator[Path]:
    """Build and load the library from a temporary copy of the C sources inside the `with` block.

    Processes that share the C sources, such as PPAC jobs for different pulses, would otherwise overwrite
    each other's active preshot. `$RTGSFIT_C_DIR` points at the copy inside the block, and
    `$RTGSFIT_CACHE_DIR` at the usual cache, so cached outputs outlive the copy. On leaving the block the
    library built there is unloaded and the copy deleted.
    """
    source = c_directory().resolve()
    cache = cache_directory().resolve()
    saved = {name: os.environ.get(name) for name in ("RTGSFIT_C_DIR", "RTGSFIT_CACHE_DIR")}
    with tempfile.TemporaryDirectory(prefix="rtgsfit_") as temporary:
        copy = Path(temporary).resolve() / "c"
        copy.mkdir()
        shutil.copy2(source / "Makefile", copy / "Makefile")
        shutil.copytree(source / "src", copy / "src", ignore=shutil.ignore_patterns(*GENERATED_SOURCES))
        shutil.copytree(source / "tools", copy / "tools")
        os.environ["RTGSFIT_C_DIR"] = str(copy)
        os.environ["RTGSFIT_CACHE_DIR"] = str(cache)
        try:
            yield copy
        finally:
            _unload_libraries(copy)
            for name, value in saved.items():
                if value is None:
                    os.environ.pop(name, None)
                else:
                    os.environ[name] = value


@dataclass
class SliceResult:
    """The outputs of one call to `rtgsfit()`, named as in c/src/rtgsfit.h."""

    status: int
    psi: FloatArray
    psi_norm: FloatArray
    mask: IntArray
    j_phi: FloatArray
    fit_dof: FloatArray
    constraint_reconstructed: FloatArray
    xpt_r: FloatArray
    xpt_z: FloatArray
    xpt_psi: FloatArray
    xpt_n: int
    xpt_diverted: int
    ip: float
    axis_psi: float
    axis_r: float
    axis_z: float
    boundary_psi: float
    current_centroid_r: float
    current_centroid_z: float
    chi_sq_magnetic: float
    chi_sq_total: float
    lapack_info: int
    timing: FloatArray | None  # [s], ordered as TIMING_SECTIONS


_DOUBLE_P = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
_INT32_P = np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags="C_CONTIGUOUS")
_I32 = ctypes.c_int32


class Rtgsfit:
    """One compiled RT-GSFit library plus the iteration state (`psi_norm` and `mask`).

    ```python
    rtgsfit = Rtgsfit.build(preshot)
    result = rtgsfit(constraint_measured, coil_current)
    ```
    The library keeps a static workspace, so use one `Rtgsfit` at a time. Creating an `Rtgsfit` for a
    rebuilt library (another preshot or other options) unloads the old library; earlier `Rtgsfit`
    objects then raise.
    """

    def __init__(self, library_path: str | Path, preshot: Preshot, timing: bool = False) -> None:
        self.library_path = Path(library_path)
        self.preshot = preshot
        self.timing = timing
        self._loaded = _load_library(self.library_path)
        self._lib = self._loaded.cdll
        self._lib.rtgsfit.restype = _I32
        self._lib.rtgsfit.argtypes = (
            [_DOUBLE_P, _I32] * 2 + [_DOUBLE_P, _I32, _INT32_P, _I32] + [_DOUBLE_P, _I32] * 7
            + [ctypes.POINTER(_I32)] * 2 + [ctypes.POINTER(ctypes.c_double)] * 9 + [ctypes.POINTER(_I32)]
        )  # fmt: skip
        self._lib.rtgsfit_get_sizes.restype = _I32
        self._lib.rtgsfit_get_sizes.argtypes = [_INT32_P, _I32]
        self._lib.rtgsfit_get_preshot_checksum.restype = ctypes.c_uint32
        self._lib.rtgsfit_get_preshot_checksum.argtypes = []
        self._lib.rtgsfit_timing_get.restype = _I32
        self._lib.rtgsfit_timing_get.argtypes = [_DOUBLE_P, _I32]
        self._lib.rtgsfit_timing_reset.restype = None
        self._lib.rtgsfit_timing_reset.argtypes = []
        self._check_preshot()
        self.sizes = preshot.sizes
        self.reset()

    @classmethod
    def build(cls, preshot: Preshot, options: BuildOptions = DEFAULT_BUILD_OPTIONS) -> Rtgsfit:
        return cls(build_library(preshot, options), preshot, timing=options.timing)

    def _check_preshot(self) -> None:
        """Check that the library was compiled from `self.preshot`: first the sizes, then every value."""
        sizes = np.zeros(len(dd.SIZE_NAMES), dtype=np.int32)
        if self._lib.rtgsfit_get_sizes(sizes, len(sizes)) != 0:
            raise RuntimeError("rtgsfit_get_sizes failed: the library and the data dictionary disagree")
        compiled = dict(zip(dd.SIZE_NAMES, sizes.tolist(), strict=True))
        if compiled != self.preshot.sizes:
            raise RuntimeError(f"{self.library_path} was built for sizes {compiled}, not {self.preshot.sizes}")
        checksum = int(self._lib.rtgsfit_get_preshot_checksum())
        expected = preshot_checksum(self.preshot)
        if checksum != expected:
            raise RuntimeError(
                f"{self.library_path} was built from another preshot (checksum {checksum:08X}, expected "
                f"{expected:08X}); build it with Rtgsfit.build(preshot)"
            )

    def reset(self) -> None:
        """Restart from the initial conditions in the preshot."""
        self.psi_norm = np.array(self.preshot["INITIAL:PSI_NORM"], dtype=np.float64)
        self.mask = np.array(self.preshot["INITIAL:MASK"], dtype=np.int32)

    def __call__(self, constraint_measured: FloatArray, coil_current: FloatArray) -> SliceResult:
        """One iteration; get the inputs with `Signals.constraint_measured` and `Signals.coil_current`."""
        if self._loaded.unloaded:
            raise RuntimeError(
                f"{self.library_path} was rebuilt and reloaded after this Rtgsfit was created; "
                "create a new one with Rtgsfit.build(preshot)"
            )
        sizes = self.sizes
        constraint_measured = np.ascontiguousarray(constraint_measured, dtype=np.float64)
        coil_current = np.ascontiguousarray(coil_current, dtype=np.float64)
        if constraint_measured.shape != (sizes["N_CONSTRAINT"],) or coil_current.shape != (sizes["N_COIL"],):
            raise ValueError(
                f"rtgsfit() needs constraint_measured of shape ({sizes['N_CONSTRAINT']},) and coil_current of "
                f"shape ({sizes['N_COIL']},); got {constraint_measured.shape} and {coil_current.shape}"
            )
        arrays = {
            "psi": sizes["N_GRID"], "j_phi": sizes["N_GRID"], "fit_dof": sizes["N_FIT_DOF"],
            "constraint_reconstructed": sizes["N_CONSTRAINT"],
            "xpt_r": sizes["N_XPT_MAX"], "xpt_z": sizes["N_XPT_MAX"], "xpt_psi": sizes["N_XPT_MAX"],
        }  # fmt: skip
        out = {name: np.zeros(size) for name, size in arrays.items()}
        int_scalars = {name: _I32(0) for name in ("xpt_n", "xpt_diverted", "lapack_info")}
        scalars = {
            name: ctypes.c_double(0.0)
            for name in (
                "ip", "axis_psi", "axis_r", "axis_z", "boundary_psi", "current_centroid_r",
                "current_centroid_z", "chi_sq_magnetic", "chi_sq_total",
            )
        }  # fmt: skip
        if self.timing:
            self._lib.rtgsfit_timing_reset()
        array_args: list[Any] = []
        for name in arrays:
            array_args += [out[name], len(out[name])]
        status = self._lib.rtgsfit(
            constraint_measured, len(constraint_measured), coil_current, len(coil_current),
            self.psi_norm, len(self.psi_norm), self.mask, len(self.mask),
            *array_args,
            ctypes.byref(int_scalars["xpt_n"]), ctypes.byref(int_scalars["xpt_diverted"]),
            *(ctypes.byref(value) for value in scalars.values()),
            ctypes.byref(int_scalars["lapack_info"]),
        )  # fmt: skip
        timing = None
        if self.timing:
            timing = np.zeros(len(TIMING_SECTIONS))
            self._lib.rtgsfit_timing_get(timing, len(timing))
            timing *= 1e-6
        return SliceResult(
            status=int(status),
            psi_norm=self.psi_norm.copy(),
            mask=self.mask.copy(),
            **out,
            **{name: int(value.value) for name, value in int_scalars.items()},
            **{name: float(value.value) for name, value in scalars.items()},
            timing=timing,
        )
