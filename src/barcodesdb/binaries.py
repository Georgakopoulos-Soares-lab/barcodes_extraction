"""Locating and invoking the compiled C++ programs.

All heavy work -- k-mer scanning, bitmap scanning, index decoding -- happens in
the C++ binaries. This module only finds them and hands over control, so the
Python layer never sits in a hot loop.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

#: Programs shipped with the package, and what each is for.
PROGRAMS = {
    "bdb-extract": "build k-mer presence bitmaps from sequences",
    "bdb-merge": "OR partial bitmaps into one",
    "bdb-dump": "list absent k-mers (barcodes) with filters",
    "bdb-query": "check whether given k-mers are present",
}

_BIN_DIR = Path(__file__).resolve().parent / "_bin"


class BinaryNotFound(RuntimeError):
    pass


def binary_path(name: str) -> Path:
    """Return the path to a compiled program.

    Prefers the copy inside the installed package; falls back to PATH so a
    developer working from a source checkout can point at ``./bin``.
    """
    local = _BIN_DIR / name
    if local.is_file() and os.access(local, os.X_OK):
        return local
    found = shutil.which(name)
    if found:
        return Path(found)
    raise BinaryNotFound(
        f"could not find the compiled program {name!r}.\n"
        f"Looked in {_BIN_DIR} and on PATH.\n"
        "If you installed from source, run `make` in the repository root, or\n"
        "reinstall with `pip install --force-reinstall barcodesdb`."
    )


def available() -> dict[str, Path | None]:
    out: dict[str, Path | None] = {}
    for name in PROGRAMS:
        try:
            out[name] = binary_path(name)
        except BinaryNotFound:
            out[name] = None
    return out


def run(name: str, args: list[str], *, capture: bool = False) -> subprocess.CompletedProcess:
    """Run a compiled program, passing our stdio straight through by default."""
    exe = binary_path(name)
    cmd = [str(exe), *args]
    if capture:
        return subprocess.run(cmd, text=True, capture_output=True)
    return subprocess.run(cmd)


def exec_replace(name: str, args: list[str]) -> None:
    """Replace this process with the C++ program.

    Used for long-running work (`build`, `dump`). The Python wrapper leaves no
    lingering parent process, and Ctrl-C / SIGTERM reach the C++ program directly
    rather than having to be forwarded.
    """
    exe = binary_path(name)
    sys.stdout.flush()
    sys.stderr.flush()
    os.execv(str(exe), [str(exe), *args])


def default_threads() -> int:
    """Cores this process may actually use.

    ``os.cpu_count()`` reports the machine's cores, which over-reports badly
    inside a Slurm allocation, cgroup or container. The affinity mask is what
    the scheduler will honour, so that is what we report and what the C++ side
    defaults to independently.
    """
    try:
        return max(1, len(os.sched_getaffinity(0)))  # type: ignore[attr-defined]
    except AttributeError:
        return max(1, os.cpu_count() or 1)
