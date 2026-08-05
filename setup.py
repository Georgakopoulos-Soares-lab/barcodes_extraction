"""Build hook: compile the C++ programs and ship them inside the package.

These are standalone executables rather than Python extension modules, so they
are built with a plain compiler invocation and copied into barcodesdb/_bin/,
where binaries.py finds them.

Environment variables:
  CXX                  compiler to use (default: auto-detect c++/g++/clang++)
  BARCODESDB_CXXFLAGS  replace the default optimisation flags entirely
  BARCODESDB_MARCH     set to 1 to add -march=native. Off by default: it makes
                       the binary illegal to run on an older CPU than the build
                       machine, which breaks shared filesystems and containers.
  BARCODESDB_NO_ZLIB   set to 1 to build without gzip support
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import sysconfig
import tempfile
from pathlib import Path

from setuptools import setup, Distribution
from setuptools.command.build_py import build_py as _build_py


class BinaryDistribution(Distribution):
    """Force a platform-specific wheel tag.

    The package ships compiled executables, so a wheel built here is valid only
    for this OS/architecture. Without this, setuptools tags it `py3-none-any`
    and pip would happily install a Linux-aarch64 build on macOS or x86, where
    the binaries cannot execute. Publishing the sdist alone is the normal route;
    this makes any wheel that does get built honest about what it is.
    """

    def has_ext_modules(self):  # noqa: D102
        return True

    def is_pure(self):  # noqa: D102
        return False

HERE = Path(__file__).resolve().parent
CPP = HERE / "cpp"
PROGRAMS = {
    "bdb-extract": "extract.cpp",
    "bdb-merge": "merge.cpp",
    "bdb-dump": "dump.cpp",
    "bdb-query": "query.cpp",
}


def _find_compiler() -> str:
    if os.environ.get("CXX"):
        return os.environ["CXX"]
    for cand in ("c++", "g++", "clang++"):
        if shutil.which(cand):
            return cand
    raise SystemExit(
        "barcodesdb needs a C++17 compiler to build its core programs.\n"
        "Install one and retry, e.g.:\n"
        "  Debian/Ubuntu : sudo apt install build-essential zlib1g-dev\n"
        "  RHEL/Fedora   : sudo dnf install gcc-c++ zlib-devel\n"
        "  macOS         : xcode-select --install\n"
        "  conda         : conda install -c conda-forge cxx-compiler zlib"
    )


def _probe(cxx: str, flags: list[str], source: str) -> bool:
    """Return True if `source` compiles and links with `flags`."""
    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "probe.cpp"
        src.write_text(source)
        out = Path(td) / "probe"
        try:
            r = subprocess.run([cxx, *flags, "-o", str(out), str(src)],
                               capture_output=True, timeout=120)
            return r.returncode == 0
        except (OSError, subprocess.TimeoutExpired):
            return False


ZLIB_PROBE = "#include <zlib.h>\nint main(){ gzFile f=nullptr; (void)f; return 0; }\n"
STATIC_PROBE = "#include <string>\nint main(){ std::string s=\"x\"; return (int)s.size()-1; }\n"


class build_py(_build_py):
    def run(self):
        self.build_binaries()
        super().run()

    def build_binaries(self):
        cxx = _find_compiler()
        out_dir = HERE / "src" / "barcodesdb" / "_bin"
        out_dir.mkdir(parents=True, exist_ok=True)

        base = os.environ.get("BARCODESDB_CXXFLAGS")
        flags = base.split() if base else ["-O3", "-DNDEBUG"]
        flags += ["-std=c++17", "-pthread", f"-I{CPP}"]
        if os.environ.get("BARCODESDB_MARCH") == "1":
            flags.append("-march=native")

        libs: list[str] = []
        if os.environ.get("BARCODESDB_NO_ZLIB") == "1":
            print("barcodesdb: zlib disabled by request; .gz input will not be supported")
        elif _probe(cxx, ["-x", "c++", "-std=c++17"] + [f"-I{CPP}"] + ["-lz"], ZLIB_PROBE):
            flags.append("-DHAVE_ZLIB")
            libs.append("-lz")
        else:
            raise SystemExit(
                "barcodesdb requires zlib development headers (sequence files are\n"
                "normally gzipped). Install them and retry:\n"
                "  Debian/Ubuntu : sudo apt install zlib1g-dev\n"
                "  RHEL/Fedora   : sudo dnf install zlib-devel\n"
                "  macOS         : brew install zlib   (or use the conda package)\n"
                "  conda         : conda install -c conda-forge zlib\n"
                "Or set BARCODESDB_NO_ZLIB=1 to build without gzip support."
            )

        # Statically link the C++ runtime where supported. Without this the
        # binaries pick up whatever libstdc++ the build host had, and fail with
        # a GLIBCXX version error when the package is used from a different
        # environment on the same machine -- common on HPC and in conda envs.
        link_extra: list[str] = []
        if _probe(cxx, ["-x", "c++", "-std=c++17", "-static-libstdc++", "-static-libgcc"],
                  STATIC_PROBE):
            link_extra += ["-static-libstdc++", "-static-libgcc"]

        print(f"barcodesdb: building with {cxx} {' '.join(flags + link_extra)}")
        for name, src in PROGRAMS.items():
            target = out_dir / name
            cmd = [cxx, *flags, *link_extra, "-o", str(target), str(CPP / src), *libs]
            print(f"  {name} <- cpp/{src}")
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode != 0:
                sys.stderr.write(r.stdout + r.stderr)
                raise SystemExit(f"barcodesdb: failed to compile {src}")
            target.chmod(0o755)

        # Make the freshly built binaries visible to an in-place/editable build too.
        if self.build_lib:
            dest = Path(self.build_lib) / "barcodesdb" / "_bin"
            dest.mkdir(parents=True, exist_ok=True)
            for name in PROGRAMS:
                shutil.copy2(out_dir / name, dest / name)
                (dest / name).chmod(0o755)


setup(cmdclass={"build_py": build_py}, distclass=BinaryDistribution)
