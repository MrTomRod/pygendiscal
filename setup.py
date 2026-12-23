import glob
import os
import sys

from Cython.Build import cythonize
from setuptools import Extension, setup

VENDOR = os.path.join("vendor", "GenDisCal")
if not os.path.exists(os.path.join(VENDOR, "src", "genosig.c")):
    sys.exit("GenDisCal sources are missing: run `git submodule update --init`")

# genosig.c is compiled as part of _shim.c, which includes it to reach its
# private struct; argparser.c only serves the command line program.
SKIPPED = {"genosig.c", "argparser.c"}
sources = [
    os.path.join("src", "pygendiscal", "_gendiscal.pyx"),
    os.path.join("src", "pygendiscal", "_shim.c"),
]
sources += sorted(
    path.replace(os.sep, "/")
    for path in glob.glob(os.path.join(VENDOR, "src", "*.c"))
    if os.path.basename(path) not in SKIPPED
)

if sys.platform == "win32":
    compile_args, libraries = [], []
else:
    # -w: the vendored code is not ours to clean up. No -ffast-math and no
    # OpenMP: results must match GenDisCal's, and its only OpenMP section is
    # in code this module does not call. -ffp-contract=off: no fused
    # multiply-add, which ARM compilers use by default and which rounds
    # differently, so that every platform computes the same values.
    compile_args, libraries = ["-O3", "-w", "-ffp-contract=off"], ["m"]

# Build against the stable ABI, so that one wheel serves Python 3.14 and later.
LIMITED_API = 0x030E0000

extension = Extension(
    "pygendiscal._gendiscal",
    sources=sources,
    define_macros=[("Py_LIMITED_API", LIMITED_API)],
    py_limited_api=True,
    include_dirs=[
        os.path.join("src", "pygendiscal"),
        os.path.join(VENDOR, "include"),
        os.path.join(VENDOR, "src"),
    ],
    libraries=libraries,
    extra_compile_args=compile_args,
)

setup(
    ext_modules=cythonize([extension], language_level=3),
    options={"bdist_wheel": {"py_limited_api": "cp314"}},
)
