"""Fixtures: test genomes, and a GenDisCal binary built from the vendored sources."""

import csv
import glob
import gzip
import io
import os
import shutil
import subprocess
import sysconfig

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VENDOR = os.path.join(ROOT, "vendor", "GenDisCal")
DATA = os.path.join(ROOT, "tests", "data")

# A genome built to hit every rule of GenDisCal's reader: text before the
# first header, lower case, runs of N, U for T, Windows line ends, an empty
# record, a contig below the default minimum length and one with IUPAC codes.
MESSY = (
    b"ACGTTGCA" * 300 + b"\n"
    b">long mixed case\n" + (b"acgtTGCAggcc" * 20 + b"\n") * 12
    + b">crlf\r\n" + (b"GATTACAGATTACACCGG" * 5 + b"\r\n") * 30
    + b">empty\n"
    + b">with gaps\n" + b"ACGGT" * 300 + b"N" * 50 + b"\n" + b"TTGCAUUGC" * 200 + b"\n"
    + b">short\n" + b"ACGT" * 100 + b"\n"
    + b">iupac\n" + b"ACGTRYACGT" * 300 + b"\n"
    + b">last, no final newline\n" + b"CCGGAATTCGAT" * 250
)


class GenDisCal:
    """Runs the command line program GenDisCal."""

    def __init__(self, binary, workdir):
        self.binary = binary
        self.workdir = workdir
        self._runs = 0

    def _run(self, files, options):
        self._runs += 1
        output = os.path.join(self.workdir, f"run{self._runs}.csv")
        result = subprocess.run(
            [self.binary, *files, *options, "-o", output],
            capture_output=True,
            cwd=self.workdir,
        )
        assert result.returncode == 0, result.stderr.decode(errors="replace")
        return output

    def distances(self, files, *options):
        """Return ``{(name1, name2): distance}`` as printed, to six decimals."""
        with open(self._run(files, options), newline="") as handle:
            return {
                (row["File1"], row["File2"]): float(row["Distance"])
                for row in csv.DictReader(handle)
            }

    def database(self, files, *options):
        """Return the path of the signature database GenDisCal writes for ``files``."""
        output = self._run(files, [*options, "-k", "stop"])
        return os.path.splitext(output)[0] + ".sdb"


@pytest.fixture(scope="session")
def gendiscal(tmp_path_factory):
    compiler = (sysconfig.get_config_var("CC") or "cc").split()[0]
    if shutil.which(compiler) is None:
        pytest.skip("no C compiler to build GenDisCal with")
    workdir = tmp_path_factory.mktemp("gendiscal")
    binary = str(workdir / "GenDisCal")
    sources = sorted(glob.glob(os.path.join(VENDOR, "src", "*.c")))
    subprocess.run(
        [compiler, "-O3", "-w", "-DNOOPENMP", "-I", os.path.join(VENDOR, "include"), *sources,
         os.path.join(VENDOR, "GenDisCal.c"), "-o", binary, "-lm"],
        check=True,
    )
    return GenDisCal(binary, str(workdir))


@pytest.fixture(scope="session")
def genomes(tmp_path_factory):
    """Paths of the test genomes as plain FASTA files, by short name."""
    directory = tmp_path_factory.mktemp("genomes")
    paths = {}
    for name in ("EC590", "K12"):
        path = directory / f"{name}.fasta"
        with gzip.open(os.path.join(DATA, f"e.coli-{name}.fasta.gz"), "rb") as source:
            path.write_bytes(source.read())
        paths[name] = str(path)
    messy = directory / "messy.fasta"
    messy.write_bytes(MESSY)
    paths["messy"] = str(messy)
    return paths
