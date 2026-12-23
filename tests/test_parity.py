"""pygendiscal must return what the GenDisCal program returns."""

import gzip
import math
import os
import shutil
import struct
import subprocess

import pytest

import pygendiscal
from pygendiscal import Signature

from conftest import VENDOR

# (arguments of Signature.from_file, the matching --basis arguments)
BASES = [
    ({"basis": "karl", "k": 4}, ["-b", "karl", "4"]),
    ({"basis": "karl", "k": 6}, ["-b", "karl", "6"]),
    ({"basis": "karl", "k": 5, "single_strand": True}, ["-b", "s_karl", "5"]),
    ({"basis": "karlL", "k": 4}, ["-b", "karlL", "4"]),
    ({"basis": "freq", "k": 3}, ["-b", "freq", "3"]),
    ({"basis": "freq", "k": 7}, ["-b", "freq", "7"]),
    ({"basis": "exp", "k": 4}, ["-b", "exp", "4"]),
    ({"basis": "mmzinf", "k": 4}, ["-b", "mmzinf", "4"]),
    ({"basis": "minhash"}, ["-b", "minhash"]),
    ({"basis": "minhash", "k": 17}, ["-b", "minhash", "17"]),
    ({"basis": "GC"}, ["-b", "GC"]),
    ({"basis": "len"}, ["-b", "len"]),
    ({"preset": "PaSiT4"}, ["-p", "PaSiT4"]),
    ({"preset": "PaSiT6"}, ["-p", "PaSiT6"]),
    ({"preset": "TETRA"}, ["-p", "TETRA"]),
    ({"preset": "approxANI"}, ["-p", "approxANI"]),
    ({"preset": "approxANI-binomial"}, ["-p", "approxANI-binomial"]),
]

# (arguments of Signature.from_file, arguments of distance, GenDisCal options)
COMPARISONS = [
    ({"preset": "PaSiT4"}, {"preset": "PaSiT4"}, ["-p", "PaSiT4"]),
    ({"preset": "PaSiT6"}, {"preset": "PaSiT6"}, ["-p", "PaSiT6"]),
    ({"preset": "TETRA"}, {"preset": "TETRA"}, ["-p", "TETRA"]),
    ({"preset": "approxANI"}, {"preset": "approxANI"}, ["-p", "approxANI"]),
    ({"preset": "approxANI-binomial"}, {"preset": "approxANI-binomial"}, ["-p", "approxANI-binomial"]),
    ({}, {}, []),
    ({"basis": "karl", "k": 5}, {"method": "PaSiT", "param": 0.05}, ["-b", "karl", "5", "-m", "PaSiT", "0.05"]),
    ({"basis": "karl", "k": 4}, {"method": "SVC"}, ["-b", "karl", "4", "-m", "SVC"]),
    ({"basis": "karl", "k": 4}, {"method": "hamming"}, ["-b", "karl", "4", "-m", "hamming"]),
    ({"basis": "karl", "k": 4}, {"method": "sateucl"}, ["-b", "karl", "4", "-m", "sateucl"]),
    ({"basis": "karlL", "k": 4}, {"method": "PaSiTL"}, ["-b", "karlL", "4", "-m", "PaSiTL"]),
    ({"basis": "karlL", "k": 4}, {"method": "PaSiT"}, ["-b", "karlL", "4", "-m", "PaSiT"]),
    ({"basis": "freq", "k": 4}, {"method": "manhattan"}, ["-b", "freq", "4", "-m", "manhattan"]),
    ({"basis": "freq", "k": 4}, {"method": "euclid"}, ["-b", "freq", "4", "-m", "euclid"]),
    ({"basis": "freq", "k": 6}, {"method": "corr"}, ["-b", "freq", "6", "-m", "corr"]),
    ({"basis": "exp", "k": 4}, {"method": "rankcorr"}, ["-b", "exp", "4", "-m", "rankcorr"]),
    ({"basis": "mmzinf", "k": 5}, {"method": "pearson"}, ["-b", "mmzinf", "5", "-m", "pearson"]),
    ({"basis": "minhash", "k": 17}, {"method": "approxANI", "param": 17}, ["-b", "minhash", "17", "-m", "approxANI", "17"]),
    ({"basis": "minhash", "k": 17}, {"method": "approxANI-binomial", "param": 17},
     ["-b", "minhash", "17", "-m", "approxANI-binomial", "17"]),
]

# the methods GenDisCal can report as a similarity with --common_format
SIMILARITIES = [
    ({"preset": "TETRA"}, {"preset": "TETRA"}, ["-p", "TETRA", "--common_format"]),
    ({"preset": "approxANI"}, {"preset": "approxANI"}, ["-p", "approxANI", "--common_format"]),
    ({"preset": "approxANI-binomial"}, {"preset": "approxANI-binomial"}, ["-p", "approxANI-binomial", "--common_format"]),
    ({"basis": "freq", "k": 4}, {"method": "rankcorr"}, ["-b", "freq", "4", "-m", "rankcorr", "--common_format"]),
]

NAMES = ("EC590", "K12", "messy")


def ident(case):
    return " ".join(case[-1]) or "defaults"


def signatures(genomes, **options):
    # GenDisCal drops the contig with IUPAC codes of the messy genome
    return [Signature.from_file(genomes[name], invalid="ignore", **options) for name in NAMES]


@pytest.mark.parametrize("case", BASES, ids=ident)
def test_signatures_are_identical(gendiscal, genomes, case):
    options, cli_options = case
    files = [genomes[name] for name in NAMES]
    expected = {s.name: s for s in pygendiscal.load(gendiscal.database(files, *cli_options))}
    assert len(expected) == len(NAMES)
    for signature in signatures(genomes, **options):
        reference = expected[signature.name]
        assert signature.basis == reference.basis
        assert signature.tobytes() == reference.tobytes()


@pytest.mark.parametrize("case", BASES, ids=ident)
def test_database_is_identical(gendiscal, genomes, case):
    options, cli_options = case
    files = [genomes[name] for name in NAMES]
    with open(gendiscal.database(files, *cli_options), "rb") as handle:
        expected = handle.read()
    assert pygendiscal.dumps(signatures(genomes, **options)) == expected


def undefined(signature):
    values = signature.tolist()
    return any(isinstance(value, float) and not math.isfinite(value) for value in values)


@pytest.mark.parametrize("case", COMPARISONS + SIMILARITIES, ids=ident)
def test_distances_are_identical(gendiscal, genomes, case):
    options, method, cli_options = case
    similarity = "--common_format" in cli_options
    compare = pygendiscal.similarity if similarity else pygendiscal.distance
    expected = gendiscal.distances([genomes[name] for name in NAMES], *cli_options)
    sigs = signatures(genomes, **options)
    checked = 0
    for a in sigs:
        for b in sigs:
            reported = expected.get((a.name, b.name), expected.get((b.name, a.name)))
            if undefined(a) or undefined(b):
                # the tiny messy genome has no defined z-scores. GenDisCal leaves
                # undefined results out of its output, with two exceptions: a
                # genome compared with itself, where it does not look at the
                # values, and rank correlation, where ranking the NaN values
                # like numbers yields a figure that means nothing
                ranked = method.get("method") in ("rankcorr", "spearman")
                assert reported is None or a.name == b.name or ranked
                with pytest.raises(ValueError, match="undefined values"):
                    compare(a, b, **method)
            else:
                ours = compare(a, b, **method)
                # the program prints six decimals
                assert round(ours, 6) == pytest.approx(reported, abs=1e-9)
                checked += 1
    assert checked >= 4


def test_comparing_leaves_signatures_alone(genomes):
    """GenDisCal 1.3.1 sorted signatures in place when computing rank correlations."""
    sigs = signatures(genomes, basis="freq", k=4)
    before = [s.tobytes() for s in sigs]
    first = pygendiscal.pairwise(sigs, method="rankcorr").tolist()
    assert [s.tobytes() for s in sigs] == before
    assert pygendiscal.pairwise(sigs, method="rankcorr").tolist() == first
    assert first[0][2] > 0.4 and first[1][2] > 0.4


def test_distances_from_gendiscal_signatures(gendiscal, genomes):
    """Signatures computed by GenDisCal give the very same distances as ours."""
    files = [genomes[name] for name in NAMES]
    theirs = {s.name: s for s in pygendiscal.load(gendiscal.database(files, "-p", "PaSiT4"))}
    ours = {s.name: s for s in signatures(genomes, preset="PaSiT4")}
    for a in ours:
        for b in ours:
            assert pygendiscal.distance(ours[a], ours[b]) == pygendiscal.distance(theirs[a], theirs[b])


def test_gendiscal_reads_our_database(gendiscal, genomes, tmp_path):
    files = [genomes[name] for name in NAMES]
    database = tmp_path / "ours.sdb"
    pygendiscal.dump(signatures(genomes, preset="PaSiT4"), database)
    assert gendiscal.distances([str(database)], "-p", "PaSiT4") == gendiscal.distances(files, "-p", "PaSiT4")


def test_reads_sig_files_of_gendiscal(gendiscal, genomes, tmp_path):
    """`--keepsigs` leaves a .sig file next to each input."""
    copy = tmp_path / "K12.fasta"
    shutil.copy(genomes["K12"], copy)
    gendiscal.distances([str(copy), genomes["EC590"]], "-p", "PaSiT4", "-k")
    loaded = Signature.load(str(copy) + ".sig")
    ours = Signature.from_file(genomes["K12"], preset="PaSiT4")
    assert loaded.name == ours.name == "K12.fasta"
    assert loaded.tobytes() == ours.tobytes()
    with open(str(copy) + ".sig", "rb") as handle:
        assert handle.read() == ours.dumps()
    # GenDisCal 1.3.1 wrote these files without the leading "GS" marker
    assert Signature.loads(ours.dumps()[4:]).tobytes() == ours.tobytes()


def test_from_sequences_matches_from_file(genomes):
    for name in ("EC590", "messy"):
        with open(genomes[name], "rb") as handle:
            sequences = pygendiscal._gendiscal._read_fasta(handle.read())
        for options in ({"preset": "PaSiT4"}, {"preset": "approxANI"}, {"basis": "len"}):
            a = Signature.from_sequences(sequences, invalid="ignore", **options)
            b = Signature.from_file(genomes[name], invalid="ignore", **options)
            assert a.tobytes() == b.tobytes()


def test_gzip_matches_plain(genomes, tmp_path):
    for name in NAMES:
        compressed = tmp_path / f"{name}.fasta.gz"
        with open(genomes[name], "rb") as handle:
            compressed.write_bytes(gzip.compress(handle.read(), 1))
        a = Signature.from_file(compressed, invalid="ignore")
        b = Signature.from_file(genomes[name], invalid="ignore")
        assert a.name == b.name == f"{name}.fasta"
        assert a.tobytes() == b.tobytes()


def test_messy_genome_filtering(genomes):
    """The rules of GenDisCal's reader, spelled out on the length signature."""
    def length(**options):
        return Signature.from_file(genomes["messy"], basis="len", **options).tolist()[0]

    headerless, mixed, crlf = 2400, 2880, 2700
    gaps, short, iupac, last = 1500 + 50 + 1800, 400, 3000, 3000
    assert length(invalid="ignore") == headerless + mixed + crlf + gaps + last
    assert length(invalid="ignore", min_length=0) == headerless + mixed + crlf + gaps + short + last
    assert length(invalid="ignore", min_length=2900) == gaps + last
    with pytest.raises(ValueError, match="other than A, C, G, T, U and N"):
        length()
    with pytest.warns(pygendiscal.InvalidSequenceWarning):
        assert length(invalid="warn") == length(invalid="ignore")
    assert iupac >= pygendiscal.DEFAULT_MIN_LENGTH  # it is dropped for its content, not its length


def test_whole_file_is_read(gendiscal, tmp_path):
    """GenDisCal 1.3.1 stopped reading when a line break ended its 16 MiB buffer."""
    edge = 0x1000000 - 2
    header = b">a\n"
    first = (b"ACGT" * (edge // 4 + 1))[: edge - len(header)]
    rest = (b"ACGT" * 250 + b"\n") * 5
    path = tmp_path / "edge.fasta"
    path.write_bytes(header + first + b"\n" + rest)
    full = len(first) + 5000
    assert Signature.from_file(path, basis="len").tolist() == [full]
    with open(gendiscal.database([str(path)], "-b", "len"), "rb") as handle:
        assert struct.unpack("=Q", handle.read()[-8:])[0] == full


def test_version_matches_vendored_sources():
    if os.path.exists(os.path.join(VENDOR, ".git")) and shutil.which("git"):
        commit = subprocess.run(
            ["git", "-C", VENDOR, "rev-parse", "HEAD"], capture_output=True, text=True, check=True
        ).stdout.strip()
        assert commit == pygendiscal.__gendiscal_commit__
    with open(os.path.join(VENDOR, "GenDisCal.c"), encoding="latin-1") as handle:
        source = handle.read()
    assert f'"GenDisCal v{pygendiscal.__gendiscal_version__}"' in source
