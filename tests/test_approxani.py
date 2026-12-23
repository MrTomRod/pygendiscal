"""approxANI: what is compared, and what the estimate is worth.

A minhash signature holds the number of sampled k-mers in element 0, then the
smallest hashes in increasing order, then padding (the largest int64) when the
genome has fewer hashes than the signature has room for.
"""

import math
import random

import pytest

import pygendiscal
from pygendiscal import Signature

PADDING = 2**63 - 1
ALPHABET = bytes(b"ACGT"[i % 4] for i in range(256))


def random_sequence(size, seed):
    return random.Random(seed).randbytes(size).translate(ALPHABET)


def mutated(sequence, rate, seed):
    rng = random.Random(seed)
    result = bytearray(sequence)
    for i, base in enumerate(result):
        if rng.random() < rate:
            result[i] = rng.choice(b"ACGT".replace(bytes([base]), b""))
    return bytes(result)


def sketch(sequence):
    return Signature.from_sequences(sequence, preset="approxANI", min_length=0)


def hashes(signature):
    return [value for value in signature.tolist()[1:] if value != PADDING]


def ani(a, b):
    return 1 - pygendiscal.distance(a, b, preset="approxANI")


def expected_ani(a, b, k=21):
    """The estimate from the hashes alone: Jaccard index over the range of
    hashes that both signatures cover, converted as Mash does."""
    x, y = hashes(a), hashes(b)
    limit = min(x[-1] if len(x) == len(a.tolist()) - 1 else PADDING,
                y[-1] if len(y) == len(b.tolist()) - 1 else PADDING)
    x, y = {v for v in x if v <= limit}, {v for v in y if v <= limit}
    jaccard = len(x & y) / len(x | y)
    return 1 + math.log(2 * jaccard / (1 + jaccard)) / k if jaccard else 0.0


def test_layout():
    short, full = sketch(random_sequence(60_000, 1)), sketch(random_sequence(400_000, 2))
    for signature in (short, full):
        values = signature.tolist()
        assert len(values) == 3000
        assert hashes(signature) == sorted(set(hashes(signature)))
    # every sampled k-mer of a short genome is kept, the rest is padding
    values = short.tolist()
    assert values[0] == len(hashes(short)) < 2999
    assert values[1 + values[0]:] == [PADDING] * (2999 - values[0])
    # a long genome fills the signature with its smallest hashes
    assert full.tolist()[0] > len(hashes(full)) == 2999


@pytest.mark.parametrize("size", [5_000, 20_000, 60_000, 130_000])
def test_unrelated_short_sequences_share_nothing(size):
    """Padding used to count as shared hashes: 60 kb gave 97% identity."""
    a, b = sketch(random_sequence(size, 11)), sketch(random_sequence(size, 17))
    assert PADDING in a.tolist() and PADDING in b.tolist()
    assert not set(hashes(a)) & set(hashes(b))
    assert pygendiscal.distance(a, b, preset="approxANI") == 1
    assert pygendiscal.similarity(a, b, preset="approxANI") == 0


def test_equal_kmer_counts_are_not_a_shared_hash():
    """Equal counts in element 0 used to give 62% identity to unrelated genomes."""
    a, b = sketch(random_sequence(200_000, 13)), sketch(random_sequence(200_000, 20))
    assert a.tolist()[0] == b.tolist()[0] == 4530
    assert not set(hashes(a)) & set(hashes(b))
    assert pygendiscal.distance(a, b, preset="approxANI") == 1


@pytest.mark.parametrize("size", [5_000, 20_000, 60_000, 130_000, 200_000, 1_000_000])
@pytest.mark.parametrize("rate", [0.01, 0.05])
def test_estimate_follows_the_mutation_rate(size, rate):
    genome = random_sequence(size, 99)
    a, b = sketch(genome), sketch(mutated(genome, rate, 5))
    assert ani(a, b) == pytest.approx(expected_ani(a, b), abs=1e-12)
    assert ani(a, b) == pytest.approx(1 - rate, abs=0.004)
    assert ani(a, b) == ani(b, a)


@pytest.mark.parametrize("size", [5_000, 60_000, 400_000])
def test_identical_sequences(size):
    genome = random_sequence(size, 3)
    a, b = sketch(genome), sketch(genome)
    assert a.tobytes() == b.tobytes()
    assert pygendiscal.distance(a, b, preset="approxANI") == 0
    assert pygendiscal.similarity(a, b, preset="approxANI") == 100


def test_partial_overlap():
    """Half of each genome is shared and identical: Jaccard index near 1/3."""
    shared = random_sequence(40_000, 1)
    a = sketch(shared + random_sequence(40_000, 2))
    b = sketch(shared + random_sequence(40_000, 3))
    assert ani(a, b) == pytest.approx(expected_ani(a, b), abs=1e-12)
    assert ani(a, b) == pytest.approx(1 + math.log(2 * (1 / 3) / (1 + 1 / 3)) / 21, abs=0.003)


def test_short_against_long():
    """A complete hash set compared with a truncated one."""
    genome = random_sequence(2_000_000, 3)
    part, whole = sketch(genome[:60_000]), sketch(genome)
    assert PADDING in part.tolist() and PADDING not in whole.tolist()
    assert ani(part, whole) == pytest.approx(expected_ani(part, whole), abs=1e-12)
    assert ani(part, whole) == ani(whole, part)
    assert 0.8 < ani(part, whole) < 0.9      # containment is not identity


def test_no_shared_hash_is_the_end_of_the_scale():
    """Distance 1 means "no shared hash", and the next value down is far away."""
    a = sketch(random_sequence(400_000, 1))
    one_shared = 1 + math.log(2 * (1 / 5999) / (1 + 1 / 5999)) / 21
    assert one_shared == pytest.approx(0.619, abs=0.001)
    assert pygendiscal.distance(a, sketch(random_sequence(400_000, 2)), preset="approxANI") == 1


def empty_sketch():
    """A stored signature without hashes, as version 0.2.0 could produce."""
    signature = sketch(random_sequence(60_000, 1))
    values = [0] + [PADDING] * 2999
    raw = bytearray(signature.dumps())
    payload = b"".join(v.to_bytes(8, "little", signed=True) for v in values)
    raw[-len(payload):] = payload
    return pygendiscal.loads(bytes(raw))[0]


def test_signature_without_hashes():
    for sequence in ("ACGT" * 4, "N" * 5000, "ACGTTGCAAC" * 3):   # the last one: 21-mers, none sampled
        with pytest.raises(ValueError, match="no signature can be computed"):
            sketch(sequence)
    empty = empty_sketch()
    assert hashes(empty) == []
    other = sketch(random_sequence(60_000, 1))
    for a, b in ((empty, other), (other, empty), (empty, empty_sketch())):
        with pytest.raises(ValueError, match="empty signature"):
            pygendiscal.distance(a, b, preset="approxANI")
    with pytest.raises(ValueError, match="empty signature"):
        pygendiscal.pairwise([other, empty], preset="approxANI")


def test_signatures_made_by_version_0_1_0_still_work():
    """0.1.0 overwrote the last hash of a short signature with padding."""
    genome = random_sequence(60_000, 99)
    a, b = sketch(genome), sketch(mutated(genome, 0.01, 5))
    old = []
    for signature in (a, b):
        values = signature.tolist()
        values[values[0]] = PADDING
        raw = bytearray(signature.dumps())
        payload = b"".join(v.to_bytes(8, "little", signed=True) for v in values)
        raw[-len(payload):] = payload
        old.append(pygendiscal.loads(bytes(raw))[0])
    assert len(hashes(old[0])) == len(hashes(a)) - 1
    assert ani(*old) == pytest.approx(ani(a, b), abs=2e-4)
    assert ani(old[0], b) == pytest.approx(ani(a, b), abs=2e-4)


# --- approxANI-binomial -------------------------------------------------------

def binomial_ani(a, b):
    return 1 - pygendiscal.distance(a, b, preset="approxANI-binomial")


def test_binomial_uses_the_same_signatures():
    genome = random_sequence(60_000, 1)
    assert (Signature.from_sequences(genome, preset="approxANI-binomial").tobytes()
            == Signature.from_sequences(genome, preset="approxANI").tobytes())
    assert pygendiscal.PRESETS["approxANI-binomial"].basis == "minhash"


@pytest.mark.parametrize("size", [5_000, 60_000, 400_000])
@pytest.mark.parametrize("rate", [0.01, 0.05, 0.10, 0.15])
def test_binomial_is_the_exponential_of_the_mash_identity(size, rate):
    """identity = (2j / (1 + j)) ** (1 / k) = exp(Mash identity - 1)"""
    genome = random_sequence(size, 99)
    a, b = sketch(genome), sketch(mutated(genome, rate, 5))
    assert binomial_ani(a, b) == pytest.approx(math.exp(ani(a, b) - 1), abs=1e-12)
    assert binomial_ani(a, b) > ani(a, b)
    assert binomial_ani(a, b) == binomial_ani(b, a)
    assert (pygendiscal.similarity(a, b, preset="approxANI-binomial")
            == pytest.approx(100 * binomial_ani(a, b), abs=1e-10))


@pytest.mark.parametrize("rate, tolerance", [(0.01, 0.002), (0.05, 0.004), (0.10, 0.008), (0.15, 0.012)])
def test_binomial_follows_the_mutation_rate(rate, tolerance):
    """Averaged over genomes, the binomial estimate is centred on the identity
    while approxANI falls below it as the genomes diverge."""
    binomial, mash = [], []
    for seed in range(6):
        genome = random_sequence(200_000, seed)
        a, b = sketch(genome), sketch(mutated(genome, rate, 100 + seed))
        binomial.append(binomial_ani(a, b))
        mash.append(ani(a, b))
    mean = sum(binomial) / len(binomial)
    assert mean == pytest.approx(1 - rate, abs=tolerance / 2)
    assert all(value == pytest.approx(1 - rate, abs=tolerance) for value in binomial)
    if rate >= 0.10:
        assert sum(mash) / len(mash) < 1 - rate - 0.003


def test_binomial_end_points():
    genome = random_sequence(60_000, 3)
    a, b, other = sketch(genome), sketch(genome), sketch(random_sequence(60_000, 4))
    assert pygendiscal.distance(a, b, preset="approxANI-binomial") == 0
    assert pygendiscal.similarity(a, b, preset="approxANI-binomial") == 100
    assert pygendiscal.distance(a, other, preset="approxANI-binomial") == 1
    assert pygendiscal.similarity(a, other, preset="approxANI-binomial") == 0
    with pytest.raises(ValueError, match="empty signature"):
        pygendiscal.distance(a, empty_sketch(), preset="approxANI-binomial")
    karl = Signature.from_sequences(genome, preset="PaSiT4", min_length=0)
    with pytest.raises(ValueError):
        pygendiscal.distance(karl, karl, method="approxANI-binomial")


def test_binomial_batches():
    sigs = [sketch(mutated(random_sequence(60_000, 1), rate, 2)) for rate in (0.0, 0.02, 0.06)]
    matrix = pygendiscal.pairwise(sigs, preset="approxANI-binomial", threads=2)
    for i in range(3):
        for j in range(3):
            assert matrix[i, j] == pygendiscal.distance(sigs[i], sigs[j], preset="approxANI-binomial")
