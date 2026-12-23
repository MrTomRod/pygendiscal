"""The Python side: object behaviour, errors, storage and batches."""

import pickle
import random
import threading

import pytest

import pygendiscal
from pygendiscal import Signature

np = pytest.importorskip("numpy")


def random_genome(seed, length=6000, contigs=3):
    rng = random.Random(seed)
    return ["".join(rng.choices("ACGT", k=length)) for _ in range(contigs)]


@pytest.fixture(scope="module")
def sigs():
    return [Signature.from_sequences(random_genome(i), name=f"g{i}") for i in range(12)]


def test_from_sequences_accepts_text_and_bytes():
    genome = random_genome(1)
    reference = Signature.from_sequences(genome).tobytes()
    assert Signature.from_sequences([s.encode() for s in genome]).tobytes() == reference
    assert Signature.from_sequences([bytearray(s.encode()) for s in genome]).tobytes() == reference
    assert Signature.from_sequences(iter(genome)).tobytes() == reference
    assert Signature.from_sequences([s.lower() for s in genome]).tobytes() == reference
    single = Signature.from_sequences(genome[0])
    assert single.tobytes() == Signature.from_sequences([genome[0]]).tobytes()


def test_signature_properties():
    genome = random_genome(2)
    a = Signature.from_sequences(genome, preset="PaSiT6", name="x")
    assert (a.name, a.basis, a.k, len(a)) == ("x", "karl", 6, 4096)
    assert repr(a) == "<Signature 'x' basis='karl' k=6 len=4096>"
    b = Signature.from_sequences(genome, preset="approxANI")
    assert (b.name, b.basis, b.k, len(b)) == (None, "minhash", None, 3000)
    c = Signature.from_sequences(genome, basis="karlL", k=3)
    assert (c.k, len(c)) == (3, 65)
    assert Signature.from_sequences(genome, basis="len").tolist() == [18000]
    gc = Signature.from_sequences(["GGCC" * 600, "ATAT" * 600], basis="GC").tolist()
    assert gc == [0.5]


def test_signature_is_immutable():
    a = Signature.from_sequences(random_genome(3), name="x")
    with pytest.raises(AttributeError):
        a.name = "y"
    with pytest.raises(AttributeError):
        a.anything = 1
    view = memoryview(a)
    assert view.readonly
    with pytest.raises(TypeError):
        view[0] = 1.0
    array = np.asarray(a)
    assert not array.flags.writeable
    with pytest.raises(TypeError):
        Signature()


def test_buffer_protocol():
    genome = random_genome(4)
    for options, dtype in (({"preset": "PaSiT4"}, "float64"), ({"preset": "approxANI"}, "int64"),
                           ({"basis": "len"}, "uint64")):
        signature = Signature.from_sequences(genome, **options)
        array = np.asarray(signature)
        assert array.dtype == dtype
        assert array.shape == (len(signature),)
        assert array.tolist() == signature.tolist()
        assert array.tobytes() == signature.tobytes()
    # the view keeps the signature alive
    array = np.asarray(Signature.from_sequences(genome))
    assert np.isfinite(array).all()


def test_invalid_sequences():
    good = "ACGT" * 1000
    bad = "ACGR" * 1000
    with pytest.raises(ValueError, match="1 of the 2 sequence"):
        Signature.from_sequences([good, bad])
    with pytest.warns(pygendiscal.InvalidSequenceWarning, match="left out"):
        warned = Signature.from_sequences([good, bad], invalid="warn")
    ignored = Signature.from_sequences([good, bad], invalid="ignore")
    assert warned.tobytes() == ignored.tobytes() == Signature.from_sequences([good]).tobytes()
    # nothing usable left
    with pytest.raises(ValueError, match="no signature can be computed"):
        Signature.from_sequences([bad], invalid="ignore")
    with pytest.raises(ValueError, match="no signature can be computed"):
        Signature.from_sequences([bad], invalid="ignore", basis="len")
    with pytest.raises(ValueError):
        Signature.from_sequences(["ACGT\0" * 1000])
    with pytest.raises(ValueError, match="invalid must be"):
        Signature.from_sequences([good], invalid="skip")
    # a short invalid sequence is filtered out before it is looked at
    Signature.from_sequences([good, "ACGR"])
    # non-ASCII text is invalid, not an encoding error
    with pytest.raises(ValueError, match="other than"):
        Signature.from_sequences([good, "ACGÄ" * 1000])


def test_min_length():
    short = "ACGT" * 400
    assert pygendiscal.DEFAULT_MIN_LENGTH == 2000
    with pytest.raises(ValueError, match="0 are at least 2000 long"):
        Signature.from_sequences([short])
    with pytest.raises(ValueError, match="no signature can be computed"):
        Signature.from_sequences([])
    assert Signature.from_sequences([short], min_length=0, basis="len").tolist() == [1600]
    assert Signature.from_sequences([short, "", short], min_length=0, basis="len").tolist() == [3200]


def test_option_errors():
    genome = random_genome(5)
    for options in ({"basis": "nope"}, {"preset": "nope"}, {"preset": "GC"}, {"basis": "karl", "k": 0},
                    {"basis": "karl", "k": 16}, {"basis": "exp", "k": 2}, {"basis": "GC", "k": 4},
                    {"basis": "minhash", "k": 12}):
        with pytest.raises(ValueError):
            Signature.from_sequences(genome, **options)
    with pytest.raises(TypeError):
        Signature.from_sequences(genome, preset="PaSiT4", k=4)
    a = Signature.from_sequences(genome)
    for options in ({"method": "nope"}, {"preset": "nope"}, {"method": "corr", "param": 1},
                    {"method": "PaSiT", "param": -1}):
        with pytest.raises(ValueError):
            pygendiscal.distance(a, a, **options)
    with pytest.raises(TypeError):
        pygendiscal.distance(a, a, preset="PaSiT4", method="PaSiT")
    with pytest.raises(TypeError):
        pygendiscal.distance(a, None)


def test_incompatible_signatures():
    genome = random_genome(6)
    karl4 = Signature.from_sequences(genome, basis="karl", k=4)
    karl5 = Signature.from_sequences(genome, basis="karl", k=5)
    freq4 = Signature.from_sequences(genome, basis="freq", k=4)
    minhash = Signature.from_sequences(genome, preset="approxANI")
    length = Signature.from_sequences(genome, basis="len")
    with pytest.raises(ValueError, match="different lengths"):
        pygendiscal.distance(karl4, karl5)
    with pytest.raises(ValueError, match="different bases"):
        pygendiscal.distance(karl4, freq4)
    with pytest.raises(ValueError, match="different bases"):
        pygendiscal.distance(karl4, minhash)
    for a, method in ((minhash, "PaSiT"), (karl4, "approxANI"), (karl4, "PaSiTL"), (length, "manhattan")):
        with pytest.raises(ValueError, match="this method cannot compare"):
            pygendiscal.distance(a, a, method=method)
    with pytest.raises(ValueError, match="different lengths"):
        pygendiscal.pairwise([karl4, karl4, karl5])
    with pytest.raises(ValueError, match="different bases"):
        pygendiscal.distance_pairs([(karl4, karl4), (karl4, freq4)])
    with pytest.raises(TypeError):
        pygendiscal.pairwise([karl4, "x"])


def test_distance_and_similarity():
    a = Signature.from_sequences(random_genome(7))
    b = Signature.from_sequences(random_genome(8))
    d = pygendiscal.distance(a, b)
    assert 0 < d <= 1
    assert d == pygendiscal.distance(b, a) == pygendiscal.distance(a, b, preset="PaSiT4")
    assert d == pygendiscal.distance(a, b, method="SVC", param=0.02)
    assert pygendiscal.distance(a, a) == 0
    # full precision, against the definition of PaSiT
    x, y = np.asarray(a), np.asarray(b)
    assert d == pytest.approx(np.minimum(np.abs(x - y), 0.02).mean() / 0.02, rel=1e-12)
    # PaSiT has no similarity
    for method in ("PaSiT", "manhattan", "euclid", "hamming", "sateucl"):
        with pytest.raises(ValueError, match="no similarity counterpart"):
            pygendiscal.similarity(a, b, method=method)
    with pytest.raises(ValueError, match="not 1 - ANI"):
        pygendiscal.pairwise([a, b], preset="PaSiT4", similarity=True)

    # correlations: similarity is r, distance is (1 - r) / 2
    r = pygendiscal.similarity(a, b, method="corr")
    assert r == pytest.approx(np.corrcoef(x, y)[0, 1], rel=1e-9)
    assert pygendiscal.distance(a, b, method="corr") == pytest.approx((1 - r) / 2, rel=1e-9)
    assert pygendiscal.similarity(a, a, method="corr") == 1
    assert pygendiscal.similarity(a, a, method="rankcorr") == 1
    assert pygendiscal.distance(a, a, method="rankcorr") == 0

    # approxANI: similarity is the identity in percent
    genome = random_genome(9, length=40000, contigs=1)[0]
    rng = random.Random(0)
    mutated = "".join(rng.choice("ACGT") if rng.random() < 0.02 else base for base in genome)
    m1 = Signature.from_sequences(genome, preset="approxANI")
    m2 = Signature.from_sequences(mutated, preset="approxANI")
    ani = pygendiscal.similarity(m1, m2, preset="approxANI")
    assert 95 < ani < 100
    assert pygendiscal.distance(m1, m2, preset="approxANI") == pytest.approx(1 - ani / 100, rel=1e-12)
    assert pygendiscal.similarity(m1, m1, preset="approxANI") == 100
    assert pygendiscal.distance(m1, m1, preset="approxANI") == 0


def test_pairwise(sigs):
    n = len(sigs)
    square = pygendiscal.pairwise(sigs)
    assert square.shape == (n, n) and len(square) == n
    matrix = np.asarray(square)
    assert matrix.shape == (n, n) and not matrix.flags.writeable
    assert (matrix == matrix.T).all() and (matrix.diagonal() == 0).all()
    for i in range(n):
        for j in range(n):
            assert square[i, j] == pygendiscal.distance(sigs[i], sigs[j])
    assert square[-1] == matrix[-1].tolist() and square.tolist() == matrix.tolist()
    with pytest.raises(IndexError):
        square[n, 0]

    condensed = pygendiscal.pairwise(sigs, condensed=True)
    assert condensed.shape == (n * (n - 1) // 2,)
    expected = [matrix[i, j] for i in range(n) for j in range(i + 1, n)]
    assert condensed.tolist() == expected == np.asarray(condensed).tolist()

    queries = sigs[:3]
    search = pygendiscal.pairwise(sigs, queries)
    assert search.shape == (3, n)
    assert np.array_equal(np.asarray(search), matrix[:3])
    with pytest.raises(ValueError):
        pygendiscal.pairwise(sigs, queries, condensed=True)

    assert pygendiscal.pairwise([]).shape == (0, 0)
    assert pygendiscal.pairwise([], condensed=True).shape == (0,)
    assert pygendiscal.pairwise(sigs[:1], condensed=True).tolist() == []
    assert pygendiscal.pairwise(sigs, []).shape == (0, n)

    similar = np.asarray(pygendiscal.pairwise(sigs, method="corr", similarity=True))
    assert (similar.diagonal() == 1).all()
    assert similar[0, 1] == pygendiscal.similarity(sigs[0], sigs[1], method="corr")


def test_distance_pairs(sigs):
    pairs = [(sigs[0], sigs[1]), (sigs[5], sigs[2]), (sigs[3], sigs[3]), (sigs[1], sigs[0])]
    result = pygendiscal.distance_pairs(pairs)
    assert result.shape == (4,)
    assert result.tolist() == [pygendiscal.distance(a, b) for a, b in pairs]
    assert result[0] == result[3] and result[2] == 0
    assert np.asarray(result).tolist() == result.tolist()
    assert pygendiscal.distance_pairs(iter(pairs)).tolist() == result.tolist()
    assert pygendiscal.distance_pairs([]).tolist() == []
    with pytest.raises(TypeError):
        pygendiscal.distance_pairs([(sigs[0], "x")])
    with pytest.raises(IndexError):
        result[4]


@pytest.mark.parametrize("method", ["PaSiT", "corr", "rankcorr", "euclid"])
@pytest.mark.parametrize("threads", [2, 5, 64, 0])
def test_threads_give_the_same_result(sigs, method, threads):
    pairs = [(a, b) for a in sigs for b in sigs]
    for call in (
        lambda t: pygendiscal.pairwise(sigs, method=method, threads=t),
        lambda t: pygendiscal.pairwise(sigs, method=method, threads=t, condensed=True),
        lambda t: pygendiscal.pairwise(sigs, sigs[:5], method=method, threads=t),
        lambda t: pygendiscal.distance_pairs(pairs, method=method, threads=t),
    ):
        assert call(threads).tolist() == call(1).tolist()
    with pytest.raises(ValueError):
        pygendiscal.pairwise(sigs, threads=-1)


def test_signatures_can_be_shared_between_threads(sigs):
    """Sketching and comparing run without the interpreter lock."""
    genomes = [random_genome(100 + i, length=50000) for i in range(8)]
    expected = [Signature.from_sequences(g, preset="PaSiT6").tobytes() for g in genomes]
    reference = pygendiscal.pairwise(sigs, method="rankcorr").tolist()
    results, matrices = [None] * 8, [None] * 8

    def work(i):
        results[i] = Signature.from_sequences(genomes[i], preset="PaSiT6").tobytes()
        matrices[i] = pygendiscal.pairwise(sigs, method="rankcorr").tolist()

    workers = [threading.Thread(target=work, args=(i,)) for i in range(8)]
    for worker in workers:
        worker.start()
    for worker in workers:
        worker.join()
    assert results == expected
    assert all(matrix == reference for matrix in matrices)


def test_storage(sigs, tmp_path):
    a = sigs[0]
    for restored in (Signature.loads(a.dumps()), pickle.loads(pickle.dumps(a))):
        assert (restored.name, restored.basis, restored.k) == (a.name, a.basis, a.k)
        assert restored.tobytes() == a.tobytes()
        assert pygendiscal.distance(restored, sigs[1]) == pygendiscal.distance(a, sigs[1])
    a.dump(tmp_path / "a.sig")
    assert Signature.load(tmp_path / "a.sig").tobytes() == a.tobytes()

    pygendiscal.dump(sigs, tmp_path / "all.sdb")
    restored = pygendiscal.load(tmp_path / "all.sdb")
    assert [s.name for s in restored] == [s.name for s in sigs]
    assert [s.tobytes() for s in restored] == [s.tobytes() for s in sigs]
    assert pygendiscal.loads(pygendiscal.dumps([])) == []
    with pytest.raises(ValueError, match="expected one signature"):
        Signature.load(tmp_path / "all.sdb")

    for options in ({"preset": "approxANI"}, {"basis": "len"}, {"basis": "GC"}, {"basis": "karlL", "k": 3}):
        signature = Signature.from_sequences(random_genome(11), **options)
        restored = Signature.loads(signature.dumps())
        assert restored.name is None and restored.basis == signature.basis
        assert restored.tobytes() == signature.tobytes()

    named = Signature.from_sequences(random_genome(12), name="Ünïcode näme")
    assert Signature.loads(named.dumps()).name == "Ünïcode näme"


def test_corrupt_storage(sigs):
    data = pygendiscal.dumps(sigs[:2])
    for corrupt in (b"", b"abc", data[:-1], data[:40], data + b"x", b"\0" * 64, b"\xff" * 64,
                    b">seq\nACGT\n"):
        with pytest.raises(ValueError):
            pygendiscal.loads(corrupt)
    with pytest.raises(FileNotFoundError):
        pygendiscal.load("does/not/exist.sdb")
    with pytest.raises(FileNotFoundError):
        Signature.from_file("does/not/exist.fasta")


def test_fasta_names(tmp_path):
    genome = random_genome(13)
    text = "".join(f">c{i}\n{s}\n" for i, s in enumerate(genome))
    for filename, expected in (
        ("sample.fna", "sample.fna"),
        ("GCF_000005845.2_ASM584v2_genomic.fna", "GCF_000005845.2"),
        ("GCA_1.fa", "GCA_1.fa"),
    ):
        path = tmp_path / filename
        path.write_text(text)
        signature = Signature.from_file(path)
        assert signature.name == expected
        assert signature.tobytes() == Signature.from_sequences(genome).tobytes()
    assert Signature.from_file(path, name="mine").name == "mine"
    assert Signature.from_file(str(path)).name == "GCA_1.fa"


def test_versions():
    assert pygendiscal.__gendiscal_version__ == "1.3.1"
    assert len(pygendiscal.__gendiscal_commit__) == 40
    assert pygendiscal.__version__
    assert set(pygendiscal.PRESETS) == {"PaSiT4", "PaSiT6", "TETRA", "approxANI", "approxANI-binomial"}
    assert pygendiscal.PRESETS["PaSiT4"] == ("karl", 4, "PaSiT", 0.02)


# --- genomes without a usable signature ---------------------------------------

COUNTING = [{"preset": "PaSiT4"}, {"preset": "PaSiT6"}, {"preset": "TETRA"}, {"basis": "freq", "k": 4},
            {"basis": "karlL", "k": 4}, {"basis": "mmzinf", "k": 4}]


@pytest.mark.parametrize("options", COUNTING, ids=str)
@pytest.mark.parametrize("sequences", [["N" * 5000], ["N" * 5000 + "ACG"], ["ACG"], ["ACNGTNACN" * 500, "NNNN"]],
                         ids=["all N", "N and 3 bases", "3 bases", "N every third base"])
def test_genome_without_any_kmer(options, sequences):
    """GenDisCal computes a signature of NaN (or of zeros) for these."""
    with pytest.raises(ValueError, match="no signature can be computed.*bases in a row other than N"):
        Signature.from_sequences(sequences, min_length=0, **options)


def test_one_kmer_is_enough_for_a_signature():
    for options, k in (({"preset": "PaSiT4"}, 4), ({"preset": "PaSiT6"}, 6), ({"basis": "freq", "k": 4}, 4)):
        signature = Signature.from_sequences(["N" * 100 + "ACGTAC"[:k] + "N" * 100], min_length=0, **options)
        assert np.isfinite(np.asarray(signature)).all()
    # GC and len do not count k-mers
    assert Signature.from_sequences("N" * 50, basis="len", min_length=0).tolist() == [50.0]
    assert Signature.from_sequences("N" * 50, basis="GC", min_length=0).tolist() == [0.0]


def test_undefined_signature_cannot_be_compared():
    """z-scores need more than a handful of k-mers: GenDisCal stores NaN, and
    reports nothing for such a genome. The signature is kept as GenDisCal makes
    it, but comparing it is an error instead of NaN."""
    good = Signature.from_sequences(random_genome(1), preset="TETRA", name="good")
    poor = Signature.from_sequences("ACGTTGCAAGGCTTAACCGG", preset="TETRA", min_length=0, name="poor")
    assert np.isnan(np.asarray(poor)).any()
    assert pygendiscal.loads(poor.dumps())[0].tobytes() == poor.tobytes()
    for call in (
        lambda: pygendiscal.distance(good, poor, preset="TETRA"),
        lambda: pygendiscal.distance(poor, good, preset="TETRA"),
        lambda: pygendiscal.similarity(good, poor, preset="TETRA"),
        lambda: pygendiscal.distance(poor, poor, preset="TETRA"),
        lambda: pygendiscal.pairwise([good, poor], preset="TETRA"),
        lambda: pygendiscal.pairwise([good], [poor], preset="TETRA"),
        lambda: pygendiscal.distance_pairs([(good, good), (good, poor)], preset="TETRA"),
        lambda: pygendiscal.distance(good, pygendiscal.loads(poor.dumps())[0], preset="TETRA"),
    ):
        with pytest.raises(ValueError, match="'poor'.*undefined values"):
            call()
    assert pygendiscal.pairwise([good, good], preset="TETRA").tolist() == [[0.0, 0.0], [0.0, 0.0]]


def test_genome_without_any_kmer_other_ways_in(tmp_path):
    for options in ({"preset": "PaSiT4"}, {"preset": "PaSiT4", "single_strand": True}):
        with pytest.raises(ValueError, match="bases in a row other than N"):
            Signature.from_sequences(["N" * 3000, "ACGNACGN" * 400], **options)
    path = tmp_path / "empty.fasta"
    path.write_text(">a\n" + "N" * 3000 + "\n>b\n" + "ACN" * 1000 + "\n")
    with pytest.raises(ValueError, match="no signature can be computed for 'empty.fasta'"):
        Signature.from_file(path, preset="PaSiT6")
    # with minhash, the message tells the two causes apart
    with pytest.raises(ValueError, match="21 bases in a row other than N"):
        Signature.from_sequences("N" * 5000, preset="approxANI")
    with pytest.raises(ValueError, match="too short to sample"):
        Signature.from_sequences("ACGTTGCAAC" * 3, preset="approxANI", min_length=0)


def test_undefined_signature_in_every_form():
    good = [Signature.from_sequences(random_genome(i), preset="TETRA", name=f"good{i}") for i in range(3)]
    poor = Signature.from_sequences("ACGTTGCAAGGCTTAACCGG", preset="TETRA", min_length=0, name="poor")
    for other in (pickle.loads(pickle.dumps(poor)), pygendiscal.loads(poor.dumps())[0]):
        for call in (
            lambda: pygendiscal.pairwise(good + [other], preset="TETRA", condensed=True),
            lambda: pygendiscal.pairwise(good + [other], preset="TETRA", threads=3),
            lambda: pygendiscal.pairwise(good, [other], preset="TETRA", threads=2),
            lambda: pygendiscal.distance_pairs([(g, other) for g in good], preset="TETRA", threads=2),
        ):
            with pytest.raises(ValueError, match="'poor'.*undefined values"):
                call()


def stored(signature, values, name):
    """A copy of a signature holding other values, as if read from a file."""
    raw = bytearray(signature.dumps())
    payload = np.asarray(values, dtype=np.asarray(signature).dtype).tobytes()
    raw[-len(payload):] = payload
    copy = pygendiscal.loads(bytes(raw))[0]
    assert copy.tolist() == list(values)
    return copy


def test_stored_signature_with_infinite_values():
    genome = random_genome(1)
    karl = Signature.from_sequences(genome, preset="PaSiT4", name="x")
    values = karl.tolist()
    values[3] = float("inf")
    with pytest.raises(ValueError, match="undefined values"):
        pygendiscal.distance(karl, stored(karl, values, "x"), preset="PaSiT4")


def test_correlation_needs_more_than_one_value():
    """GenDisCal computes 0/0 for these, which is NaN or, depending on how
    the processor rounds, a number."""
    low = Signature.from_sequences("ACGT" * 1000 + "AAAAAAAA", basis="GC", name="low")
    high = Signature.from_sequences("ACGT" * 1000 + "GGGGGGGG", basis="GC", name="high")
    assert pygendiscal.distance(low, high, method="manhattan") > 0
    for method in ("corr", "rankcorr"):
        for call in (
            lambda: pygendiscal.distance(low, high, method=method),
            lambda: pygendiscal.similarity(low, high, method=method),
            lambda: pygendiscal.pairwise([low, high, low], method=method, condensed=True),
            lambda: pygendiscal.pairwise([low], [high], method=method),
            lambda: pygendiscal.distance_pairs([(low, low), (low, high)], method=method),
        ):
            with pytest.raises(ValueError, match="this method cannot compare signatures made with this basis"):
                call()


def test_undefined_result_of_defined_signatures():
    """One k-mer each on a single strand: the length-aware threshold of PaSiTL
    is zero and the result 0/0."""
    a = Signature.from_sequences("ACGT", basis="karlL", k=4, single_strand=True, min_length=0, name="a")
    b = Signature.from_sequences("TTGA", basis="karlL", k=4, single_strand=True, min_length=0, name="b")
    c = Signature.from_sequences(random_genome(1), basis="karlL", k=4, single_strand=True, name="c")
    assert pygendiscal.distance(a, c, method="PaSiTL") > 0
    with pytest.raises(ValueError, match="result for 'a' and 'b' is undefined"):
        pygendiscal.distance(a, b, method="PaSiTL")
    with pytest.raises(ValueError, match="result for 'a' and 'b' is undefined"):
        pygendiscal.pairwise([a, b, c], method="PaSiTL")
    with pytest.raises(ValueError, match="result for 'a' and 'b' is undefined"):
        pygendiscal.pairwise([a, b, c], method="PaSiTL", condensed=True)
    with pytest.raises(ValueError, match="result for 'b' and 'a' is undefined"):
        pygendiscal.pairwise([a, c], [c, b], method="PaSiTL", threads=2)
    with pytest.raises(ValueError, match="result for 'a' and 'b' is undefined"):
        pygendiscal.distance_pairs([(a, c), (a, b)], method="PaSiTL")
