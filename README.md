# pygendiscal

Python bindings to [GenDisCal](https://github.com/LM-UGent/GenDisCal), a k-mer
based genome distance calculator and the reference implementation of PaSiT.

`pygendiscal` links GenDisCal's own C code and returns the values GenDisCal
computes, at full precision and without starting a process or writing files.
It is built from GenDisCal v1.3.1 plus a handful of bug fixes (see
[below](#the-vendored-gendiscal)).

- **Reusable signatures.** A genome is turned into an immutable `Signature`
  once and compared as often as needed.
- **In memory.** Signatures are built from sequences you already hold, or from
  plain or gzip-compressed FASTA files.
- **Compatible storage.** Signatures are read and written in GenDisCal's
  binary format (`.sig`, `.sdb`), and can be pickled.
- **Parallel.** Sketching and comparing run without the interpreter lock.
- **Batches.** All against all (square or condensed), queries against
  references, or any selection of pairs.
- **Explicit errors** where GenDisCal silently drops input or prints `-1`.

## Installing

pygendiscal needs Python 3.14 or later.

```console
$ pip install pygendiscal
```

Wheels are provided for Linux (x86-64 and aarch64). On other platforms pip
builds the package from source, which needs a C compiler. To build from a
checkout, note that the GenDisCal sources come as a git submodule:

```console
$ git clone --recurse-submodules https://github.com/MrTomRod/pygendiscal
$ pip install ./pygendiscal
```

There are no runtime dependencies. NumPy is optional: results expose the
buffer protocol, so `numpy.asarray` views them without copying.

## Usage

```python
import pygendiscal

a = pygendiscal.Signature.from_file("a.fasta.gz", preset="PaSiT4")
b = pygendiscal.Signature.from_sequences(contigs, preset="PaSiT4", name="b")

pygendiscal.distance(a, b, preset="PaSiT4")      # 0.09548292656785157
```

`contigs` is an iterable of `str` or bytes-like sequences, one per contig.

### Presets, bases and methods

A preset names a signature basis together with the method meant to compare it.
Pass it both when making signatures and when comparing them.

| Preset               | Signature (`basis`, `k`) | Comparison (`method`, `param`) |
|----------------------|--------------------------|--------------------------------|
| `PaSiT4`             | `karl`, 4                | `PaSiT`, 0.02                  |
| `PaSiT6`             | `karl`, 6                | `PaSiT`, 0.02                  |
| `TETRA`              | `exp`, 4                 | `corr`                         |
| `approxANI`          | `minhash`, 21            | `approxANI`, 21                |
| `approxANI-binomial` | `minhash`, 21            | `approxANI-binomial`, 21       |

Without a preset, `basis`/`k` and `method`/`param` take the same names as
GenDisCal's `--basis` and `--method`; the defaults are those of `PaSiT4`.
Bases: `karl`, `karlL`, `freq`, `exp`, `mmzinf`, `minhash`, `GC`, `len`.
Methods: `PaSiT` (`SVC`, `satman`), `PaSiTL`, `sateucl`, `hamming`,
`manhattan` (`AMD`, `reldist`), `euclid` (`ED`), `corr` (`pearson`),
`rankcorr` (`spearman`), `approxANI`, `approxANI-binomial`.

### Distance and similarity

`distance` always returns a distance: 0 for identical signatures, growing as
they differ. **A PaSiT distance is not `1 - ANI`** and has no similarity
counterpart; asking for one raises an error.

`similarity` exists for the methods where GenDisCal defines one
(`--common_format`): the correlation coefficient (1 to -1) for `corr` and
`rankcorr`, and the estimated identity in percent (100 to 0) for `approxANI` and
`approxANI-binomial`.

```python
m1 = pygendiscal.Signature.from_file("a.fasta", preset="approxANI")
m2 = pygendiscal.Signature.from_file("b.fasta", preset="approxANI")
pygendiscal.distance(m1, m2, preset="approxANI")     # 1 - ANI: 0.0055
pygendiscal.similarity(m1, m2, preset="approxANI")   # ANI in percent: 99.45
```

### `approxANI` and `approxANI-binomial`

Both presets use the same signatures and estimate the same Jaccard index *j*
of the genomes' 21-mers; a signature made for one can be compared with the
other. They differ in how *j* becomes an identity:

| Preset               | Identity                      | Model                        |
|----------------------|-------------------------------|------------------------------|
| `approxANI`          | `1 + ln(2j / (1 + j)) / k`    | Poisson, as in Mash          |
| `approxANI-binomial` | `(2j / (1 + j)) ** (1 / k)`   | binomial, as in Mash Screen  |

`approxANI` is GenDisCal's own preset: 1 minus the
[Mash distance](https://doi.org/10.1186/s13059-016-0997-x). That is the
first-order approximation of the binomial value and falls below it as genomes
diverge. With the Jaccard index computed exactly from sequences carrying a
known fraction of substitutions:

| True identity | `approxANI` | `approxANI-binomial` |
|---------------|-------------|----------------------|
| 0.9900        | 0.9900      | 0.9900               |
| 0.9496        | 0.9486      | 0.9499               |
| 0.8998        | 0.8954      | 0.9007               |
| 0.8502        | 0.8382      | 0.8506               |

`approxANI-binomial` exists only in the GenDisCal fork vendored here. The
k-th root is the estimator of
[Mash Screen](https://doi.org/10.1186/s13059-019-1841-x),
[Skmer](https://doi.org/10.1186/s13059-019-1632-4) ("Mash*") and
[Belbasi et al.](https://doi.org/10.1093/bioinformatics/btac244). The two
scales must not be mixed: store which preset a distance was computed with.

Neither preset removes sampling error. A signature holds at most 2,999 hashes,
so estimates near 90% identity scatter by a few tenths of a percentage point,
and those below roughly 80% rest on a handful of shared hashes.

### Many comparisons

```python
import numpy as np

# all against all, as a square matrix or in SciPy's condensed form
square = np.asarray(pygendiscal.pairwise(sigs, preset="PaSiT4", threads=8))
condensed = np.asarray(pygendiscal.pairwise(sigs, preset="PaSiT4", condensed=True))

# queries (rows) against references (columns)
hits = pygendiscal.pairwise(references, queries, preset="PaSiT4")

# any selection of pairs
values = pygendiscal.distance_pairs([(a, b), (a, c)], preset="PaSiT4")
```

`condensed` follows the order of `scipy.spatial.distance.pdist`, so the result
can go straight into `scipy.cluster.hierarchy.linkage`. `threads=0` uses one
thread per CPU. Signatures can also be made in your own threads: sketching
releases the interpreter lock.

### Storing signatures

```python
a.dump("a.sig")                         # one signature
pygendiscal.dump(sigs, "genomes.sdb")   # a database, readable by GenDisCal
sigs = pygendiscal.load("genomes.sdb")  # always a list
data = a.dumps()                        # bytes; also loads(), and pickle works
```

The format is GenDisCal's and, like there, depends on the byte order of the
machine. It stores the name, the kind of signature and its values, but not
`min_length` or, for minhash, `k`.

## What to know when coming from the GenDisCal program

The numbers are GenDisCal's: the test suite builds the program from the
vendored sources and checks signatures byte for byte and distances against its
output. The handling of unusable input differs on purpose:

| Situation | GenDisCal | pygendiscal |
|---|---|---|
| A contig holds anything but `ACGTUN` (IUPAC codes included) | drops the whole contig, a warning at most | `ValueError`; `invalid="warn"` or `"ignore"` drops the contig as GenDisCal does |
| Contigs under 2000 bp | dropped (`--filtershort`) | dropped too, same default: set `min_length` to change it |
| No usable sequence | exits successfully, prints `-1` | `ValueError` |
| No k-mer at all: only `N`, or shorter than *k* | a signature of `nan` (of zeros for `freq`) | `ValueError` when the signature is made |
| Signatures that cannot be compared | prints `-1` | `ValueError` |
| Precision | six decimals | full double precision |
| Result that is undefined although the signatures are not (the correlation of two `GC` values, `PaSiTL` on genomes with a single k-mer) | pair left out of the output, or a meaningless figure depending on the processor | `ValueError` |
| Signature with undefined values (for example z-scores of a tiny or repetitive genome) | pair left out of the output; `rankcorr` prints a meaningless figure, and a genome against itself prints 0 | signature made as GenDisCal makes it; `ValueError` when it is compared |

### The vendored GenDisCal

The submodule `vendor/GenDisCal` is GenDisCal v1.3.1 with the fixes proposed
upstream in [LM-UGent/GenDisCal#3](https://github.com/LM-UGent/GenDisCal/pull/3)
and [#4](https://github.com/LM-UGent/GenDisCal/pull/4), and the
`approxANI-binomial` preset proposed in
[#5](https://github.com/LM-UGent/GenDisCal/pull/5).
`pygendiscal.__gendiscal_version__` and `pygendiscal.__gendiscal_commit__` say
what a build contains. Compared with a stock GenDisCal 1.3.1 binary, results
differ only where that binary is affected by one of these defects:

- **`rankcorr` altered the signatures it compared** (it sorted them in place),
  so in a run with more than two genomes most rank correlations were wrong.
- **Reading stopped, silently, when a line break fell on the edge of the
  16 MiB read buffer**, truncating some FASTA files larger than that.
  (pygendiscal reads FASTA files itself, following the same parsing rules, to
  support gzip and sequences in memory.)
- **`.sig` files written by `--keepsigs` crashed GenDisCal when read back.**
  pygendiscal reads both the old and the fixed layout.
- **With `--common_format`, a genome compared with itself got a correlation
  of 0** instead of 1.
- **`approxANI` compared more than hashes.** Signatures of genomes under
  about 130 kb are padded, and the padding counted as shared hashes: unrelated
  60 kb sequences came out 97% identical. The number of sampled k-mers stored
  in front of the hashes was compared too, which gave unrelated genomes with
  equal numbers 62% instead of 0%. For genomes above that size the correction
  moves identities by less than 0.00002. Signatures made by pygendiscal 0.1.0
  on x86-64 remain valid; distances computed from short genomes do not.
- **`approxANI` hashes depended on the processor.** Signatures made on ARM
  differed from those made on x86-64. They now match x86-64, so signatures
  made by pygendiscal 0.1.0 on ARM have to be computed again.

An `approxANI` distance of 1 means that no hash is shared, not that the genomes
have no base in common: a single shared hash already gives an identity of 62%
(68% with `approxANI-binomial`). A signature without any hash
(a genome shorter than *k*) cannot be compared and raises `ValueError`.

GenDisCal's `--preset GC` is not recognised by the program and silently
behaves like `PaSiT4`; pygendiscal has no such preset (use `basis="GC"`).

Not covered: alignment-based ANI (`alignseqs`, `ANIb`), gene finding,
taxonomy, and the output formats of the program.

`approxANI` signatures take about 0.3 s per bacterial genome to compute, as
in GenDisCal; the k-mer signatures take about 10 ms.

## Development

```console
$ pip install -e ".[test]"
$ pytest
```

The bindings are `src/pygendiscal/_gendiscal.pyx` (Cython) on top of
`src/pygendiscal/_shim.c`, which includes GenDisCal's `genosig.c` to reach its
private signature struct, so the bindings need no patch of their own. Fixes to
GenDisCal go to the fork the submodule points at, and from there upstream.

## License and citation

MIT, like GenDisCal (Copyright © 2019 Gleb Goussarov). If you use this
package, please cite the GenDisCal authors:

> Goussarov G, Cleenwerck I, Mysara M, Leys N, Monsieurs P, Tahon G, Carlier A,
> Vandamme P, Van Houdt R. PaSiT: a novel approach based on short-oligonucleotide
> frequencies for efficient bacterial identification and typing.
> *Bioinformatics* 2020;36(8):2337-2344. doi:10.1093/bioinformatics/btz964
