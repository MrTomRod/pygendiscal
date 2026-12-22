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

Wheels are provided for Linux (x86-64 and aarch64) and macOS (Apple Silicon).
On other platforms pip builds the package from source, which needs a C compiler. To build from a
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

| Preset      | Signature (`basis`, `k`) | Comparison (`method`, `param`) |
|-------------|--------------------------|--------------------------------|
| `PaSiT4`    | `karl`, 4                | `PaSiT`, 0.02                  |
| `PaSiT6`    | `karl`, 6                | `PaSiT`, 0.02                  |
| `TETRA`     | `exp`, 4                 | `corr`                         |
| `approxANI` | `minhash`, 21            | `approxANI`, 21                |

Without a preset, `basis`/`k` and `method`/`param` take the same names as
GenDisCal's `--basis` and `--method`; the defaults are those of `PaSiT4`.
Bases: `karl`, `karlL`, `freq`, `exp`, `mmzinf`, `minhash`, `GC`, `len`.
Methods: `PaSiT` (`SVC`, `satman`), `PaSiTL`, `sateucl`, `hamming`,
`manhattan` (`AMD`, `reldist`), `euclid` (`ED`), `corr` (`pearson`),
`rankcorr` (`spearman`), `approxANI`.

### Distance and similarity

`distance` always returns a distance: 0 for identical signatures, growing as
they differ. **A PaSiT distance is not `1 - ANI`** and has no similarity
counterpart; asking for one raises an error.

`similarity` exists for the methods where GenDisCal defines one
(`--common_format`): the correlation coefficient (1 to -1) for `corr` and
`rankcorr`, and the estimated identity in percent (100 to 0) for `approxANI`.

```python
m1 = pygendiscal.Signature.from_file("a.fasta", preset="approxANI")
m2 = pygendiscal.Signature.from_file("b.fasta", preset="approxANI")
pygendiscal.distance(m1, m2, preset="approxANI")     # 1 - ANI: 0.0055
pygendiscal.similarity(m1, m2, preset="approxANI")   # ANI in percent: 99.45
```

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
| Signatures that cannot be compared | prints `-1` | `ValueError` |
| Precision | six decimals | full double precision |
| Undefined result (for example z-scores of a tiny genome) | pair left out of the output | `nan` |

### The vendored GenDisCal

The submodule `vendor/GenDisCal` is GenDisCal v1.3.1 with the fixes proposed
upstream in [LM-UGent/GenDisCal#3](https://github.com/LM-UGent/GenDisCal/pull/3).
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
