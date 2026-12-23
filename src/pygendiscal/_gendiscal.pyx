# cython: language_level=3, binding=True, embedsignature=True
"""Bindings to the signature and distance code of GenDisCal."""

cimport cython
from cpython.buffer cimport PyBUF_FORMAT, PyBUF_WRITABLE
from libc.math cimport isnan
from libc.stdlib cimport calloc, free, malloc

import gzip
import os
import struct
import warnings
from concurrent.futures import ThreadPoolExecutor
from typing import NamedTuple, Optional


cdef extern from "_shim.h" nogil:
    ctypedef struct genosig_t:
        pass

    enum:
        PGD_BASIS_GC
        PGD_BASIS_FREQ
        PGD_BASIS_KARL
        PGD_BASIS_KARLL
        PGD_BASIS_EXP
        PGD_BASIS_MMZINF
        PGD_BASIS_LEN
        PGD_BASIS_MINHASH

        PGD_METHOD_MANHATTAN
        PGD_METHOD_EUCLID
        PGD_METHOD_PASIT
        PGD_METHOD_PASITL
        PGD_METHOD_SATEUCL
        PGD_METHOD_PEARSON
        PGD_METHOD_SPEARMAN
        PGD_METHOD_APPROXANI
        PGD_METHOD_APPROXANI_BINOMIAL

        PGD_SIGTYPE_I32
        PGD_SIGTYPE_I64
        PGD_SIGTYPE_DBL
        PGD_SIGTYPE_SZT
        PGD_SIGTYPE_MUXED

        PGD_SIGNAME_COUNTS
        PGD_SIGNAME_FREQPROF
        PGD_SIGNAME_MMZ
        PGD_SIGNAME_KARLIN
        PGD_SIGNAME_HASHLIST
        PGD_SIGNAME_MUXED
        PGD_SIGNAME_GC
        PGD_SIGNAME_GENOMELEN
        PGD_SIGNAME_KARLINL

        PGD_OK
        PGD_ERR_EMPTY
        PGD_ERR_KIND
        PGD_ERR_LENGTH
        PGD_ERR_METHOD

    genosig_t* pgd_from_sequences(const char* const* seqs, const size_t* lens, size_t n,
                                  size_t minlen, int single_strand, int basis, size_t k,
                                  const char* name, size_t* n_kept, size_t* n_invalid,
                                  int* no_kmer)
    int pgd_is_undefined(const genosig_t* sig)
    cdef enum:
        PGD_NO_KMER
        PGD_NO_HASH
    genosig_t* pgd_from_raw(int signame, int sigtype, size_t siglen, const void* data,
                            size_t nbytes, const char* name)
    void pgd_free(genosig_t* sig)
    int pgd_signame(const genosig_t* sig)
    int pgd_sigtype(const genosig_t* sig)
    size_t pgd_siglen(const genosig_t* sig)
    size_t pgd_sigsize(const genosig_t* sig)
    const void* pgd_data(const genosig_t* sig)
    const char* pgd_name(const genosig_t* sig)
    char* pgd_asbin(genosig_t* sig, size_t* outsize)
    void pgd_free_buffer(void* buffer)
    int pgd_check(int method, const genosig_t* a, const genosig_t* b)
    double pgd_distance(int method, int common_format, genosig_t* a, genosig_t* b, double param)
    void pgd_distance_many(int method, int common_format, genosig_t* a, genosig_t** others,
                           size_t n, double param, double* out)
    void pgd_distance_pairs(int method, int common_format, genosig_t** as_, genosig_t** bs,
                            size_t n, size_t stride, double param, double* out)


# --- Options -----------------------------------------------------------------

#: The length below which GenDisCal ignores a sequence (``--filtershort``).
DEFAULT_MIN_LENGTH = 2000


class Preset(NamedTuple):
    """A signature basis paired with the distance method meant for it."""

    basis: str
    k: Optional[int]
    method: str
    param: Optional[float]


#: The presets of GenDisCal's ``--preset`` option. Its ``GC`` preset is left
#: out: GenDisCal does not recognise it and uses its defaults instead.
PRESETS = {
    "PaSiT4": Preset("karl", 4, "PaSiT", 0.02),
    "PaSiT6": Preset("karl", 6, "PaSiT", 0.02),
    "TETRA": Preset("exp", 4, "corr", None),
    "approxANI": Preset("minhash", 21, "approxANI", 21.0),
    "approxANI-binomial": Preset("minhash", 21, "approxANI-binomial", 21.0),
}

# basis name -> (code, takes k, default k)
_BASES = {
    "GC": (PGD_BASIS_GC, False, None),
    "freq": (PGD_BASIS_FREQ, True, 4),
    "karl": (PGD_BASIS_KARL, True, 4),
    "karlL": (PGD_BASIS_KARLL, True, 4),
    "exp": (PGD_BASIS_EXP, True, 4),
    "mmzinf": (PGD_BASIS_MMZINF, True, 4),
    "len": (PGD_BASIS_LEN, False, None),
    "minhash": (PGD_BASIS_MINHASH, True, 21),
}

# method name -> (code, default parameter or None if it takes none, fixed parameter)
_METHODS = {
    "manhattan": (PGD_METHOD_MANHATTAN, None, 0.0),
    "AMD": (PGD_METHOD_MANHATTAN, None, 0.0),
    "reldist": (PGD_METHOD_MANHATTAN, None, 0.0),
    "euclid": (PGD_METHOD_EUCLID, None, 0.0),
    "ED": (PGD_METHOD_EUCLID, None, 0.0),
    "PaSiT": (PGD_METHOD_PASIT, 0.02, None),
    "SVC": (PGD_METHOD_PASIT, 0.02, None),
    "satman": (PGD_METHOD_PASIT, 0.02, None),
    "PaSiTL": (PGD_METHOD_PASITL, 0.02, None),
    "sateucl": (PGD_METHOD_SATEUCL, 0.02, None),
    # GenDisCal implements this as PaSiT with a threshold of zero
    "hamming": (PGD_METHOD_PASIT, None, 0.0),
    "corr": (PGD_METHOD_PEARSON, None, 0.0),
    "pearson": (PGD_METHOD_PEARSON, None, 0.0),
    "rankcorr": (PGD_METHOD_SPEARMAN, None, 0.0),
    "spearman": (PGD_METHOD_SPEARMAN, None, 0.0),
    "approxANI": (PGD_METHOD_APPROXANI, 21.0, None),
    "approxANI-binomial": (PGD_METHOD_APPROXANI_BINOMIAL, 21.0, None),
}

_BASIS_OF_SIGNAME = {
    PGD_SIGNAME_COUNTS: "count",
    PGD_SIGNAME_FREQPROF: "freq",
    PGD_SIGNAME_MMZ: "exp",
    PGD_SIGNAME_KARLIN: "karl",
    PGD_SIGNAME_HASHLIST: "minhash",
    PGD_SIGNAME_GC: "GC",
    PGD_SIGNAME_GENOMELEN: "len",
    PGD_SIGNAME_KARLINL: "karlL",
}

_ITEMSIZE_OF_SIGTYPE = {
    PGD_SIGTYPE_I32: 4,
    PGD_SIGTYPE_I64: 8,
    PGD_SIGTYPE_DBL: 8,
    PGD_SIGTYPE_SZT: sizeof(size_t),
}

# which value types each kind of signature may be stored with
_SIGTYPE_OF_SIGNAME = {
    PGD_SIGNAME_COUNTS: PGD_SIGTYPE_I32,
    PGD_SIGNAME_FREQPROF: PGD_SIGTYPE_DBL,
    PGD_SIGNAME_MMZ: PGD_SIGTYPE_DBL,
    PGD_SIGNAME_KARLIN: PGD_SIGTYPE_DBL,
    PGD_SIGNAME_HASHLIST: PGD_SIGTYPE_I64,
    PGD_SIGNAME_GC: PGD_SIGTYPE_DBL,
    PGD_SIGNAME_GENOMELEN: PGD_SIGTYPE_SZT,
    PGD_SIGNAME_KARLINL: PGD_SIGTYPE_DBL,
}


class InvalidSequenceWarning(UserWarning):
    """A sequence was ignored because GenDisCal does not accept its characters."""


_INVALID_POLICIES = ("error", "warn", "ignore")
# the methods whose result GenDisCal can also express as a similarity
_SIMILARITY_METHODS = (
    PGD_METHOD_PEARSON, PGD_METHOD_SPEARMAN, PGD_METHOD_APPROXANI, PGD_METHOD_APPROXANI_BINOMIAL,
)


def _resolve_basis(basis, k, preset):
    """Return ``(code, k)`` for the given basis options."""
    if preset is not None:
        if basis is not None or k is not None:
            raise TypeError("pass either `preset` or `basis`/`k`, not both")
        try:
            chosen = PRESETS[preset]
        except KeyError:
            raise ValueError(f"unknown preset {preset!r}, expected one of {sorted(PRESETS)}") from None
        basis, k = chosen.basis, chosen.k
    elif basis is None:
        basis = "karl"
    try:
        code, takes_k, default_k = _BASES[basis]
    except KeyError:
        raise ValueError(f"unknown basis {basis!r}, expected one of {sorted(_BASES)}") from None
    if not takes_k:
        if k is not None:
            raise ValueError(f"basis {basis!r} does not take a k-mer length")
        return code, 0
    if k is None:
        k = default_k
    k = int(k)
    if code == PGD_BASIS_MINHASH:
        # GenDisCal silently uses k=21 for anything up to 12
        if k <= 12:
            raise ValueError("basis 'minhash' needs k > 12")
    elif code in (PGD_BASIS_EXP, PGD_BASIS_MMZINF):
        if not 3 <= k <= 15:
            raise ValueError(f"basis {basis!r} needs 3 <= k <= 15")
    elif not 1 <= k <= 15:
        raise ValueError(f"basis {basis!r} needs 1 <= k <= 15")
    return code, k


def _resolve_method(method, param, preset, similarity=False):
    """Return ``(code, param)`` for the given method options."""
    code, param, method = _resolve_method_name(method, param, preset)
    if similarity and code not in _SIMILARITY_METHODS:
        raise ValueError(
            f"method {method!r} yields a distance with no similarity counterpart "
            "(in particular, a PaSiT distance is not 1 - ANI); similarities exist "
            "for 'corr', 'rankcorr', 'approxANI' and 'approxANI-binomial'"
        )
    return code, param


def _resolve_method_name(method, param, preset):
    if preset is not None:
        if method is not None or param is not None:
            raise TypeError("pass either `preset` or `method`/`param`, not both")
        try:
            chosen = PRESETS[preset]
        except KeyError:
            raise ValueError(f"unknown preset {preset!r}, expected one of {sorted(PRESETS)}") from None
        method, param = chosen.method, chosen.param
    elif method is None:
        method = "PaSiT"
    try:
        code, default_param, fixed_param = _METHODS[method]
    except KeyError:
        raise ValueError(f"unknown method {method!r}, expected one of {sorted(_METHODS)}") from None
    if default_param is None:
        if param is not None:
            raise ValueError(f"method {method!r} does not take a parameter")
        return code, fixed_param, method
    if param is None:
        return code, default_param, method
    param = float(param)
    if param != param or param < 0:
        raise ValueError(f"the parameter of method {method!r} must not be negative")
    return code, param, method


cdef int _require_defined(Signature sig) except -1:
    if sig._undefined:
        raise ValueError(
            f"cannot compare the signature of {'a genome' if sig.name is None else repr(sig.name)}: "
            f"it holds undefined values (NaN), the genome being too short or too repetitive "
            f"for basis {sig.basis!r}"
        )
    return 0


cdef object _undefined_result(Signature a, Signature b):
    names = " and ".join("a genome" if s.name is None else repr(s.name) for s in (a, b))
    return ValueError(
        f"the result for {names} is undefined (NaN): this method cannot compare their "
        f"signatures of basis {a.basis!r}, for instance because one of them is constant"
    )


cdef Py_ssize_t _first_nan(const double* values, Py_ssize_t n) noexcept nogil:
    cdef Py_ssize_t i
    for i in range(n):
        if isnan(values[i]):
            return i
    return -1


cdef object _check_error(int status):
    if status == PGD_ERR_EMPTY:
        return ValueError("cannot compare an empty signature")
    if status == PGD_ERR_KIND:
        return ValueError("cannot compare signatures made with different bases")
    if status == PGD_ERR_LENGTH:
        return ValueError("cannot compare signatures of different lengths")
    return ValueError("this method cannot compare signatures made with this basis")


cdef bytes _encode_name(object name):
    cdef bytes encoded
    if name is None:
        return None
    encoded = (<str?> name).encode("utf-8", "surrogateescape")
    if b"\0" in encoded:
        raise ValueError("a name cannot contain NUL characters")
    return encoded


# --- FASTA -------------------------------------------------------------------

def _read_fasta(bytes data):
    """Split the content of a FASTA file into its sequences.

    This follows the reader of GenDisCal (``nucseq_array_from_fasta``): a line
    starting with ``>`` ends the current sequence, any other line is appended
    to it after removing one trailing carriage return, and a record without
    any residue does not count. GenDisCal's reader is not used directly since
    it only reads uncompressed files from disk.
    """
    cdef list sequences = []
    cdef bint has_cr = b"\r" in data
    cdef bint first = True
    if b"\0" in data:
        raise ValueError("the file contains NUL characters, so it is not a FASTA file")
    for record in (b"\n" + data).split(b"\n>"):
        if first:
            # lines before the first header, which GenDisCal reads as a sequence
            body = record
            first = False
        else:
            _, _, body = record.partition(b"\n")
        if has_cr:
            body = b"".join(
                [line[:-1] if line.endswith(b"\r") else line for line in body.split(b"\n")]
            )
        else:
            body = body.replace(b"\n", b"")
        if body:
            sequences.append(body)
    return sequences


def _automatic_name(str filename):
    """Name a signature after its file like GenDisCal's ``genosig_autoname``."""
    cdef Py_ssize_t end
    name = filename.replace("\\", "/").rpartition("/")[2]
    if name.startswith(("GCF_", "GCA_")):
        end = name.find("_", 5)
        if end >= 0:
            name = name[:end]
    return name


# --- Signature ---------------------------------------------------------------

@cython.final
cdef class Signature:
    """The signature of a genome: the vector GenDisCal compares.

    Create one with `Signature.from_sequences` or `Signature.from_file`, or
    get stored ones back with `load`. A signature cannot be modified, so it
    can be reused and shared between threads freely. It exposes its values
    through the buffer protocol: ``numpy.asarray(signature)`` and
    ``memoryview(signature)`` give a read-only view without copying.
    """

    cdef genosig_t* _sig
    cdef Py_ssize_t _shape
    cdef Py_ssize_t _itemsize
    cdef bint _undefined

    def __cinit__(self):
        self._sig = NULL

    def __init__(self):
        raise TypeError("use Signature.from_sequences, Signature.from_file or pygendiscal.load")

    def __dealloc__(self):
        if self._sig is not NULL:
            pgd_free(self._sig)
            self._sig = NULL

    @staticmethod
    cdef Signature _wrap(genosig_t* sig):
        cdef Signature self = Signature.__new__(Signature)
        cdef int sigtype = pgd_sigtype(sig)
        self._sig = sig
        self._shape = <Py_ssize_t> pgd_siglen(sig)
        self._itemsize = _ITEMSIZE_OF_SIGTYPE.get(sigtype, 1)
        self._undefined = pgd_is_undefined(sig)
        return self

    @staticmethod
    def from_sequences(
        object sequences,
        *,
        object basis=None,
        object k=None,
        object preset=None,
        object name=None,
        size_t min_length=DEFAULT_MIN_LENGTH,
        bint single_strand=False,
        str invalid="error",
    ):
        """Compute the signature of a genome held in memory.

        Arguments:
            sequences: The sequences (contigs) of the genome, as an iterable
                of `str` or bytes-like objects. A single `str` or `bytes` is
                taken as a genome of one sequence.
            basis (`str`): The kind of signature: ``"karl"`` (the default),
                ``"freq"``, ``"exp"``, ``"mmzinf"``, ``"karlL"``,
                ``"minhash"``, ``"GC"`` or ``"len"``.
            k (`int`): The k-mer length. Defaults to 4, or 21 for minhash.
            preset (`str`): A key of `PRESETS`, instead of ``basis`` and ``k``.
            name (`str`): A name to store with the signature.
            min_length (`int`): Sequences shorter than this are left out. The
                default of 2000 is that of GenDisCal (``--filtershort``);
                pass 0 to use every sequence.
            single_strand (`bool`): Count k-mers on the given strand only,
                like the ``s_`` prefix of GenDisCal bases.
            invalid (`str`): What to do about a sequence holding anything but
                A, C, G, T, U and N, in either case. GenDisCal leaves such a
                sequence out as a whole, IUPAC ambiguity codes included.
                ``"error"`` (the default) raises a `ValueError`; ``"warn"``
                does what GenDisCal does and emits an
                `InvalidSequenceWarning`; ``"ignore"`` does so quietly.

        Raises:
            `ValueError`: When a sequence is invalid (see ``invalid``), or
                when nothing is left to compute a signature from: no sequence
                is long enough, or those that are hold no k-mer at all
                (only ``N``, or fewer than ``k`` bases in a row).
        """
        cdef int code
        cdef size_t klen
        cdef list held = []
        cdef bytes item
        cdef bytes cname = _encode_name(name)
        cdef const char* cname_ptr = NULL
        cdef const char** seqs = NULL
        cdef size_t* lens = NULL
        cdef size_t n, i
        cdef size_t kept = 0
        cdef size_t bad = 0
        cdef int no_kmer = 0
        cdef genosig_t* sig

        code, klen = _resolve_basis(basis, k, preset)
        if invalid not in _INVALID_POLICIES:
            raise ValueError(f"invalid must be one of {_INVALID_POLICIES}, not {invalid!r}")
        if isinstance(sequences, (str, bytes, bytearray, memoryview)):
            sequences = (sequences,)
        for sequence in sequences:
            if isinstance(sequence, str):
                try:
                    item = (<str> sequence).encode("ascii")
                except UnicodeEncodeError:
                    # GenDisCal rejects every non-ASCII byte, whatever it is
                    item = b"?" * len(sequence)
            elif isinstance(sequence, bytes):
                item = <bytes> sequence
            else:
                item = bytes(sequence)
            if b"\0" in item:
                raise ValueError("a sequence cannot contain NUL characters")
            held.append(item)

        n = len(held)
        if cname is not None:
            cname_ptr = cname
        seqs = <const char**> malloc((n + 1) * sizeof(char*))
        lens = <size_t*> malloc((n + 1) * sizeof(size_t))
        try:
            if seqs is NULL or lens is NULL:
                raise MemoryError()
            for i in range(n):
                # borrowed from the bytes objects, which `held` keeps alive
                item = <bytes> held[i]
                seqs[i] = <const char*> item
                lens[i] = <size_t> len(item)
            with nogil:
                sig = pgd_from_sequences(
                    seqs, lens, n, min_length, single_strand, code, klen,
                    cname_ptr, &kept, &bad, &no_kmer,
                )
        finally:
            free(seqs)
            free(lens)
        if sig is NULL:
            raise MemoryError("could not allocate the signature")

        source = "the genome" if name is None else repr(name)
        if bad and invalid != "ignore":
            message = (
                f"{bad} of the {kept} sequence(s) of {source} that are at least "
                f"{min_length} long contain characters other than A, C, G, T, U and N"
            )
            if invalid == "error":
                pgd_free(sig)
                raise ValueError(
                    message + "; GenDisCal leaves such sequences out entirely, "
                    "pass invalid='warn' or invalid='ignore' to do the same"
                )
            warnings.warn(message + " and were left out", InvalidSequenceWarning, stacklevel=2)
        if pgd_data(sig) is NULL or pgd_siglen(sig) == 0 or kept == bad:
            pgd_free(sig)
            raise ValueError(
                f"no signature can be computed for {source}: of {n} sequence(s), "
                f"{kept} are at least {min_length} long and {bad} of those are invalid"
            )
        if no_kmer:
            pgd_free(sig)
            if no_kmer == PGD_NO_HASH:
                reason = f"they are too short to sample a {klen}-mer from"
            else:
                reason = f"none of them holds {klen} bases in a row other than N"
            raise ValueError(
                f"no signature can be computed for {source}: of the {kept - bad} "
                f"sequence(s) used, {reason}"
            )
        return Signature._wrap(sig)

    @staticmethod
    def from_file(
        object path,
        *,
        object basis=None,
        object k=None,
        object preset=None,
        object name=None,
        size_t min_length=DEFAULT_MIN_LENGTH,
        bint single_strand=False,
        str invalid="error",
    ):
        """Compute the signature of a genome stored in a FASTA file.

        The file may be compressed with gzip. Unless ``name`` is given, the
        signature is named like GenDisCal names it: after the file, or just
        after the accession if the file name starts with ``GCF_`` or
        ``GCA_``. A ``.gz`` extension is left out of the name.

        The other arguments are those of `Signature.from_sequences`.
        """
        cdef bytes data
        with open(path, "rb") as file:
            data = file.read()
        filename = os.fsdecode(path)
        if data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
            if filename.endswith(".gz"):
                filename = filename[:-3]
        if name is None:
            name = _automatic_name(filename)
        return Signature.from_sequences(
            _read_fasta(data),
            basis=basis,
            k=k,
            preset=preset,
            name=name,
            min_length=min_length,
            single_strand=single_strand,
            invalid=invalid,
        )

    @staticmethod
    def _from_raw(int signame, int sigtype, size_t siglen, bytes data, object name):
        """Rebuild a signature from its stored fields."""
        cdef bytes cname = _encode_name(name)
        cdef const char* cname_ptr = NULL
        cdef genosig_t* sig
        if _SIGTYPE_OF_SIGNAME.get(signame) != sigtype:
            raise ValueError(f"unsupported kind of signature (name {signame}, type {sigtype})")
        if siglen == 0 or len(data) != siglen * _ITEMSIZE_OF_SIGTYPE[sigtype]:
            raise ValueError("the signature data does not have the announced size")
        if cname is not None:
            cname_ptr = cname
        sig = pgd_from_raw(signame, sigtype, siglen, <const char*> data, len(data), cname_ptr)
        if sig is NULL:
            raise MemoryError("could not allocate the signature")
        return Signature._wrap(sig)

    def __reduce__(self):
        return Signature._from_raw, (
            pgd_signame(self._sig),
            pgd_sigtype(self._sig),
            pgd_siglen(self._sig),
            self.tobytes(),
            self.name,
        )

    def __getbuffer__(self, Py_buffer* buffer, int flags):
        cdef int sigtype = pgd_sigtype(self._sig)
        if flags & PyBUF_WRITABLE:
            raise BufferError("a Signature is read-only")
        if sigtype == PGD_SIGTYPE_DBL:
            buffer.format = "d"
        elif sigtype == PGD_SIGTYPE_I64:
            buffer.format = "q"
        elif sigtype == PGD_SIGTYPE_I32:
            buffer.format = "I"
        elif sizeof(size_t) == 8:
            buffer.format = "Q"
        else:
            buffer.format = "I"
        if not flags & PyBUF_FORMAT:
            buffer.format = NULL
        buffer.buf = <void*> pgd_data(self._sig)
        buffer.len = <Py_ssize_t> pgd_sigsize(self._sig)
        buffer.itemsize = self._itemsize
        buffer.ndim = 1
        buffer.shape = &self._shape
        buffer.strides = &self._itemsize
        buffer.suboffsets = NULL
        buffer.readonly = 1
        buffer.internal = NULL
        buffer.obj = self

    def __len__(self):
        return self._shape

    def __repr__(self):
        k = self.k
        detail = "" if k is None else f" k={k}"
        return f"<Signature {self.name!r} basis={self.basis!r}{detail} len={len(self)}>"

    @property
    def name(self):
        """`str` or `None`: The name stored with the signature."""
        cdef const char* name = pgd_name(self._sig)
        if name is NULL:
            return None
        return (<bytes> name).decode("utf-8", "surrogateescape")

    @property
    def basis(self):
        """`str`: The kind of signature, as in the ``basis`` argument.

        The value types of ``"exp"`` and ``"mmzinf"`` are stored the same way
        by GenDisCal, so both read back as ``"exp"``.
        """
        return _BASIS_OF_SIGNAME[pgd_signame(self._sig)]

    @property
    def k(self):
        """`int` or `None`: The k-mer length, where the signature shows it."""
        cdef int signame = pgd_signame(self._sig)
        cdef size_t length = pgd_siglen(self._sig)
        cdef size_t k = 0
        if signame == PGD_SIGNAME_KARLINL:
            length -= 1
        elif signame not in (PGD_SIGNAME_COUNTS, PGD_SIGNAME_FREQPROF, PGD_SIGNAME_MMZ, PGD_SIGNAME_KARLIN):
            return None
        while length > 1 and length % 4 == 0:
            length //= 4
            k += 1
        return k if length == 1 and k > 0 else None

    def tobytes(self):
        """Return the values of the signature as `bytes`, in native layout."""
        return (<const char*> pgd_data(self._sig))[:pgd_sigsize(self._sig)]

    def tolist(self):
        """Return the values of the signature as a `list`."""
        return memoryview(self).tolist()

    def dumps(self):
        """Return the signature in GenDisCal's binary format.

        This is the content of a ``.sig`` file as `Signature.dump` writes it.
        """
        return _SIG_PREFIX + self._record()

    cdef bytes _record(self):
        cdef size_t size = 0
        cdef char* data = pgd_asbin(self._sig, &size)
        if data is NULL:
            raise MemoryError("could not serialise the signature")
        try:
            return data[:size]
        finally:
            pgd_free_buffer(data)

    def dump(self, object path):
        """Write the signature to ``path`` in GenDisCal's binary format."""
        with open(path, "wb") as file:
            file.write(self.dumps())

    @staticmethod
    def loads(object data):
        """Read the single signature held by ``data``, see `loads`."""
        return _single(loads(data))

    @staticmethod
    def load(object path):
        """Read the single signature stored in ``path``, see `load`."""
        return _single(load(path))


def _single(list signatures):
    if len(signatures) != 1:
        raise ValueError(f"expected one signature, found {len(signatures)}")
    return signatures[0]


# --- Storage -----------------------------------------------------------------

# GenDisCal writes ('G' << 24) + ('S' << 16) as a native 32-bit integer
_SIG_PREFIX = struct.pack("=i", (ord("G") << 24) + (ord("S") << 16))
# unused, signature name, signature type, length, size in bytes, label length
_RECORD_HEADER = struct.Struct("=HHHQQQ")


def _parse_record(object view, Py_ssize_t position, list output, int depth):
    cdef Py_ssize_t total = len(view)
    if total - position < _RECORD_HEADER.size:
        raise ValueError("truncated signature data")
    _, signame, sigtype, siglen, sigsize, labellen = _RECORD_HEADER.unpack_from(view, position)
    position += _RECORD_HEADER.size
    if labellen > total - position:
        raise ValueError("truncated signature data")
    label = bytes(view[position:position + labellen])
    position += labellen

    if signame == PGD_SIGNAME_MUXED and sigtype == PGD_SIGTYPE_MUXED:
        if depth > 0:
            raise ValueError("nested signature databases are not supported")
        if siglen > total - position:
            raise ValueError("truncated signature data")
        for _ in range(siglen):
            position = _parse_record(view, position, output, depth + 1)
        return position

    if _SIGTYPE_OF_SIGNAME.get(signame) != sigtype:
        raise ValueError(f"unsupported kind of signature (name {signame}, type {sigtype})")
    if sigsize > total - position:
        raise ValueError("truncated signature data")
    name = label.decode("utf-8", "surrogateescape") if label else None
    data = bytes(view[position:position + sigsize])
    output.append(Signature._from_raw(signame, sigtype, siglen, data, name))
    return position + sigsize


def loads(object data):
    """Read signatures from the content of a ``.sig`` or ``.sdb`` file.

    Returns:
        `list` of `Signature`: The signatures, in the order they are stored.

    The binary format of GenDisCal 1.3 is understood, whether written by
    this module or by GenDisCal: signature databases (``--keepsigs stop``)
    as well as the single ``.sig`` files GenDisCal leaves next to its inputs.
    Like in GenDisCal, the format depends on the byte order of the machine.
    """
    cdef list output = []
    cdef Py_ssize_t position = 0
    view = memoryview(data).cast("B")
    if bytes(view[:4]) == _SIG_PREFIX:
        position = 4
    position = _parse_record(view, position, output, 0)
    if position != len(view):
        raise ValueError("unexpected data after the signatures")
    return output


def load(object path):
    """Read the signatures stored in a ``.sig`` or ``.sdb`` file, see `loads`."""
    with open(path, "rb") as file:
        return loads(file.read())


def dumps(object signatures):
    """Return signatures as the content of a GenDisCal ``.sdb`` database."""
    cdef list records = []
    cdef Signature signature
    for signature in signatures:
        records.append(signature._record())
    header = _RECORD_HEADER.pack(
        0, PGD_SIGNAME_MUXED, PGD_SIGTYPE_MUXED, len(records), len(records) * sizeof(void*), 0
    )
    return b"".join([_SIG_PREFIX, header] + records)


def dump(object signatures, object path):
    """Write signatures to ``path`` as a GenDisCal ``.sdb`` database."""
    data = dumps(signatures)
    with open(path, "wb") as file:
        file.write(data)


# --- Distances ---------------------------------------------------------------

_METHOD_ARGUMENTS = """method (`str`): The method, named as in GenDisCal: ``"PaSiT"`` (the
            default, also ``"SVC"`` or ``"satman"``), ``"PaSiTL"``,
            ``"sateucl"``, ``"hamming"``, ``"manhattan"`` (``"AMD"``,
            ``"reldist"``), ``"euclid"`` (``"ED"``), ``"corr"``
            (``"pearson"``), ``"rankcorr"`` (``"spearman"``), ``"approxANI"``
            or ``"approxANI-binomial"``.
        param (`float`): The parameter of the method: the threshold of
            ``PaSiT``, ``PaSiTL`` and ``sateucl`` (0.02 by default) or the
            k-mer length of ``approxANI`` (21 by default).
        preset (`str`): A key of `PRESETS`, instead of ``method`` and ``param``."""


cdef double _compare(Signature a, Signature b, object method, object param, object preset,
                     bint similarity) except? -1:
    cdef int code
    cdef double cparam
    cdef int status
    cdef double result
    code, cparam = _resolve_method(method, param, preset, similarity)
    _require_defined(a)
    _require_defined(b)
    status = pgd_check(code, a._sig, b._sig)
    if status != PGD_OK:
        raise _check_error(status)
    with nogil:
        result = pgd_distance(code, similarity, a._sig, b._sig, cparam)
    if isnan(result):
        raise _undefined_result(a, b)
    return result


def distance(
    Signature a not None,
    Signature b not None,
    *,
    object method=None,
    object param=None,
    object preset=None,
):
    """Compute the distance between two signatures.

    Arguments:
        a (`Signature`), b (`Signature`): The signatures to compare.
        {arguments}

    Returns:
        `float`: The distance exactly as GenDisCal computes it, at full
        precision: 0 for the most similar signatures, growing as they differ.
        Most methods are bounded by 1.

    A distance is specific to its method. In particular a PaSiT distance is
    not ``1 - ANI``; only ``approxANI`` and ``approxANI-binomial`` estimate
    that, the second without the bias of the first for diverged genomes.

    Raises:
        `ValueError`: When the signatures cannot be compared with each other
            or by this method, where GenDisCal would report -1, or when one
            of them holds undefined values (NaN), which happens with genomes
            too short or too repetitive for the basis.
    """
    return _compare(a, b, method, param, preset, False)


def similarity(
    Signature a not None,
    Signature b not None,
    *,
    object method=None,
    object param=None,
    object preset=None,
):
    """Compute the similarity of two signatures, for the methods that have one.

    This is what GenDisCal reports with ``--common_format``: the correlation
    coefficient itself, from 1 down to -1, for ``corr`` and ``rankcorr``, and
    the estimated average nucleotide identity in percent, from 100 down to 0,
    for ``approxANI`` and ``approxANI-binomial``.

    Arguments:
        a (`Signature`), b (`Signature`): The signatures to compare.
        {arguments}

    Raises:
        `ValueError`: For any other method, or when the signatures cannot be
            compared. PaSiT has no similarity counterpart.
    """
    return _compare(a, b, method, param, preset, True)


distance.__doc__ = distance.__doc__.format(arguments=_METHOD_ARGUMENTS)
similarity.__doc__ = similarity.__doc__.format(arguments=_METHOD_ARGUMENTS)


@cython.final
cdef class DistanceArray:
    """Distances computed in one go, as a read-only array of doubles.

    The array has one dimension (`distance_pairs`, or `pairwise` with
    ``condensed=True``) or two (`pairwise`). It exposes its values through
    the buffer protocol, so ``numpy.asarray(array)`` gives a view without
    copying, which SciPy accepts wherever it takes a distance matrix.
    Without NumPy, index it (``array[i]``, ``array[i, j]``) or call `tolist`.
    """

    cdef double* _data
    cdef int _ndim
    cdef Py_ssize_t[2] _shape
    cdef Py_ssize_t[2] _strides

    def __cinit__(self, tuple shape):
        cdef Py_ssize_t size = 1
        self._ndim = len(shape)
        if self._ndim not in (1, 2):
            raise ValueError("expected one or two dimensions")
        self._shape[1] = 1
        for axis in range(self._ndim):
            if shape[axis] < 0:
                raise ValueError("negative dimensions")
            self._shape[axis] = shape[axis]
            size *= self._shape[axis]
        self._strides[self._ndim - 1] = sizeof(double)
        if self._ndim == 2:
            self._strides[0] = self._shape[1] * sizeof(double)
        self._data = <double*> calloc(max(size, 1), sizeof(double))
        if self._data is NULL:
            raise MemoryError()

    def __init__(self, tuple shape):
        pass

    def __dealloc__(self):
        free(self._data)

    def __getbuffer__(self, Py_buffer* buffer, int flags):
        if flags & PyBUF_WRITABLE:
            raise BufferError("a DistanceArray is read-only")
        if flags & PyBUF_FORMAT:
            buffer.format = "d"
        else:
            buffer.format = NULL
        buffer.buf = self._data
        buffer.len = self._shape[0] * self._shape[1] * sizeof(double)
        buffer.itemsize = sizeof(double)
        buffer.ndim = self._ndim
        buffer.shape = self._shape
        buffer.strides = self._strides
        buffer.suboffsets = NULL
        buffer.readonly = 1
        buffer.internal = NULL
        buffer.obj = self

    @property
    def shape(self):
        """`tuple` of `int`: The size of each dimension."""
        if self._ndim == 1:
            return (self._shape[0],)
        return (self._shape[0], self._shape[1])

    def __len__(self):
        return self._shape[0]

    cdef Py_ssize_t _index(self, object value, int axis) except -1:
        cdef Py_ssize_t index = value
        if index < 0:
            index += self._shape[axis]
        if index < 0 or index >= self._shape[axis]:
            raise IndexError("index out of range")
        return index

    def __getitem__(self, object key):
        cdef Py_ssize_t i, j
        if isinstance(key, tuple):
            if self._ndim != 2 or len(key) != 2:
                raise IndexError(f"this DistanceArray has {self._ndim} dimension(s)")
            i = self._index(key[0], 0)
            j = self._index(key[1], 1)
            return self._data[i * self._shape[1] + j]
        i = self._index(key, 0)
        if self._ndim == 1:
            return self._data[i]
        return [self._data[i * self._shape[1] + j] for j in range(self._shape[1])]

    def tolist(self):
        """Return the values as a `list`, of rows if there are two dimensions."""
        return [self[i] for i in range(self._shape[0])]

    def __repr__(self):
        return f"<DistanceArray shape={self.shape}>"


cdef list _as_signatures(object signatures, str what):
    cdef list result = list(signatures)
    for item in result:
        if not isinstance(item, Signature):
            raise TypeError(f"{what} must be Signature objects, not {type(item).__name__}")
    return result


cdef int _worker_count(object threads, Py_ssize_t tasks) except -1:
    cdef int workers = int(threads)
    if workers < 0:
        raise ValueError("threads must not be negative")
    if workers == 0:
        workers = os.cpu_count() or 1
    return max(1, min(workers, tasks))


cdef object _run(object compute, int workers):
    """Call ``compute(worker)`` for each worker, in threads if there are several."""
    if workers == 1:
        compute(0)
        return
    with ThreadPoolExecutor(max_workers=workers) as pool:
        # consume the iterator so that an exception surfaces here
        for _ in pool.map(compute, range(workers)):
            pass


def pairwise(
    object signatures,
    object queries=None,
    *,
    object method=None,
    object param=None,
    object preset=None,
    bint similarity=False,
    bint condensed=False,
    object threads=1,
):
    """Compare every signature with every other one, or with every query.

    Arguments:
        signatures: An iterable of `Signature`.
        queries: An iterable of `Signature`. When omitted, ``signatures`` are
            compared with each other, like GenDisCal's default mode;
            otherwise each query is compared with every signature, like its
            ``--search`` mode.
        {arguments}
        similarity (`bool`): Compute similarities, see `similarity`.
        condensed (`bool`): Return only the distances of the pairs
            ``i < j`` as one dimension, ordered like
            `scipy.spatial.distance.pdist`: (0, 1), (0, 2) ... (1, 2) ...
            Not available together with ``queries``.
        threads (`int`): The number of threads to use; 0 means one per CPU.
            The computation does not hold the interpreter lock.

    Returns:
        `DistanceArray`: With ``queries``, one row per query and one column
        per signature. Without, a square symmetric matrix, or its condensed
        form.

    A signature is not compared with itself, as in GenDisCal: that is
    reported as a distance of 0, an identity of 100 or a correlation of 1.
    """
    cdef int code
    cdef double cparam
    cdef int status
    cdef list columns = _as_signatures(signatures, "signatures")
    cdef list rows
    cdef bint symmetric = queries is None
    cdef Py_ssize_t n_rows, n_columns, i, j
    cdef genosig_t** column_sigs = NULL
    cdef genosig_t** row_sigs = NULL
    cdef DistanceArray result
    cdef double* out
    cdef int workers

    code, cparam = _resolve_method(method, param, preset, similarity)
    if condensed and not symmetric:
        raise ValueError("a condensed matrix cannot be computed against queries")
    rows = columns if symmetric else _as_signatures(queries, "queries")
    n_rows = len(rows)
    n_columns = len(columns)
    if condensed:
        result = DistanceArray((n_rows * (n_rows - 1) // 2,))
    else:
        result = DistanceArray((n_rows, n_columns))
    if n_rows == 0 or n_columns == 0:
        return result
    out = result._data
    workers = _worker_count(threads, n_rows)

    # every signature must be comparable with the first one; being
    # comparable is transitive, so this covers every pair
    for item in columns + ([] if symmetric else rows):
        _require_defined(<Signature> item)
        status = pgd_check(code, (<Signature> columns[0])._sig, (<Signature> item)._sig)
        if status != PGD_OK:
            raise _check_error(status)

    column_sigs = <genosig_t**> malloc(n_columns * sizeof(genosig_t*))
    row_sigs = <genosig_t**> malloc(n_rows * sizeof(genosig_t*))
    try:
        if column_sigs is NULL or row_sigs is NULL:
            raise MemoryError()
        for j in range(n_columns):
            column_sigs[j] = (<Signature> columns[j])._sig
        for i in range(n_rows):
            row_sigs[i] = (<Signature> rows[i])._sig

        def compute(Py_ssize_t worker):
            cdef Py_ssize_t row, start, offset
            with nogil:
                row = worker
                while row < n_rows:
                    if condensed:
                        # the pairs (row, row + 1) ... (row, n - 1)
                        start = row + 1
                        offset = row * (2 * n_rows - row - 1) // 2
                    elif symmetric:
                        # the upper triangle; the lower one is mirrored below
                        start = row
                        offset = row * n_columns + start
                    else:
                        start = 0
                        offset = row * n_columns
                    pgd_distance_many(
                        code, similarity, row_sigs[row], column_sigs + start,
                        n_columns - start, cparam, out + offset,
                    )
                    row += workers

        _run(compute, workers)
        if symmetric and not condensed:
            with nogil:
                for i in range(n_rows):
                    for j in range(i):
                        out[i * n_columns + j] = out[j * n_columns + i]
    finally:
        free(column_sigs)
        free(row_sigs)

    cdef Py_ssize_t total = n_rows * (n_rows - 1) // 2 if condensed else n_rows * n_columns
    cdef Py_ssize_t where
    with nogil:
        where = _first_nan(out, total)
    if where >= 0:
        if condensed:
            i = 0
            while where >= n_rows - i - 1:
                where -= n_rows - i - 1
                i += 1
            j = i + 1 + where
        else:
            i, j = where // n_columns, where % n_columns
        raise _undefined_result(<Signature> rows[i], <Signature> columns[j])
    return result


def distance_pairs(
    object pairs,
    *,
    object method=None,
    object param=None,
    object preset=None,
    bint similarity=False,
    object threads=1,
):
    """Compare selected pairs of signatures.

    Arguments:
        pairs: An iterable of ``(a, b)`` tuples of `Signature`.
        {arguments}
        similarity (`bool`): Compute similarities, see `similarity`.
        threads (`int`): The number of threads to use; 0 means one per CPU.
            The computation does not hold the interpreter lock.

    Returns:
        `DistanceArray`: One value per pair, in the order of ``pairs``.
    """
    cdef int code
    cdef double cparam
    cdef int status
    cdef list held = []
    cdef Py_ssize_t n, i
    cdef genosig_t** left = NULL
    cdef genosig_t** right = NULL
    cdef DistanceArray result
    cdef double* out
    cdef int workers

    code, cparam = _resolve_method(method, param, preset, similarity)
    for pair in pairs:
        a, b = pair
        if not isinstance(a, Signature) or not isinstance(b, Signature):
            raise TypeError("pairs must hold Signature objects")
        _require_defined(<Signature> a)
        _require_defined(<Signature> b)
        status = pgd_check(code, (<Signature> a)._sig, (<Signature> b)._sig)
        if status != PGD_OK:
            raise _check_error(status)
        held.append((a, b))
    n = len(held)
    result = DistanceArray((n,))
    if n == 0:
        return result
    out = result._data
    workers = _worker_count(threads, n)

    left = <genosig_t**> malloc(n * sizeof(genosig_t*))
    right = <genosig_t**> malloc(n * sizeof(genosig_t*))
    try:
        if left is NULL or right is NULL:
            raise MemoryError()
        for i in range(n):
            left[i] = (<Signature> held[i][0])._sig
            right[i] = (<Signature> held[i][1])._sig

        def compute(Py_ssize_t worker):
            with nogil:
                # every `workers`-th pair, starting with the worker's own
                pgd_distance_pairs(
                    code, similarity, left + worker, right + worker,
                    n - worker, workers, cparam, out + worker,
                )

        _run(compute, workers)
    finally:
        free(left)
        free(right)
    with nogil:
        i = _first_nan(out, n)
    if i >= 0:
        raise _undefined_result(<Signature> held[i][0], <Signature> held[i][1])
    return result


pairwise.__doc__ = pairwise.__doc__.format(arguments=_METHOD_ARGUMENTS)
distance_pairs.__doc__ = distance_pairs.__doc__.format(arguments=_METHOD_ARGUMENTS)
