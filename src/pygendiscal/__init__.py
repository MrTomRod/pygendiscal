"""Python bindings to GenDisCal, a k-mer based genome distance calculator.

GenDisCal turns each genome into a signature, a vector derived from its
k-mer content, and compares signatures with a distance method such as PaSiT.
This package calls GenDisCal's own code and so returns the same values.

Example:
    >>> import pygendiscal
    >>> a = pygendiscal.Signature.from_file("a.fasta", preset="PaSiT4")
    >>> b = pygendiscal.Signature.from_file("b.fasta", preset="PaSiT4")
    >>> pygendiscal.distance(a, b, preset="PaSiT4")
"""

from ._gendiscal import (
    DEFAULT_MIN_LENGTH,
    PRESETS,
    DistanceArray,
    InvalidSequenceWarning,
    Preset,
    Signature,
    distance,
    distance_pairs,
    dump,
    dumps,
    load,
    loads,
    pairwise,
    similarity,
)

__version__ = "0.2.0"
#: The version of the GenDisCal sources this package is built from.
__gendiscal_version__ = "1.3.1"
#: The commit of those sources: version 1.3.1 with the fixes proposed in
#: https://github.com/LM-UGent/GenDisCal/pull/3 and /pull/4, and the
#: approxANI-binomial preset proposed in /pull/5
__gendiscal_commit__ = "920b5e492fd14a3bee7f8fd3366fecc8e8b54da4"

__all__ = [
    "DEFAULT_MIN_LENGTH",
    "PRESETS",
    "DistanceArray",
    "InvalidSequenceWarning",
    "Preset",
    "Signature",
    "distance",
    "distance_pairs",
    "dump",
    "dumps",
    "load",
    "loads",
    "pairwise",
    "similarity",
]
