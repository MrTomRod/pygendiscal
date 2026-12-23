import os
from collections.abc import Buffer, Iterable
from typing import List, Literal, NamedTuple, Optional, Tuple, Union, overload

DEFAULT_MIN_LENGTH: int

Basis = Literal["karl", "karlL", "freq", "exp", "mmzinf", "minhash", "GC", "len"]
Method = Literal[
    "PaSiT", "SVC", "satman", "PaSiTL", "sateucl", "hamming", "manhattan", "AMD",
    "reldist", "euclid", "ED", "corr", "pearson", "rankcorr", "spearman", "approxANI", "approxANI-binomial",
]
PresetName = Literal["PaSiT4", "PaSiT6", "TETRA", "approxANI", "approxANI-binomial"]
InvalidPolicy = Literal["error", "warn", "ignore"]
Sequence = Union[str, bytes, bytearray, memoryview]
Path = Union[str, bytes, "os.PathLike[str]", "os.PathLike[bytes]"]

class Preset(NamedTuple):
    basis: str
    k: Optional[int]
    method: str
    param: Optional[float]

PRESETS: dict[str, Preset]

class InvalidSequenceWarning(UserWarning): ...

class Signature(Buffer):
    @staticmethod
    def from_sequences(
        sequences: Union[Sequence, Iterable[Sequence]],
        *,
        basis: Optional[Basis] = None,
        k: Optional[int] = None,
        preset: Optional[PresetName] = None,
        name: Optional[str] = None,
        min_length: int = 2000,
        single_strand: bool = False,
        invalid: InvalidPolicy = "error",
    ) -> Signature: ...
    @staticmethod
    def from_file(
        path: Path,
        *,
        basis: Optional[Basis] = None,
        k: Optional[int] = None,
        preset: Optional[PresetName] = None,
        name: Optional[str] = None,
        min_length: int = 2000,
        single_strand: bool = False,
        invalid: InvalidPolicy = "error",
    ) -> Signature: ...
    @staticmethod
    def load(path: Path) -> Signature: ...
    @staticmethod
    def loads(data: Buffer) -> Signature: ...
    def dump(self, path: Path) -> None: ...
    def dumps(self) -> bytes: ...
    def tobytes(self) -> bytes: ...
    def tolist(self) -> Union[List[float], List[int]]: ...
    def __len__(self) -> int: ...
    def __buffer__(self, flags: int, /) -> memoryview: ...
    @property
    def name(self) -> Optional[str]: ...
    @property
    def basis(self) -> str: ...
    @property
    def k(self) -> Optional[int]: ...

class DistanceArray(Buffer):
    @property
    def shape(self) -> Union[Tuple[int], Tuple[int, int]]: ...
    def tolist(self) -> Union[List[float], List[List[float]]]: ...
    def __len__(self) -> int: ...
    def __buffer__(self, flags: int, /) -> memoryview: ...
    @overload
    def __getitem__(self, key: Tuple[int, int]) -> float: ...
    @overload
    def __getitem__(self, key: int) -> Union[float, List[float]]: ...

def load(path: Path) -> List[Signature]: ...
def loads(data: Buffer) -> List[Signature]: ...
def dump(signatures: Iterable[Signature], path: Path) -> None: ...
def dumps(signatures: Iterable[Signature]) -> bytes: ...
def distance(
    a: Signature,
    b: Signature,
    *,
    method: Optional[Method] = None,
    param: Optional[float] = None,
    preset: Optional[PresetName] = None,
) -> float: ...
def similarity(
    a: Signature,
    b: Signature,
    *,
    method: Optional[Method] = None,
    param: Optional[float] = None,
    preset: Optional[PresetName] = None,
) -> float: ...
def pairwise(
    signatures: Iterable[Signature],
    queries: Optional[Iterable[Signature]] = None,
    *,
    method: Optional[Method] = None,
    param: Optional[float] = None,
    preset: Optional[PresetName] = None,
    similarity: bool = False,
    condensed: bool = False,
    threads: int = 1,
) -> DistanceArray: ...
def distance_pairs(
    pairs: Iterable[Tuple[Signature, Signature]],
    *,
    method: Optional[Method] = None,
    param: Optional[float] = None,
    preset: Optional[PresetName] = None,
    similarity: bool = False,
    threads: int = 1,
) -> DistanceArray: ...
