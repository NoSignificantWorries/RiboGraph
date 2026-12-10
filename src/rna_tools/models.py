from dataclasses import dataclass

import numpy as np
import RNA


@dataclass(frozen=True, slots=True)
class RNASequence:
    sequence: str
    identifier: str | None = None

    def __len__(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True, slots=True)
class Structure:
    structure: str
    energy: float

    def __len__(self) -> int:
        return len(self.structure)


@dataclass(frozen=True)
class SuboptsResult:
    delta_energy: int
    data: list[Structure]


@dataclass(frozen=True)
class PartitionResult:
    ensemble_energy: float
    matrix: np.ndarray


@dataclass(frozen=True)
class KinfoldResult:
    ...


@dataclass
class RNAAnalysisResult:
    sequence: RNASequence
    mfe_result: Structure | None = None
    subopts_result: SuboptsResult | None = None


@dataclass(slots=True)
class RNAContext:
    sequence: str
    md: RNA.md
    fc: RNA.fold_compound
    _mfe_calculated: bool = False
    _pf_calculated: bool = False

    @classmethod
    def create(cls, sequence: str, md: RNA.md | None = None) -> "RNAContext":
        if md is None:
            md = RNA.md()

        md.uniq_ML = 1

        fc = RNA.fold_compound(sequence, md)

        return cls(sequence=sequence, md=md, fc=fc)


