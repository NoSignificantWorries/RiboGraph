import re
from collections import Counter
from pathlib import Path
from subprocess import CalledProcessError
from typing import Any

import numpy as np
import RNA

from .cmd_runner import CommandRunner, LocalRunner
from .models import (
    EnergyStructure,
    KinfoldResult,
    PartitionResult,
    RNAContext,
    RNASequence,
    SuboptsResult,
)


class BasicTool:
    def __init__(self, context: RNAContext | None = None, runner: CommandRunner = LocalRunner()) -> None:
        self.context: RNAContext | None = context
        self.runner: CommandRunner = runner

    def _build_context(self, sequence: RNASequence | None) -> None:
        if self.context is None:
            if sequence is None:
                raise ValueError("Empty context and sequence in the object!")
            else:
                self.context = RNAContext.create(sequence.sequence)

    def run(self, *args, **kwargs) -> Any:
        raise NotImplementedError(f"Method 'run' for the class '{type(self).__name__}' not implemented!")


class RNAfold(BasicTool):
    def __init__(self, context: RNAContext | None, runner: CommandRunner = LocalRunner()) -> None:
        super().__init__(context, runner)

    def run(self, sequence: RNASequence | None = None) -> EnergyStructure:
        self._build_context(sequence)

        struct, energy = self.context.fc.mfe()
        return EnergyStructure(struct, energy)


class RNAeval(BasicTool):
    def __init__(self, context: RNAContext | None, runner: CommandRunner = LocalRunner()) -> None:
        super().__init__(context, runner)

    def run(self, sequence: RNASequence | None = None, structure: str = "") -> EnergyStructure:
        self._build_context(sequence)

        energy = self.context.fc.eval_structure(structure)
        return EnergyStructure(structure, energy)


class RNAsubopts(BasicTool):
    def __init__(self, context: RNAContext | None, runner: CommandRunner = LocalRunner()) -> None:
        super().__init__(context, runner)

    def run(self, sequence: RNASequence | None = None, delta_energy: int = 1) -> SuboptsResult:
        self._build_context(sequence)

        results: list[EnergyStructure] = []

        def collect(structure, energy, data):
            if structure is not None:
                data.append(EnergyStructure(structure, energy))

        self.context.fc.subopt_cb(delta_energy * 100, collect, results)
        results = sorted(results, key=lambda x: x.energy)
        return SuboptsResult(delta_energy, results)


class RNApartition(BasicTool):
    def __init__(self, context: RNAContext | None, runner: CommandRunner = LocalRunner()) -> None:
        super().__init__(context, runner)

    def run(self, sequence: RNASequence | None) -> PartitionResult:
        self._build_context(sequence)

        _, ensemble_energy = self.context.fc.pf()

        bpp = self.context.fc.bpp()
        matrix = np.array(bpp)

        return PartitionResult(ensemble_energy, matrix)


class RNAboltzmann_sampling(BasicTool):
    def __init__(self, context: RNAContext | None, runner: CommandRunner = LocalRunner()) -> None:
        super().__init__(context, runner)

    def run(self, sequence: RNASequence | None = None, n_samples: int = 100) -> dict[EnergyStructure, tuple[int, float]]:
        self._build_context(sequence)

        _, energy = self.context.fc.mfe()

        self.context.fc.exp_params_rescale(energy)

        self.context.fc.pf()

        samples = self.context.fc.pbacktrack(n_samples)

        collect = []
        for sample, cnt in Counter(samples).items():
            energy = self.context.fc.eval_structure(sample)
            collect.append((EnergyStructure(sample, energy), (cnt, cnt / n_samples)))

        sampling = dict(sorted(collect, key=lambda x: x[1][1], reverse=True))

        return sampling


class RNApostional_entropy(BasicTool):
    def __init__(self, context: RNAContext | None, runner: CommandRunner = LocalRunner()) -> None:
        super().__init__(context, runner)

    def run(self, sequence: RNASequence | None = None) -> list[int]:
        self._build_context(sequence)

        _, energy = self.context.fc.mfe()

        self.context.fc.exp_params_rescale(energy)

        self.context.fc.pf()

        entropy = self.context.fc.positional_entropy()

        return list(entropy[1:])


class Kinfold(BasicTool):
    def __init__(self, runner: CommandRunner, log_path: Path) -> None:
        super().__init__(None, runner)
        self.log_path = log_path

    def run(self, sequence: RNASequence, time: int, count: int) -> KinfoldResult | None:
        try:
            result = self.runner.run([
                    "Kinfold",
                    f"--num={count}",
                    f"--time={time}",
                    f"--log={self.log_path!s}",
                ], sequence.sequence)
        except CalledProcessError:
            return None

        structs: dict[str, EnergyStructure] = {}
        paths: dict[str, dict[str, float]] = {}

        pattern = re.compile(r"([\.\)\(]+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)(\s*([A-Z1-9]+))?")

        runs = []
        current_run = []
        for m in pattern.finditer(result):
            struct, energy, time_step, tag = m.group(1), float(m.group(2)), float(m.group(3)), m.group(5)
            current_run.append((EnergyStructure(struct, energy), time_step))
            if tag:
                runs.append((current_run, tag))
                current_run = []
        if current_run:
            runs.append(current_run)

        return KinfoldResult()


def coordinates(structure: str) -> np.ndarray:
    coords = RNA.get_xy_coordinates(structure)

    xy = np.array([
        [coords.get(i).X, coords.get(i).Y]
        for i in range(len(structure))
    ])

    return xy


def get_pairs(structure: str) -> dict[int, int]:
    pairs: dict[int, int] = {}
    stack = []
    for i, state in enumerate(structure):
        if state == "(":
            stack.append(i)
        elif state == ")":
            j = stack.pop(-1)
            pairs[i] = j
            pairs[j] = i
    return pairs

