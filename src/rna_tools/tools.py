import re
from collections import Counter
from collections.abc import Callable
from pathlib import Path
from subprocess import CalledProcessError
from typing import Any

import numpy as np
import RNA

from .cmd_runner import CommandRunner, LocalRunner
from .models import (
    KinfoldResult,
    PartitionResult,
    RNAContext,
    RNASequence,
    Structure,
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

    def run(self, sequence: RNASequence | None = None) -> Structure:
        self._build_context(sequence)

        struct, energy = self.context.fc.mfe()
        return Structure(struct, energy)


class RNAeval(BasicTool):
    def __init__(self, context: RNAContext | None, runner: CommandRunner = LocalRunner()) -> None:
        super().__init__(context, runner)

    def run(self, sequence: RNASequence | None = None, structure: str = "") -> Structure:
        self._build_context(sequence)

        energy = self.context.fc.eval_structure(structure)
        return Structure(structure, energy)


class RNAsubopts(BasicTool):
    def __init__(self, context: RNAContext | None, runner: CommandRunner = LocalRunner()) -> None:
        super().__init__(context, runner)

    def run(self, sequence: RNASequence | None = None, delta_energy: int = 1) -> SuboptsResult:
        self._build_context(sequence)

        results: list[Structure] = []

        def collect(structure, energy, data):
            if structure is not None:
                data.append(Structure(structure, energy))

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

    def run(self, sequence: RNASequence | None = None, n_samples: int = 100) -> dict[Structure, tuple[int, float]]:
        self._build_context(sequence)

        _, energy = self.context.fc.mfe()

        self.context.fc.exp_params_rescale(energy)

        self.context.fc.pf()

        samples = self.context.fc.pbacktrack(n_samples)

        collect = []
        for sample, cnt in Counter(samples).items():
            energy = self.context.fc.eval_structure(sample)
            collect.append((Structure(sample, energy), (cnt, cnt / n_samples)))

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
    pattern = re.compile(r"^([().]+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)(?:\s+([A-Z]+\d+))?$", re.MULTILINE)
    R: float = 8.314462  # J/(mol*K)

    def __init__(self, runner: CommandRunner, log_path: Path, temp: float = 310.15) -> None:
        super().__init__(None, runner)
        self.T: float = temp
        self.log_path = log_path

    @property
    def rt(self):
        # 1 kcal = 4184 J
        return self.R * self.T / 4184

    def kawasaki(self, delta_energy: float) -> float:
        return float(np.exp(-delta_energy / (2 * self.rt)))

    def metropolis(self, delta_energy: float) -> float:
        return min(1.0, float(np.exp(-delta_energy / self.rt)))

    def run(self, sequence: RNASequence, time: int, count: int, start: str | None = None, stop: str | None = None, grow:
            int = 0, glen: int = 1, metropolis: bool = False) -> KinfoldResult | None:
        cmd = [
                "Kinfold",
                f"--num={count}",
                f"--time={time}",
                f"--log={self.log_path!s}",
              ]
        if metropolis:
            cmd.append("--met")

        if grow > 0:
            cmd.append(f"--grow={grow}")
            if glen > 0 and glen <= len(sequence):
                cmd.append(f"--glen={glen}")
            else:
                raise ValueError("Wrong start length for the grow mode! It must be in [1, N].")

        input_data = f"{sequence.sequence}\n"
        if start:
            input_data += f"{start}\n"
            cmd.append("--start")
        if stop:
            input_data += f"{stop}\n"
            cmd.append("--stop")

        try:
            result = self.runner.run(cmd, input_data)
        except CalledProcessError:
            return None

        k_func: Callable[[float], float] = self.metropolis if metropolis else self.kawasaki

        structs: dict[str, Structure] = {}
        connections: dict[tuple[str, str], dict[str, float]] = {}
        energy_transitions: dict[tuple[str, str], tuple[float, float]] = {}
        paths: dict[str, list[str]] = {}

        last_time: float = 0.0
        last_index: int = 0
        index_by_struct: dict[str, str] = {}

        last_path_index: int = 0
        current_path: list[str] = []
        for m in self.pattern.finditer(result):
            struct, energy, time_step, tag = m.group(1), float(m.group(2)), float(m.group(3)), m.group(4)
            idx = index_by_struct.get(struct)
            if idx is None:
                idx = f"S{last_index}"
                index_by_struct[struct] = idx
                structs[idx] = Structure(struct, energy)
                last_index += 1

            if current_path:
                prev_idx = current_path[-1]
                connections[(prev_idx, idx)] = connections.get((prev_idx, idx), {})
                connections[(prev_idx, idx)][f"p{last_path_index}"] = time_step - last_time
                delta = energy - structs[prev_idx].energy
                energy_transitions[(prev_idx, idx)] = delta, k_func(delta)

            current_path.append(idx)

            if tag:
                paths[f"p{last_path_index}"] = current_path
                current_path = []
                last_path_index += 1

        if current_path:
            paths[f"p{last_path_index}"] = current_path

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

