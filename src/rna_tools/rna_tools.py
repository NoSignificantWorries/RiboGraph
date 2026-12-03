from enum import Enum
from pathlib import Path


class ToolsBackand(str, Enum):
    SYSTEM = "system"
    DOCKER = "docker"


class Tools:
    def __init__(self, backend: ToolsBackand, out: Path = Path("../../data/output")) -> None:
        self._backend = backend
        self._out = out
        self._out.mkdir(parents=True, exist_ok=True)

    def RNAfold(self) -> tuple[str, float]:
        ...

