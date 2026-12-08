import subprocess
from typing import Protocol


class CommandRunner(Protocol):
    def run(self, command: list[str], input: str | None = None) -> str:
        ...


class LocalRunner(CommandRunner):
    def run(self, command: list[str], input: str | None = None) -> str:
        result = subprocess.run(
            command,
            input=input,
            capture_output=True,
            text=True,
            check=True,
        )
        return result.stdout


class DockerRunner(CommandRunner):
    def run(self, command: list[str], input: str | None = None) -> str:
        result = subprocess.run(
            ["docker", "exec", "-i", "rna-tools", *command],
            input=input,
            capture_output=True,
            text=True,
            check=True,
        )
        return result.stdout

