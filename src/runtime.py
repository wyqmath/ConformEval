import hashlib
import json
import platform

try:
    import resource
except ImportError:
    resource = None
import time
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path


def file_sha256(path: Path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def json_write(path: Path, obj) -> None:
    Path(path).write_bytes(
        (json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n").encode(
            "utf-8"
        )
    )


def safe_path(root: Path, name: str) -> Path:
    rel = Path(name)
    path = (root / rel).resolve()
    if (
        rel.is_absolute()
        or ".." in rel.parts
        or not path.is_relative_to(root.resolve())
    ):
        raise ValueError(f"unsafe archive path: {name}")
    return path


def versions() -> dict:
    result = {"python": platform.python_version()}
    for name in [
        "numpy",
        "scipy",
        "scikit-learn",
        "torch",
        "transformers",
        "sentencepiece",
        "huggingface-hub",
    ]:
        try:
            result[name] = version(name)
        except PackageNotFoundError:
            pass
    return result


def timestamp() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


class RunRecord:
    """Save actual inputs, configuration and outcomes, including failed runs."""

    def __init__(self, output: Path, configuration: dict):
        self.output = output
        if output.exists():
            raise ValueError(
                f"refusing to overwrite existing output directory: {output}"
            )
        output.mkdir(parents=True)
        self.clock = time.monotonic()
        self.data = {
            "project": "ConformEval",
            "status": "RUNNING",
            "started_at": timestamp(),
            "configuration": configuration,
            "dependencies": versions(),
            "hardware": {
                "platform": platform.platform(),
                "machine": platform.machine(),
            },
            "inputs": [],
            "input_sha256": {},
            "code_sha256": {
                p.name: file_sha256(p)
                for p in sorted(Path(__file__).parent.glob("*.py"))
            },
            "warnings": [],
        }
        self.save()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, error, traceback):
        self.finish(error)
        return False

    def track(self, path: Path):
        name = str(path.resolve())
        if not path.is_file():
            raise FileNotFoundError(path)
        if name not in self.data["inputs"]:
            self.data["input_sha256"][name] = file_sha256(path)
            self.data["inputs"].append(name)

    def save(self):
        json_write(self.output / "run.json", self.data)

    def finish(self, error=None):
        self.data.update(
            status="FAILED" if error is not None else "PASS",
            ended_at=timestamp(),
            seconds=time.monotonic() - self.clock,
            peak_rss_bytes=(
                int(
                    resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                    * (1 if platform.system() == "Darwin" else 1024)
                )
                if resource
                else None
            ),
        )
        if error is not None:
            self.data.update(error_type=type(error).__name__, error=str(error))
        self.data["outputs"] = [
            p.relative_to(self.output).as_posix()
            for p in sorted(self.output.rglob("*"))
            if p.is_file() and p.name != "run.json"
        ]
        self.save()
        return error
