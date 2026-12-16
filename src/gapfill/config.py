"""Load the project config and resolve paths relative to the project root."""
from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = PROJECT_ROOT / "config" / "config.yaml"


@dataclass
class Config:
    """Parsed `config/config.yaml`. Paths are absolute."""

    raw: dict[str, Any]
    root: Path = PROJECT_ROOT

    def path(self, dotted: str) -> Path:
        """Resolve a dotted config key holding a relative path, e.g. `inputs.draft_model`."""
        return (self.root / str(self.get(dotted))).resolve()

    def get(self, dotted: str, default: Any = None) -> Any:
        node: Any = self.raw
        for part in dotted.split("."):
            if not isinstance(node, dict) or part not in node:
                if default is not None:
                    return default
                raise KeyError(f"missing config key: {dotted}")
            node = node[part]
        return node

    # Frequently used shortcuts, so scripts do not repeat string keys.
    @property
    def solver(self) -> str:
        return self.get("solver", "gurobi")

    @property
    def objective(self) -> str:
        return self.get("model.objective")

    @property
    def ngam(self) -> str:
        return self.get("model.ngam")

    @property
    def results_dir(self) -> Path:
        return (self.root / self.get("results_dir", "results")).resolve()

    @property
    def log_file(self) -> Path:
        return (self.root / self.get("log_file", "logs/workflow.log")).resolve()


def load_config(path: str | Path | None = None) -> Config:
    path = Path(path) if path else DEFAULT_CONFIG
    with open(path) as fh:
        return Config(raw=yaml.safe_load(fh))


def setup_logging(logfile: Path | None = None, level: int = logging.INFO) -> logging.Logger:
    """Log to stderr and, if given, append to `logfile` so every step shares one file."""
    handlers: list[logging.Handler] = [logging.StreamHandler()]
    if logfile is not None:
        logfile.parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(logfile, mode="a"))
    # keep other libraries' noise out of the log, so only the workflow's own lines remain:
    # gurobipy prints the licence banner (licence id, registered e-mail) at INFO, and meneco
    # warns about every exchange reaction having no products, which is normal
    for noisy, noisy_level in (("gurobipy", logging.WARNING), ("cobra", logging.WARNING),
                               ("meneco", logging.ERROR)):
        logging.getLogger(noisy).setLevel(noisy_level)
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)-7s %(name)s | %(message)s",
        handlers=handlers,
        force=True,
    )
    return logging.getLogger("gapfill")
