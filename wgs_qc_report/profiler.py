"""Lightweight per-phase timing for report generation."""

import json
import logging
import time
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path


class PhaseTimer:
    """Records named phase durations using time.perf_counter()."""

    def __init__(self):
        self._phases: dict[str, float] = {}
        self._start: float | None = None
        self._current_phase: str | None = None

    @contextmanager
    def timer(self, name: str):
        """Context manager that records wall-clock duration of a named phase."""
        start = time.perf_counter()
        try:
            yield
        finally:
            elapsed = time.perf_counter() - start
            self._phases[name] = self._phases.get(name, 0.0) + elapsed

    @property
    def total_seconds(self) -> float:
        return sum(self._phases.values())

    def reset(self):
        """Clear all recorded phases."""
        self._phases.clear()

    def log_summary(self, logger: logging.Logger, sample_id: str):
        """Log a compact timing table."""
        total = self.total_seconds
        if total == 0:
            return
        logger.info(f"=== Profile: {sample_id} ({total:.1f}s total) ===")
        for name, elapsed in self._phases.items():
            pct = (elapsed / total) * 100
            logger.info(f"  {name:<25} {elapsed:>6.1f}s {pct:>5.1f}%")

    def save_jsonl(self, path: Path, sample_id: str, version: str):
        """Append one JSON line per sample run."""
        record = {
            "timestamp": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "sample_id": sample_id,
            "version": version,
            "total_seconds": round(self.total_seconds, 2),
            "phases": {k: round(v, 2) for k, v in self._phases.items()},
        }
        with open(path, "a") as f:
            f.write(json.dumps(record) + "\n")


class NullPhaseTimer:
    """No-op version for when profiling is off."""

    @contextmanager
    def timer(self, name: str):
        yield

    def reset(self):
        pass

    def log_summary(self, logger, sample_id):
        pass

    def save_jsonl(self, path, sample_id, version):
        pass
