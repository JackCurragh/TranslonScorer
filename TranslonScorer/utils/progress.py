"""Low-overhead progress reporting for long-running CLI commands.

This module deliberately does not persist run state or implement orchestration.
Nextflow owns task caching, retries, and resume.  The reporter only emits
human-readable or JSONL observations, and throttles progress events so callers
can safely invoke it at batch or chromosome boundaries.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import IO, Any, Callable, Literal, Optional

ProgressMode = Literal["human", "jsonl", "off"]


class ProgressReporter:
    """Emit cheap, optional progress observations.

    ``progress`` is throttled by ``heartbeat_seconds``. Phase, warning, and
    completion events are always emitted because they occur infrequently.
    Output is buffered by the file object; no fsync is performed.
    """

    schema_version = 1

    def __init__(
        self,
        mode: ProgressMode = "human",
        *,
        progress_file: Optional[str | Path] = None,
        heartbeat_seconds: float = 60.0,
        stream: Optional[IO[str]] = None,
        clock: Callable[[], float] = time.monotonic,
    ) -> None:
        if mode not in ("human", "jsonl", "off"):
            raise ValueError(f"unknown progress mode: {mode!r}")
        if heartbeat_seconds < 0:
            raise ValueError("heartbeat_seconds must be non-negative")
        if progress_file is not None and mode != "jsonl":
            raise ValueError("progress_file requires --progress jsonl")
        self.mode = mode
        self.progress_file = Path(progress_file) if progress_file is not None else None
        self.heartbeat_seconds = float(heartbeat_seconds)
        self.stream = stream or sys.stderr
        self._clock = clock
        self._last_progress: dict[str, float] = {}
        self._active_phases: list[str] = []
        self._phase_starts: dict[str, list[float]] = {}
        self._handle: Optional[IO[str]] = None

    def _output(self) -> IO[str]:
        if self.progress_file is not None:
            if self._handle is None:
                self.progress_file.parent.mkdir(parents=True, exist_ok=True)
                # Keep JSONL writes buffered. Forced lifecycle events flush;
                # throttled progress/counter events do not synchronously touch
                # the filesystem on every callback.
                self._handle = self.progress_file.open("a", encoding="utf-8", buffering=8192)
            return self._handle
        return self.stream

    def _emit(self, event: str, *, force: bool = True, **fields: object) -> None:
        if self.mode == "off":
            return
        if self.mode == "jsonl":
            record = {"schema_version": self.schema_version, "event": event, **fields}
            output = self._output()
            output.write(json.dumps(record, separators=(",", ":"), sort_keys=True) + "\n")
            if force:
                output.flush()
            return
        phase = fields.get("phase")
        if event == "progress":
            completed = fields.get("completed", "?")
            total = fields.get("total", "?")
            unit = fields.get("unit", "units")
            message = f"progress {phase}: {completed}/{total} {unit}"
        elif event == "counter":
            message = f"counter {phase}: {fields.get('name')}={fields.get('value')}"
        elif event == "warning":
            message = f"warning {phase}: {fields.get('code')} ({fields.get('count', 1)})"
        elif event == "phase_failed":
            detail = fields.get("error") or fields.get("error_type") or "unknown error"
            message = f"phase_failed {phase}: {detail}"
        else:
            message = f"{event} {phase}" if phase else event
        if event in {"phase_completed", "phase_failed"} and fields.get("duration_s") is not None:
            message += f" ({fields['duration_s']}s)"
        print(message, file=self.stream, flush=force)

    def phase_started(self, phase: str) -> None:
        self._active_phases.append(phase)
        self._phase_starts.setdefault(phase, []).append(self._clock())
        self._emit("phase_started", phase=phase)

    def _remove_active_phase(self, phase: str) -> Optional[float]:
        # Phase calls are normally nested, but removing the most recent
        # matching entry also handles independent utility phases safely.
        elapsed = None
        for index in range(len(self._active_phases) - 1, -1, -1):
            if self._active_phases[index] == phase:
                del self._active_phases[index]
                starts = self._phase_starts.get(phase)
                if starts:
                    elapsed = max(0.0, self._clock() - starts.pop())
                    if not starts:
                        del self._phase_starts[phase]
                return elapsed
        return elapsed

    def phase_completed(self, phase: str, *, duration_s: Optional[float] = None) -> None:
        elapsed = self._remove_active_phase(phase)
        fields: dict[str, Any] = {"phase": phase}
        if duration_s is None and elapsed is not None:
            duration_s = elapsed
        if duration_s is not None:
            fields["duration_s"] = round(float(duration_s), 3)
        self._emit("phase_completed", **fields)

    def phase_skipped(self, phase: str, *, reason: Optional[str] = None) -> None:
        self._remove_active_phase(phase)
        fields: dict[str, Any] = {"phase": phase}
        if reason:
            fields["reason"] = reason
        self._emit("phase_skipped", **fields)

    def phase_failed(self, phase: str, *, error: Optional[BaseException] = None) -> None:
        """Record a failed phase without changing the original exception."""
        elapsed = self._remove_active_phase(phase)
        fields: dict[str, Any] = {"phase": phase}
        if elapsed is not None:
            fields["duration_s"] = round(float(elapsed), 3)
        if error is not None:
            fields["error_type"] = type(error).__name__
            fields["error"] = str(error)
        self._emit("phase_failed", **fields)

    def progress(
        self,
        phase: str,
        completed: int,
        total: Optional[int],
        *,
        unit: str,
        force: bool = False,
    ) -> None:
        now = self._clock()
        if (
            not force
            and now - self._last_progress.get(phase, float("-inf")) < self.heartbeat_seconds
        ):
            return
        self._last_progress[phase] = now
        self._emit(
            "progress",
            force=force,
            phase=phase,
            completed=int(completed),
            total=total,
            unit=unit,
        )

    def counter(self, phase: str, name: str, value: int, *, force: bool = False) -> None:
        self._emit("counter", force=force, phase=phase, name=name, value=int(value))

    def warning(self, phase: str, code: str, count: int = 1) -> None:
        self._emit("warning", phase=phase, code=code, count=int(count))

    def close(self) -> None:
        if self._handle is not None:
            self._handle.close()
            self._handle = None

    def __enter__(self) -> "ProgressReporter":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        if exc_type is not None:
            error = exc if isinstance(exc, BaseException) else None
            # Preserve the original exception while making the failed phase
            # explicit in the optional progress stream.
            for phase in reversed(self._active_phases.copy()):
                self.phase_failed(phase, error=error)
        self.close()
