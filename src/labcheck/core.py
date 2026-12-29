"""Core abstractions: Verdict, Check, Pipeline.

Every check is a pure function: data in → verdict out.
Every pipeline is fail-closed by default: an errored check is a failure, not a pass.
A pipeline in which no check ran never passes.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Callable, Protocol, runtime_checkable


class Status(str, Enum):
    PASS = "pass"
    FAIL = "fail"
    WARNING = "warning"
    ERROR = "error"
    SKIPPED = "skipped"


_DID_NOT_RUN = (Status.SKIPPED, Status.ERROR)


@dataclass(frozen=True)
class Verdict:
    """Result of a single check."""

    status: Status
    check_name: str
    message: str
    details: dict[str, Any] = field(default_factory=dict)

    @property
    def ok(self) -> bool:
        return self.status in (Status.PASS, Status.WARNING, Status.SKIPPED)


@runtime_checkable
class Check(Protocol):
    """A single sanity check. Must be a callable returning a Verdict."""

    name: str
    failure_mode: str

    def __call__(self, data: Any, **kwargs: Any) -> Verdict: ...


def check(
    name: str,
    failure_mode: str,
    declared_only: bool = False,
) -> Callable[[Callable[..., Verdict]], CheckImpl]:
    """Decorator to turn a function into a Check.

    Set `declared_only` if the check reads what the user reports about an analysis, not the data itself.
    """

    def decorator(fn: Callable[..., Verdict]) -> CheckImpl:
        return CheckImpl(name=name, failure_mode=failure_mode, fn=fn, declared_only=declared_only)

    return decorator


@dataclass(frozen=True)
class CheckImpl:
    name: str
    failure_mode: str
    fn: Callable[..., Verdict]
    declared_only: bool = False

    def __call__(self, data: Any, **kwargs: Any) -> Verdict:
        try:
            return self.fn(data, **kwargs)
        except Exception as exc:
            return Verdict(
                status=Status.ERROR,
                check_name=self.name,
                message=f"Check raised {type(exc).__name__}: {exc}",
            )


@dataclass
class Pipeline:
    """Composable chain of checks. Fail-closed: errors count as failures.

    Checks named in `required` must run: a skip, error or absence blocks a pass.
    """

    checks: list[Check] = field(default_factory=list)
    fail_closed: bool = True
    required: list[str] = field(default_factory=list)

    def add(self, c: Check) -> Pipeline:
        self.checks.append(c)
        return self

    def run(self, data: Any, **kwargs: Any) -> PipelineResult:
        verdicts: list[Verdict] = []
        ran: set[str] = set()
        on_trust: list[str] = []
        for c in self.checks:
            v = c(data, **kwargs)
            verdicts.append(v)
            if v.status not in _DID_NOT_RUN:
                ran.add(c.name)
                if getattr(c, "declared_only", False):
                    on_trust.append(c.name)
        return PipelineResult(
            verdicts=verdicts,
            fail_closed=self.fail_closed,
            missing_required=[n for n in self.required if n not in ran],
            on_trust=on_trust,
        )


@dataclass(frozen=True)
class PipelineResult:
    verdicts: list[Verdict]
    fail_closed: bool
    missing_required: list[str] = field(default_factory=list)
    on_trust: list[str] = field(default_factory=list)

    @property
    def any_ran(self) -> bool:
        return any(v.status not in _DID_NOT_RUN for v in self.verdicts)

    @property
    def passed(self) -> bool:
        if not self.any_ran or self.missing_required:
            return False
        for v in self.verdicts:
            if v.status == Status.FAIL:
                return False
            if self.fail_closed and v.status == Status.ERROR:
                return False
        return True

    @property
    def failures(self) -> list[Verdict]:
        out = [v for v in self.verdicts if v.status == Status.FAIL]
        if self.fail_closed:
            out.extend(v for v in self.verdicts if v.status == Status.ERROR)
        return out

    @property
    def warnings(self) -> list[Verdict]:
        return [v for v in self.verdicts if v.status == Status.WARNING]

    @property
    def skipped(self) -> list[Verdict]:
        return [v for v in self.verdicts if v.status == Status.SKIPPED]

    def summary(self) -> str:
        counts = {}
        for v in self.verdicts:
            counts[v.status.value] = counts.get(v.status.value, 0) + 1
        status = "PASS" if self.passed else "FAIL"
        parts = [f"{status}:"]
        parts.extend(f"{cnt} {name}" for name, cnt in sorted(counts.items()))
        if not self.any_ran:
            parts.append("no checks ran")
        if self.missing_required:
            parts.append(f"required but did not run: {', '.join(self.missing_required)}")
        if self.on_trust:
            parts.append(f"taken on trust: {', '.join(self.on_trust)}")
        if self.skipped:
            parts.append(f"not checked: {', '.join(v.check_name for v in self.skipped)}")
        return " | ".join(parts)
