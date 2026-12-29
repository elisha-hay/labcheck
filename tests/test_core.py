"""Tests for core abstractions."""

import pytest

from labcheck.checks import bench, expression, gene_id, methodology
from labcheck.core import Check, CheckImpl, Pipeline, PipelineResult, Status, Verdict, check


def test_verdict_ok():
    assert Verdict(Status.PASS, "t", "ok").ok
    assert Verdict(Status.WARNING, "t", "warn").ok
    assert Verdict(Status.SKIPPED, "t", "skip").ok
    assert not Verdict(Status.FAIL, "t", "bad").ok
    assert not Verdict(Status.ERROR, "t", "err").ok


def test_check_decorator():
    @check(name="always_pass", failure_mode="test")
    def always_pass(data, **kw):
        return Verdict(Status.PASS, "always_pass", "ok")

    assert isinstance(always_pass, Check)
    assert always_pass.name == "always_pass"
    v = always_pass({})
    assert v.status == Status.PASS


def test_check_catches_exceptions():
    @check(name="boom", failure_mode="test")
    def boom(data, **kw):
        raise ValueError("kaboom")

    v = boom({})
    assert v.status == Status.ERROR
    assert "kaboom" in v.message


def test_pipeline_pass():
    @check(name="p1", failure_mode="t")
    def p1(data, **kw):
        return Verdict(Status.PASS, "p1", "ok")

    @check(name="p2", failure_mode="t")
    def p2(data, **kw):
        return Verdict(Status.WARNING, "p2", "meh")

    pipe = Pipeline(checks=[p1, p2])
    result = pipe.run({})
    assert result.passed
    assert len(result.warnings) == 1
    assert len(result.failures) == 0


def test_pipeline_fail_closed():
    @check(name="ok", failure_mode="t")
    def ok(data, **kw):
        return Verdict(Status.PASS, "ok", "fine")

    @check(name="err", failure_mode="t")
    def err(data, **kw):
        raise RuntimeError("oops")

    pipe = Pipeline(checks=[ok, err], fail_closed=True)
    result = pipe.run({})
    assert not result.passed
    assert len(result.failures) == 1

    pipe_open = Pipeline(checks=[ok, err], fail_closed=False)
    result_open = pipe_open.run({})
    assert result_open.passed


def test_pipeline_summary():
    @check(name="f", failure_mode="t")
    def f(data, **kw):
        return Verdict(Status.FAIL, "f", "bad")

    result = Pipeline(checks=[f]).run({})
    s = result.summary()
    assert "FAIL" in s


@check(name="passes", failure_mode="t")
def _passes(data, **kw):
    return Verdict(Status.PASS, "passes", "ok")


@check(name="skips", failure_mode="t")
def _skips(data, **kw):
    return Verdict(Status.SKIPPED, "skips", "no input")


@check(name="errors", failure_mode="t")
def _errors(data, **kw):
    raise RuntimeError("oops")


@pytest.mark.parametrize("fail_closed", [True, False])
@pytest.mark.parametrize("checks", [[], [_skips], [_errors], [_skips, _errors]])
def test_nothing_ran_never_passes(checks, fail_closed):
    result = Pipeline(checks=checks, fail_closed=fail_closed).run({})
    assert not result.passed
    assert "no checks ran" in result.summary()


def test_individual_skip_is_reported_but_does_not_block():
    result = Pipeline(checks=[_passes, _skips]).run({})
    assert result.passed
    assert [v.check_name for v in result.skipped] == ["skips"]
    assert "not checked: skips" in result.summary()


@pytest.mark.parametrize("name", ["skips", "errors", "not_in_pipeline"])
def test_required_check_that_did_not_run_blocks(name):
    result = Pipeline(
        checks=[_passes, _skips, _errors], fail_closed=False, required=[name],
    ).run({})
    assert not result.passed
    assert result.missing_required == [name]
    assert name in result.summary()


def test_required_check_that_ran_passes():
    assert Pipeline(checks=[_passes, _skips], required=["passes"]).run({}).passed


ALL_CHECKS = [
    c
    for module in (bench, expression, gene_id, methodology)
    for c in vars(module).values()
    if isinstance(c, CheckImpl)
]


@pytest.mark.parametrize("c", ALL_CHECKS, ids=lambda c: c.name)
def test_no_check_passes_on_empty_input(c):
    assert c({}).status in (Status.SKIPPED, Status.ERROR)


def test_sex_check_skips_when_no_sample_is_labelled():
    v = expression.sex_chromosome_consistency(
        {"matrix": [[1, 2]], "genes": ["XIST", "ACTB"], "samples": ["a"], "sex": {"b": "M"}}
    )
    assert v.status == Status.SKIPPED
