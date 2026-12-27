"""Reject incomplete or mixed CCL screens before accepting a timing."""
from copy import deepcopy

import pytest

from cclbench.project_screen import assemble, bounds
from cclbench.project_timing import selected_candidate


def fixture(n):
    common = dict(references=[dict(index=i) for i in range(12)])
    parts = []
    for p in range(n):
        first, last = bounds(p, n)
        rows = [dict(index=i, delta_chi2=.01) for i in range(first, last)]
        parts.append(dict(common=deepcopy(common), setting="c0", part=p, parts=n, rows=rows))
    return common, parts


@pytest.mark.parametrize("count", [1, 2, 3, 5, 12])
def test_same_selection(count):
    common, parts = fixture(count)
    result = assemble(common, "c0", parts)
    assert result["passed"] and len(result["rows"]) == 12
    saved = dict(common, stage="select", complete=True, passed=True, setting="c0",
                 attempts=[result])
    assert selected_candidate(saved, common).name == "c0"


def test_fail_first():
    common, parts = fixture(3)
    parts[1]["rows"] = parts[1]["rows"][:2]
    parts[1]["rows"][-1]["delta_chi2"] = .2
    result = assemble(common, "c0", parts)
    assert not result["passed"]
    assert [r["index"] for r in result["rows"]] == list(range(6))


@pytest.mark.parametrize("bad", ["index", "row", "timed", "common", "truncated", "empty"])
def test_bad_part(bad):
    common, parts = fixture(3)
    if bad == "index":
        parts[1]["part"] = 0
    elif bad == "row":
        parts[1]["rows"][0]["index"] = 0
    elif bad == "timed":
        parts[1]["rows"][0]["seconds"] = .5
    elif bad == "common":
        parts[1]["common"]["unrelated"] = True
    elif bad == "truncated":
        parts[1]["rows"].pop()
    else:
        parts[1]["rows"].clear()
    with pytest.raises(ValueError):
        assemble(common, "c0", parts)
