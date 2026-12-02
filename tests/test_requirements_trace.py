"""Every requirement in docs/requirements_trace.md must be verified by at least one test marked with its id."""
import re
from pathlib import Path


def test_every_requirement_has_a_test(req_seen):
    text = (Path(__file__).resolve().parents[1] / "docs/requirements_trace.md").read_text()
    ids = set(re.findall(r"\b(REQ-[A-Z0-9]+-\d+)\b", text))
    assert ids, "no requirement ids found"
    # REQ-DML-01..03 are verified by the R testthat suite
    python_ids = {i for i in ids if not i.startswith(("REQ-DML-01", "REQ-DML-02", "REQ-DML-03"))}
    missing = sorted(python_ids - set(req_seen))
    assert not missing, f"requirements without a test: {missing}"
