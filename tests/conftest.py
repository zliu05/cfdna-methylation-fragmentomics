"""Collects which requirement each test verifies so that coverage of requirements can itself be tested."""
import pytest

REQ_SEEN: dict[str, list[str]] = {}


def pytest_collection_modifyitems(items):
    for it in items:
        for m in it.iter_markers("req"):
            REQ_SEEN.setdefault(m.args[0], []).append(it.nodeid)


@pytest.fixture(scope="session")
def req_seen():
    return REQ_SEEN


@pytest.fixture(scope="session")
def real_bam():
    from pathlib import Path

    p = Path(__file__).resolve().parents[1] / "data/public/cfdna/hg19.chr1.6Mb.bam"
    if not p.exists():
        pytest.skip("run `python scripts/fetch_public_data.py` first")
    return str(p)
