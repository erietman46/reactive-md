import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pytest  # noqa: E402


@pytest.fixture(autouse=True)
def _local_cluster_profile(monkeypatch):
    """The tests must not depend on the cluster they run on (the Stage-1
    verification job runs them on DelftBlue/Snellius with PATCHY_CLUSTER
    set): pin the 'local' profile."""
    from patchy import workflow as wf
    monkeypatch.setattr(wf, "CLUSTER", wf.cluster_profile("local"))
