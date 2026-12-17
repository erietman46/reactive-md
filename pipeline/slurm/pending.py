#!/usr/bin/env python3
"""State of a task list, for the follow-up jobs:
    pending.py TASKS.tsv
prints the counts and exits 0 when every task completed, 10 when some can
be continued (pending, incomplete, stale or still marked running), 11 when
the only unfinished tasks are failed ones (inspect them; never rerun
automatically)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from patchy import workflow as wf  # noqa: E402


def main(path):
    tasks, counts, bad = wf.summarize(path)
    print(f"{os.path.basename(path)}: {len(tasks)} tasks: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))
    for s, t in bad[:10]:
        print(f"  {s:10s} {t['dir']}")
    unfinished = {k: v for k, v in counts.items() if k != "completed"}
    if not unfinished:
        return 0
    if set(unfinished) == {"failed"}:
        return 11
    return 10


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
