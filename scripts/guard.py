"""Runtime integrity guard for PC-2032 verification scripts."""

from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True


def enforce_runtime_guard() -> None:
    """Refuse optimized Python execution (-O / -OO / PYTHONOPTIMIZE)."""
    if not __debug__ or sys.flags.optimize != 0 or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        sys.stderr.write("ERROR: Optimized Python (-O/-OO/PYTHONOPTIMIZE) is forbidden.\n")
        raise SystemExit(2)


def assert_no_pyc(root_dir: str) -> int:
    """Count .pyc/.pyo files inside root_dir without touching outside dirs."""
    count = 0
    for dirpath, dirnames, filenames in os.walk(root_dir):
        if ".git" in dirnames:
            dirnames.remove(".git")
        for fn in filenames:
            if fn.endswith((".pyc", ".pyo")):
                count += 1
    return count
