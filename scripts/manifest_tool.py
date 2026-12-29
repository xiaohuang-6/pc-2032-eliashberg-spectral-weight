#!/usr/bin/env python3
"""Build or verify SHA-256 manifest.json for PC-2032."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import enforce_runtime_guard

enforce_runtime_guard()

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "manifest.json"
EXCLUDE_DIRS = {".git", "build", "slurm_logs", "__pycache__"}
EXCLUDE_FILES = {"manifest.json", "slurm_run1.sh", "slurm_gate.sh"}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files() -> dict[str, dict]:
    entries = {}
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT)
        if any(part in EXCLUDE_DIRS for part in rel.parts):
            continue
        if rel.name in EXCLUDE_FILES or rel.suffix in (".pyc", ".pyo"):
            continue
        entries[rel.as_posix()] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
    return entries


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "verify"
    files = collect_files()
    if mode == "build":
        doc = {"problem": "PC-2032", "file_count": len(files), "files": files}
        MANIFEST.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n")
        print(f"Built {MANIFEST} with {len(files)} files")
        return
    if mode == "verify":
        assert MANIFEST.exists(), f"Missing {MANIFEST}"
        doc = json.loads(MANIFEST.read_text())
        expected = doc["files"]
        assert set(expected.keys()) == set(files.keys()), (
            f"File set mismatch: missing={sorted(set(expected) - set(files))}, "
            f"extra={sorted(set(files) - set(expected))}"
        )
        bad = []
        for k, meta in expected.items():
            if files[k]["sha256"] != meta["sha256"]:
                bad.append(k)
        assert not bad, f"SHA-256 mismatch for: {bad}"
        print(f"MANIFEST VERIFIED: {len(files)} files")
        return
    raise SystemExit(f"Unknown mode: {mode}")


if __name__ == "__main__":
    main()
