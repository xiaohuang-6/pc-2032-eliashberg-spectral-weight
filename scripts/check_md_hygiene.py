#!/usr/bin/env python3
"""Markdown math delimiter, header, leak, and PYC hygiene checker for PC-2032."""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import assert_no_pyc, enforce_runtime_guard

enforce_runtime_guard()

ROOT = Path(__file__).resolve().parent.parent
LEAK_PATTERNS = [
    r"/global/homes/",
    r"/pscratch/",
    r"answer_keys",
    r"xhuang6",
    r"_priv_pdfs",
    r"sk-[A-Za-z0-9]{16,}",
    r"ghp_[A-Za-z0-9]{20,}",
    r"Bearer\s+[A-Za-z0-9\-_\.]{20,}",
]


def check_math_balanced(text: str, name: str) -> None:
    # Strip fenced code blocks before counting $/$$
    stripped = re.sub(r"```.*?```", "", text, flags=re.S)
    stripped = re.sub(r"`[^`\n]+`", "", stripped)
    # Check no blockquote math fences (> ```math)
    assert "> ```math" not in text, f"{name}: forbidden '> ```math' found"
    # Check $$ balance
    dd = len(re.findall(r"(?<!\\)\$\$", stripped))
    assert dd % 2 == 0, f"{name}: unbalanced $$ count={dd}"
    no_dd = re.sub(r"(?<!\\)\$\$", "", stripped)
    sd = len(re.findall(r"(?<!\\)\$", no_dd))
    assert sd % 2 == 0, f"{name}: unbalanced single $ count={sd}"


def check_no_leaks(text: str, name: str) -> int:
    hits = 0
    for pat in LEAK_PATTERNS:
        found = re.findall(pat, text)
        if found:
            sys.stderr.write(f"LEAK HIT in {name}: pattern={pat} count={len(found)}\n")
            hits += len(found)
    return hits


def main() -> None:
    md_files = [ROOT / "README.md", ROOT / "proof.md", ROOT / "log.md"]
    if len(sys.argv) > 1:
        md_files.extend(Path(p) for p in sys.argv[1:])
    leak_hits = 0
    for p in md_files:
        if not p.exists():
            continue
        t = p.read_text(encoding="utf-8")
        check_math_balanced(t, p.name)
        leak_hits += check_no_leaks(t, p.name)
        # Check no nested ### or #### inside fenced blocks or double-headers
        if p.name == "README.md" or p.name == "proof.md" or p.name.endswith("_issue.md"):
            lines = t.splitlines()
            in_fence = False
            for idx, line in enumerate(lines, 1):
                if line.startswith("```"):
                    in_fence = not in_fence
                if in_fence and re.match(r"^#{3,4}\s", line):
                    raise AssertionError(f"{p.name}:{idx}: nested header inside fence: {line}")
    # Scan all tracked text files in repo for secret/path leaks
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT)
        if any(part in {".git", "build", "slurm_logs", "__pycache__"} for part in rel.parts):
            continue
        if rel.suffix in (".png", ".pdf", ".jpg", ".o"):
            continue
        if rel.name in ("check_md_hygiene.py", "slurm_run1.sh", "slurm_gate.sh"):
            continue
        try:
            t = p.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        leak_hits += check_no_leaks(t, rel.as_posix())
    pyc_count = assert_no_pyc(str(ROOT))
    print(f"HYGIENE: PYC_COUNT={pyc_count} LEAK_HITS={leak_hits}")
    assert pyc_count == 0, f"Found {pyc_count} .pyc/.pyo files"
    assert leak_hits == 0, f"Found {leak_hits} leak hits"


if __name__ == "__main__":
    main()
