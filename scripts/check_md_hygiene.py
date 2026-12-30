#!/usr/bin/env python3
"""Markdown math/header/hygiene validator for PC-675 repo and GitHub issue body."""
from __future__ import annotations

import os
import re
import sys

FORBIDDEN_REGEXES = [
    (r"/pscratch/", "/pscratch/"),
    (r"/global/homes/", "/global/homes/"),
    (r"xhuang6", "xhuang6"),
    (r"answer_keys", "answer_keys"),
    (r"INC0268777", "INC0268777"),
    (r"ghp_", "ghp_"),
    (r"\bsk-[A-Za-z0-9_-]{16,}", "sk-<token>"),
]

REQUIRED_18_HEADERS = [
    "### Problem",
    "### Which open part does this address?",
    "### Earlier submissions this builds on",
    "### Result",
    "### Claim",
    "### Checker verdict",
    "### Materials",
    "### AI trajectory",
    "### Sources used",
    "### Tools used",
    "### AI models and settings",
    "### Harness",
    "### Approximate AI working time",
    "### Tokens or cost",
    "### Contributors",
    "### Notes",
    "### Confirmation",
    "### Credit consent",
]


def check_balanced_math(text: str, label: str) -> list[str]:
    errs = []
    # Strip fenced code blocks and inline code spans before counting $ / $$
    cleaned = re.sub(r"```.*?```", "", text, flags=re.S)
    cleaned = re.sub(r"`[^`\n]*`", "", cleaned)
    if "> ```math" in text:
        errs.append(f"{label}: contains forbidden '> ```math'")
    # Count $$ first
    dd = cleaned.count("$$")
    if dd % 2 != 0:
        errs.append(f"{label}: unbalanced $$ count={dd}")
    no_dd = cleaned.replace("$$", "")
    # Ignore escaped \$
    no_esc = re.sub(r"\\\$", "", no_dd)
    ds = no_esc.count("$")
    if ds % 2 != 0:
        errs.append(f"{label}: unbalanced $ count={ds}")
    return errs


def check_file(path: str, is_issue: bool = False) -> list[str]:
    errs = []
    text = open(path, encoding="utf-8").read()
    errs += check_balanced_math(text, os.path.basename(path))
    for pat, label in FORBIDDEN_REGEXES:
        if re.search(pat, text):
            errs.append(f"{os.path.basename(path)}: leak hit {label!r}")
    if is_issue:
        h3 = [ln.strip() for ln in text.splitlines() if ln.startswith("### ")]
        h4 = [ln.strip() for ln in text.splitlines() if ln.startswith("#### ")]
        if h4:
            errs.append(f"{os.path.basename(path)}: contains nested #### headers: {h4}")
        if h3 != REQUIRED_18_HEADERS:
            errs.append(f"{os.path.basename(path)}: header mismatch got {len(h3)}: {h3}")
    return errs


def main() -> int:
    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    errs = []
    for name in ("README.md", "proof.md", "log.md"):
        p = os.path.join(repo, name)
        if os.path.isfile(p):
            errs += check_file(p, is_issue=False)
    for arg in sys.argv[1:]:
        errs += check_file(arg, is_issue=True)
    if errs:
        for e in errs:
            print("HYGIENE FAIL:", e, file=sys.stderr)
        return 1
    print("HYGIENE PASS: balanced math, zero leaks, headers ok")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
