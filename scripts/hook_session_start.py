#!/usr/bin/env python3
"""Antigravity SessionStart hook that injects the compact research digest
to avoid re-reading raw CSVs or re-running exploratory checks."""

from __future__ import annotations

import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
DIGEST = ROOT / "results" / "digest.txt"


def main() -> int:
    _ = sys.stdin.read()
    if DIGEST.exists():
        summary = DIGEST.read_text(encoding="utf-8").strip()
        msg = (
            "Token-saving workspace active: prefer `./scripts/run_pipeline.sh` "
            "(runs test+sim+audit and prints compact digest) and `results/digest.txt` "
            "instead of reading raw CSVs.\n" + summary
        )
    else:
        msg = (
            "Token-saving workspace active: run `./scripts/run_pipeline.sh` to execute "
            "tests, simulations, invariant audits, and generate `results/digest.txt`."
        )

    out = {
        "injectSteps": [
            {
                "systemMessage": {
                    "systemMessage": msg,
                }
            }
        ]
    }
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception:
        print('{"injectSteps":[]}')
        raise SystemExit(0)
