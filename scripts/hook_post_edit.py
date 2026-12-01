#!/usr/bin/env python3
"""Non-blocking Antigravity PostToolUse hook.

- After editing/writing C++ sources in src/ or tests/, runs `make -s test` and
  records a 1-line status in results/.hook_status.txt.
- After running hilbert_sim / make sim / run_pipeline.sh, refreshes results/digest.txt
  and auto-generated tables in docs/experimental_results.md.
Always writes `{}` to stdout and exits 0 so it never blocks research.
"""

from __future__ import annotations

import json
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
STATUS_FILE = ROOT / "results" / ".hook_status.txt"


def main() -> int:
    try:
        raw = sys.stdin.read().strip()
        payload = json.loads(raw) if raw else {}
    except Exception:
        print("{}")
        return 0

    tool_call = payload.get("toolCall", {}) or {}
    tool_name = tool_call.get("name", "")
    args = tool_call.get("args", {}) or {}
    had_error = bool(payload.get("error"))

    (ROOT / "results").mkdir(parents=True, exist_ok=True)

    if tool_name in ("edit_file", "write_file") and not had_error:
        path_str = str(args.get("Path", ""))
        rel = ""
        try:
            rel = str(pathlib.Path(path_str).resolve().relative_to(ROOT.resolve()))
        except Exception:
            rel = path_str

        if (rel.startswith("src/") or rel.startswith("tests/")) and rel.endswith((".hpp", ".cpp")):
            proc = subprocess.run(
                ["make", "-s", "test"],
                cwd=str(ROOT),
                capture_output=True,
                text=True,
                timeout=15,
            )
            if proc.returncode == 0:
                STATUS_FILE.write_text(f"PASS: make -s test after {rel}\n", encoding="utf-8")
            else:
                tail = (proc.stderr or proc.stdout).strip().splitlines()[-3:]
                STATUS_FILE.write_text(
                    f"FAIL: make -s test after {rel}: {' | '.join(tail)}\n",
                    encoding="utf-8",
                )

    elif tool_name == "run_command" and not had_error:
        cmd = str(args.get("CommandLine", ""))
        if ("make sim" in cmd or "hilbert_sim" in cmd) and "run_pipeline.sh" not in cmd:
            proc = subprocess.run(
                ["python3", "scripts/analyze_results.py", "--update-docs"],
                cwd=str(ROOT),
                capture_output=True,
                text=True,
                timeout=10,
            )
            if proc.returncode == 0:
                STATUS_FILE.write_text("SYNC: digest.txt & docs updated after sim\n", encoding="utf-8")
            else:
                STATUS_FILE.write_text(
                    f"WARN: analyze_results.py failed: {proc.stderr.strip()}\n",
                    encoding="utf-8",
                )

    print("{}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception:
        print("{}")
        raise SystemExit(0)
