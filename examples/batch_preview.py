"""Run explicit case files locally. No DICOM creation, import, job watcher or network service."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("cases", type=Path, nargs="+")
    parser.add_argument("--kind", choices=["expected", "actual"], default="expected")
    parser.add_argument("--out", required=True, type=Path)
    a = parser.parse_args(argv)
    a.out.mkdir(exist_ok=False, parents=True)
    failed = False
    with (a.out / "status.jsonl").open("x", encoding="utf-8") as log:
        for i, case in enumerate(a.cases, 1):
            dest = a.out / f"case_{i:04d}"
            call = [
                sys.executable,
                "-m",
                "traj2rp",
                "--json",
                "preview",
                str(case),
                "--kind",
                a.kind,
                "--out",
                str(dest),
            ]
            result = subprocess.run(call, capture_output=True, text=True, check=False)
            try:
                row = json.loads(result.stdout)
            except json.JSONDecodeError:
                row = {
                    "ok": False,
                    "error": "Worker did not return JSON. Check the local environment.",
                }
            row["index"] = i
            row["exit_code"] = result.returncode
            ok = result.returncode == 0 and row.get("ok") and row.get("dicom_written") is False
            if not ok:
                failed = True
            log.write(json.dumps(row, allow_nan=False) + "\n")
            log.flush()
            print(f"{i:04d} {'review ready' if ok else 'failed'}")
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
