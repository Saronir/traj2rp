"""Local inventory of candidate VOSTL files. No beam assignment or file changes."""

import argparse
from pathlib import Path

from traj2rp.inputs import read_trajectory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="One local folder, without subfolders")
    args = parser.parse_args()
    if not args.folder.is_dir():
        parser.error("Choose an existing folder containing the beam logs")
    paths = sorted(p for p in args.folder.iterdir() if p.is_file() and p.suffix.lower() == ".bin")
    if not paths:
        parser.error("No .bin files in this folder")
    failed = False
    print("Snapshots   Expected MU     Actual MU    Local filename")
    for path in paths:
        try:
            _, data = read_trajectory(path)
            print(
                f"{data['snapshot_count']:9d}  {data['expected_mu_end']:12.6f}"
                f"  {data['actual_mu_end']:12.6f}    {path.name!r}"
            )
        except (OSError, ValueError, TypeError, KeyError, IndexError) as exc:
            failed = True
            print(f"Could not read {path.name!r} ({type(exc).__name__})")
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
