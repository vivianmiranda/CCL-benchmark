"""Distribute the untimed CCL accuracy screen over disjoint point groups.

Select in the same fixed order as project_timing, verifying all twelve
points and the build identity. Use one independent process per part.
Only project_timing.measure in a fresh, isolated process supplies the clock.
"""
import argparse
import json
from pathlib import Path

from . import project_timing as timing
from . import run, settings


def bounds(part, count):
    if count < 1 or count > timing.COUNT or not 0 <= part < count:
        raise ValueError("Choose 1 to 12 nonempty groups and a zero-based part")
    return part * timing.COUNT // count, (part + 1) * timing.COUNT // count


def assemble(common, candidate, parts):
    """Check each part, then keep the same first failure as a serial run."""
    rows = []
    for index, part in enumerate(parts):
        start, stop = bounds(index, len(parts))
        if (part["common"] != common or part["setting"] != candidate
                or part["part"] != index or part["parts"] != len(parts)):
            raise ValueError("Mismatched input set, calibration, part or software")
        records = part["rows"]
        if not records or len(records) > stop - start:
            raise ValueError("Invalid number of rows")
        for row, expected in zip(records, common["references"][start:stop]):
            if "seconds" in row or any(row.get(k) != v for k, v in expected.items()):
                raise ValueError("Wrong reference, order or measured record")
        if not all(timing.row_passed(row) for row in records[:-1]):
            raise ValueError("A part continued after failure")
        if len(records) < stop - start and timing.row_passed(records[-1]):
            raise ValueError("A passing part is incomplete")
        if not rows or timing.row_passed(rows[-1]):
            rows.extend(records)
    if not rows or (timing.row_passed(rows[-1]) and not timing.passed_series(rows)):
        raise ValueError("Incomplete selection")
    return dict(setting=candidate, rows=rows, passed=timing.passed_series(rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["part", "join"])
    parser.add_argument("--directory", type=Path, required=True)
    parser.add_argument("--parts", type=int, required=True)
    parser.add_argument("--part", type=int)
    parser.add_argument("--candidate", choices=list(settings.BY_NAME), required=True)
    parser.add_argument("points", type=Path, nargs="+")
    args = parser.parse_intermixed_args()
    if (args.part is None) != (args.action == "join"):
        parser.error("--part applies to part only")
    bounds(0, args.parts)
    items, references, factor = timing.load_bank(args.points)
    data, layout = items[0]
    common = timing.common_receipt(data, layout, references, timing.ccl_identity())
    folder = args.directory
    folder.mkdir(parents=True, exist_ok=True)

    def path(name, index):
        return folder / f"{name}-part-{index}.json"

    if args.action == "part":
        candidate = settings.candidate(args.candidate)
        start, stop = bounds(args.part, args.parts)
        if path(candidate.name, args.part).exists():
            parser.error("Use a new directory for a fresh selection")
        rows = timing.run_series(items[start:stop], references[start:stop], factor,
                                 candidate, measure=False)
        run._atomic_json(path(candidate.name, args.part), dict(part=args.part, parts=args.parts,
                         common=common, setting=candidate.name, rows=rows))
        return 0

    attempts = []
    for setting in settings.CANDIDATES:
        # Reassemble earlier attempts from their checked, immutable records too.
        parts = [json.loads(path(setting.name, i).read_bytes()) for i in range(args.parts)]
        attempt = assemble(common, setting.name, parts)
        attempts.append(attempt)
        if setting.name == args.candidate:
            break
        if attempt["passed"]:
            parser.error("An earlier setting already passed")
    result = dict(common, stage="select", complete=True, attempts=attempts,
                  passed=attempt["passed"], parts=args.parts)
    if attempt["passed"]:
        result["setting"] = setting.name
        timing.selected_candidate(result, common)
    destination = folder / f"{setting.name}-selection.json"
    if destination.exists():
        parser.error("Preserve the previous selection")
    run._atomic_json(destination, result)
    return 0 if attempt["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
