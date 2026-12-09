"""Facility mode, no writes: redraw every session's cross-sections and rebuild psf.csv and the viewer
in memory, and list the library files a real run would change.

After a code change that should not change any result, this must list nothing, or only the viewer's
build.yaml (its `inputs_seen` follows the newest file under data/psf).

    uv run python scripts/facility_dry_check.py
"""
from psfdistill import config, pipeline
from psfdistill.session import sessions

if not config.FACILITY:
    raise SystemExit("facility mode only: psfdistill.toml with a [facility] table")

changed = []


def compare(path, data):
    differs = not (path.exists() and path.read_bytes() == data)
    if differs:
        changed.append(path)
    return differs


pipeline.write_if_changed = compare
for s in sessions():
    if any(s.folder.glob("psf_*.json")):
        pipeline.draw_cross_sections(s)
pipeline.table()
print("would change:", *(f"\n  {p}" for p in changed) if changed else " nothing")
