"""psfdistill: inbox -> session raw/ -> PSFs, fits, pictures -> psf.csv.

    uv run psfdistill               import the inbox, process every session not done yet, rebuild psf.csv
    uv run psfdistill run NAME...   (re)process the named sessions; a trial: run _extra/NAME
    uv run psfdistill table         rebuild psf.csv only
    uv run psfdistill figures [NAME...]  redraw cross-sections.png from the saved PSFs
    uv run psfdistill status        list the sessions and what they have
"""

from __future__ import annotations

import argparse

from . import config, pipeline
from .session import Session, sessions


def pending(s: Session) -> bool:
    stamp = s.work / "done"
    if not any(s.folder.glob("psf_*.json")) or not stamp.exists():
        return True
    return s.input_mtime() > stamp.stat().st_mtime


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(prog="psfdistill", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", nargs="?", default="all", choices=["all", "run", "table", "status", "import", "figures"])
    ap.add_argument("names", nargs="*", help="session folder names (for run)")
    ap.add_argument("--force", action="store_true", help="re-export the acquisition even if cached")
    a = ap.parse_args(argv)

    if a.command == "status":
        for s in sessions():
            files = sorted(f.name for f in s.folder.iterdir() if f.is_file())
            print(f"{s.name}\n   {'PENDING' if pending(s) else 'done'}; {', '.join(files) or 'raw only'}"
                  + (f"\n   ! {'; '.join(s.check())}" if s.check() else ""))
        return
    if a.command == "import":
        pipeline.import_inbox()
        return
    if a.command == "figures":
        for s in ([Session(config.PSF_ROOT / n) for n in a.names] or sessions()):
            if any(s.folder.glob("psf_*.json")):
                pipeline.draw_cross_sections(s)
        return
    if a.command == "run":
        for n in a.names:
            pipeline.run(Session(config.PSF_ROOT / n), force=a.force)
    elif a.command == "all":
        pipeline.import_inbox()
        failed = []
        for s in sessions():
            if pending(s):
                try:
                    pipeline.run(s, force=a.force)
                except Exception as e:
                    failed.append(s.name)
                    pipeline.log(f"{s.name}: FAILED: {e}")
        if failed:
            pipeline.log("failed: " + ", ".join(failed))
    pipeline.table()


if __name__ == "__main__":
    main()
