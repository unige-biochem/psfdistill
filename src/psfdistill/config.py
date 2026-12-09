"""Where things are.

Without a config file, psfdistill runs standalone: `psfdistill run <folder>` on any folder holding
`raw/` and a `session.yaml`, the results written beside them.

`psfdistill.toml` at the repository's root (or the file `PSFDISTILL_CONFIG` names), kept out of git,
can set the Fiji heap and, with a `[facility]` table, switch on the facility mode: sessions live in a
SharePoint library synced by OneDrive, new ones arrive through an inbox, and every run rebuilds
`psf.csv` and the viewer. See `psfdistill.example.toml`.
"""

from __future__ import annotations

import os
import tomllib
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

CONFIG_FILE = Path(os.environ.get("PSFDISTILL_CONFIG") or REPO / "psfdistill.toml")
_cfg = tomllib.loads(CONFIG_FILE.read_text(encoding="utf-8")) if CONFIG_FILE.exists() else {}
_facility = _cfg.get("facility") or {}

# --- the facility mode -------------------------------------------------------------------------
FACILITY = bool(_facility)

# The SharePoint library, synced by OneDrive: every write is an upload, so write only on change.
LIBRARY = Path(_facility["library"]) if FACILITY else None
PSF_ROOT = LIBRARY / "data" / "psf" if FACILITY else None
# The viewer is a build, beside its build.yaml; pages link it as build:viewers/psf (docs/library.md
# in sharepoint-biochem-ipa).
VIEWER_BUILD = LIBRARY / "builds" / "viewers" / "psf" if FACILITY else None
# The same library on the web (SP_IMAGE_URL_BASE in the site repo's .env): the viewer's links
# must be absolute
LIBRARY_URL = _facility.get("library_url")
# Every scope's identity block (objectives, paths, lines), written by the site's publish into the
# library: repositories meet only there (docs/library.md in sharepoint-biochem-ipa).
REGISTRY = LIBRARY / "site" / "registry.json" if FACILITY else None
# New bead acquisitions are dropped here, one folder per session, named as in the library.
# Emptied once imported: the library's raw/ is the record.
INBOX = Path(_facility["inbox"]) if FACILITY and _facility.get("inbox") else None

# Intermediate files (the exported stack, bead tables, Fiji outputs) of the facility's sessions.
# Disposable. A standalone session keeps its own in <folder>/work/.
WORK = REPO / "work"

# --- Fiji, assembled by jgo with pinned versions -----------------------------------------------
FIJI_LAUNCHER = REPO / "fiji" / "launcher" / "run_fiji.py"
FIJI_VERSION = "2.18.0"
FIJI_DEPS = ["ch.epfl.biop:bigdataviewer-biop-tools:0.24.2"]
FIJI_HEAP = os.environ.get("PSFDISTILL_FIJI_HEAP") or (_cfg.get("fiji") or {}).get("heap") or "12G"
