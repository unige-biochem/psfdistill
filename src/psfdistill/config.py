"""Where things are. The pipeline runs on the facility PC only, so paths are hard-coded."""

from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

# The SharePoint library, synced by OneDrive: every write is an upload, so write only on change.
LIBRARY = Path(r"E:\Université de Genève\biochem-ipa - Documents")
PSF_ROOT = LIBRARY / "data" / "psf"
# The viewer is a build, beside its build.yaml; pages link it as build:viewers/psf (docs/library.md
# in sharepoint-biochem-ipa).
VIEWER_BUILD = LIBRARY / "builds" / "viewers" / "psf"
# The same library on the web (SP_IMAGE_URL_BASE in the site repo's .env): the viewer's links must be absolute
LIBRARY_URL = "https://unigech.sharepoint.com/teams/ipa/Documents%20partages"

# Every scope's identity block (objectives, paths, lines), written by the site's publish into the
# library: repositories meet only there (docs/library.md in sharepoint-biochem-ipa).
REGISTRY = LIBRARY / "site" / "registry.json"

# New bead acquisitions are dropped here, one folder per session, named as in the library.
# Emptied once imported: the library's raw/ is the record.
INBOX = Path(r"I:\common\sharepoint-biochem-psf-distill")

# Intermediate files (the exported stack, bead tables, Fiji outputs). Disposable.
WORK = REPO / "work"

# Fiji, assembled by jgo with pinned versions.
FIJI_LAUNCHER = REPO / "fiji" / "launcher" / "run_fiji.py"
FIJI_VERSION = "2.18.0"
FIJI_DEPS = ["ch.epfl.biop:bigdataviewer-biop-tools:0.24.2"]
FIJI_HEAP = "12G"
