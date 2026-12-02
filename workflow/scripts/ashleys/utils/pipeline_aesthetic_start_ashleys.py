"""Start banner of the ashleys-qc pipeline.

Thin wrapper around the shared module workflow/scripts/utils/pipeline_aesthetic_start.py
(the banner and help code used to be duplicated here).
"""

import importlib.util
from pathlib import Path

_SHARED = Path(__file__).resolve().parents[2] / "utils" / "pipeline_aesthetic_start.py"
_spec = importlib.util.spec_from_file_location("_shared_pipeline_aesthetic_start", _SHARED)
_shared = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_shared)

argparse_help = _shared.argparse_help
render_banner = _shared.render_banner


def pipeline_aesthetic_start(config, **kwargs):
    kwargs.setdefault("name", "ashleys-qc-pipeline")
    return _shared.pipeline_aesthetic_start(config, **kwargs)
