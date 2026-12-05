"""Show the start banner, the help or the e-mail of the pipeline in the terminal, without running Snakemake.

    uv run --with pyyaml python workflow/scripts/utils/preview_messages.py banner [key=value ...]
    uv run --with pyyaml python workflow/scripts/utils/preview_messages.py help
    uv run --with pyyaml python workflow/scripts/utils/preview_messages.py email-success|email-error [key=value ...]
    uv run --with pyyaml python workflow/scripts/utils/preview_messages.py email-html [success|error]   (writes and opens a file)

Configuration comes from config/config.yaml; key=value overrides it (e.g. reference=mm39 ashleys_pipeline=True).
The samples are examples, nothing is read from or written to a run folder.
"""

import datetime
import importlib.util
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml

UTILS = Path(__file__).resolve().parent
REPO = UTILS.parents[2]
sys.path.insert(0, str(UTILS))

SAMPLES = {
    "AliceHelaSupertBIBR10DMNI": {"selected": 52, "total": 96},
    "AliceHelaSupertMNI": {"selected": 47, "total": 96},
}
ERROR_LOG = (
    "Error in rule ashleys_bwa_strandseq_to_reference_alignment:\n    message: boom\n    jobid: 5\n"
    "    log: /data/run/AliceHelaSupertMNI/log/ashleys_bwa/AliceHelaSupertMNI_17.log (check log file(s) for error details)\n"
)


def load(name):
    spec = importlib.util.spec_from_file_location(name, UTILS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def parse_config(pairs):
    config = yaml.safe_load(open(REPO / "config" / "config.yaml"))
    config["data_location"] = "/g/korbel2/StrandSeq/2026-04-13-AAJ2CLFM5"
    config["ashleys_pipeline"] = True  # the example run starts from FASTQ; override with ashleys_pipeline=False
    for pair in pairs:
        key, _, value = pair.partition("=")
        config[key] = yaml.safe_load(value)
    return config


def main(argv):
    what = argv[0] if argv else "banner"
    config = parse_config([a for a in argv[1:] if "=" in a])
    container = "docker://ghcr.io/friendsofstrandseq/mosaicatcher-pipeline:{}-v{}".format(config["reference"], config["version"])
    if what == "banner":
        banner = load("pipeline_aesthetic_start")
        banner.pipeline_aesthetic_start(config, samples={s: i["total"] for s, i in SAMPLES.items()}, container=container, stream=sys.stdout)
    elif what == "help":
        banner = load("pipeline_aesthetic_start")
        banner.argparse_help(config, stream=sys.stdout)
    elif what in ("email-success", "email-error"):
        mail = load("make_log_useful")
        status = "SUCCESS" if what.endswith("success") else "ERROR"
        subject = mail.build_subject(status, config["version"], config["data_location"], len(SAMPLES), config["reference"])
        body = mail.build_body(status, config, samples_info=SAMPLES, container=container, defaults=yaml.safe_load(open(REPO / "config" / "config.yaml")),
                               log_text=ERROR_LOG if status == "ERROR" else "", start=datetime.datetime(2026, 4, 13, 10, 15), end=datetime.datetime(2026, 4, 13, 15, 27), host="login1")
        print("Subject: " + subject + "\n\n" + body)
    elif what == "email-html":
        mail_html = load("email_html")
        status = "ERROR" if "error" in argv[1:] else "SUCCESS"
        html = mail_html.build_html(status, config, SAMPLES, container=container, log_text=ERROR_LOG if status == "ERROR" else "",
                                    start=datetime.datetime(2026, 4, 13, 10, 15), end=datetime.datetime(2026, 4, 13, 15, 27), host="login1")
        path = os.path.join(tempfile.gettempdir(), "mosaicatcher_email_{}.html".format(status.lower()))
        open(path, "w").write(html)
        print(path)
        if sys.platform == "darwin":
            subprocess.run(["open", path])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
