"""The heartbeat monitor runs from cron with the system python3 (3.6 on the cluster)."""

import os
import subprocess

import heartbeat_monitor as hm


def test_stale_heartbeat_sends_alert_on_python36(tmp_path, monkeypatch):
    # A stand-in for the `mail` command that records what it receives.
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    mail = bin_dir / "mail"
    mail.write_text(
        '#!/bin/sh\nprintf "%s\\n" "$@" > "$MAIL_OUT.args"\ncat > "$MAIL_OUT.body"\n'
    )
    mail.chmod(0o755)
    monkeypatch.setenv("PATH", "{}{}{}".format(bin_dir, os.pathsep, os.environ["PATH"]))
    monkeypatch.setenv("MAIL_OUT", str(tmp_path / "sent"))

    # Python 3.6 does not know these Popen arguments.
    class Popen36(subprocess.Popen):
        def __init__(self, *args, **kwargs):
            for name in ("text", "capture_output"):
                if name in kwargs:
                    raise TypeError(
                        "__init__() got an unexpected keyword argument %r" % name
                    )
            super().__init__(*args, **kwargs)

    monkeypatch.setattr(subprocess, "Popen", Popen36)

    state = tmp_path / "state"
    state.mkdir()
    rc = hm.main(["--state-dir", str(state), "--recipient", "someone@example.org"])

    assert rc == 0
    assert "someone@example.org" in (tmp_path / "sent.args").read_text()
    assert "has not written a heartbeat" in (tmp_path / "sent.body").read_text()
    assert (state / "last_alert_date").exists()
    assert " SENT " in (state / "heartbeat_monitor.log").read_text()
