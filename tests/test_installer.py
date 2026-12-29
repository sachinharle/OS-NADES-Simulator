"""install.sh, without downloading anything: it must not touch what it did not make. CI also runs a real installation."""
import os
import socket
import subprocess
import sys
from pathlib import Path

import pytest

from osnades import cli

SCRIPT = Path(__file__).resolve().parent.parent / "install.sh"
pytestmark = pytest.mark.skipif(sys.platform == "win32", reason="macOS and Linux only")


def run(home: Path, *args: str) -> subprocess.CompletedProcess:
    env = {"HOME": str(home), "PATH": os.environ["PATH"], "OSNADES_ALLOW_ROOT": "1"}
    return subprocess.run(["sh", str(SCRIPT), *args], capture_output=True, text=True, env=env, timeout=60,
                          stdin=subprocess.DEVNULL, start_new_session=True)  # new session: no terminal to ask in


def fake_installation(home: Path) -> Path:
    app = home / ".local/share/osnades"
    (app / "env/bin").mkdir(parents=True)
    (app / "env/bin/osnades").write_text("")
    (app / ".osnades-installer").write_text("")
    (home / ".local/bin").mkdir()
    (home / ".local/bin/osnades").symlink_to(app / "env/bin/osnades")
    (home / ".osnades/library").mkdir(parents=True)
    return app


def test_options(tmp_path):
    assert "--uninstall" in run(tmp_path, "--help").stdout
    p = run(tmp_path, "--bogus")
    assert p.returncode == 1 and "unknown option" in p.stderr
    assert list(tmp_path.iterdir()) == []


def test_another_programs_folder_is_refused(tmp_path):
    other = tmp_path / ".local/share/osnades"
    other.mkdir(parents=True)
    (other / "file").write_text("mine")
    for args in ((), ("--uninstall", "--yes")):
        assert run(tmp_path, *args).returncode == 1
    assert [f.name for f in other.iterdir()] == ["file"]


def test_uninstall_asks_and_keeps_the_library(tmp_path):
    app = fake_installation(tmp_path)
    p = run(tmp_path, "--uninstall")
    assert p.returncode == 1 and "--yes" in p.stdout and "nothing was removed" in p.stderr and app.exists()
    assert run(tmp_path, "--uninstall", "--yes").returncode == 0
    assert not app.exists() and not (tmp_path / ".local/bin/osnades").is_symlink()
    assert (tmp_path / ".osnades/library").is_dir()


def test_uninstall_keeps_foreign_files(tmp_path):
    app = fake_installation(tmp_path)
    (app / "note.txt").write_text("mine")
    command = tmp_path / ".local/bin/osnades"
    command.unlink()
    command.write_text("another program")
    assert run(tmp_path, "--uninstall", "--yes").returncode == 0
    assert [f.name for f in app.iterdir()] == ["note.txt"] and command.read_text() == "another program"


def test_app_command(monkeypatch):
    """The app is for this computer only, takes a free port, and does not wait for an e-mail address."""
    seen = {}
    monkeypatch.setattr(cli.subprocess, "call", lambda cmd, env: seen.update(cmd=cmd, env=env) or 0)
    with socket.socket() as busy:
        busy.bind(("127.0.0.1", 0))
        busy.listen()
        port = busy.getsockname()[1]
        assert cli.free_port(port) != port
        assert cli.main(["app"]) == 0
    assert seen["cmd"][seen["cmd"].index("--server.address") + 1] == "localhost"
    assert seen["env"]["STREAMLIT_SERVER_SHOW_EMAIL_PROMPT"] == "false"
    cli.main(["app", "--port", "9000"])
    assert seen["cmd"][-1] == "9000"
