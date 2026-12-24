"""A failed ORCA run must report its reason first: the app shows only the start of the message."""
from osnades.orca import failure_message


def test_mpi_failure_is_named(tmp_path):
    (tmp_path / "opt.out").write_text("banner\n" * 400 + "Calling Command: mpirun -np 4  orca_util_mpi opt\n  .... aborting the run\n")
    (tmp_path / "opt.err").write_text("sh: 1: mpirun: not found\n")
    start = failure_message(tmp_path / "opt.out")[:300]
    assert "mpirun: not found" in start and "cores to 1" in start


def test_docker_and_other_failures(tmp_path):
    out = tmp_path / "opt.out"
    assert "no output was written" in failure_message(out)
    out.write_text("banner\nUNRECOGNIZED KEYWORD: FOO\n-----\n")
    assert "UNRECOGNIZED KEYWORD: FOO" in failure_message(out)[:300]
    (tmp_path / "opt.err").write_text("Cannot connect to the Docker daemon at unix:///x\n")
    assert "Docker is not running" in failure_message(out)[:300]
