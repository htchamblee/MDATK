"""A program that is on PATH but cannot start because the loader does not find one of its shared libraries (pmemd.cuda
without the CUDA toolkit's libcufft.so.11) stops the step before its script runs, naming the program, the libraries
and where to point the loader; the step's own environment lines are used, so a Setup command that sets
LD_LIBRARY_PATH lets it pass.  Programs that are scripts, and programs whose libraries are found, raise nothing."""

import os
import shutil
import subprocess

import pytest

from mdatk.workflows import runner
from mdatk.workflows.runner import ScriptFailed

needs_ldd = pytest.mark.skipif(os.name == "nt" or shutil.which("bash") is None or shutil.which("ldd") is None,
                               reason="needs bash and ldd")
needs_cc = pytest.mark.skipif(shutil.which("cc") is None, reason="needs a C compiler")


@pytest.fixture
def engine(tmp_path):
    """bin/pmemd.cuda, a real executable linked to lib/libmdatkfake.so, which the loader does not find by itself."""
    lib, bin_ = tmp_path / "lib", tmp_path / "bin"
    lib.mkdir()
    bin_.mkdir()
    (tmp_path / "fake.c").write_text("int mdatk_fake(void) { return 0; }\n")
    (tmp_path / "main.c").write_text("int mdatk_fake(void);\nint main(void) { return mdatk_fake(); }\n")
    subprocess.run(["cc", "-shared", "-fPIC", "-o", str(lib / "libmdatkfake.so"), str(tmp_path / "fake.c")],
                   check=True)
    subprocess.run(["cc", "-o", str(bin_ / "pmemd.cuda"), str(tmp_path / "main.c"), "-L", str(lib), "-lmdatkfake"],
                   check=True)
    script = tmp_path / "run.sh"
    script.write_text("#!/bin/bash\npmemd.cuda -O -i md.in\necho ran > ran.txt\n")
    return dict(bin=str(bin_), lib=str(lib), script=str(script), dir=tmp_path)


@needs_ldd
@needs_cc
def test_a_missing_library_is_found_in_the_step_s_environment(engine):
    path_line = f'export PATH="{engine["bin"]}:$PATH"'
    environ = dict(os.environ)
    environ.pop("LD_LIBRARY_PATH", None)
    missing, _errors, libs = runner.program_check(engine["script"], ["pmemd.cuda"], [path_line], environ)
    assert missing == [] and libs == {"pmemd.cuda": ["libmdatkfake.so"]}
    fixed = [path_line, f'export LD_LIBRARY_PATH="{engine["lib"]}:${{LD_LIBRARY_PATH:-}}"']
    assert runner.program_check(engine["script"], ["pmemd.cuda"], fixed, environ)[2] == {}
    assert runner.missing_programs(engine["script"], ["pmemd.cuda"], [path_line], environ) == ([], [])


@needs_ldd
@needs_cc
def test_the_script_is_not_started_and_the_message_says_where_to_look(engine, monkeypatch):
    monkeypatch.delenv("LD_LIBRARY_PATH", raising=False)
    lines = []
    with pytest.raises(ScriptFailed) as err:
        runner.run_script(engine["script"], lines.append, programs=[("pmemd.cuda", r"pmemd\.cuda")],
                          setup=[f'export PATH="{engine["bin"]}:$PATH"'])
    text = str(err.value)
    assert "run.sh not started: pmemd.cuda cannot start: shared library not found: libmdatkfake.so" in text
    assert "export LD_LIBRARY_PATH=" in text and "CUDA" not in text
    assert err.value.libraries == {"pmemd.cuda": ["libmdatkfake.so"]}
    assert not (engine["dir"] / "ran.txt").exists()
    runner.run_script(engine["script"], lines.append, programs=[("pmemd.cuda", r"pmemd\.cuda")],
                      setup=[f'export PATH="{engine["bin"]}:$PATH"',
                             f'export LD_LIBRARY_PATH="{engine["lib"]}"'])
    assert "Programs found: pmemd.cuda" in lines and (engine["dir"] / "ran.txt").exists()


@needs_ldd
def test_scripts_and_programs_with_their_libraries_raise_nothing(tmp_path):
    bin_ = tmp_path / "bin"
    bin_.mkdir()
    (bin_ / "pmemd").write_text("#!/bin/bash\nexit 0\n")
    (bin_ / "pmemd").chmod(0o755)
    script = tmp_path / "run.sh"
    script.write_text("pmemd\nbash -c true\n")
    found = runner.program_check(str(script), ["pmemd", "bash"], [f'export PATH="{bin_}:$PATH"'], dict(os.environ))
    assert found == ([], [], {})


def test_the_cuda_libraries_get_the_toolkit_hint():
    text = runner.library_message({"pmemd.cuda": ["libcufft.so.11", "libcublas.so.12"]})
    assert text.startswith("pmemd.cuda cannot start: shared libraries not found: libcufft.so.11, libcublas.so.12")
    assert "CUDA toolkit's runtime libraries" in text and "libcufft.so.11 is cuFFT of CUDA 12" in text
