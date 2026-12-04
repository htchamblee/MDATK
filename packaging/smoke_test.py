"""Smoke test of a stand-alone MDATK build (AppImage, bundle folder, Windows, or macOS).

    python packaging/smoke_test.py EXE [--work DIR] [--render] [--barnaba] [--gui SECONDS]
                                       [--rnado SECONDS] [--bundled-ffmpeg] [--version X.Y.Z]

EXE is the AppImage, ``dist/mdatk/mdatk`` (Linux bundle), ``dist\\mdatk\\mdatk.exe`` (Windows),
or ``dist/MDATK-*/mdatk`` (macOS).  Runs, in order:

* ``EXE --version``
* ``EXE demo DIR --no-solvent`` (a small synthetic system) and ``EXE analyze`` on it
* ``--render``: ``EXE render`` (video + charts + PDBs, headless) and checks the video;
  with ``--bundled-ffmpeg`` no other ffmpeg is reachable on PATH, so the bundled one must work
* ``--barnaba``: ``EXE build helix`` + ``EXE pdb annotate --engine barnaba`` (bundled barnaba)
  and ``EXE workflow generate amber-build --dry-run`` (embedded module sources)
* ``--gui N``: ``EXE gui PROJECT`` must still be running after N seconds without errors
  (run under ``xvfb-run -a`` on a headless Linux machine)
* ``--rnado N``: the same for RNAdo: ``EXE rnado PROJECT`` for the AppImage, otherwise the
  ``rnado-gui`` program next to EXE (``rnado-gui PROJECT``)

Uses the standard library only; exits with 1 when a check fails.
"""

from __future__ import annotations

import argparse
import glob
import os
import shutil
import subprocess
import sys
import tempfile
import time
from typing import Dict, List, Optional

FAILED: List[str] = []


def _env(no_ffmpeg: bool) -> Dict[str, str]:
    env = dict(os.environ)
    env.pop("PYTHONPATH", None)  # the build must not need the build machine's packages
    env.setdefault("APPIMAGE_EXTRACT_AND_RUN", "1")  # AppImage without FUSE (containers, CI)
    if no_ffmpeg:
        exe_name = "ffmpeg.exe" if os.name == "nt" else "ffmpeg"
        dirs = [d for d in env.get("PATH", "").split(os.pathsep) if d]
        keep = [d for d in dirs if not os.path.isfile(os.path.join(d, exe_name))]
        if os.name != "nt" and len(keep) < len(dirs):
            # The AppImage's AppRun and macOS launcher need a few utilities (sh, readlink, etc.)
            # that live next to the system ffmpeg; keep them in a temp dir.
            tools = tempfile.mkdtemp(prefix="mdatk-smoke-path-")
            for name in ("sh", "readlink", "dirname", "basename"):
                found = shutil.which(name)
                if found:
                    os.symlink(found, os.path.join(tools, name))
            keep.append(tools)
        env["PATH"] = os.pathsep.join(keep)
        # On macOS, also remove the system ffmpeg's parent directory from DYLD_LIBRARY_PATH
        if sys.platform == "darwin":
            dyld = env.get("DYLD_LIBRARY_PATH", "")
            if dyld:
                dirs_dyld = [d for d in dyld.split(os.pathsep) if d]
                keep_dyld = [d for d in dirs_dyld if not os.path.isfile(os.path.join(d, exe_name))]
                env["DYLD_LIBRARY_PATH"] = os.pathsep.join(keep_dyld)
    return env


def run(label: str, cmd: List[str], env: Dict[str, str], timeout: float = 900,
        expect: Optional[str] = None) -> Optional[str]:
    t0 = time.time()
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, errors="replace", env=env, timeout=timeout)
    except (OSError, subprocess.TimeoutExpired) as exc:
        FAILED.append(label)
        print(f"FAIL {label}: {exc}")
        return None
    out = proc.stdout + proc.stderr
    ok = proc.returncode == 0 and (expect is None or expect in out)
    print(f"{'ok  ' if ok else 'FAIL'} {label} ({time.time() - t0:.1f} s)")
    if not ok:
        FAILED.append(label)
        print("     " + " ".join(cmd))
        print("     " + out[-3000:].replace("\n", "\n     "))
    return out if ok else None


def gui(cmd: List[str], seconds: float, env: Dict[str, str], name: str = "gui") -> None:
    """``cmd`` (an interface with a project) must still be running after ``seconds``, without errors."""
    label = f"{name} runs for {seconds:g} s"
    with tempfile.TemporaryFile() as log:
        proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, env=env)
        try:
            proc.wait(seconds)
            exited = True
        except subprocess.TimeoutExpired:
            exited = False
            proc.terminate()
            try:
                proc.wait(10)
            except subprocess.TimeoutExpired:
                proc.kill()
        log.seek(0)
        out = log.read().decode("utf-8", errors="replace")
    bad = [line for line in out.splitlines()
           if "Traceback" in line or "CRITICAL" in line or line.startswith(("ERROR", "error:"))]
    if exited or bad:
        FAILED.append(label)
        print(f"FAIL {label}: " + ("exited early" if exited else "errors in the output"))
        print("     " + out[-3000:].replace("\n", "\n     "))
    else:
        print(f"ok   {label}" + (f" (output: {len(out.splitlines())} line(s))" if out.strip() else ""))
        if out.strip():
            print("     " + out[-1500:].replace("\n", "\n     "))


def rnado_command(exe: str) -> List[str]:
    """How a build starts RNAdo: ``AppImage rnado`` (AppRun), bundle's rnado-gui, or Windows rnado-gui.exe."""
    if exe.endswith(".AppImage"):
        return [exe, "rnado"]
    exe_dir = os.path.dirname(exe)
    # macOS bundle: the launcher scripts are in the same directory as EXE
    for name in ("rnado-gui", "rnado-gui.exe"):
        path = os.path.join(exe_dir, name)
        if os.path.isfile(path):
            return [path]
    # Windows: mdatk.exe is inside dist/mdatk/
    rnado = os.path.join(exe_dir, "rnado-gui.exe")
    if os.path.isfile(rnado):
        return [rnado]
    # Fallback: the mdatk executable itself
    return [exe]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("exe")
    ap.add_argument("--work", help="folder for the test files (default: a temporary folder)")
    ap.add_argument("--version", dest="want_version", help="expected version string")
    ap.add_argument("--render", action="store_true")
    ap.add_argument("--bundled-ffmpeg", action="store_true")
    ap.add_argument("--barnaba", action="store_true")
    ap.add_argument("--gui", type=float, default=0.0, metavar="SECONDS")
    ap.add_argument("--rnado", type=float, default=0.0, metavar="SECONDS")
    ap.add_argument("--frames", type=int, default=12)
    args = ap.parse_args(argv)

    exe = os.path.abspath(args.exe)
    work = os.path.abspath(args.work or tempfile.mkdtemp(prefix="mdatk-smoke-"))
    os.makedirs(work, exist_ok=True)
    env = _env(args.bundled_ffmpeg)
    print(f"smoke test of {exe} in {work}")

    run("--version", [exe, "--version"], env, 120, expect=args.want_version or "mdatk")
    demo = os.path.join(work, "demo")
    shutil.rmtree(demo, ignore_errors=True)
    run("demo", [exe, "demo", demo, "--n-frames", str(args.frames), "--no-solvent"], env)
    project = os.path.join(demo, "demo.mdatk.toml")
    if os.path.isfile(project):
        run("analyze", [exe, "analyze", "-p", project, "-q"], env)
        if args.render:
            run("render (headless)", [exe, "render", "-p", project, "-q"], env)
            videos = glob.glob(os.path.join(demo, "**", "*.mp4"), recursive=True)
            if videos and os.path.getsize(videos[0]) > 1000:
                print(f"ok   video {os.path.basename(videos[0])} ({os.path.getsize(videos[0]) / 1e3:.0f} kB)")
            else:
                FAILED.append("video")
                print("FAIL video: no .mp4 written")
    if args.barnaba:
        helix = os.path.join(work, "helix.pdb")
        run("build helix", [exe, "build", "helix", "--seq", "GGGCGAAAGCCC", "--partner", "GGGCUUUCGCCC",
                            "-o", helix], env)
        run("pdb annotate (barnaba)", [exe, "pdb", "annotate", "--engine", "barnaba", "-o",
                                       os.path.join(work, "helix_annotated.pdb"), helix], env,
            expect="barnaba")
        run("workflow generate (embedded sources)", [exe, "workflow", "generate", "amber-build", "--dry-run",
                                                     "--out-dir", os.path.join(work, "wf"),
                                                     "-i", f"structure={helix}"], env)
    if args.gui and os.path.isfile(project):
        gui([exe, "gui", project], args.gui, env)
    if args.rnado and os.path.isfile(project):
        gui([*rnado_command(exe), project], args.rnado, env, "rnado")

    print(f"\n{'FAILED: ' + ', '.join(FAILED) if FAILED else 'all checks passed'}")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
