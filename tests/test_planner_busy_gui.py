"""A planner whose canvas is slow to draw still follows a run (run under xvfb-run -a).

The spinner of a running step turns every 50 ms.  With a plan whose canvas took longer than that to draw
(70 boxes in IBM Plex), the GTK loop never went idle, and the run's state changes - handed to the window as
idle callbacks - never arrived: the box of the first step kept spinning while the later steps ran.  Now the
spinner redraws only its own corner and the state changes come at the default priority."""

import os
import shutil
import time

import pytest

gi = pytest.importorskip("gi")
try:
    gi.require_version("Gtk", "3.0")
    from gi.repository import Gtk
except (ValueError, ImportError):  # pragma: no cover
    pytest.skip("GTK 3 introspection data not installed", allow_module_level=True)
if not os.environ.get("DISPLAY") and not os.environ.get("WAYLAND_DISPLAY"):
    pytest.skip("no display (run under xvfb-run)", allow_module_level=True)
if not Gtk.init_check([])[0]:  # pragma: no cover
    pytest.skip("cannot initialise GTK", allow_module_level=True)
if os.name == "nt" or shutil.which("bash") is None:  # pragma: no cover
    pytest.skip("needs bash", allow_module_level=True)

from mdatk.workflows import budget  # noqa: E402
from mdatk.workflows.plan import connect  # noqa: E402
from test_run_budget_gui import rnado_window, saved  # noqa: E402


def run_loop(seconds):
    """The GTK loop for ``seconds``, one event at a time (a loop that never rests cannot hold the test)."""
    end = time.time() + seconds
    while time.time() < end:
        Gtk.main_iteration_do(False)
        time.sleep(0.001)


@pytest.fixture
def windows():
    made = []
    yield made
    for w in made:
        w.destroy()
    run_loop(0.1)


def test_a_slow_canvas_still_follows_the_run(windows, tmp_path, monkeypatch):
    monkeypatch.setattr(budget, "_smi_listing", lambda: "")
    win = rnado_window(windows)
    pl = win.planner
    prev, steps = None, []
    for k in range(3):
        n = pl.add_step("user-script", 40 + 300 * k, 40)
        n.settings.update(script='echo done > "$MDATK_OUT_RESULT"\nsleep 0.4\n',
                          outputs=[{"name": "result", "kind": "text"}],
                          inputs=[{"name": "model", "kind": "any"}] if prev else [])
        if prev:
            connect(win.project.workflow, prev.id, "result", n.id, "model")
        prev = n
        steps.append(n)
    pl.changed()
    run_loop(0.3)
    saved(win, tmp_path, monkeypatch)
    canvas = pl.canvas
    draw = type(canvas)._on_draw  # the planner's own drawing, made slow for full drawings
    drawn = []

    def slow_draw(self, widget, cr):  # a canvas slower to draw than the spinner's tick
        drawn.append(cr.clip_extents())
        x0, y0, x1, y1 = cr.clip_extents()
        if (x1 - x0) * (y1 - y0) > 40 * 40:  # a full drawing; the spinner's corner is quick
            time.sleep(0.08)
        return draw(self, widget, cr)

    canvas.disconnect_by_func(canvas._on_draw)
    canvas.connect("draw", lambda widget, cr: slow_draw(canvas, widget, cr))
    pl.write(None, run=True)  # Run all…
    seen = []
    end = time.time() + 30
    while time.time() < end:
        run_loop(0.05)
        running = [k for k, n in enumerate(steps) if pl.run_state.get(n.id) == "running"]
        if running and (not seen or seen[-1] != running):
            seen.append(running)
        if all(pl.run_state.get(n.id) == "ok" for n in steps):
            break
    assert [pl.run_state.get(n.id) for n in steps] == ["ok", "ok", "ok"], (pl.run_state, seen)
    assert seen == [[0], [1], [2]], seen  # each step's spinner in turn
    assert any((x1 - x0) * (y1 - y0) <= 40 * 40 for x0, y0, x1, y1 in drawn)  # the spinner's own corner
