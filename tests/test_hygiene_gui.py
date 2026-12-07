"""GTK test of the PDB hygiene step in RNAdo's window (run under xvfb-run -a): put between an existing PDB and the
step that reads it, Auto prepares the PDB for that step; a second consumer with other needs is an error that
names both; the hygiene step's wizard follows a setting changed in the consumer's wizard."""

import os
import sys
import time

import pytest

gi = pytest.importorskip("gi")
try:
    gi.require_version("Gtk", "3.0")
    gi.require_version("Gdk", "3.0")
    from gi.repository import Gtk
except (ValueError, ImportError):  # pragma: no cover
    pytest.skip("GTK 3 introspection data not installed", allow_module_level=True)
if not os.environ.get("DISPLAY") and not os.environ.get("WAYLAND_DISPLAY"):
    pytest.skip("no display (run under xvfb-run)", allow_module_level=True)
if not Gtk.init_check([])[0]:  # pragma: no cover
    pytest.skip("cannot initialise GTK", allow_module_level=True)

from mdatk.config import Project  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
from test_hygiene import messy_l  # noqa: E402


def pump(seconds=0.3):
    end = time.time() + seconds
    while time.time() < end:
        while Gtk.events_pending():
            Gtk.main_iteration_do(False)
        time.sleep(0.005)


@pytest.fixture
def main(tmp_path):
    from mdatk.gui.rnado import RNAdoWindow

    app = Gtk.Application(application_id=None)
    app.register(None)
    p = Project()
    p.output.out_dir = str(tmp_path / "out")
    p.workflow.project_name = "apt1"
    win = RNAdoWindow(app, p, None)
    win.messages = []
    win.info = lambda t, d="": win.messages.append(("info", t, d))
    win.error = lambda t, d="": win.messages.append(("error", t, d))
    win.resize(1000, 700)
    win.show_all()
    pump(0.5)
    yield win
    win.destroy()


def issues(pl, node, level=None):
    return [i.message for i in pl.plan.steps[node.id].issues if level is None or i.level == level]


def wizard_issues(wz):
    return [row.issue.message for row in wz.issue_list.get_children()]


def test_the_hygiene_step_between_a_file_and_its_consumers(main, tmp_path):
    pdb = tmp_path / "messy.pdb"
    pdb.write_text(messy_l())
    pl = main.planner
    src = pl.add_step("input-file", 40, 40)
    src.settings.update(kind="pdb", path=str(pdb))
    hyg = pl.add_step("pdb-hygiene", 330, 40)
    amber = pl.add_step("amber-build", 620, 40)
    pl.changed()
    pump(0.2)
    assert pl.canvas._connect(src.id, "file", hyg.id, ["structure"]) is not None
    assert pl.canvas._connect(hyg.id, "structure", amber.id, ["structure"]) is not None
    pump(0.3)
    auto = [m for m in issues(pl, hyg, "info") if m.startswith("Auto: prepared for")]
    assert auto and pl.plan.steps[amber.id].label in auto[0] and "Amber · system build (tleap)" in auto[0]
    assert issues(pl, hyg, "error") == []
    assert any(m.startswith("messy.pdb: the script will convert: 4 modified residue(s)") for m in issues(pl, hyg))
    # its wizard shows what it will do; the Amber build's wizard changes a setting the profile follows
    pl.open_wizard(hyg)
    pl.open_wizard(amber)
    wz_h, wz_a = pl.wizards[hyg.id], pl.wizards[amber.id]
    pump(1.0)
    prepared = [m for m in wizard_issues(wz_h) if m.startswith("prepared for Amber")]
    assert prepared and "5'/3' terminal names yes" in prepared[0]
    form = wz_a.forms["lrna"]
    form.rows["lrna"][4](True)
    pump(0.6)
    form.rows["lrna_terminals"][4](False)
    pump(1.5)
    assert amber.settings["lrna_terminals"] is False
    prepared = [m for m in wizard_issues(wz_h) if m.startswith("prepared for Amber")]
    assert prepared and "5'/3' terminal names no" in prepared[0]
    # a second consumer with other residue names: an error naming both
    phenix = pl.add_step("phenix-rsr", 620, 380)
    pl.changed()
    assert pl.canvas._connect(hyg.id, "structure", phenix.id, ["model"]) is not None
    pump(0.6)
    conflict = [m for m in issues(pl, hyg, "error") if "give each its own PDB hygiene step" in m]
    assert conflict and pl.plan.steps[amber.id].label in conflict[0] and pl.plan.steps[phenix.id].label in conflict[0]
    pump(0.6)
    assert any("give each its own PDB hygiene step" in m for m in wizard_issues(wz_h))
    # the Amber build goes: Auto prepares for Phenix
    pl.delete_edge(next(e for e in main.project.workflow.edges if e.target == amber.id))
    pump(0.6)
    auto = [m for m in issues(pl, hyg, "info") if m.startswith("Auto: prepared for")]
    assert auto and "CCD names" in auto[0] and issues(pl, hyg, "error") == []
