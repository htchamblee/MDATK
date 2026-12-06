"""Planner step 'add-hydrogens': a PDB with every hydrogen, for the steps that need them (the AMOEBA source of
'OpenMM · MD stages' above all: AMOEBA needs every hydrogen, and the models of FARFAR2, SimRNA, Phenix or a
crystal structure have none or some).

OpenMM's ``Modeller.addHydrogens`` places the missing hydrogens with the templates of amber14 (OpenMM cannot add
them with AMOEBA) at the step's pH; the nucleotides are read under OpenMM's standard names (L under D) and written
back under their own residue and atom names, chain ids and numbers.  OpenMM gives an L sugar's C5' hydrogens the D
names, so the helper names H5' / H5'' (and the C2' hydrogens of DNA, H2' / H2'') by their side for the residue's
hand, as MDATK's structure builder does.  The script runs the OpenMM step's helper (``hydrogens IN OUT``), so the
machine that runs it needs Python with OpenMM.
"""

from __future__ import annotations

import os
from typing import Dict, List

from .. import PROJECT_ABBREV, __version__
from .base import PortValue, Tool, env_section, require_file, script_header
from .budget import Resources
from .registry import register
from .schema import GeneratedFile, Issue, Option, Port, Section
from .scripts import embed
from .scripts import openmm_md as _helper

FINISHED_PATTERN = _helper.FINISHED


@register
class AddHydrogensTool(Tool):
    name = "add-hydrogens"
    label = "OpenMM · add hydrogens"
    category = "OpenMM"
    tag = "hydrogens"
    description = ("Adds the missing hydrogens of a PDB with OpenMM (amber14's templates, at a pH), keeping its "
                   "residue and atom names; the C5' hydrogens of L sugars are named for their hand. For the AMOEBA "
                   "source of 'OpenMM · MD stages', which needs every hydrogen.")
    inputs = [Port("structure", "Structure (PDB)", ("pdb",),
                   tooltip="A model without hydrogens, or with some (FARFAR2, SimRNA, Phenix, a crystal structure).")]
    outputs = [Port("structure", "Structure with hydrogens (PDB)", ("pdb",))]
    sections = [
        Section("hydrogens", "Hydrogens", [
            Option("ph", "pH", "float", 7.0, "The pH OpenMM chooses protonation states for (amino acids: His, Asp, "
                   "Glu, Lys, Cys; the nucleotides are neutral A, C, G, U at any pH here: the N3-protonated C+ is "
                   "not among OpenMM's residues).", minimum=0.0, maximum=14.0, step=0.1, digits=1),
            Option("replace", "Rebuild every hydrogen", "bool", False,
                   "Remove the hydrogens the file has and place all of them anew (for a file whose hydrogens have "
                   "names OpenMM does not know, or bad positions). Off: the file's hydrogens are kept and only the "
                   "missing ones are added."),
            Option("python", "Python", "text", "python3", "The Python that has OpenMM (after the Environment's "
                   "module load / conda activate).", placeholder="python3"),
        ], tooltip="How the hydrogens are added."),
        env_section("module load GCC/13.2.0 OpenMPI/4.1.6 OpenMM/8.3.1-CUDA-12.2.0   (Grace)   or   conda activate "
                    "openmm"),
    ]

    def output_values(self, s, ctx):
        data = dict(ctx.data("structure"))
        data["hydrogens"] = True
        return {"structure": PortValue([ctx.own("hydrogens", "pdb")], "pdb", data)}

    def describe(self, s):
        return f"pH {s.get('ph', 7.0):g}" + (", every hydrogen rebuilt" if s.get("replace") else "")

    def resources(self, s):
        return ["openmm"]

    def programs(self, s):
        python = (s.get("python") or "python3").strip().split()[0]
        return [(python, r'(^|[\s;(&|])"?\$PYTHON"?\s')]

    def run_resources(self, s):
        return Resources(1)

    def finish_marks(self, s, ctx):
        return [(ctx.own("hydrogens", "out"), FINISHED_PATTERN)]

    def check(self, s, ctx):
        out: List[Issue] = []
        if not s["python"].strip():
            out.append(Issue("error", "give the Python that has OpenMM", ("python",)))
        data = ctx.data("structure")
        if data.get("protonated_c"):
            out.append(Issue("error", f"the structure has {data['protonated_c']} N3-protonated cytidine(s) "
                                      f"{_helper.PROTONATED_C}: OpenMM has no hydrogens for it (the structure "
                                      "builder writes them with 'Hydrogens')", ("input:structure",)))
        if data.get("build") and data.get("hydrogens") and not s["replace"]:
            out.append(Issue("info", "the structure builder already writes every hydrogen with these settings: this "
                                     "step adds none", ("input:structure",)))
        path = ctx.existing("structure")
        if path:
            try:
                atoms = _helper.read_pdb_atoms(path)
            except (OSError, _helper.RunError) as exc:
                return out + [Issue("error", f"cannot read the structure: {exc}", ("input:structure",))]
            if not atoms:
                return out + [Issue("error", f"{os.path.basename(path)} has no atoms", ("input:structure",))]
            residues = _helper.structure_residues(atoms)
            ch = [_helper.residue_label(r) for r in residues if r["name"].upper() == _helper.PROTONATED_C]
            if ch and not data.get("protonated_c"):
                out.append(Issue("error", f"{os.path.basename(path)}: {len(ch)} N3-protonated cytidine(s) "
                                          f"{_helper.PROTONATED_C} ({_helper._listing(ch)}): OpenMM has no hydrogens "
                                          "for it", ("input:structure",)))
            bare = [r for r in residues if not r["hydrogens"] and len(r["atoms"]) > 1]
            out.append(Issue("info", f"{os.path.basename(path)}: {len(residues)} residues, {len(bare)} without "
                                     "hydrogens", ("input:structure",)))
        return out

    def generate(self, s, ctx):
        n = ctx.name
        helper = n("openmm", "py")
        target, log = n("hydrogens", "pdb"), n("hydrogens", "out")
        settings: Dict[str, object] = {"version": f"{PROJECT_ABBREV} {__version__}", "source": "hydrogens",
                                       "hydrogens": {"ph": float(s["ph"]), "replace": bool(s["replace"]),
                                                     "log": log}}
        python = s["python"].strip() or "python3"
        sh = script_header("OpenMM · add hydrogens", ctx, s, n(self.tag, "sh"),
                           [f"OpenMM adds the missing hydrogens (amber14's templates, pH {s['ph']:g})."])
        sh += [f'PYTHON="{python}"', f"HELPER={helper}",
               "export OPENMM_CPU_THREADS=1  # OpenMM relaxes the new hydrogens on one CPU thread", "",
               '"$PYTHON" -c "import openmm" || { echo "ERROR: $PYTHON cannot import openmm: load its module or '
               "activate its conda environment (the step's Environment)\" >&2; exit 1; }", "",
               f'"$PYTHON" $HELPER hydrogens "{ctx.inp("structure")}" {target}',
               require_file(target, "the hydrogen step"), ""]
        return [GeneratedFile(n(self.tag, "sh"), "\n".join(sh), "run", f"adds the hydrogens, writes {target}"),
                GeneratedFile(helper, embed(
                    _helper, {"SETTINGS": settings}, "main(sys.argv[1:], SETTINGS)",
                    f"OpenMM helper of MDATK (here: add hydrogens) - written by {PROJECT_ABBREV} {__version__}.\n\n"
                    "Usage: python3 THIS_SCRIPT hydrogens IN.pdb OUT.pdb"),
                    "helper", "adds the hydrogens with OpenMM (needs Python with OpenMM)")]
