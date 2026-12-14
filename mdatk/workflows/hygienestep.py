"""Planner step 'pdb-hygiene': any PDB (a crystal, cryo-EM or NMR entry, a FARFAR2, SimRNA, Phenix or Coot model)
written in the form the step it feeds needs.

The step reads which steps its output feeds (:meth:`mdatk.workflows.base.StepContext.consumers`) and prepares the
PDB for them: 'Prepare for' Auto takes the profile of the connected step (several consumers: the operations
they all accept; consumers whose needs conflict are an error that names them), or a profile is chosen
explicitly.  A profile sets every operation of :mod:`mdatk.hygiene` (first model, alternate locations, waters,
ions, ligands, modified nucleotides, missing heavy atoms, hydrogens, residue names, 5'-phosphates, chain breaks,
records, LINK, CRYST1) to what its program needs, each requirement taken from the code that reads the PDB
(:data:`PROFILES`, the reasons quoted in the planner); every operation can be set by hand, and a setting a
connected step cannot take is an error.  The script runs MDATK's PDB tools and hygiene module, copied into the
step folder (standard library only), and, when the target needs every hydrogen, OpenMM's ``Modeller`` through
the OpenMM step's helper (the hydrogen step's command); it writes the PDB and a report of every change.  When
the input exists the planner runs the same preparation on it and says what the script will do.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .. import PROJECT_ABBREV, __version__, hygiene, pdbtools
from .base import Consumer, PortValue, Tool, env_section, require_file, script_header, shell_quote
from .modelcheck import _body
from .registry import register
from .schema import GeneratedFile, Issue, Option, Port, Section
from .scripts import embed
from .scripts import openmm_md as _openmm

# the operations a profile sets, with their values (the options add "profile": as the target needs)
OPS: Dict[str, Tuple[str, ...]] = {
    "altloc": ("occupancy", "first", "keep"),
    "waters": ("remove", "keep"),
    "ions": ("keep", "remove"),
    "ligands": ("remove", "keep"),
    "modified": ("convert", "keep"),
    "protonated_c": ("keep", "convert"),
    "missing": ("rebuild", "report"),
    "hydrogens": ("strip", "keep", "add", "rebuild"),
    "scheme": ("amber", "ccd", "rosetta", "pdb", "standard", "keep"),
    "terminals": ("yes", "no"),
    "strip_5p": ("yes", "no"),
    "breaks": ("yes", "no"),
    "records": ("keep", "rosetta", "pdb", "atom"),
    "links": ("keep", "polymer"),
    "cryst1": ("keep", "remove"),
}
OP_LABELS = {"altloc": "alternate locations", "waters": "waters", "ions": "ions", "ligands": "ligands",
             "modified": "modified residues", "protonated_c": "protonated cytidines (CH)",
             "missing": "missing heavy atoms", "hydrogens": "hydrogens", "scheme": "residue names",
             "terminals": "5'/3' terminal names", "strip_5p": "5'-phosphates removed", "breaks": "TER at chain breaks",
             "records": "ATOM / HETATM records", "links": "LINK records", "cryst1": "CRYST1"}
VALUE_LABELS = {"occupancy": "highest occupancy", "first": "first label", "keep": "keep", "remove": "remove",
                "convert": "convert", "rebuild": "rebuild", "report": "report", "strip": "strip", "add": "add missing",
                "amber": "amber", "ccd": "ccd", "rosetta": "rosetta", "pdb": "pdb", "standard": "standard",
                "yes": "yes", "no": "no", "atom": "all ATOM", "polymer": "drop those to waters / ions"}
# the elements of the single-atom ions with templates: amoeba2018.xml (OpenMM 8.6.1), and amber14 + tip3p that
# OpenMM adds hydrogens with (tested with the hydrogen step's command; Fe matches two templates there)
AMOEBA_IONS = ("LI", "NA", "K", "RB", "CS", "BE", "MG", "CA", "SR", "BA", "ZN", "F", "CL", "BR", "I")
OPENMM_IONS = ("LI", "NA", "K", "RB", "CS", "MG", "CA", "SR", "BA", "MN", "CO", "NI", "CU", "ZN", "CD", "F", "CL",
               "BR", "I")


@dataclass
class Profile:
    """The operations a target needs: op -> (preferred value, acceptable values), the reason for each (quoted
    from the code that reads the PDB) and the flags of :mod:`mdatk.hygiene` (complete, refuse_l, refuse_links,
    refuse_ch, ions_allowed)."""

    key: str
    label: str
    ops: Dict[str, Tuple[str, Tuple[str, ...]]]
    why: Dict[str, str] = field(default_factory=dict)
    flags: Dict[str, Any] = field(default_factory=dict)

    def preferred(self, op: str) -> str:
        return self.ops[op][0]

    def acceptable(self, op: str) -> Tuple[str, ...]:
        return self.ops[op][1]


def _ops(**given) -> Dict[str, Tuple[str, Tuple[str, ...]]]:
    """Every operation: a given one as (preferred, acceptable) - a value alone accepts every value - the others
    the generic preference with every value acceptable."""
    out = {}
    for op, values in OPS.items():
        g = given.get(op, CLEAN_PREFERRED[op])
        out[op] = (g, values) if isinstance(g, str) else (g[0], tuple(g))
    return out


CLEAN_PREFERRED = {"altloc": "occupancy", "waters": "remove", "ions": "keep", "ligands": "remove",
                   "modified": "keep", "protonated_c": "keep", "missing": "report", "hydrogens": "keep",
                   "scheme": "keep", "terminals": "yes", "strip_5p": "no", "breaks": "no", "records": "keep",
                   "links": "keep", "cryst1": "keep"}

_AMOEBA_WHY = {
    "altloc": "both conformers would reach OpenMM as atoms of one residue",
    "ligands": "amoeba2018.xml has templates for nucleotides, amino acids, water and single ions only "
               "(openmmstep: AMOEBA_RESIDUES)",
    "modified": "no amoeba2018 template matches them (openmm_md.template_problems)",
    "protonated_c": "amoeba2018 has no template for C+ (openmm_md.structure_problems refuses CH): kept, a CH is "
                    "refused, and listed; 'neutral C' converts it (a change of protonation state, by choice only)",
    "missing": "OpenMM matches every residue to a template by its atoms: a missing atom matches none",
    "hydrogens": "AMOEBA needs every hydrogen (openmmstep._structure_file: residues without hydrogens are an "
                 "error); the hydrogens are placed by OpenMM",
    "scheme": "the setup reads nucleotides under MDATK's scheme names only (openmm_md.nucleotide_name); the "
              "standard scheme would hide L residues' hand",
    "strip_5p": "amoeba2018's 5' ends are 5'-OH (openmmstep._structure_file: a 5'-phosphate is an error)",
    "breaks": "OpenMM bonds consecutive nucleotides of a chain by name; a TER starts a new chain",
    "links": "the AMOEBA source refuses LINK records (openmm_md.structure_problems): those to waters and ions go",
}

PROFILES: Dict[str, Profile] = {
    "clean": Profile("clean", "a clean PDB (generic)", _ops()),
    "amber": Profile(
        "amber", "Amber · system build (tleap)",
        _ops(altloc=("occupancy", "first"), waters=("remove", "keep"), ligands=("remove", "keep"),
             modified=("convert",), missing=("rebuild", "report"), hydrogens=("strip",), scheme=("amber",),
             strip_5p=("yes",), breaks=("yes", "no")),
        {"altloc": "the build's PDB preparation keeps every ATOM line (scripts/prep_pdb.prepare): both conformers "
                   "would reach tleap",
         "ligands": "tleap needs a unit for every residue: list your library's residues under 'Keep residues'",
         "modified": "AmberTools' libraries (and MDATK's L-RNA / L-DNA ones) have no unit for them",
         "missing": "tleap adds missing atoms from its unit itself (for L residues from the L library), by "
                    "internal coordinates; placed here they keep the model's geometry",
         "hydrogens": "tleap rebuilds the hydrogens from its units and fails on names they do not have",
         "scheme": "tleap reads the units of the Amber names (pdbtools amber: L-RNA LA / LA5 ..., L-DNA LDA ...); "
                   "the build renames L residues the same way (AmberBuildTool._lrna_args)",
         "strip_5p": "Amber's 5'-terminal units (G5, LG5 ...) have no phosphate (amber 'Remove 5′-terminal "
                     "phosphates')",
         "breaks": "tleap bonds consecutive residues of a TER segment by name, whatever the distance (the build's "
                   "O3′–P link check)"}),
    "amoeba": Profile(
        "amoeba", "OpenMM · MD stages (AMOEBA)",
        _ops(altloc=("occupancy", "first"), waters=("remove", "keep"), ligands=("remove",), modified=("convert",),
             protonated_c=("keep", "convert"), missing=("rebuild",), hydrogens=("rebuild", "add"),
             scheme=("rosetta", "amber", "ccd", "pdb"), strip_5p=("yes",), breaks=("yes",),
             links=("polymer",)),
        _AMOEBA_WHY, {"complete": True, "refuse_links": True, "refuse_ch": True, "ions_allowed": AMOEBA_IONS}),
    "openmm": Profile(
        "openmm", "OpenMM · add hydrogens",
        _ops(altloc=("occupancy", "first"), waters=("remove", "keep"), ligands=("remove",), modified=("convert",),
             protonated_c=("keep", "convert"), missing=("rebuild",), hydrogens=("keep", "strip"),
             scheme=("rosetta", "amber", "ccd", "pdb"), strip_5p=("yes",), breaks=("yes",)),
        dict(_AMOEBA_WHY, hydrogens="OpenMM adds the missing hydrogens; it keeps those of the file",
             ligands="OpenMM places hydrogens with amber14's templates (nucleotides, amino acids, water, ions)",
             protonated_c="OpenMM has no hydrogens or template for CH (openmm_md.hydrogens_command)",
             strip_5p="amber14's RNA templates have 5'-OH ends: a 5'-phosphate matches none (tested with "
                      "OpenMM 8.6.1)"),
        {"complete": True, "refuse_ch": True, "ions_allowed": OPENMM_IONS}),
    "refinement": Profile(
        "refinement", "Phenix / Coot refinement, restraint dictionaries (CCD names)",
        _ops(altloc=("keep", "occupancy", "first"), waters="keep", ions="keep", ligands="keep", modified="keep",
             missing="report", hydrogens=("keep", "strip"), scheme=("ccd",), records="pdb"),
        {"scheme": "Phenix and Coot know the CCD's names: L-RNA 0A ... with the 5'/3' variants 0A5 / 0A3 of the "
                   "restraint dictionaries, DNA DA ... / 0DA (refine.model_issues, dictstep: variants in CCD naming)",
         "modified": "modified nucleotides are CCD components that Phenix and Coot have restraints for"}),
    "rosetta": Profile(
        "rosetta", "Rosetta · FARFAR2 (fixed helices, -s)",
        _ops(altloc=("occupancy", "first"), waters=("remove",), ions=("remove",), ligands=("remove",),
             modified=("convert",), protonated_c=("convert",), missing="report", hydrogens=("strip", "keep"),
             scheme=("rosetta",), records=("rosetta", "atom")),
        {"scheme": "pdbtools rosetta: L-RNA 0A ..., no terminal variants",
         "records": "Rosetta ignores HETATM residues (pdbtools record policy rosetta)",
         "waters": "rna_denovo reads the RNA of its FASTA from the PDB; other residues are not in it",
         "hydrogens": "Rosetta places its own hydrogens"}),
    "standard": Profile(
        "standard", "SimRNA / RNAMake (D-RNA, standard names)",
        _ops(altloc=("occupancy", "first"), waters=("remove",), ions=("remove",), ligands=("remove",),
             modified=("convert",), protonated_c=("convert",), missing=("rebuild", "report"),
             hydrogens=("strip",), scheme=("standard",), records=("atom",), links="polymer"),
        {"scheme": "plain A C G U, every record ATOM: programs that read standard RNA only",
         "waters": "SimRNA and RNAMake read the RNA chains only",
         "hydrogens": "both read heavy atoms (SimRNA its coarse-grained beads)"},
        {"refuse_l": True}),
    "analysis": Profile(
        "analysis", "MDATK's model readers (model check, scores, ensembles, frames)",
        _ops(altloc=("occupancy", "first"), waters="remove", ligands="keep"),
        {"altloc": "MDATK's readers take the first copy of an atom and would see the other conformer's atoms as "
                   "atoms of the model (clashes)"}),
}
PROFILE_CHOICES = [("auto", "Auto: for the step it feeds"), ("amber", "Amber · system build (tleap)"),
                   ("amoeba", "OpenMM AMOEBA (every hydrogen)"), ("openmm", "OpenMM · add hydrogens"),
                   ("refinement", "Phenix / Coot (CCD names)"), ("rosetta", "Rosetta · FARFAR2"),
                   ("standard", "SimRNA / RNAMake (D-RNA)"), ("analysis", "MDATK analyses"),
                   ("clean", "Clean PDB (generic)")]
# consumers whose input takes the PDB as it is (no profile): (tool, input port)
NEUTRAL = {("namd-mdff", "model"): "NAMD's map-frame model is matched to the topology by heavy-atom names only",
           ("pdb-hygiene", "structure"): "", ("user-script", ""): "", ("structure-builder", "pdb"): ""}
ANALYSIS_STEPS = {("model-check", "models"), ("map-model-score", "model"), ("ensemble-compare", "arm_a"),
                  ("ensemble-compare", "arm_b"), ("register-census", "models"), ("frame-check", "reference"),
                  ("frame-check", "models"), ("body-hybrids", "old"), ("body-hybrids", "new"),
                  ("decoy-interface", "models"), ("decoy-interface", "references")}


def consumer_profile(c: Consumer) -> Tuple[Optional[Profile], List[Issue]]:
    """The profile a consumer needs (None: it takes the PDB as it is), adapted to its settings, and what to say."""
    s = c.settings
    notes: List[Issue] = []
    if c.tool == "amber-build":
        p = PROFILES["amber"]
        ops = dict(p.ops)
        prep = bool(s.get("prep", True))
        ops["hydrogens"] = ("strip", ("strip", "keep") if prep else ("strip",))
        if prep and not s.get("strip_5p", True):  # the build keeps 5'-phosphates: a capped end, say
            ops["strip_5p"] = ("no", ("no", "yes"))
        elif prep:
            ops["strip_5p"] = ("yes", ("yes", "no"))
        ops["terminals"] = ("yes" if s.get("lrna_terminals", True) else "no", ("yes", "no"))
        own_libs = bool((s.get("extra_libs") or "").strip())
        if own_libs:
            ops["modified"] = ("convert", ("convert", "keep"))
        if prep and s.get("strip_water", True):
            ops["waters"] = ("remove", ("remove", "keep"))
        return Profile(p.key, p.label, ops, p.why, dict(p.flags)), notes
    if c.tool == "openmm-md" and c.input == "structure":
        if s.get("source") == "amoeba" and not s.get("solvate", True):
            notes.append(Issue("warning", f"{c.label} runs without 'Solvate and add ions': it needs an AMOEBA system "
                                          "PDB with its box, which this step does not make", ("target",)))
        return PROFILES["amoeba"], notes
    if c.tool == "add-hydrogens":
        if s.get("replace"):
            p = PROFILES["openmm"]
            ops = dict(p.ops, hydrogens=("strip", ("strip", "keep")))
            return Profile(p.key, p.label, ops, p.why, dict(p.flags)), notes
        return PROFILES["openmm"], notes
    if c.tool in ("phenix-rsr", "coot-rsr", "restraint-dicts"):
        return PROFILES["refinement"], notes
    if c.tool == "farfar2":
        notes.append(Issue("info", f"{c.label}: rna_denovo matches the fixed helices to its FASTA by chain and residue "
                                   "number: the numbers are kept (Renumber: per chain from 1 if the FASTA numbers "
                                   "each chain from 1)", ("renumber",)))
        return PROFILES["rosetta"], notes
    if c.tool in ("simrna", "rnamake"):
        return PROFILES["standard"], notes
    if c.tool in ("mdatk", "vmd") or (c.tool == "namd-mdff" and c.input == "coordinates"):
        notes.append(Issue("warning", f"{c.label} reads this PDB as its {c.input}: it must have the atoms of the "
                                      "topology / trajectory in their order, which the hygiene changes", ("target",)))
        return PROFILES["analysis"], notes
    if (c.tool, c.input) in ANALYSIS_STEPS:
        return PROFILES["analysis"], notes
    key = (c.tool, c.input) if (c.tool, c.input) in NEUTRAL else (c.tool, "")
    if key in NEUTRAL and NEUTRAL[key]:
        notes.append(Issue("info", f"{c.label}: {NEUTRAL[key]}; it takes the PDB as prepared", ("target",)))
    return None, notes


@dataclass
class Decision:
    """The operations decided for a step: the profile used (label), the values, what each value must be one of
    (op -> (acceptable values, who needs it, why)), the flags and the issues found deciding them."""

    label: str
    ops: Dict[str, str]
    needs: Dict[str, List[Tuple[Tuple[str, ...], str, str]]]
    flags: Dict[str, Any]
    issues: List[Issue]


def merge(profiles: Sequence[Tuple[str, Profile]]) -> Tuple[Dict[str, str], Dict[str, Any], List[Issue],
                                                              Dict[str, List[Tuple[Tuple[str, ...], str, str]]]]:
    """The operations several consumers all accept: (values, flags, conflicts, needs).  A value is the first
    consumer's preference among the values every consumer accepts; an operation no value of which they all accept
    is a conflict that names them."""
    values: Dict[str, str] = {}
    needs: Dict[str, List[Tuple[Tuple[str, ...], str, str]]] = {}
    issues: List[Issue] = []
    for op, all_values in OPS.items():
        acc = list(all_values)
        for who, p in profiles:
            acc = [v for v in acc if v in p.acceptable(op)]
            if len(p.acceptable(op)) < len(all_values):
                needs.setdefault(op, []).append((p.acceptable(op), who, p.why.get(op, "")))
        if not acc:
            wants = "; ".join(f"{who} needs {' or '.join(VALUE_LABELS[v] for v in p.acceptable(op))}"
                              for who, p in profiles if len(p.acceptable(op)) < len(all_values))
            issues.append(Issue("error", f"the connected steps need different {OP_LABELS[op]} ({wants}): give each "
                                         "its own PDB hygiene step", ("target", op)))
            values[op] = profiles[0][1].preferred(op)
            continue
        values[op] = next((p.preferred(op) for _who, p in profiles if p.preferred(op) in acc), acc[0])
    flags: Dict[str, Any] = {}
    for _who, p in profiles:
        for key in ("complete", "refuse_l", "refuse_links", "refuse_ch"):
            flags[key] = flags.get(key, False) or bool(p.flags.get(key))
        if p.flags.get("ions_allowed"):
            have = flags.get("ions_allowed")
            mine = tuple(p.flags["ions_allowed"])
            flags["ions_allowed"] = mine if have is None else tuple(e for e in have if e in mine)
    return values, flags, issues, needs


def mirrored_hands(data: Dict[str, Any]) -> Dict[str, Any]:
    """What is known of the hands of a structure (the port data: chirality D / L / mixed, l_rna, l_dna) after the
    mirror image: D and L swap; mixed stays mixed, with both hands of each sugar present."""
    out: Dict[str, Any] = {}
    hand = data.get("chirality")
    if hand in ("D", "L"):
        out["chirality"] = "L" if hand == "D" else "D"
    for sugar in ("rna", "dna"):
        if "l_" + sugar in data or sugar in data:
            if hand == "mixed":
                out["l_" + sugar] = bool(data.get("l_" + sugar) or data.get(sugar))
            elif hand in ("D", "L"):
                out["l_" + sugar] = bool(data.get(sugar)) and hand == "D"
            else:
                out["l_" + sugar] = not data.get("l_" + sugar) and bool(data.get(sugar))
    return out


# --- options ------------------------------------------------------------------------------------------------

def _choice(key, label, tip, values, extra=()):
    choices = [("profile", "as the target needs")] + [(v, VALUE_LABELS[v]) for v in values] + list(extra)
    return Option(key, label, "choice", "profile", tip, choices=choices)


SECTIONS = [
    Section("target", "Target", [
        Option("target", "Prepare for", "choice", "auto",
               "Which program the PDB is prepared for. Auto: the step its output is connected to (several: the "
               "operations they all accept; steps with conflicting needs are an error that names them, use one "
               "hygiene step per target); nothing connected: a clean PDB (first model, one conformer, no waters "
               "or ligands, names, numbers, hydrogens and modified residues kept). A profile sets every operation "
               "below that is left at 'as the target needs'; the planner lists what it sets and why, quoting the "
               "code of the program's step. Amber: tleap's names and units (hydrogens stripped, 5'-phosphates "
               "removed, modified nucleotides converted, TER at chain breaks). OpenMM AMOEBA: every hydrogen "
               "(added by OpenMM), 5'-OH ends, complete residues, no LINK records, no ligands. Phenix / Coot: CCD "
               "names (L-RNA 0A … with 0A5 / 0A3 ends), everything else kept. Rosetta: Rosetta's names, every "
               "polymer residue as ATOM, no solvent. SimRNA / RNAMake: standard names of D-RNA only (L residues "
               "are refused unless 'Mirror image' is chosen). MDATK analyses: one conformer, names kept.",
               choices=PROFILE_CHOICES),
        Option("on_refusal", "When something cannot be repaired", "radio", "stop",
               "What the script does with what the target cannot take and the step cannot repair (a modified "
               "nucleotide it does not know, atoms it cannot place where the target needs complete residues, L "
               "nucleotides for a program of D-RNA, LINK records for AMOEBA): stop (write the report, no PDB: "
               "the steps after it do not start) or write the PDB anyway (the report lists them).",
               choices=[("stop", "stop with an error"), ("keep", "write it anyway")]),
    ], tooltip="The program the PDB is prepared for."),
    Section("content", "Models, chains and residues", [
        Option("model", "Model", "int", 1, "The model kept from a file with several (NMR ensembles, MODEL "
               "records); every other model is dropped.", minimum=1, maximum=100000),
        _choice("altloc", "Alternate locations", "Atoms modelled in two or more conformers (altloc labels A, B …). "
                "Highest occupancy: per residue the conformer with the highest summed occupancy (atoms without "
                "a label always stay; of a residue modelled twice under two names the more occupied one). First "
                "label: conformer A. Keep: every conformer (refinement programs refine them; MD and MDATK's "
                "readers would see two atoms). Occupancies and B-factors are not changed.",
                OPS["altloc"]),
        Option("chains", "Chains", "text", "", "Chain ids to keep, e.g. 'A B' (empty: every chain); waters, ions "
               "and ligands of other chains go with them.", placeholder="A B"),
        _choice("waters", "Waters", "Crystal / cryo-EM waters (HOH, WAT, …). The MD set-ups solvate the "
                "structure themselves.", OPS["waters"]),
        _choice("ions", "Ions", "Residues of a single metal or halide atom (MG, NA, K, CL …). A target with ion "
                "parameters of its own (AMOEBA, OpenMM's amber14) keeps only the ions it has parameters for and "
                "the report names the others.", OPS["ions"]),
        _choice("ligands", "Ligands", "Every other residue that is neither polymer, a modified nucleotide of a "
                "chain nor a phosphate of the chain (a D/L chimera's PO2 bridge stays): small molecules, "
                "buffer, free nucleotides (GTP …). Rosetta's virtual residues (VRT, XXX) are always removed.",
                OPS["ligands"]),
        Option("mirror", "Mirror image", "choice", "no",
               "Write the enantiomer of the whole structure: an L aptamer from a D structure (or back), a D-protein "
               "target for a mirror-image selection. Every nucleotide and amino acid is renamed for its new hand "
               "(nucleotides in the input's own name scheme unless 'Residue names' sets one; amino acids as the "
               "CCD's D components DAL …); atom names stay, waters and ions have no hand, other residues keep "
               "their names and are listed (a chiral ligand becomes another compound). Invert: x, y, z -> -x, -y, "
               "-z, which keeps a unit cell or periodic box (CRYST1 gets the space group's enantiomorph). x -> -x: "
               "the structure builder's convention for L helices; the same enantiomer, turned 180° (a crystal's "
               "space group becomes P 1).",
               choices=[("no", "no"), ("invert", "invert through the origin"), ("x", "reflect x -> -x")]),
        Option("keep_residues", "Keep residues", "text", "", "Residue names that always stay, whatever the "
               "settings above, e.g. a ligand your own force-field files describe: 'SAM, GTP'.",
               placeholder="SAM, GTP"),
        _choice("modified", "Modified nucleotides", "Modified nucleotides of a chain (PSU, 5MC, 5MU, 1MA, 2MG, "
                "M2G, 7MG, OMC, OMG, OMU, H2U, 4SU, m6A, i6A, t6A, wybutosine …, DNA 5CM, 8OG, 6MA …; MSE of "
                "proteins). Convert: to their parent component in the wwPDB Chemical Component Dictionary, the "
                "atoms the parent does not have deleted (methyls, side chains, halogens), nothing invented; "
                "pseudouridine's ring is relabelled onto uridine's (its C5 bonded to C1' becomes N1); "
                "4-thiouridine's S4 becomes O4 on the C-S bond; an L residue gets the L parent (0U …). Their "
                "hydrogens are removed. A modification MDATK does not convert (C-glycosides other than PSU, "
                "arabinose sugars, unknown codes) is refused and listed. Keep: listed only.", OPS["modified"]),
        _choice("protonated_c", "Protonated cytidines (CH)", "The CCD's N3-protonated cytidine CH (C+, which "
                "MDATK's builder writes for G·C+ Hoogsteen pairs with hydrogens). Convert: plain C, its N3 "
                "hydrogen HN3 removed (a change of protonation state, reported). The Amber and AMOEBA force "
                "fields have no C+: for the OpenMM targets a CH is kept and refused (listed) unless Convert is "
                "chosen here; nothing converts it unasked.", OPS["protonated_c"]),
    ], tooltip="What of the file is kept."),
    Section("atoms", "Atoms and names", [
        _choice("missing", "Missing heavy atoms", "Rebuild: the missing heavy atoms of nucleotides that can be "
                "placed for the residue's own hand: base atoms by fitting MDATK's base template (the structure "
                "builder's, mirrored for L) on the base atoms present (three or more, RMSD at most 0.3 Å); O2' "
                "and O3' on their carbon and OP1 / OP2 on a phosphorus bonded to O5' and the previous O3', each "
                "on the side the measured hand gives. A residue whose hand cannot be measured and other atoms "
                "(sugar ring, C5', O5', P, amino acids) are refused; the hand is measured again and a placement "
                "that would change it is undone. Never with D templates on L residues. Report: listed only.",
                OPS["missing"]),
        _choice("hydrogens", "Hydrogens", "Strip: remove every hydrogen (tleap and Rosetta rebuild them). Keep: "
                "as they are (old names renamed, the C5' / C2' pair named for the residue's hand). Add missing / "
                "Rebuild: OpenMM places the missing (every) hydrogen with amber14's templates after the "
                "clean-up, through the OpenMM step's helper (the 'OpenMM · add hydrogens' step's command): the "
                "Python below must import OpenMM where the script runs. L sugars keep their hand; their C5' "
                "hydrogens are named for it.", OPS["hydrogens"]),
        Option("ph", "pH", "float", 7.0, "The pH OpenMM chooses protonation states for when it adds hydrogens "
               "(amino acids; nucleotides are neutral).", minimum=0.0, maximum=14.0, step=0.1, digits=1),
        _choice("scheme", "Residue names", "MDATK's name schemes (mdatk.pdbtools), hands from the sugar "
                "geometry: amber (L-RNA LA / LA5 …, L-DNA LDA), ccd (L-RNA 0A … with 0A5 / 0A3, L-DNA 0DA), "
                "rosetta and pdb (L 0A …), standard (plain A C G U for both hands: chirality-blind programs "
                "only), keep. DNA is renamed with the RNA. PDB v2 atom names (O1P, C1*, 1H5' …) always become "
                "the v3 ones.", OPS["scheme"]),
        _choice("terminals", "5'/3' terminal names", "Terminal variants (A5 / A3, LA5, 0A5 …) at the free ends "
                "of every TER segment, in the schemes that have them; a chimera's linked ends keep the internal "
                "name.", OPS["terminals"]),
        _choice("strip_5p", "Remove 5'-phosphates", "P / OP1 / OP2 / OP3 of every segment's first nucleotide "
                "(Amber's and AMOEBA's 5' ends are 5'-OH); a phosphate a LINK record bonds elsewhere (a "
                "chimera's 5'-5' bridge) stays.", OPS["strip_5p"]),
        _choice("breaks", "TER at chain breaks", "End a TER segment where O3'(i)–P(i+1) is longer than 3 Å "
                "(C–N of amino acids 2.5 Å): tleap and OpenMM bond consecutive residues of a segment by name, "
                "whatever the distance.", OPS["breaks"]),
        _choice("records", "Records", "ATOM / HETATM: keep, rosetta (every polymer residue ATOM), pdb "
                "(non-standard residues HETATM) or all ATOM.", OPS["records"]),
        _choice("links", "LINK records", "Keep every LINK record (they follow their residues through every "
                "renaming and removal; a D/L chimera's 3'-3' / 5'-5' junctions are never repaired), or drop "
                "those that bond a water or an ion (metal coordination). Records of removed residues always "
                "go.", OPS["links"]),
        _choice("cryst1", "CRYST1", "Keep or remove the unit cell (CRYST1, SCALEn, ORIGXn). CONECT records are "
                "always removed.", OPS["cryst1"]),
        Option("renumber", "Residue numbers", "radio", "keep", "Keep the numbers, chain ids and insertion codes "
               "(the restraints, refinement zones and FASTA files of later steps name residues by them), or "
               "number every chain from 1 (insertion codes cleared).",
               choices=[("keep", "keep"), ("chain", "per chain from 1")]),
    ], tooltip="Atoms, hydrogens and names."),
    env_section("module load GCC/13.2.0 OpenMM/8.3.1-CUDA-12.2.0   (only to add hydrogens)", [
        Option("python", "Python", "text", "python3", "The Python that runs the clean-up (standard library only) "
               "and, when hydrogens are added, OpenMM (it must import openmm then).", placeholder="python3"),
    ]),
]


@register
class PDBHygieneTool(Tool):
    name = "pdb-hygiene"
    label = "PDB hygiene (MDATK)"
    category = "Structure building"
    tag = "hygiene"
    description = ("Any PDB (crystal, cryo-EM, NMR entry; FARFAR2, SimRNA, Phenix, Coot models) written as the "
                   "step it feeds needs it: model, alternate locations, solvent and ligands, modified "
                   "nucleotides, missing atoms, hydrogens, names, 5'-phosphates, chain breaks; L-RNA hands "
                   "measured, changed only for a mirror image.")
    inputs = [Port("structure", "Structure (PDB)", ("pdb",),
                   tooltip="Any PDB: a crystal / cryo-EM / NMR entry, a model of FARFAR2, SimRNA, Phenix, Coot or "
                           "another program.")]
    outputs = [Port("structure", "Prepared structure (PDB)", ("pdb",),
                    tooltip="The PDB as the connected step needs it (Prepare for)."),
               Port("report", "Report", ("text",), tooltip="Every change, residue by residue: removed, converted, "
                                                            "renamed, added, refused, kept.")]
    sections = SECTIONS

    # ------------------------------------------------------------ the operations
    def decide(self, s, ctx) -> Decision:
        """The operations of these settings for the step's consumers (:class:`Decision`)."""
        issues: List[Issue] = []
        consumers = ctx.consumers("structure") if ctx is not None else []
        with_profile: List[Tuple[str, Profile]] = []
        for c in consumers:
            p, notes = consumer_profile(c)
            issues += notes
            if p is not None:
                with_profile.append((c.label, p))
        needs: Dict[str, List[Tuple[Tuple[str, ...], str, str]]] = {}
        if s["target"] == "auto":
            if with_profile:
                values, flags, conflicts, needs = merge(with_profile)
                issues += conflicts
                labels = sorted({p.label for _w, p in with_profile})
                label = " + ".join(labels)
                issues.append(Issue("info", "Auto: prepared for " + ", ".join(
                    f"{who} ({p.label})" for who, p in with_profile), ("target",)))
            else:
                p = PROFILES["clean"]
                values = {op: p.preferred(op) for op in OPS}
                flags = {}
                label = p.label
                if not consumers:
                    issues.append(Issue("info", "Auto: nothing is connected to the output, so the PDB is prepared "
                                                "as a clean PDB (first model, one conformer, no waters or ligands; "
                                                "names, numbers and hydrogens kept)", ("target",)))
                else:
                    issues.append(Issue("info", "Auto: the connected steps take the PDB as it is: prepared as a "
                                                "clean PDB", ("target",)))
        else:
            p = PROFILES[s["target"]]
            values = {op: p.preferred(op) for op in OPS}
            flags = dict(p.flags)
            label = p.label
            needs = {op: [(p.acceptable(op), f"the {p.label} profile", p.why.get(op, ""))]
                     for op in OPS if len(p.acceptable(op)) < len(OPS[op])}
            # the connected steps must take what the profile makes
            for who, cp in with_profile:
                for op in OPS:
                    if len(cp.acceptable(op)) < len(OPS[op]):
                        needs.setdefault(op, []).append((cp.acceptable(op), who, cp.why.get(op, "")))
        for op in OPS:  # settings by hand
            if s[op] != "profile":
                values[op] = s[op]
        for op, wanted in needs.items():
            for acceptable, who, why in wanted:
                if values[op] not in acceptable:
                    issues.append(Issue("error", f"{OP_LABELS[op]} '{VALUE_LABELS[values[op]]}': {who} needs "
                                               f"{' or '.join(VALUE_LABELS[v] for v in acceptable)}"
                                               + (f" ({why})" if why else ""), (op,)))
        return Decision(label, values, needs, flags, issues)

    def helper_settings(self, s, plan: Decision) -> Dict[str, Any]:
        """The settings of :func:`mdatk.hygiene.prepare` (the helper's SETTINGS)."""
        v = plan.ops
        keep = [n.strip().upper() for n in s["keep_residues"].replace(";", ",").replace(" ", ",").split(",")
                if n.strip()]
        out = {"target": plan.label, "model": int(s["model"]), "altloc": v["altloc"], "chains": s["chains"].strip(),
               "waters": v["waters"], "ions": v["ions"], "ions_allowed": list(plan.flags.get("ions_allowed") or []),
               "ligands": v["ligands"], "keep_residues": keep, "modified": v["modified"],
               "protonated_c": v["protonated_c"], "names": True, "hydrogens": v["hydrogens"],
               "missing": v["missing"], "complete": bool(plan.flags.get("complete")), "breaks": v["breaks"] == "yes",
               "break_distance": 3.0, "strip_5p": v["strip_5p"] == "yes", "scheme": v["scheme"],
               "terminals": v["terminals"] == "yes", "dna": True, "renumber": s["renumber"], "records": v["records"],
               "mirror": s["mirror"],
               "links": v["links"], "cryst1": v["cryst1"], "refuse_l": bool(plan.flags.get("refuse_l")),
               "refuse_links": bool(plan.flags.get("refuse_links")), "refuse_ch": bool(plan.flags.get("refuse_ch")),
               "on_refusal": s["on_refusal"]}
        return out

    @staticmethod
    def adds_hydrogens(plan: Decision) -> bool:
        return plan.ops["hydrogens"] in ("add", "rebuild")

    # ------------------------------------------------------------ the file at plan time
    _DRY: Dict[Tuple, Any] = {}

    def dry_run(self, path: str, settings: Dict[str, Any]):
        """:func:`mdatk.hygiene.prepare` on the input that exists (cached by file and settings): the Result, or the
        error text."""
        try:
            st = os.stat(path)
        except OSError as exc:
            return str(exc)
        key = (path, st.st_mtime, st.st_size, json.dumps(settings, sort_keys=True))
        if key not in self._DRY:
            if len(self._DRY) > 32:
                self._DRY.clear()
            try:
                if pdbtools.is_empty_slot(path):
                    self._DRY[key] = "empty slot"
                else:
                    self._DRY[key] = hygiene.prepare(path, settings)
            except (OSError, pdbtools.PDBError) as exc:
                self._DRY[key] = str(exc)
        return self._DRY[key]

    def check(self, s, ctx):
        plan = self.decide(s, ctx)
        out = list(plan.issues)
        if not s["python"].strip():
            out.append(Issue("error", "give the Python interpreter", ("python",)))
        settings = self.helper_settings(s, plan)
        out.append(Issue("info", f"prepared for {plan.label}: " + self.ops_text(plan), ("target",)))
        if self.adds_hydrogens(plan):
            out.append(Issue("info", f"the hydrogens are added by OpenMM after the clean-up: "
                                     f"{s['python'].strip() or 'python3'} must import openmm where the script runs "
                                     "(the Environment's module load / conda activate)", ("hydrogens", "python")))
        data = ctx.data("structure")
        if data.get("empty_slots"):
            out.append(Issue("info", "the input may be an empty slot of a model check: it is passed on as it is",
                             ("input:structure",)))
        path = ctx.existing("structure")
        if path and not getattr(ctx, "preview", False):
            out += self.file_issues(path, settings, s)
        return out

    @staticmethod
    def ops_text(plan: Decision) -> str:
        return ", ".join(f"{OP_LABELS[op]} {VALUE_LABELS[plan.ops[op]]}" for op in OPS)

    def file_issues(self, path: str, settings: Dict[str, Any], s) -> List[Issue]:
        name = os.path.basename(path)
        key = ("input:structure",)
        try:
            counts = hygiene.scan(path)
        except (OSError, pdbtools.PDBError) as exc:
            if pdbtools.is_empty_slot(path):
                return [Issue("info", f"{name} is an empty slot of a model check: passed on as it is", key)]
            return [Issue("error", f"cannot read {name}: {exc}", key)]
        out = [Issue("info", f"{name}: " + scan_text(counts), key)]
        if s["model"] > counts["models"]:
            out.append(Issue("error", f"{name} has {counts['models']} models: there is no model {s['model']}",
                             ("model",)))
            return out
        result = self.dry_run(path, settings)
        if isinstance(result, str):
            out.append(Issue("error", f"{name}: {result}", key))
            return out
        lines = result.report.lines
        verbs = {"removed": "remove", "converted": "convert", "renamed": "rename", "added": "add", "kept": "keep"}
        for k, verb in verbs.items():
            if lines[k]:
                out.append(Issue("info", f"{name}: the script will {verb}: " + " / ".join(lines[k]), key))
        for note in lines["notes"]:
            if note.startswith("WARNING"):
                out.append(Issue("warning", f"{name}: {note[len('WARNING:'):].strip()}", key))
            elif not note.startswith("hydrogens are added by OpenMM"):
                out.append(Issue("info", f"{name}: {note}", key))
        if result.refusals:
            level = "error" if s["on_refusal"] == "stop" else "warning"
            then = ("the script stops (write it anyway: 'When something cannot be repaired')"
                    if level == "error" else "written anyway")
            for line in result.refusals:
                out.append(Issue(level, f"{name}: refused: {line}; {then}", key + ("on_refusal",)))
        return out

    # ------------------------------------------------------------ ports
    def output_values(self, s, ctx):
        plan = self.decide(s, ctx)
        data = {k: v for k, v in ctx.data("structure").items() if k not in ("scheme",)}
        path = ctx.existing("structure")
        result = self.dry_run(path, self.helper_settings(s, plan)) if path else None
        if result is not None and not isinstance(result, str):
            facts = dict(result.facts)
            facts.pop("modified", None)
            data.update(facts)
            if not facts.get("protonated_c"):
                data.pop("protonated_c", None)
        else:
            if plan.ops["strip_5p"] == "yes":
                data["phosphate5"] = False
            if plan.ops["hydrogens"] == "strip":
                data["hydrogens"] = False
            if plan.ops["protonated_c"] == "convert":
                data.pop("protonated_c", None)
            if s["mirror"] != "no":
                data.update(mirrored_hands(data))
        if self.adds_hydrogens(plan):
            data["hydrogens"] = True
        data["hygiene"] = plan.label
        return {"structure": PortValue([ctx.own(self.tag, "pdb")], "pdb", data),
                "report": PortValue([ctx.own("report", "txt")], "text")}

    def describe(self, s):
        if s.get("target", "auto") == "auto":
            return "Auto: for the step it feeds"
        return f"for {PROFILES[s['target']].label}"

    def summary_lines(self, s, ctx):
        plan = self.decide(s, ctx)
        lines = [f"Prepared for {plan.label}:", ""]
        for op in OPS:
            why = next((w for _a, _who, w in plan.needs.get(op, []) if w), "")
            lines.append(f"- {OP_LABELS[op]}: {VALUE_LABELS[plan.ops[op]]}" + (f" ({why})" if why else ""))
        return lines

    # ------------------------------------------------------------ resources
    def resources(self, s):
        """OpenMM when the settings alone say it adds hydrogens (:meth:`step_resources` knows the consumers)."""
        return ["openmm"] if s.get("hydrogens") in ("add", "rebuild") or s.get("target") == "amoeba" else []

    def step_resources(self, s, ctx):
        return ["openmm"] if self.adds_hydrogens(self.decide(s, ctx)) else []

    def programs(self, s):
        python = (s.get("python") or "python3").strip().split()[0]
        return [(python, r'(^|[\s;(&|])"?\$PYTHON"?\s')]

    def finish_marks(self, s, ctx):
        return [(ctx.own(self.tag, "log"), hygiene.HYGIENE_FINISHED)]

    # ------------------------------------------------------------ files
    def generate(self, s, ctx):
        plan = self.decide(s, ctx)
        settings = self.helper_settings(s, plan)
        n = ctx.name
        script, helper = n(self.tag, "sh"), n("hygiene", "py")
        target, report, log = n(self.tag, "pdb"), n("report", "txt"), n(self.tag, "log")
        python = s["python"].strip() or "python3"
        add_h = self.adds_hydrogens(plan)
        sh = script_header(f"PDB hygiene for {plan.label}", ctx, s, script,
                           [f"Operations: {self.ops_text(plan)}."])
        sh += [f'PYTHON="{python}"', "", "# Outputs of an earlier run go first: a failed run must leave nothing that "
               "looks finished", f"rm -f {target} {report} {log}", ""]
        source = shell_quote(ctx.inp("structure"))
        if add_h:
            heavy, with_h = n("heavy", "pdb"), n("openmm-h", "pdb")
            omm = n("openmm", "py")
            sh += ["# 1. clean-up (standard library only)",
                   f'"$PYTHON" {helper} {source} {heavy} {report} 2>&1 | tee -a {log}',
                   require_file(heavy, "the clean-up"), "",
                   "# an empty slot of a model check (no atoms) is passed on as it is",
                   f"if ! grep -q '^ATOM\\|^HETATM' {heavy}; then cp {heavy} {target}; exit 0; fi", "",
                   f"# 2. every hydrogen, placed by OpenMM (amber14's templates, pH {s['ph']:g}) with the OpenMM "
                   "step's helper",
                   "export OPENMM_CPU_THREADS=1  # OpenMM relaxes the new hydrogens on one CPU thread",
                   '"$PYTHON" -c "import openmm" || { echo "ERROR: $PYTHON cannot import openmm: load its module or '
                   "activate its conda environment (the step's Environment)\" >&2; exit 1; }",
                   f'"$PYTHON" {omm} hydrogens {heavy} {with_h} 2>&1 | tee -a {log}', require_file(with_h, "OpenMM"),
                   "",
                   "# 3. the header records back, heavy atoms and hands checked",
                   f'"$PYTHON" {helper} --finish {heavy} {with_h} {target} {report} 2>&1 | tee -a {log}',
                   require_file(target, "the hygiene step"), f"rm -f {with_h}", ""]
        else:
            sh += [f'"$PYTHON" {helper} {source} {target} {report} 2>&1 | tee -a {log}',
                   require_file(target, "the hygiene step"), ""]
        sh += [f'echo "Prepared: {target}  Report: {report}"', ""]
        doc = (f"PDB hygiene - written by {PROJECT_ABBREV} {__version__} (mdatk.pdbtools and mdatk.hygiene, standard "
               "library only).\n\nUsage: python3 THIS_SCRIPT IN.pdb OUT.pdb REPORT.txt | --finish BEFORE.pdb H.pdb "
               "OUT.pdb REPORT.txt | --scan IN.pdb")
        files = [GeneratedFile(script, "\n".join(sh), "run", f"prepares the PDB, writes {target}"),
                 GeneratedFile(helper, helper_source(settings, doc), "helper",
                               "the clean-up (mdatk.pdbtools + mdatk.hygiene)")]
        if add_h:
            cfg = {"version": f"{PROJECT_ABBREV} {__version__}", "source": "hydrogens",
                   "hydrogens": {"ph": float(s["ph"]), "replace": plan.ops["hydrogens"] == "rebuild",
                                 "log": n("openmm-h", "out")}}
            files.append(GeneratedFile(n("openmm", "py"), embed(
                _openmm, {"SETTINGS": cfg}, "main(sys.argv[1:], SETTINGS)",
                f"OpenMM helper of MDATK (here: add hydrogens) - written by {PROJECT_ABBREV} {__version__}.\n\n"
                "Usage: python3 THIS_SCRIPT hydrogens IN.pdb OUT.pdb"), "helper",
                "adds the hydrogens with OpenMM (needs Python with OpenMM)"))
        return files


def helper_source(settings: Dict[str, Any], doc: str) -> str:
    """A standalone script: MDATK's PDB tools followed by the hygiene module, calling ``hygiene_main`` with the
    step's settings; standard library only."""
    tools = ["# --- MDATK's PDB tools (mdatk.pdbtools) ---", _body(pdbtools), "", "",
             "# --- MDATK's PDB hygiene (mdatk.hygiene) ---"]
    return embed(hygiene, {"SETTINGS": settings}, "hygiene_main(sys.argv[1:], SETTINGS)", doc, imports=tools)


def scan_text(counts: Dict[str, Any]) -> str:
    """The counts of :func:`mdatk.hygiene.scan` in a line."""
    parts = []
    if counts["models"] > 1:
        parts.append(f"{counts['models']} models")
    for key, what in (("altloc_residues", "residue(s) with alternate locations"), ("waters", "water(s)"),
                      ("ions", "ion(s)"), ("ligands", "ligand(s)"), ("virtual", "Rosetta virtual residue(s)")):
        if counts[key]:
            parts.append(f"{counts[key]} {what}")
    if counts["ion_elements"]:
        parts[-1 if counts["ligands"] == 0 else -2] += f" ({', '.join(counts['ion_elements'])})"
    if counts["ligand_names"]:
        parts.append("ligands " + ", ".join(counts["ligand_names"][:8]))
    if counts["modified"]:
        parts.append(f"modified {', '.join(counts['modified'])}"
                     + (f" (not convertible: {', '.join(counts['modified_unknown'])})" if counts["modified_unknown"]
                        else ""))
    if counts["incomplete"]:
        parts.append(f"{len(counts['incomplete'])} nucleotide(s) with missing heavy atoms "
                     f"({', '.join(counts['incomplete'][:6])}{' …' if len(counts['incomplete']) > 6 else ''})")
    parts.append(f"{counts['hydrogens']} hydrogens")
    if counts["old_names"]:
        parts.append(f"{counts['old_names']} PDB v2 atom names")
    if counts["links"]:
        parts.append(f"{counts['links']} LINK record(s)")
    if counts["protonated_c"]:
        parts.append(f"{counts['protonated_c']} CH")
    hands = counts["hands"]
    parts.append(f"nucleotides {hands['D']} D, {hands['L']} L" + (f", {hands['?']} undetermined" if hands["?"]
                                                                   else ""))
    parts.append("CRYST1" if counts["cryst1"] else "no CRYST1")
    return "; ".join(parts)
