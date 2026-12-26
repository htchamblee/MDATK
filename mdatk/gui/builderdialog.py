"""Structure builder window of RNAdo: the GUI of :mod:`mdatk.builder` and :mod:`mdatk.chimera` ('mdatk build
helix' / 'chimera' / 'mutate' / 'fit').

It uses only RNAdo's host interface (:class:`mdatk.gui.host.Host`): the project file that logs the
builds and the output log.  The long jobs run in the window's background worker: the junction fits of a
chimera and the density fit show their progress and stop with Cancel (logged as cancelled), the helices of
the other pairings show a busy bar.
"""

from __future__ import annotations

import contextlib
import hashlib
import os
from typing import Optional

import gi

gi.require_version("Gtk", "3.0")
from gi.repository import Gtk  # noqa: E402

from .. import builder, chimera, pdbtools  # noqa: E402
from ..citations import chimera_resources, helix_resources, keys_for  # noqa: E402
from ..progress import Cancelled  # noqa: E402
from ..projectfile import logged  # noqa: E402
from . import widgets as W  # noqa: E402
from .dialogtext import selectable_text  # noqa: E402
from .host import Host  # noqa: E402

PDB_FILES = ("PDB files", ["*.pdb", "*.ent"])
MAP_FILES = ("Density maps", ["*.mrc", "*.map", "*.ccp4"])
NA_LABELS = [("rna", "RNA (A-form)"), ("dna", "DNA (B-form)")]
SCHEME_LABELS = [
    ("", "default (A/C/G/U; L: 0A/0C/0G/0U)"),
    ("amber", "Amber (L: LA/LC/LG/LU + 5'/3', Dudek & Trylska)"),
    ("ccd", "CCD for Coot / Phenix (L: 0A … + 0A5/0A3)"),
    ("rosetta", "Rosetta (L: 0A/0C/0G/0U, all ATOM)"),
    ("pdb", "PDB deposition (L: 0A …, non-standard as HETATM)"),
]
DNA_SCHEME_LABELS = [  # the same schemes named for DNA (pdbtools.scheme_name with sugar 'dna')
    ("", "default (DA/DC/DG/DT; L: 0DA/0DC/0DG/0DT)"),
    ("amber", "Amber (DA5/DA3; L: LDA/LDC/LDG/LDT + 5'/3', MDATK names)"),
    ("ccd", "CCD for Coot / Phenix (L: 0DA …, no 5'/3' names)"),
    ("rosetta", "Rosetta (L: 0DA/0DC/0DG/0DT, all ATOM)"),
    ("pdb", "PDB deposition (L: 0DA …, non-standard as HETATM)"),
]
CHIMERA_SCHEME_LABELS = [  # a chimera may hold both nucleic acids
    ("", "default (A/C/G/U, DA …; L: 0A …, 0DA …)"),
    ("amber", "Amber (L: LA …, LDA …; 5'/3' at the free ends)"),
    ("ccd", "CCD for Coot / Phenix (L: 0A …, 0DA …)"),
    ("rosetta", "Rosetta (L: 0A …, 0DA …, all ATOM)"),
    ("pdb", "PDB deposition (L: 0A …, 0DA …, non-standard as HETATM)"),
]
PARTNER_LABELS = [("auto", "complement (canonical partners)"), ("none", "none (single strand)"),
                  ("explicit", "explicit sequence")]
PAIRING_LABELS = [("wc", "Watson-Crick (cWW), antiparallel A-form"),
                  ("reverse-wc", "reverse Watson-Crick (tWW), parallel: not built for RNA"),
                  ("hoogsteen", "Hoogsteen (cWH: A·U, G·C+), parallel"),
                  ("reverse-hoogsteen", "reverse Hoogsteen (tWH), antiparallel: not built for RNA"),
                  ("hh", "Hoogsteen/Hoogsteen A·A (tHH, PDB 4JRD), parallel")]
DNA_PAIRING_LABELS = [("wc", "Watson-Crick (cWW), antiparallel B-form")] + PAIRING_LABELS[1:]
TRIPLEX_LABELS = [("none", "none (duplex)"), ("hoogsteen", "pyrimidine motif: Hoogsteen, parallel"),
                  ("reverse-hoogsteen", "purine motif: reverse Hoogsteen, antiparallel: not built for RNA")]
# the items of forms RNA is not known to adopt (mdatk.builder.rna_unknown): greyed out, the reason in the tooltip
UNKNOWN_PAIRINGS = {p: builder.rna_unknown(p) for p, _label in PAIRING_LABELS if builder.rna_unknown(p)}
UNKNOWN_TRIPLEXES = {m: builder.rna_unknown("wc", m) for m, _label in TRIPLEX_LABELS
                     if m != "none" and builder.rna_unknown("wc", m)}
PAGES = ("helix", "chimera", "mutate", "fit")
DESIGN_HELP = ("SEGMENT LINK SEGMENT [LINK SEGMENT …]\n"
               "Segment: HAND[-NA]:SEQUENCE[/PARTNER]: HAND D or L; NA RNA or DNA (default: below); SEQUENCE "
               "strand 1, 5'->3'; PARTNER auto (the Watson-Crick complement, also without '/'), none or - (a "
               "single strand) or the partner strand 5'->3'.\n"
               "Link: 3'-5', 5'-3', 3'-3' or 5'-5' (also 3-5, 35); its first end is the free end of the strand "
               "built so far.\n"
               "Examples:\n"
               "D-RNA:GGCAUC 3'-5' L-RNA:GAUGCC  (5'-D-RNA(6)-p-L-RNA(6)-3')\n"
               "D-DNA:GGCAT 3'-3' L-DNA:GGCAT  (5'-D-DNA(5)-3'p3'-L-DNA(5)-5')\n"
               "D:GAUC/none 5'-5' L-DNA:GATC  (3'-D-RNA(4)-5'p5'-L-DNA(4)-3')")


def design_digest(segments, links) -> str:
    """Six hex digits of a parsed chimera design: the hands, nucleic acids, sequences and partners of its
    segments and its links, so that designs of one layout differ, and one design typed two ways ('D:GC',
    'D-RNA:gc/auto') does not."""
    parts = [f"{seg.kind}:{seg.sequence}/{seg.partner or 'none'}" for seg in segments]
    text = " ".join([parts[0]] + [f"{link} {part}" for link, part in zip(links, parts[1:])])
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:6]


def chimera_file_name(design: str, na: str = "rna", linked: bool = False) -> str:
    """The suggested file of a chimera, named after its segments and links and a digest of the design
    (:func:`design_digest`): 'chimera_D-RNA6_p_L-RNA6_<digest>.pdb' for D-RNA:GGCAUC 3'-5' L-RNA:GAUGCC,
    'chimera_D-DNA5_3p3_L-DNA5_<digest>.pdb' for a 3'-3' bridge ('' when the design does not read); with the
    partner strands linked (``linked``) '..._linked_<digest>.pdb'."""
    try:
        segments, links, _notes = chimera.parse_design(design, na)
    except builder.BuildError:
        return ""
    words = [f"{segments[0].kind}{len(segments[0].sequence)}"]
    for link, seg in zip(links, segments[1:]):
        words += ["p" if link not in chimera.BRIDGES else f"{link[0]}p{link[0]}", f"{seg.kind}{len(seg.sequence)}"]
    return "chimera_" + "_".join(words + (["linked"] if linked else []) + [design_digest(segments, links)]) + ".pdb"


def chimera_log_line(opts: dict) -> str:
    """The first line of a chimera build's step-log summary: the design as typed (on one line) and the options
    that shape the model, so that the log can rebuild it (the title, as 'mdatk build chimera' logs it, names
    no sequences)."""
    parts = [f"default nucleic acid {opts['na'].upper()}", f"chains {opts['chains'] or 'A, B, C ...'}",
             f"residue names {opts['scheme'] or 'default'}"]
    if not opts["terminals"]:
        parts.append("no terminal names")
    if opts["phosphate5"]:
        parts.append("5'-phosphate")
    if opts["hydrogens"]:
        parts.append("hydrogens")
    if opts.get("link_partners"):
        parts.append("partner strands linked")
    return f"Design: {' '.join(opts['design'].split())} ({'; '.join(parts)})"


def grey_items(combo: Gtk.ComboBoxText, reasons) -> None:
    """Grey out the items of ``combo`` whose ids are keys of ``reasons`` (id -> why): the list shows them
    insensitive, so that they cannot be chosen (:func:`item_available`)."""
    combo._mdatk_unavailable = dict(reasons)
    for cell in combo.get_cells():
        combo.set_cell_data_func(cell, _item_sensitive, combo)


def _item_sensitive(_layout, cell, model, it, combo) -> None:
    cell.set_property("sensitive", item_available(combo, model.get_value(it, 1)))  # (ComboBoxText: column 1 id)


def item_available(combo: Gtk.ComboBoxText, ident: Optional[str]) -> bool:
    """Whether the item ``ident`` of ``combo`` can be chosen (not greyed out by :func:`grey_items`)."""
    return ident not in getattr(combo, "_mdatk_unavailable", {})


def _relabel(combo: Gtk.ComboBoxText, items) -> None:
    """New labels for the items of ``combo`` (the same ids); the chosen item stays chosen."""
    chosen = combo.get_active_id()
    combo.remove_all()
    for ident, text in items:
        combo.append(ident, text)
    combo.set_active_id(chosen)


@contextlib.contextmanager
def _user_cancel(rep):
    """The builders stop a cancelled fit with a BuildError ('cancelled', 'density fit: cancelled'); after the
    user pressed Cancel it becomes :class:`mdatk.progress.Cancelled`, which the step log records as cancelled
    (not failed) and the worker reports without a traceback."""
    try:
        yield
    except builder.BuildError:
        if rep.cancel_event.is_set():
            raise Cancelled("cancelled") from None
        raise


class BuilderWindow(Gtk.Window):
    def __init__(self, host: Host):
        super().__init__(title="Structure builder · RNAdo",
                         transient_for=host if isinstance(host, Gtk.Window) else None)
        self.host = host
        self.worker = None
        self._auto = {"chimera": "", "mutate": "", "fit": ""}
        self._rna_pairing = ("wc", "none")  # the pairing and triplex chosen for RNA, back after a DNA helix
        self.set_default_size(980, 680)
        outer = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
        self.add(outer)
        paned = Gtk.Paned(orientation=Gtk.Orientation.HORIZONTAL)
        outer.pack_start(paned, True, True, 0)
        self.notebook = Gtk.Notebook()
        self.notebook.append_page(self._helix_page(), Gtk.Label(label="Ideal helix"))
        self.notebook.append_page(self._chimera_page(), Gtk.Label(label="Chimera"))
        self.notebook.append_page(self._mutate_page(), Gtk.Label(label="Mutate"))
        self.notebook.append_page(self._fit_page(), Gtk.Label(label="Fit to map"))
        self.notebook.connect("switch-page", lambda _nb, _p, n: self._sync(n))
        self.notebook.set_size_request(500, -1)
        paned.pack1(self.notebook, False, False)
        right = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=4, margin=8)
        right.pack_start(W.label("<b>Report</b>", markup=True), False, False, 0)
        self.report = Gtk.TextView(monospace=True, editable=False)
        self.report.set_wrap_mode(Gtk.WrapMode.WORD_CHAR)
        sw = Gtk.ScrolledWindow()
        sw.set_shadow_type(Gtk.ShadowType.IN)
        sw.add(self.report)
        right.pack_start(sw, True, True, 0)
        self.progress = Gtk.ProgressBar(show_text=True)
        self.progress.set_no_show_all(True)
        right.pack_start(self.progress, False, False, 0)
        paned.pack2(right, True, False)
        paned.set_position(520)
        bar = Gtk.Box(spacing=6, margin=8)
        bar.pack_end(W.button("Close", self.destroy), False, False, 0)
        self.write_button = W.button("Write PDB", self.run_current, "Run the current page and write its "
                                     "output file", "document-save-symbolic")
        self.write_button.get_style_context().add_class("suggested-action")
        bar.pack_end(self.write_button, False, False, 0)
        self.check_button = W.button("Check", self.check_current, "Validate the inputs of the current page "
                                     "(nothing is written)")
        bar.pack_end(self.check_button, False, False, 0)
        self.cancel_button = W.button("Cancel", self._cancel, "Stop the running fit, of a chimera's junctions or "
                                      "into a density map (nothing is written)")
        self.cancel_button.set_no_show_all(True)
        bar.pack_end(self.cancel_button, False, False, 0)
        outer.pack_start(bar, False, False, 0)
        self.connect("destroy", lambda *_: self._cancel())
        self._sync(0)

    # ------------------------------------------------------------------ pages
    def _helix_page(self) -> Gtk.Widget:
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        f = W.Form()
        self.na = W.combo(NA_LABELS)
        self.na.set_active_id("rna")
        self.na.connect("changed", lambda *_: self._on_na())
        f.add("Nucleic acid", self.na, "RNA: the A-form (crystal-derived), every pairing and the triplexes; DNA: the "
              "Arnott B-form, Watson-Crick duplexes and single strands")
        self.seq = W.entry("e.g. GGCAUCGAUGCC", "Strand 1, 5'->3' (RNA: T is read as U; DNA: U is read as T). "
                           "(L) before a base: an L nucleotide in a D helix, e.g. GCG(L)TGCG; (D) a D one in an L helix")
        f.add("Sequence (5'->3')", self.seq)
        self.partner_mode = W.combo(PARTNER_LABELS)
        self.partner_mode.set_active_id("auto")
        self.partner_mode.connect("changed", lambda *_: self._sync())
        f.add("Partner strand", self.partner_mode, "An explicit partner (5'->3', same length) may contain "
              "mismatches and G·U wobbles (DNA: G·T)")
        self.partner = W.entry("partner 5'->3'")
        f.add("Partner sequence", self.partner)
        self.chirality = W.combo([("D", "D (right-handed)"), ("L", "L (mirror image, left-handed)")])
        self.chirality.set_active_id("D")
        f.add("Chirality", self.chirality)
        self.pairing = W.combo(PAIRING_LABELS)
        self.pairing.set_active_id("wc")
        self.pairing.connect("changed", lambda *_: self._sync())
        grey_items(self.pairing, UNKNOWN_PAIRINGS)
        f.add("Pairing", self.pairing, "Base-pair geometry of the duplex; for the Hoogsteen pairing strand 1 is "
              "the purine strand (A, G at every position), hh pairs A·A only. Mismatches of a purine are allowed "
              "and reported. RNA only: a DNA helix is the Watson-Crick B-form duplex. Greyed out: "
              + "; ".join(UNKNOWN_PAIRINGS.values()) + ".")
        self.triplex = W.combo(TRIPLEX_LABELS)
        self.triplex.set_active_id("none")
        self.triplex.connect("changed", lambda *_: self._sync())
        grey_items(self.triplex, UNKNOWN_TRIPLEXES)
        f.add("Triplex", self.triplex, "A third strand in the major groove on the Hoogsteen edge of the strand-1 "
              "purines (Watson-Crick RNA duplex only; strand 1 all purines). Greyed out: "
              + "; ".join(UNKNOWN_TRIPLEXES.values()) + ".")
        self.third = W.entry("third strand 5'->3' (empty: motif bases)", "Empty: U / C+ (pyrimidine motif) or "
                             "A / G (purine motif) on the strand-1 A / G")
        f.add("Third strand", self.third)
        box.pack_start(W.frame("Sequence", f), False, False, 0)
        n = W.Form()
        self.chain1, self.chain2, self.chain3 = W.entry("A", width=3), W.entry("B", width=3), W.entry("C", width=3)
        self.chain1.set_text("A")
        self.chain2.set_text("B")
        self.chain3.set_text("C")
        n.add_row("Chains (strand 1 / 2 / 3)", [self.chain1, self.chain2, self.chain3])
        self.start1, self.start2, self.start3 = W.spin(-999, 9999, 1), W.spin(-999, 9999, 1), W.spin(-999, 9999, 1)
        self.start1.set_value(1)
        self.start2.set_value(1)
        self.start3.set_value(1)
        n.add_row("First residue (1 / 2 / 3)", [self.start1, self.start2, self.start3])
        self.scheme = W.combo(SCHEME_LABELS)
        self.scheme.set_active_id("")
        n.add("Residue names", self.scheme)
        self.terminals = W.check("5'/3' terminal names (Amber, CCD)", "DNA: Amber only (the CCD has no 5'/3' "
                                 "variants of DNA)")
        self.terminals.set_active(True)
        n.add_wide(self.terminals)
        self.phosphate5 = W.check("Keep a 5'-phosphate (P, OP1, OP2, OP3)")
        n.add_wide(self.phosphate5)
        self.hydrogens = W.check("Add hydrogens (default: heavy atoms only)")
        n.add_wide(self.hydrogens)
        box.pack_start(W.frame("Names and atoms", n), False, False, 0)
        o = W.Form()
        self.helix_out = W.file_chooser_button("Output PDB", Gtk.FileChooserAction.SAVE, patterns=[PDB_FILES])
        o.add("Output PDB", self.helix_out)
        box.pack_start(W.frame("Output", o), False, False, 0)
        box.pack_start(W.hint(f"RNA, Watson-Crick: an A-RNA unit from high-resolution crystal structures (Arnott "
                              f"bases), C3'-endo sugars, 10.8 bp per turn (twist {builder.TWIST:.2f}°, rise "
                              f"{builder.RISE:.3f} Å). Other pairings and "
                              "triplexes: the PDB 4JRD nucleotide with fitted helices and backbones (starting "
                              "models: minimise; the report lists link gaps, clashes and mismatches). DNA: a B-DNA unit "
                              "from high-resolution crystal structures (Arnott bases), C2'-endo sugars, 10 bp per "
                              f"turn (twist {builder.DNA_TWIST:.1f}°, rise {builder.DNA_RISE:.2f} Å); "
                              "Watson-Crick duplexes (G·T wobbles allowed) and single strands only. The L helix "
                              "is the exact mirror image of the D helix."), False, False, 0)
        return W.scrolled(box)

    def _chimera_page(self) -> Gtk.Widget:
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        f = W.Form()
        self.design = W.entry("e.g. D-RNA:GGCAUC 3'-5' L-RNA:GAUGCC")
        self.design.connect("changed", lambda *_: self._suggest("chimera"))
        f.add("Design", self.design, DESIGN_HELP)
        self.chim_na = W.combo(NA_LABELS)
        self.chim_na.set_active_id("rna")
        self.chim_na.connect("changed", lambda *_: self._suggest("chimera"))
        f.add("Default nucleic acid", self.chim_na, "The nucleic acid of the segments that name none (D:GGCAUC, "
              "L:GAUGCC/none); D-RNA:…, L-DNA:… name their own")
        self.chim_chains = W.entry("default A, B, C …", "Chain ids, comma-separated: the strand-1 chains in design "
                                   "order (strand 1 is split at the 3'-3' / 5'-5' links), then the partner strands "
                                   "in segment order")
        f.add("Chains (optional)", self.chim_chains)
        self.chim_link = W.check("Link the partner strands (one continuous partner chain)",
                                 "Join the partner strands too, by a phosphodiester at every junction (fitted with "
                                 "strand 1's): two chains in all instead of a nicked partner per segment. Every link "
                                 "3'-5' or 5'-3', every segment paired")
        self.chim_link.connect("toggled", lambda *_: self._suggest("chimera"))
        f.add_wide(self.chim_link)
        box.pack_start(W.frame("Design", f), False, False, 0)
        n = W.Form()
        self.chim_scheme = W.combo(CHIMERA_SCHEME_LABELS)
        self.chim_scheme.set_active_id("")
        n.add("Residue names", self.chim_scheme, "Each residue named for its hand and nucleic acid; the bridging "
              "phosphate of a 3'-3' / 5'-5' link is PO2")
        self.chim_terminals = W.check("5'/3' terminal names at the free strand ends (Amber, CCD)",
                                      "The residues bonded through a junction keep their internal names; DNA: Amber "
                                      "only")
        self.chim_terminals.set_active(True)
        n.add_wide(self.chim_terminals)
        self.chim_phosphate5 = W.check("Keep a 5'-phosphate (P, OP1, OP2, OP3) on the free 5' ends")
        n.add_wide(self.chim_phosphate5)
        self.chim_hydrogens = W.check("Add hydrogens (default: heavy atoms only)")
        n.add_wide(self.chim_hydrogens)
        box.pack_start(W.frame("Names and atoms", n), False, False, 0)
        o = W.Form()
        self.chim_out = W.file_chooser_button("Output PDB", Gtk.FileChooserAction.SAVE, patterns=[PDB_FILES])
        o.add("Output PDB", self.chim_out)
        box.pack_start(W.frame("Output", o), False, False, 0)
        box.pack_start(W.hint("Each segment is an ideal helix (or single strand) of its hand and nucleic acid, as "
                              "on the Ideal helix page; strand 1 runs through every segment. Each junction is a "
                              "rigid-body fit of the next segment (O3'-P "
                              f"{chimera.LINK_BOND:.2f} Å, the end pairs stacked, no clashes), the design and its "
                              "mirror image both fitted (seconds per junction): a starting model, minimise before "
                              "production. 3'-3' and 5'-5' links write a bridging phosphate PO2 as a group of its "
                              "own (a TER segment; HETATM, ATOM in the standard scheme) with LINK and CONECT "
                              "records, and strand 1 is split into chains there. Linked partner strands: each "
                              "junction's two phosphodiesters are fitted together."), False, False, 0)
        return W.scrolled(box)

    def _mutate_page(self) -> Gtk.Widget:
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        f = W.Form()
        self.mut_input = W.file_chooser_button("Select a PDB file", patterns=[PDB_FILES])
        self.mut_input.entry.connect("changed", lambda *_: self._suggest("mutate"))
        f.add("Input PDB", self.mut_input)
        self.mutations = W.entry("e.g. A:5G, B:20C")
        f.add("Mutations", self.mutations, "Chain:residue number followed by the new base")
        self.compensatory = W.check("Compensatory mutations of the paired partners")
        self.compensatory.set_active(True)
        self.compensatory.set_tooltip_text("Every mutated base that is Watson-Crick / G·U paired in the input "
                                           "gets its partner changed to the complement, unless you mutate the "
                                           "partner yourself")
        self.compensatory.connect("toggled", lambda *_: self._sync())
        f.add_wide(self.compensatory)
        self.wobble = W.check("Keep G·U pairs where possible")
        f.add_wide(self.wobble)
        self.mut_out = W.file_chooser_button("Output PDB", Gtk.FileChooserAction.SAVE, patterns=[PDB_FILES])
        f.add("Output PDB", self.mut_out)
        box.pack_start(W.frame("Mutations", f), False, False, 0)
        box.pack_start(W.hint("The new base is superposed on the old glycosidic frame (C1', N9/N1 and its two "
                              "ring neighbours); sugar and backbone atoms are kept as they are. Residue "
                              "names keep their scheme and chirality (LG -> LC, 0G -> 0C)."), False, False, 0)
        return W.scrolled(box)

    def _fit_page(self) -> Gtk.Widget:
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        f = W.Form()
        self.fit_input = W.file_chooser_button("Select a PDB file", patterns=[PDB_FILES])
        self.fit_input.entry.connect("changed", lambda *_: self._suggest("fit"))
        f.add("Model PDB", self.fit_input)
        self.fit_map = W.file_chooser_button("Select a density map", patterns=[MAP_FILES])
        f.add("Density map", self.fit_map)
        self.resolution = W.spin(0.5, 50.0, 0.1, 1)
        self.resolution.set_value(4.0)
        f.add("Resolution (Å)", self.resolution, "Width of the map simulated from the model")
        self.search = W.combo([("global", "global search (all orientations)"),
                               ("local", "local refinement of the model as placed")])
        self.search.set_active_id("global")
        self.search.connect("changed", lambda *_: self._sync())
        f.add("Search", self.search)
        self.step = W.spin(5.0, 45.0, 5.0, 0)
        self.step.set_value(30.0)
        f.add("Angular step (°)", self.step)
        self.fit_out = W.file_chooser_button("Output PDB", Gtk.FileChooserAction.SAVE, patterns=[PDB_FILES])
        f.add("Output PDB", self.fit_out)
        box.pack_start(W.frame("Rigid-body fit", f), False, False, 0)
        box.pack_start(W.hint("Only coordinates change: every other line of the model is written as it was."),
                       False, False, 0)
        return W.scrolled(box)

    def _on_na(self) -> None:
        """DNA is built as the Watson-Crick B-form duplex (or a single strand): the insensitive pairing and
        triplex show that (the RNA choices come back with RNA), and the scheme labels name the DNA residues."""
        dna = self.na.get_active_id() == "dna"
        if dna:
            self._rna_pairing = (self.pairing.get_active_id(), self.triplex.get_active_id())
        _relabel(self.pairing, DNA_PAIRING_LABELS if dna else PAIRING_LABELS)
        _relabel(self.scheme, DNA_SCHEME_LABELS if dna else SCHEME_LABELS)
        pairing, triplex = ("wc", "none") if dna else self._rna_pairing
        self.pairing.set_active_id(pairing)
        self.triplex.set_active_id(triplex)
        self._sync()

    def _sync(self, page: Optional[int] = None) -> None:
        dna = self.na.get_active_id() == "dna"  # B-DNA: Watson-Crick duplexes and single strands only
        explicit = self.partner_mode.get_active_id() == "explicit"
        self.partner.set_sensitive(explicit)
        duplex = self.partner_mode.get_active_id() != "none"
        self.chain2.set_sensitive(duplex)
        self.start2.set_sensitive(duplex)
        self.pairing.set_sensitive(duplex and not dna)
        self.triplex.set_sensitive(duplex and not dna and self.pairing.get_active_id() == "wc")
        triple = self.triplex.get_sensitive() and self.triplex.get_active_id() != "none"
        for widget in (self.third, self.chain3, self.start3):
            widget.set_sensitive(triple)
        self.wobble.set_sensitive(self.compensatory.get_active())
        self.step.set_sensitive(self.search.get_active_id() == "global")
        page = self.notebook.get_current_page() if page is None else page
        self.check_button.set_sensitive(PAGES[page] != "fit")

    def _folder(self) -> str:
        """The folder of a suggested output that has no input file: the project file's, else the current one."""
        path = self._project()
        return os.path.dirname(os.path.abspath(path)) if path else os.getcwd()

    def _suggest(self, page: str) -> None:
        """<input>_mut.pdb / <input>_fit.pdb, and for a chimera a name from its design next to the project
        file (:func:`chimera_file_name`), while the output is empty or still the previous suggestion."""
        dst = {"chimera": self.chim_out, "mutate": self.mut_out, "fit": self.fit_out}[page]
        current = dst.entry.get_text().strip()
        if current and current != self._auto[page]:
            return
        if page == "chimera":
            design = self.design.get_text().strip()
            name = chimera_file_name(design, self.chim_na.get_active_id() or "rna", self.chim_link.get_active())
            if design and not name:
                return  # a design being typed: the last suggestion stays until it reads again
            self._auto[page] = os.path.join(self._folder(), name) if name else ""
        else:
            src = self.mut_input if page == "mutate" else self.fit_input
            path = src.entry.get_text().strip()
            stem, ext = os.path.splitext(path)
            self._auto[page] = f"{stem}_{'mut' if page == 'mutate' else 'fit'}{ext or '.pdb'}" if path else ""
        dst.entry.set_text(self._auto[page])

    # --------------------------------------------------------------- actions
    def page(self) -> str:
        return PAGES[self.notebook.get_current_page()]

    def set_page(self, name: str) -> None:
        """Show page ``name`` (one of PAGES)."""
        self.notebook.set_current_page(PAGES.index(name))

    def helix_options(self) -> dict:
        dna = self.na.get_active_id() == "dna"
        mode = self.partner_mode.get_active_id()
        partner = self.partner.get_text().strip() if mode == "explicit" else mode
        c1 = self.chain1.get_text().strip() or "A"
        c2 = self.chain2.get_text().strip() or "B"
        pairing = self.pairing.get_active_id() if mode != "none" and not dna else "wc"
        triplex = self.triplex.get_active_id() if mode != "none" and pairing == "wc" and not dna else "none"
        chains, start = (c1, c2), (int(self.start1.get_value()), int(self.start2.get_value()))
        if triplex != "none":
            chains += (self.chain3.get_text().strip() or "C",)
            start += (int(self.start3.get_value()),)
        return dict(sequence=self.seq.get_text(), partner=partner, chirality=self.chirality.get_active_id(),
                    chains=chains, start=start,
                    scheme=self.scheme.get_active_id() or None, terminals=self.terminals.get_active(),
                    hydrogens=self.hydrogens.get_active(), phosphate5=self.phosphate5.get_active(),
                    pairing=pairing, triplex=None if triplex == "none" else triplex,
                    third=self.third.get_text().strip() or "auto", na=self.na.get_active_id() or "rna")

    def chimera_options(self) -> dict:
        """The keyword arguments of :func:`mdatk.chimera.build_chimera` from the chimera page."""
        return dict(design=self.design.get_text(), na=self.chim_na.get_active_id() or "rna",
                    scheme=self.chim_scheme.get_active_id() or None, terminals=self.chim_terminals.get_active(),
                    hydrogens=self.chim_hydrogens.get_active(), phosphate5=self.chim_phosphate5.get_active(),
                    chains=self.chim_chains.get_text().strip() or None, link_partners=self.chim_link.get_active())

    def _show(self, text: str) -> None:
        self.report.get_buffer().set_text(text)

    def _output(self, chooser, source: str = "", page: str = "") -> Optional[str]:
        """The output file of ``page``; a file the window suggested (:meth:`_suggest`) that exists is replaced
        only when the user says so (the browse dialog asks the same of a file chosen there)."""
        out = chooser.entry.get_text().strip()
        if not out:
            self._show("Choose an output file.")
            return None
        if source and os.path.abspath(out) == os.path.abspath(source):
            self._show("The output must not overwrite the input file.")
            return None
        if page and out == self._auto.get(page) and os.path.exists(out) and not self._ask_replace(out):
            self._show(f"Nothing written: {out} exists. Choose another output file, or Write PDB again and "
                       "replace it.")
            return None
        return out

    def _ask_replace(self, path: str) -> bool:
        """Yes / No: replace ``path``, an existing file the window suggested as the output?"""
        dlg = Gtk.MessageDialog(transient_for=self, modal=True, message_type=Gtk.MessageType.QUESTION,
                                buttons=Gtk.ButtonsType.YES_NO, text=f"Replace {os.path.basename(path)}?")
        dlg.format_secondary_text(f"The suggested output file {path} exists already (an earlier build?). Yes "
                                  "replaces it; No writes nothing, so that you can choose another file.")
        dlg.set_default_response(Gtk.ResponseType.NO)
        selectable_text(dlg)
        ok = dlg.run() == Gtk.ResponseType.YES
        dlg.destroy()
        return ok

    def _input(self, chooser, what: str) -> Optional[str]:
        path = chooser.entry.get_text().strip()
        if not path or not os.path.isfile(path):
            self._show(f"Choose an existing {what} first.")
            return None
        return path

    def check_current(self) -> None:
        if self.page() == "helix":
            opts = self.helix_options()
            msgs = builder.check_helix(opts["sequence"], opts["partner"], opts["pairing"], opts["triplex"],
                                       opts["third"], na=opts["na"], chirality=opts["chirality"])
            self._show("\n".join(f"{level.upper()}: {text}" for level, text in msgs))
        elif self.page() == "chimera":  # the chain ids too, by the rule of the build (and of the planner step)
            opts = self.chimera_options()
            msgs = chimera.check_chimera(opts["design"], opts["na"], hydrogens=opts["hydrogens"],
                                         phosphate5=opts["phosphate5"], chains=opts["chains"],
                                         link_partners=opts["link_partners"])
            self._show("\n".join(f"{level.upper()}: {text}" for level, text in msgs))
        elif self.page() == "mutate":
            path = self._input(self.mut_input, "input PDB")
            if not path:
                return
            try:
                muts = builder.parse_mutations(self.mutations.get_text())
                s = pdbtools.read_pdb(path)
            except (OSError, ValueError) as exc:  # ValueError: a PDBError, or a file that is not text (UTF-8)
                self._show(f"ERROR: {exc}")
                return
            have = {(r.chain, r.resseq, r.icode): r for r in s.residues()}
            lines = []
            for m in muts:
                res = have.get((m.chain, m.resseq, m.icode))
                lines.append(f"{m.where} -> {m.base}: " + (f"{res.name}" if res else "NOT FOUND"))
            self._show("\n".join(lines))

    def run_current(self) -> None:
        if self.worker is not None:  # a job of the worker has not reported back yet (Write PDB is insensitive)
            return
        {"helix": self.run_helix, "chimera": self.run_chimera, "mutate": self.run_mutate,
         "fit": self.run_fit}[self.page()]()

    def _project(self):
        return self.host.project_path

    def _log(self, text: str) -> None:
        self.host.append_log(text)

    def _start(self, job, on_done, message: str) -> None:
        """Run ``job(reporter)`` in the window's worker with the progress bar and the Cancel button."""
        from .worker import Worker
        self._show(message)
        self.progress.set_fraction(0.0)
        self.progress.set_text("")
        self.progress.show()
        self.cancel_button.show()
        self.write_button.set_sensitive(False)
        self.worker = Worker(job, lambda _t: None, self._on_progress, on_done)
        self.worker.start()

    def _finish(self) -> None:
        """A background job has reported back: no progress bar, no Cancel, Write PDB again."""
        self.worker = None
        self.progress.hide()
        self.cancel_button.hide()
        self.write_button.set_sensitive(True)

    def run_helix(self) -> None:
        out = self._output(self.helix_out)
        if not out:
            return
        opts = self.helix_options()
        other = opts["pairing"] != "wc" or opts["triplex"] not in (None, "", "none")
        project = self._project()

        def job(_rep=None):
            notes = []
            kind = builder.helix_kind(opts["pairing"], opts["triplex"], opts["na"])
            title = f"Ideal {kind} {opts['chirality']}-{opts['na'].upper()} helix {opts['sequence'].strip()}"
            with logged(project, "build helix", title) as entry:
                text = builder.build_helix(notes=notes, **opts)
                with open(out, "w", encoding="utf-8") as fh:
                    fh.write(text)
                entry.files = [out]
                entry.summary = "\n".join(notes)
                entry.citations = keys_for(helix_resources(
                    opts["na"], opts["pairing"], opts["triplex"],
                    bool(builder.marked_hands(opts["sequence"], opts["partner"]))))
            return out, notes

        if other:  # the fitted pairings can take tens of seconds: build in the background
            from .worker import Worker
            self._show("Building the helix (other pairings take a few seconds per 10 nucleotides) …")
            self.progress.set_text("building the helix")
            self.progress.show()
            self.progress.pulse()
            self.write_button.set_sensitive(False)
            self.worker = Worker(job, lambda _t: None, lambda *_: self.progress.pulse(), self._on_helix_done)
            self.worker.start()
            return
        try:
            result = job()
        except (OSError, ValueError) as exc:
            self._show(f"ERROR: {exc}")
            return
        self._on_helix_done(result, None, None)

    def _on_helix_done(self, result, error, trace) -> None:
        self._finish()
        if error is not None:
            self._show(f"ERROR: {error}")
            return
        out, notes = result
        self._show("\n".join([f"Wrote {out}", ""] + notes))
        self._log(f"Structure builder: wrote {out}")

    def run_chimera(self) -> None:
        out = self._output(self.chim_out, page="chimera")
        if not out:
            return
        opts = self.chimera_options()
        try:
            what = chimera.describe(opts["design"], opts["na"])
        except builder.BuildError:  # the build fails inside the logged step with its own message, as in the CLI
            what = opts["design"].strip()
        project = self._project()

        def job(rep):
            notes = []
            with logged(project, "build chimera", f"Chimera {what}") as entry, _user_cancel(rep):
                text = chimera.build_chimera(notes=notes, progress=rep.progress, cancel=rep.cancel_event.is_set,
                                             **opts)
                with open(out, "w", encoding="utf-8") as fh:
                    fh.write(text)
                entry.files = [out]
                entry.summary = "\n".join([chimera_log_line(opts)] + notes)  # the design, then the notes
                entry.citations = keys_for(chimera_resources(chimera.nucleic_acids(opts["design"], opts["na"])))
            return out, notes

        self._start(job, self._on_chimera_done, f"Fitting the junctions of {what} (the design and its mirror "
                    "image, seconds per junction) …")

    def _on_chimera_done(self, result, error, trace) -> None:
        self._finish()
        if isinstance(error, Cancelled):
            self._show("Cancelled: the junction fit stopped, nothing was written.")
            return
        if error is not None:
            self._show(f"ERROR: {error}")
            return
        out, notes = result
        self._show("\n".join([f"Wrote {out}", ""] + notes))
        self._log(f"Structure builder: wrote {out}")

    def run_mutate(self) -> None:
        path = self._input(self.mut_input, "input PDB")
        if not path:
            return
        out = self._output(self.mut_out, path, page="mutate")
        if not out:
            return
        spec = self.mutations.get_text().strip()
        try:
            with logged(self._project(), "build mutate", f"Mutation of {os.path.basename(path)}: {spec}") as entry:
                text, notes = builder.mutate(path, spec, compensatory=self.compensatory.get_active(),
                                             wobble=self.wobble.get_active())
                with open(out, "w", encoding="utf-8") as fh:
                    fh.write(text)
                entry.files = [out]
                entry.summary = "\n".join(notes)
        except (OSError, ValueError) as exc:
            self._show(f"ERROR: {exc}")
            return
        self._show("\n".join([f"Wrote {out}", ""] + notes))
        self._log(f"Structure builder: wrote {out}")

    def run_fit(self) -> None:
        if self.worker is not None and self.worker.running:
            return
        path = self._input(self.fit_input, "model PDB")
        mpath = path and self._input(self.fit_map, "density map")
        if not path or not mpath:
            return
        out = self._output(self.fit_out, path, page="fit")
        if not out:
            return
        resolution, search, step = self.resolution.get_value(), self.search.get_active_id(), self.step.get_value()
        project = self._project()

        def job(rep):
            title = f"Rigid-body fit of {os.path.basename(path)} into {os.path.basename(mpath)}"
            with logged(project, "build fit", title) as entry, _user_cancel(rep):
                text, cc, notes = builder.fit_to_map(
                    path, mpath, resolution, search, step, progress=rep.progress,
                    cancelled=lambda: rep.cancel_event.is_set())
                with open(out, "w", encoding="utf-8") as fh:
                    fh.write(text)
                entry.files = [out]
                entry.summary = "\n".join(notes)
            return out, cc, notes

        self._start(job, self._on_fit_done, f"Fitting {os.path.basename(path)} into {os.path.basename(mpath)} …")

    def _on_progress(self, fraction: float, message: str) -> None:
        self.progress.set_fraction(fraction)
        self.progress.set_text(message)

    def _on_fit_done(self, result, error, trace) -> None:
        self._finish()
        if isinstance(error, Cancelled):
            self._show("Cancelled: the density fit stopped, nothing was written.")
            return
        if error is not None:
            self._show(f"ERROR: {error}")
            return
        out, cc, notes = result
        self._show("\n".join([f"Wrote {out} (CC {cc:.3f})", ""] + notes))
        self._log(f"Structure builder: wrote {out} (density fit CC {cc:.3f})")

    def _cancel(self) -> None:
        if self.worker is not None and self.worker.running:
            self.worker.cancel()
