"""Messy PDB inputs for the PDB hygiene tests, made from MDATK's structure builder (D and L, RNA and DNA): several
models, alternate locations, waters / ions / ligands, modified nucleotides, missing atoms and hydrogens, PDB v2
atom names, 5'-phosphates and LINK records."""

import math

from mdatk import builder, pdbtools


def helix(seq="GGCAUC", hand="D", na="rna", hydrogens=False, phosphate5=False, partner="auto", scheme=None):
    return builder.build_helix(seq, partner=partner, chirality=hand, hydrogens=hydrogens, phosphate5=phosphate5,
                               na=na, scheme=scheme)


def structure(text):
    return pdbtools.read_pdb(text)


def residue(s, chain, num):
    return next(r for r in s.residues() if r.chain == chain and r.resseq == num)


def atom(res, name):
    return next(a for a in res.atoms if a.name == name)


def moved(a, dx=0.0, dy=0.0, dz=0.0, occupancy=None, alt=None, name=None):
    x, y, z = a.xyz
    tail = a.tail[:3] + f"{x + dx:8.3f}{y + dy:8.3f}{z + dz:8.3f}" + (
        f"{occupancy:6.2f}" if occupancy is not None else a.tail[27:33]) + a.tail[33:]
    return pdbtools.Atom(a.record, name or a.name, alt if alt is not None else a.alt, tail, a.element)


def hetatm(name, resname, chain, num, xyz, element):
    line = (f"HETATM    1 {name:<4s} {resname:>3s} {chain}{num:>4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
            f"  1.00 20.00          {element:>2s}")
    return line


def text_of(s):
    return pdbtools.write_pdb(s, strip_conect=True)


def add_lines(text, lines, where="end"):
    body = [ln for ln in text.splitlines() if ln.strip() != "END"]
    if where == "header":
        return "\n".join(lines + body + ["END"]) + "\n"
    return "\n".join(body + lines + ["END"]) + "\n"


def two_models(text, shift=5.0):
    """The structure as model 1 and, moved by ``shift`` Å along x, as model 2."""
    lines = text.splitlines()
    first = next(k for k, ln in enumerate(lines) if ln.startswith(("ATOM", "HETATM")))
    header = [ln for ln in lines[:first] if not ln.startswith("MODEL")]
    atoms = [ln for ln in lines if ln.startswith(("ATOM", "HETATM", "TER"))]
    second = []
    for ln in atoms:
        if ln.startswith(("ATOM", "HETATM")):
            x = float(ln[30:38]) + shift
            ln = ln[:30] + f"{x:8.3f}" + ln[38:]
        second.append(ln)
    models = ["MODEL        1"] + atoms + ["ENDMDL", "MODEL        2"] + second + ["ENDMDL", "END"]
    return "\n".join(header + models) + "\n"


def with_altlocs(text, chain="A", num=2, shift=0.6, occupancy_a=0.6):
    """Residue chain:num modelled twice: label A (occupancy ``occupancy_a``) as built, label B moved."""
    s = structure(text)
    res = residue(s, chain, num)
    a = [moved(x, occupancy=occupancy_a, alt="A") for x in res.atoms]
    b = [moved(x, dx=shift, occupancy=round(1.0 - occupancy_a, 2), alt="B") for x in res.atoms]
    res.atoms = a + b
    return text_of(s)


def with_solvent(text):
    """A water, an Mg2+ with a LINK record to an OP1, a Mn2+, and two ligands (glycerol, sulphate)."""
    s = structure(text)
    res = residue(s, "A", 2)
    op1 = atom(res, "OP1").xyz
    mg = (op1[0] + 2.1, op1[1], op1[2])
    lines = [hetatm("O", "HOH", "A", 101, (20.0, 0.0, 0.0), "O"),
             hetatm("O", "HOH", "A", 102, (21.0, 3.0, 0.0), "O"),
             hetatm("MG", "MG", "A", 201, mg, "MG"),
             hetatm("MN", "MN", "A", 202, (25.0, 0.0, 0.0), "MN"),
             hetatm("C1", "GOL", "A", 301, (30.0, 0.0, 0.0), "C"),
             hetatm("O1", "GOL", "A", 301, (31.4, 0.0, 0.0), "O"),
             hetatm("S", "SO4", "A", 302, (35.0, 0.0, 0.0), "S"),
             hetatm("O1", "SO4", "A", 302, (36.5, 0.0, 0.0), "O")]
    out = add_lines(text_of(s), ["TER"] + lines)
    link = pdbtools.link_line(pdbtools.LinkAtom("OP1", res.name, "A", 2), pdbtools.LinkAtom("MG", "MG", "A", 201),
                              2.1)
    return add_lines(out, [link], "header")


def to_psu(res):
    """A uridine relabelled as pseudouridine would be modelled on the same ring positions (inverse of the
    conversion's relabelling; elements swapped where the ring atom's element differs)."""
    back = {"N1": ("C5", "C"), "C2": ("C4", "C"), "O2": ("O4", "O"), "C4": ("C2", "C"), "O4": ("O2", "O"),
            "C5": ("N1", "N")}
    for a in res.atoms:
        if a.name in back:
            a.name, a.element = back[a.name]
    res.name = "PSU"


def with_modifications(text):
    """D-RNA: A:2 (G) as OMG with its 2'-O-methyl, A:5 (U) as PSU, A:6 (C) as 5MC, B:2 (A) as 1MA; returns
    the text."""
    s = structure(text)
    g = residue(s, "A", 2)
    o2, c2 = atom(g, "O2'").xyz, atom(g, "C2'").xyz
    d = [o2[k] - c2[k] for k in range(3)]
    n = math.sqrt(sum(v * v for v in d))
    cm2 = tuple(o2[k] + 1.42 * d[k] / n for k in range(3))
    g.atoms.append(moved(atom(g, "O2'"), name="CM2", dx=cm2[0] - o2[0], dy=cm2[1] - o2[1], dz=cm2[2] - o2[2]))
    g.atoms[-1].element = "C"
    g.name = "OMG"
    to_psu(residue(s, "A", 5))
    c = residue(s, "A", 6)
    c5 = atom(c, "C5")
    c.atoms.append(moved(c5, name="CM5", dx=1.0, dy=1.0))
    c.atoms[-1].element = "C"
    c.name = "5MC"
    a = residue(s, "B", 2)
    a.atoms.append(moved(atom(a, "N1"), name="CM1", dx=1.2, dy=0.6))
    a.atoms[-1].element = "C"
    a.name = "1MA"
    for res in (g, residue(s, "A", 5), c, a):
        for x in res.atoms:
            x.record = "HETATM"
    return text_of(s)


def without_atoms(text, removals):
    """``removals``: [(chain, number, atom names)]."""
    s = structure(text)
    for chain, num, names in removals:
        res = residue(s, chain, num)
        res.atoms = [a for a in res.atoms if a.name not in names]
    return text_of(s)


def old_names(text):
    """PDB v2 spellings: O1P / O2P, '*' for the prime, 1H5' / 2H5' (and HO2' as 2HO*)."""
    table = {"OP1": "O1P", "OP2": "O2P", "H5'": "1H5*", "H5''": "2H5*", "HO2'": "2HO*", "H2'": "1H2*"}
    s = structure(text)
    for res in s.residues():
        for a in res.atoms:
            a.name = table.get(a.name, a.name.replace("'", "*"))
    return text_of(s)


def drop_some_hydrogens(text, every=3):
    s = structure(text)
    k = 0
    for res in s.residues():
        keep = []
        for a in res.atoms:
            if pdbtools.is_hydrogen(a, res.name):
                k += 1
                if k % every == 0:
                    continue
            keep.append(a)
        res.atoms = keep
    return text_of(s)
