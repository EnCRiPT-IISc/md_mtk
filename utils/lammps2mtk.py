#!/usr/bin/env python3
"""Convert a LAMMPS simulation set-up into the three MD-MTK input files.

usage: lammps2mtk.py <LAMMPS input file> [--input FILE.json] [--config FILE.json]
                                         [--forcefield FILE.json]

The LAMMPS input file (the script given to LAMMPS, e.g. in.lmp) must contain a read_data
command; the data file it names is looked up relative to the input file. Three files are
written, replacing files of the same name:
    input.json   forcefield.json   config.json
in the folder the script is run in. Each name can be changed with the option of that
file (short forms -i, -c, -f); it must end in .json and may include a folder, which
must exist. The three names must differ. The input file refers to the other two by
their path relative to its own folder, because MD-MTK reads them from the folder it
is run in. Note that the program bin/simulate always reads a file named input.json;
an input file of another name is for a driver that passes the name to init. The
energy log of a run is named after the configuration file (sim.<name>.log).
Below, the three files are called by their default names.

Conditions: units real or metal (energies in metal units are converted to kcal/mol),
boundary p p p, a cubic orthogonal box.

Read from the input file (files named by "include" are read too, and simple variables
such as "variable Ow equal 4" are substituted):
  atom_style, mass, set type N charge q
  pair_style, pair_coeff, pair_modify mix
  bond_style, bond_coeff, angle_style, angle_coeff, dihedral_style, dihedral_coeff,
  improper_style, improper_coeff
  fix shake / fix rattle            rigid three-site water
  neighbor, timestep, run, run_style respa, velocity ... create, thermo, dump,
  kspace_style                      for input.json
Read from the data file: box, Masses, Atoms, Bonds, Angles, Dihedrals, Impropers and the
coefficient sections. As in LAMMPS, a command that comes after read_data replaces what
the data file gave.

config.json
  "Box length", "Positions" (type, x, y, z in the order of the LAMMPS atom IDs; IDs that
  are not 1..N are renumbered), "Bonds", "Angles", "Dihedrals", "Impropers" (type followed
  by the atoms, in the LAMMPS order) and "Rigid waters" (template, O, H1, H2).

forcefield.json
  "Atom type"       name, mass and charge of each LAMMPS atom type, in that order. MD-MTK
                    has one charge per type, so all atoms of a type must carry the same.
                    The name of every type is asked for on standard input. Where the
                    LAMMPS files suggest one (a comment in the Masses section, a variable
                    used as type number such as ${Ow}, "dump_modify ... element") it is
                    offered in brackets and an empty answer accepts it.
  "Pair potential"  one entry for every pair of types:
                      lj/cut, lj/cut/coul/long   -> lj        (epsilon, sigma)
                      lj/mdf                     -> lj/mdf
                      buck, buck/coul/long       -> buck      (A, rho, C)
                      buck/mdf                   -> buck/mdf
                      no short-range term, or one with zero strength -> coul
                    hybrid and hybrid/overlay are understood. MD-MTK always adds the
                    Ewald real-space term from the charges.
                      sw (Stillinger-Weber)      -> sw2, see below
                    Left out when there is none (pair_style tersoff).
  "Three-body potential"  from pair_style sw (style sw3) and pair_style tersoff, see below
  "Bond potential"      harmonic
  "Angle potential"     harmonic, cosine/squared
  "Dihedral potential"  opls
  "Improper potential"  distance, cvff with n = 2 (as cvff_2)
  "Rigid water"     from fix shake or fix rattle: a water molecule is an angle of a
                    constrained type whose two bonds are of a constrained type. Its bonds
                    and angle leave "Bonds" and "Angles"; bond and angle types that are
                    left without terms are dropped and the others renumbered.

pair_style sw
  "pair_coeff * * file element ..." names the potential file (looked up relative to the
  input file) and one element per atom type. The elements are offered as type names.
  MD-MTK has the Stillinger-Weber form of mW water only, so the file must fit it:
    - a = 1.8, A = 7.049556277, B = 0.6022245584, p = 4, q = 0 for every pair; each
      pair becomes {"pair_style": "sw2", "epsilon", "sigma"} in "Pair potential"
      (the two-body term);
    - at most one element with a three-body term (lambda not zero in its entry
      "X X X"), with gamma = 1.2 and costheta0 = -1/3; it becomes
      {"style": "sw3", "Elements": [X, X, X], "lambda"} in "Three-body potential"
      (epsilon and sigma are those of its sw2 pair);
    - lambda = 0 in every entry with another element.
  The two-body term of a pair i-j is read from the entry "i j j", as LAMMPS does; the
  entries "i j j" and "j i i" must agree. sw cannot be combined with other pair styles.

pair_style tersoff
  "pair_coeff * * file element ..." as for sw. Every entry of the potential file whose
  three elements are in use becomes one entry of "Three-body potential":
    {"style": "tersoff", "Elements": [i, j, k], "m", "gamma", "lambda3", "c", "d",
     "costheta0", "n", "beta", "lambda2", "B", "cutoff_R", "cutoff_D", "lambda1", "A"}
  with A and B converted to kcal/mol. There is no "Pair potential" section. m must be
  1 or 3. tersoff cannot be combined with other pair styles, and the variants
  (tersoff/mod, tersoff/zbl, ...) are not supported.

input.json
  "Forcefield file", "Config file"   forcefield.json and config.json
  "Cutoff distance", "MDF distance"  from pair_style (the MDF distance only with an
                                     .../mdf style); with pair_style sw the largest
                                     a*sigma of the pairs, with pair_style tersoff
                                     the largest R + D
  "Neighbor list skin"               neighbor; the LAMMPS default (2.0) if absent
  "Timestep"                         timestep, in fs; the LAMMPS default (1 fs) if absent
  "Number of timesteps"              sum of the run commands; 0 if there is none
  "respa"                            run_style respa N n1 ...: "loop factors" are n1 ...,
                                     "levels" those of bond, angle, dihedral, improper,
                                     pair and kspace, with the LAMMPS defaults for the
                                     ones not given. Left out without run_style respa.
  "Temperature", "Random number seed"  velocity ... create T seed. Without it: the
                                     temperature of the first fix with a "temp" keyword,
                                     else 300 with a warning; seed 12345.
  "Print frequency"                  thermo; 0 if absent (MD-MTK then writes no energies)
  "Dump frequency"                   interval of the first dump command; 0 if absent.
                                     MD-MTK does not read this key yet.
  "kspace"                           false only if LAMMPS has neither kspace_style nor a
                                     .../coul/long pair style
"""
import argparse
import math
import os
import re
import sys

EV_TO_KCAL = 23.060548          # 1 eV in kcal/mol, for units metal

# column of the atom type and of x in an Atoms line (0-based), and of the charge if any
ATOM_STYLES = {
    "full":      {"type": 2, "x": 4, "q": 3},
    "charge":    {"type": 1, "x": 3, "q": 2},
    "molecular": {"type": 2, "x": 3, "q": None},
    "bond":      {"type": 2, "x": 3, "q": None},
    "angle":     {"type": 2, "x": 3, "q": None},
    "atomic":    {"type": 1, "x": 2, "q": None},
}

# section of the data file -> (key in config.json, number of atoms in one term)
BONDED = {"Bonds": ("Bonds", 2), "Angles": ("Angles", 3),
          "Dihedrals": ("Dihedrals", 4), "Impropers": ("Impropers", 4)}

SECTIONS = {"Masses", "Atoms", "Velocities", "Bonds", "Angles", "Dihedrals", "Impropers",
            "Pair Coeffs", "PairIJ Coeffs", "Bond Coeffs", "Angle Coeffs", "Dihedral Coeffs",
            "Improper Coeffs", "BondBond Coeffs", "BondAngle Coeffs", "MiddleBondTorsion Coeffs",
            "EndBondTorsion Coeffs", "AngleTorsion Coeffs", "AngleAngleTorsion Coeffs",
            "BondBond13 Coeffs", "AngleAngle Coeffs", "Atom Type Labels", "Bond Type Labels",
            "Angle Type Labels", "Dihedral Type Labels", "Improper Type Labels"}

# LAMMPS pair (sub-)style -> (MD-MTK style, parameter names, has the Coulomb term itself)
PAIR_STYLES = {
    "lj/cut":           ("lj", ("epsilon", "sigma"), False),
    "lj/cut/coul/long": ("lj", ("epsilon", "sigma"), True),
    "lj/mdf":           ("lj/mdf", ("epsilon", "sigma"), False),
    "buck":             ("buck", ("A", "rho", "C"), False),
    "buck/coul/long":   ("buck", ("A", "rho", "C"), True),
    "buck/mdf":         ("buck/mdf", ("A", "rho", "C"), False),
    "coul/long":        (None, (), True),
    "sw":               (None, (), False),      # handled by Converter.set_sw
    "tersoff":          (None, (), False),      # handled by Converter.set_tersoff
}
MANYBODY_STYLES = ("sw", "tersoff")             # read from a potential file, used alone
# Stillinger-Weber constants that MD-MTK fixes (styles sw2 and sw3): name -> (value, column
# in an entry of the potential file, counted after the three elements)
SW_PAIR_CONSTANTS = {"a": (1.8, 2), "A": (7.049556277, 6), "B": (0.6022245584, 7),
                     "p": (4.0, 8), "q": (0.0, 9)}
SW_TRIPLET_CONSTANTS = {"gamma": (1.2, 4), "costheta0": (-1.0 / 3.0, 5)}
# numbers of an entry of a tersoff potential file, in order, under their MD-MTK names
TERSOFF_PARAMETERS = ("m", "gamma", "lambda3", "c", "d", "costheta0", "n", "beta", "lambda2", "B",
                      "cutoff_R", "cutoff_D", "lambda1", "A")
# parameters that are energies (times a power of length) and scale with the energy unit
ENERGY_PARAMETERS = {"epsilon", "A", "C", "k", "K", "K1", "K2", "K3", "K4"}

# bonded styles: LAMMPS style -> (MD-MTK style, names of the LAMMPS coefficients in order)
BOND_STYLES = {"harmonic": ("harmonic", ("k", "r0"))}
ANGLE_STYLES = {"harmonic": ("harmonic", ("k", "theta0")),
                "cosine/squared": ("cosine/squared", ("k", "theta0"))}
DIHEDRAL_STYLES = {"opls": ("opls", ("K1", "K2", "K3", "K4"))}
IMPROPER_STYLES = {"distance": ("distance", ("K2", "K4")),
                   "cvff": ("cvff_2", ("K", "d", "n"))}
BONDED_KINDS = {
    "bond":     {"styles": BOND_STYLES, "section": "Bond Coeffs", "key": "Bond potential", "tag": "bond_style"},
    "angle":    {"styles": ANGLE_STYLES, "section": "Angle Coeffs", "key": "Angle potential", "tag": "angle_style"},
    "dihedral": {"styles": DIHEDRAL_STYLES, "section": "Dihedral Coeffs", "key": "Dihedral potential",
                 "tag": "dihedral_style"},
    "improper": {"styles": IMPROPER_STYLES, "section": "Improper Coeffs", "key": "Improper potential",
                 "tag": "improper_style"},
}

def stop(message):
    sys.exit(f"lammps2mtk: {message}")


# ── reading the two LAMMPS files ───────────────────────────────────────────────────────
def read_input(path, seen=None):
    """Commands of a LAMMPS input file as (words, comment), with included files in place."""
    seen = seen or set()
    real = os.path.realpath(path)
    if real in seen:
        stop(f"{path} includes itself")
    seen.add(real)
    try:
        f = open(path)
    except OSError as err:
        stop(f"cannot read {path}: {err.strerror}")
    commands, pending = [], ""
    with f:
        for raw in f:
            text, _, comment = raw.partition("#")
            text = (pending + text).strip()
            pending = ""
            if text.endswith("&"):              # continuation line
                pending = text[:-1] + " "
                continue
            words = text.split()
            if not words:
                continue
            if words[0] == "include" and len(words) > 1:
                commands += read_input(os.path.join(os.path.dirname(path), words[1]), seen)
            else:
                commands.append((words, comment.strip()))
    return commands


def read_data(path):
    """Return the header lines and {section: (comment after its name, [(text, comment)])}."""
    header, sections = [], {}
    current = None
    try:
        f = open(path)
    except OSError as err:
        stop(f"cannot read the data file {path}: {err.strerror}")
    with f:
        next(f, None)                       # the first line is a title
        for raw in f:
            text, _, comment = raw.partition("#")
            text = text.strip()
            if not text:
                continue
            if text in SECTIONS:
                current = text
                sections[current] = (comment.strip(), [])
            elif current is None:
                header.append(text)
            else:
                sections[current][1].append((text, comment.strip()))
    return header, sections


def box_length(header):
    bounds = {}
    for line in header:
        words = line.split()
        if line.endswith("xy xz yz"):
            if any(float(w) != 0.0 for w in words[:3]):
                stop("the box is triclinic; MD-MTK needs a cubic box")
        elif len(words) == 4 and words[2].endswith("lo") and words[3].endswith("hi"):
            bounds[words[2][0]] = float(words[1]) - float(words[0])
    if sorted(bounds) != ["x", "y", "z"]:
        stop("box bounds (xlo xhi, ylo yhi, zlo zhi) not found in the data file")
    lengths = [bounds[d] for d in "xyz"]
    if max(lengths) - min(lengths) > 1.0e-6 * max(lengths):
        stop(f"the box is not cubic ({lengths[0]:.6f} x {lengths[1]:.6f} x {lengths[2]:.6f}); "
             "MD-MTK needs a cubic box")
    return lengths[0]


def header_count(header, what):
    for line in header:
        words = line.split()
        if len(words) >= 2 and " ".join(words[1:]) == what:
            return int(words[0])
    return 0


def integer(word, what):
    try:
        return int(word)
    except ValueError:
        stop(f"{what} '{word}' is not a number (type labels are not supported)")


def number(word, what):
    try:
        return float(word)
    except ValueError:
        stop(f"{what}: '{word}' is not a number")


def type_range(word, ntypes, what):
    """Types named by N, *, N*, *N or M*N."""
    if "*" in word:
        lo, _, hi = word.partition("*")
        lo = integer(lo, what) if lo else 1
        hi = integer(hi, what) if hi else ntypes
    else:
        lo = hi = integer(word, what)
    if lo < 1 or hi > ntypes:
        stop(f"{what} '{word}' is outside 1..{ntypes}")
    return range(lo, hi + 1)


# ── the conversion ─────────────────────────────────────────────────────────────────────
class Converter:
    def __init__(self, input_file):
        self.input_file = input_file
        self.forcefield_name = "forcefield.json"   # as written in the MD-MTK input file
        self.config_name = "config.json"
        self.notes = []
        self.variables = {}
        self.units = "lj"
        self.atom_style = "atomic"
        self.data_file = None
        self.ntypes = 0
        self.atoms = {}                   # LAMMPS ID -> [type, x, y, z, charge]
        self.terms = {}                   # "Bonds" ... -> [[type, atoms...]]
        self.masses = {}
        self.charges = {}                 # per type, from "set type"
        self.names = [{}, {}, {}]         # candidates per type: Masses comment, variable, element list
        self.pair_style = []              # [(sub-style, [arguments])]
        self.pair_hybrid = None           # None, "hybrid" or "hybrid/overlay"
        self.pair_mix = "geometric"
        self.pair_short = {}              # (i, j) -> (LAMMPS style, [coefficients])
        self.pair_coulomb = set()         # pairs with a Coulomb term
        self.sw = None                    # pair_style sw: (i, j) -> (MD-MTK style, {parameter: value})
        self.threebody = None             # pair_style sw, tersoff: [(style, (i, j, k), {parameter: value})]
        self.file_cutoff = None           # cutoff that follows from the potential file of sw or tersoff
        self.bonded_style = {kind: None for kind in BONDED_KINDS}
        self.bonded_coeff = {kind: {} for kind in BONDED_KINDS}   # type -> (LAMMPS style, [coefficients])
        self.shake = None                 # (bond types, angle types)
        # for input.json
        self.skin = None
        self.timestep = None
        self.nsteps = 0
        self.respa = None                 # (loop factors, {keyword: level})
        self.temperature = None
        self.fix_temperature = None
        self.seed = None
        self.thermo = 0
        self.dump = None
        self.kspace = False

    def note(self, text):
        if text not in self.notes:
            self.notes.append(text)

    # variables ------------------------------------------------------------------------
    def substitute(self, word):
        def value(match):
            name = match.group(1) or match.group(2)
            if name not in self.variables:
                stop(f"variable '{name}' is used in '{word}' but not defined by a simple 'variable' command")
            return self.variables[name]
        return re.sub(r"\$\{(\w+)\}|\$(\w)", value, word)

    def type_name_hint(self, raw_word, types):
        """A type given as ${Name}: remember the variable name for that type."""
        match = re.fullmatch(r"\$\{(\w+)\}|\$(\w)", raw_word)
        if match and len(types) == 1:
            self.names[1].setdefault(types[0], match.group(1) or match.group(2))

    # the input file -------------------------------------------------------------------
    def run(self):
        commands = read_input(self.input_file)
        if not any(raw[0] == "read_data" and len(raw) > 1 for raw, _ in commands):
            stop(f"no read_data command in {self.input_file}; it is needed to find the data file")
        for raw, comment in commands:
            command = raw[0]
            if command == "variable":
                if len(raw) >= 4 and raw[2] in ("equal", "index", "string"):
                    self.variables[raw[1]] = " ".join(self.substitute(w) for w in raw[3:]).strip("\"'")
                continue
            words = [self.substitute(w) for w in raw]
            rest = words[1:]
            handler = getattr(self, "cmd_" + command, None)
            if handler:
                handler(rest, raw[1:], comment)

    def cmd_units(self, rest, raw, comment):
        self.units = rest[0]
        if self.units not in ("real", "metal"):
            stop(f"units {self.units}: only real and metal are supported")

    def cmd_boundary(self, rest, raw, comment):
        if rest[:3] != ["p", "p", "p"]:
            stop(f"boundary {' '.join(rest)}: MD-MTK is periodic in all three directions")

    def cmd_atom_style(self, rest, raw, comment):
        self.atom_style = rest[0]
        if self.atom_style not in ATOM_STYLES:
            stop(f"atom style '{self.atom_style}' is not supported "
                 f"(supported: {', '.join(sorted(ATOM_STYLES))})")

    def cmd_special_bonds(self, rest, raw, comment):
        values = [w for w in rest if re.fullmatch(r"[-+0-9.eE]+", w)]
        if any(float(v) != 0.0 for v in values) or any(w in rest for w in ("amber", "charmm", "dreiding")):
            self.note(f"WARNING: special_bonds {' '.join(rest)}: MD-MTK leaves out 1-2, 1-3 and 1-4 pairs "
                      "completely (all factors zero)")

    def cmd_read_data(self, rest, raw, comment):
        if self.data_file is not None:
            stop("more than one read_data command")
        if self.units == "lj":
            stop("the units command is missing before read_data (LAMMPS would use units lj)")
        self.data_file = os.path.join(os.path.dirname(self.input_file), rest[0])
        header, sections = read_data(self.data_file)
        self.box = box_length(header)
        self.ntypes = header_count(header, "atom types")
        self.ntypes_bonded = {kind: header_count(header, f"{kind} types") for kind in BONDED_KINDS}

        if "Atoms" not in sections:
            stop(f"no Atoms section in {self.data_file}")
        hint, lines = sections["Atoms"]
        if hint and hint.split()[0] != self.atom_style:
            self.note(f"WARNING: the input file says atom_style {self.atom_style}, the data file "
                      f"'Atoms # {hint.split()[0]}'; {self.atom_style} was used")
        col = ATOM_STYLES[self.atom_style]
        for text, _ in lines:
            w = text.split()
            if len(w) < col["x"] + 3:
                stop(f"Atoms line too short for atom style '{self.atom_style}': {text}")
            aid = integer(w[0], "atom ID")
            if aid in self.atoms:
                stop(f"atom ID {aid} appears twice")
            q = float(w[col["q"]]) if col["q"] is not None else 0.0
            self.atoms[aid] = [integer(w[col["type"]], "atom type"),
                               float(w[col["x"]]), float(w[col["x"] + 1]), float(w[col["x"] + 2]), q]

        for section, (key, n) in BONDED.items():
            rows = []
            for text, _ in sections.get(section, ("", []))[1]:
                w = text.split()
                if len(w) < n + 2:
                    stop(f"{section} line too short: {text}")
                term = [integer(w[1], f"{section} type")]
                for word in w[2:2 + n]:
                    aid = integer(word, "atom ID")
                    if aid not in self.atoms:
                        stop(f"{section}: atom {aid} is not in the Atoms section")
                    term.append(aid)
                rows.append(term)
            self.terms[key] = rows

        for text, comment in sections.get("Masses", ("", []))[1]:
            w = text.split()
            t = integer(w[0], "atom type")
            self.masses[t] = number(w[1], "mass")
            if comment:
                self.names[0][t] = comment.split()[0]

        # coefficients given in the data file
        for text, _ in sections.get("Pair Coeffs", ("", []))[1]:
            w = text.split()
            self.set_pair(w[0], w[0], w[1:])
        for text, _ in sections.get("PairIJ Coeffs", ("", []))[1]:
            w = text.split()
            self.set_pair(w[0], w[1], w[2:])
        for kind, info in BONDED_KINDS.items():
            hint, lines = sections.get(info["section"], ("", []))
            if lines and self.bonded_style[kind] is None and hint:
                self.bonded_style[kind] = hint.split()[0]
            for text, _ in lines:
                w = text.split()
                self.set_bonded(kind, w[0], w[1:])

    def cmd_mass(self, rest, raw, comment):
        types = list(type_range(rest[0], self.ntypes, "atom type in mass"))
        self.type_name_hint(raw[0], types)
        for t in types:
            self.masses[t] = number(rest[1], "mass")

    def cmd_set(self, rest, raw, comment):
        if "charge" not in rest:
            return
        if rest[0] != "type" or rest[2] != "charge":
            self.note(f"WARNING: 'set {' '.join(rest)}' was ignored; only 'set type N charge q' is understood")
            return
        types = list(type_range(rest[1], self.ntypes, "atom type in set"))
        self.type_name_hint(raw[1], types)
        for t in types:
            self.charges[t] = number(rest[3], "charge")

    def cmd_dump_modify(self, rest, raw, comment):
        if "element" in rest:
            first = rest.index("element") + 1
            for t, name in enumerate(rest[first:first + self.ntypes], start=1):
                if re.fullmatch(r"[A-Za-z]\w*", name):
                    self.names[2][t] = name

    # pair interactions ----------------------------------------------------------------
    def cmd_pair_style(self, rest, raw, comment):
        self.pair_hybrid = rest[0] if rest[0] in ("hybrid", "hybrid/overlay") else None
        words = rest[1:] if self.pair_hybrid else rest
        self.pair_style = []
        for w in words:
            if re.fullmatch(r"[-+]?[0-9.]+([eE][-+]?[0-9]+)?", w):
                if not self.pair_style:
                    stop(f"pair_style {' '.join(rest)}: a style name is expected first")
                self.pair_style[-1][1].append(float(w))
            else:
                if w not in PAIR_STYLES:
                    stop(f"pair style '{w}' is not supported (supported: {', '.join(sorted(PAIR_STYLES))})")
                self.pair_style.append((w, []))
        self.pair_short, self.pair_coulomb = {}, set()
        self.sw, self.threebody, self.file_cutoff = None, None, None
        for name in MANYBODY_STYLES:
            if name in [n for n, _ in self.pair_style] and (self.pair_hybrid or len(self.pair_style) > 1):
                stop(f"pair_style {name} cannot be combined with other pair styles")

    def cmd_pair_modify(self, rest, raw, comment):
        for key, value in zip(rest, rest[1:]):
            if key == "mix":
                if value not in ("geometric", "arithmetic"):
                    stop(f"pair_modify mix {value} is not supported")
                self.pair_mix = value
            elif key == "tail" and value == "yes":
                self.note("NOTE: pair_modify tail yes: MD-MTK has no long-range correction for the "
                          "dispersion energy; use 'tail no' in LAMMPS when comparing energies")
            elif key == "shift" and value == "yes":
                self.note("WARNING: pair_modify shift yes: MD-MTK does not shift the pair energy")

    def cmd_pair_coeff(self, rest, raw, comment):
        if self.data_file is None:
            stop("pair_coeff comes before read_data")
        if self.pair_style and self.pair_style[0][0] == "sw":
            self.set_sw(rest)
            return
        if self.pair_style and self.pair_style[0][0] == "tersoff":
            self.set_tersoff(rest)
            return
        for word, r in zip(rest[:2], raw[:2]):
            self.type_name_hint(r, list(type_range(word, self.ntypes, "atom type in pair_coeff")))
        self.set_pair(rest[0], rest[1], rest[2:])

    def set_pair(self, word_i, word_j, args):
        if not self.pair_style:
            stop("pair coefficients are given before pair_style")
        if self.pair_hybrid:
            if not args or args[0] not in PAIR_STYLES:
                stop(f"pair_coeff {word_i} {word_j}: a sub-style of the hybrid pair style is expected")
            style, args = args[0], args[1:]
            if style not in [s for s, _ in self.pair_style]:
                stop(f"pair_coeff {word_i} {word_j} {style}: this sub-style is not in pair_style")
        else:
            style = self.pair_style[0][0]
        mdmtk, names, coulomb = PAIR_STYLES[style]
        if mdmtk and len(args) < len(names):
            stop(f"pair_coeff {word_i} {word_j} {style}: {len(names)} coefficients expected "
                 f"({', '.join(names)})")
        if mdmtk and len(args) > len(names):
            self.note(f"WARNING: pair_coeff {word_i} {word_j} {style}: the cutoffs given for this pair "
                      "were ignored; MD-MTK has one cutoff for all pairs")
        coeffs = [number(a, f"pair_coeff {word_i} {word_j}") for a in args[:len(names)]]
        for i in type_range(word_i, self.ntypes, "atom type in pair_coeff"):
            for j in type_range(word_j, self.ntypes, "atom type in pair_coeff"):
                if "*" in word_i + word_j and i > j:
                    continue
                pair = (min(i, j), max(i, j))
                if coulomb:
                    self.pair_coulomb.add(pair)
                if mdmtk:
                    old = self.pair_short.get(pair)
                    if self.pair_hybrid == "hybrid/overlay" and old and old[0] != style:
                        stop(f"types {pair[0]} and {pair[1]} have two short-range terms ({old[0]} and "
                             f"{style}); MD-MTK has one per pair")
                    self.pair_short[pair] = (style, coeffs)

    def potential_file(self, style, rest, nnumbers):
        """'pair_coeff * * file element ...' of a many-body style: the element of each
        atom type, the path of the potential file and its entries, {(e1, e2, e3): numbers}."""
        if len(rest) < 3 or rest[0] != "*" or rest[1] != "*":
            stop(f"pair_style {style}: 'pair_coeff * * file element ...' is expected")
        elements = rest[3:]
        if len(elements) != self.ntypes:
            stop(f"pair_coeff * * {rest[2]}: {self.ntypes} elements expected, one per atom type")
        if "NULL" in elements:
            stop(f"pair_style {style}: the element NULL (a type without this potential) is not supported")
        for t, element in enumerate(elements, start=1):
            self.names[2].setdefault(t, element)

        # entries of three elements and nnumbers numbers, which may run over several lines
        path = os.path.join(os.path.dirname(self.input_file), rest[2])
        try:
            with open(path) as f:
                words = [w for line in f for w in line.partition("#")[0].split()]
        except OSError as err:
            stop(f"cannot read the potential file {path}: {err.strerror}")
        size = nnumbers + 3
        if len(words) % size:
            stop(f"{path}: every entry must have three elements and {nnumbers} numbers")
        entries = {}
        for k in range(0, len(words), size):
            entries[tuple(words[k:k+3])] = [number(w, f"entry {' '.join(words[k:k+3])} of {path}")
                                            for w in words[k+3:k+size]]
        return elements, path, entries

    def set_tersoff(self, rest):
        """pair_coeff * * file element ... of pair_style tersoff: three-body entries."""
        elements, path, entries = self.potential_file("tersoff", rest, len(TERSOFF_PARAMETERS))
        self.threebody, self.file_cutoff = [], 0.0
        for i in range(1, self.ntypes + 1):
            for j in range(1, self.ntypes + 1):
                for k in range(1, self.ntypes + 1):
                    key = (elements[i-1], elements[j-1], elements[k-1])
                    if key not in entries:
                        stop(f"{path}: no entry '{' '.join(key)}'")
                    values = dict(zip(TERSOFF_PARAMETERS, entries[key]))
                    if values["m"] not in (1.0, 3.0):
                        stop(f"{path}, entry '{' '.join(key)}': m must be 1 or 3")
                    values["m"] = int(values["m"])
                    for name in ("A", "B"):
                        if self.units == "metal":
                            values[name] *= EV_TO_KCAL
                    self.file_cutoff = max(self.file_cutoff, values["cutoff_R"] + values["cutoff_D"])
                    self.threebody.append(("tersoff", (i, j, k), values))

    def set_sw(self, rest):
        """pair_coeff * * file element ... of pair_style sw: sw2 pairs and an sw3 entry."""
        elements, path, entries = self.potential_file("sw", rest, 11)

        def entry(a, b, c):
            if (a, b, c) not in entries:
                stop(f"{path}: no entry '{a} {b} {c}'")
            return entries[(a, b, c)]

        def check(a, b, c, constants):
            for name, (value, column) in constants.items():
                found = entry(a, b, c)[column]
                if abs(found - value) > 1.0e-6 * max(1.0, abs(value)):
                    stop(f"{path}, entry '{a} {b} {c}': {name} = {fmt(found)}, but MD-MTK has "
                         f"{name} = {fmt(value)} fixed for the styles sw2 and sw3")

        distinct = sorted(set(elements))
        # the three-body term: lambda*epsilon of every triplet of the elements in use
        three_body = [e for e in distinct if entry(e, e, e)[3] * entry(e, e, e)[0] != 0.0]
        if len(three_body) > 1:
            stop(f"{path}: {' and '.join(three_body)} both have a three-body term; MD-MTK has it for "
                 "one atom type only")
        for a in distinct:
            for b in distinct:
                for c in distinct:
                    if (a, b, c) != tuple(three_body * 3) and entry(a, b, c)[3] * entry(a, b, c)[0] != 0.0:
                        stop(f"{path}, entry '{a} {b} {c}': lambda is not zero; MD-MTK has the "
                             "three-body term only among atoms of one type")
        if three_body and elements.count(three_body[0]) > 1:
            stop(f"pair_style sw: {three_body[0]} is the element of several atom types; MD-MTK has the "
                 "three-body term for one atom type only")

        self.sw, self.threebody, self.file_cutoff = {}, [], 0.0
        for i in range(1, self.ntypes + 1):
            for j in range(i, self.ntypes + 1):
                a, b = elements[i-1], elements[j-1]
                epsilon, sigma = entry(a, b, b)[0], entry(a, b, b)[1]
                other = entry(b, a, a)
                if abs(other[0] - epsilon) > 1.0e-6 * abs(epsilon) or abs(other[1] - sigma) > 1.0e-6 * abs(sigma):
                    stop(f"{path}: the entries '{a} {b} {b}' and '{b} {a} {a}' differ in epsilon or sigma")
                if epsilon == 0.0:
                    self.sw[(i, j)] = ("coul", {})
                    continue
                check(a, b, b, SW_PAIR_CONSTANTS)
                check(b, a, a, SW_PAIR_CONSTANTS)
                self.file_cutoff = max(self.file_cutoff, SW_PAIR_CONSTANTS["a"][0] * sigma)
                self.sw[(i, j)] = ("sw2", {"epsilon": epsilon, "sigma": sigma})
                if three_body and a == b == three_body[0]:
                    check(a, a, a, SW_TRIPLET_CONSTANTS)
                    self.threebody.append(("sw3", (i, i, i), {"lambda": entry(a, a, a)[3]}))
        if self.file_cutoff == 0.0:
            stop(f"{path}: epsilon is zero for every pair")

    # bonded interactions --------------------------------------------------------------
    def bonded_command(self, kind, rest):
        self.bonded_style[kind] = rest[0]
        if rest[0] == "hybrid":
            self.bonded_hybrid = getattr(self, "bonded_hybrid", set()) | {kind}

    def cmd_bond_style(self, rest, raw, comment):
        self.bonded_command("bond", rest)

    def cmd_angle_style(self, rest, raw, comment):
        self.bonded_command("angle", rest)

    def cmd_dihedral_style(self, rest, raw, comment):
        self.bonded_command("dihedral", rest)

    def cmd_improper_style(self, rest, raw, comment):
        self.bonded_command("improper", rest)

    def cmd_bond_coeff(self, rest, raw, comment):
        self.set_bonded("bond", rest[0], rest[1:])

    def cmd_angle_coeff(self, rest, raw, comment):
        self.set_bonded("angle", rest[0], rest[1:])

    def cmd_dihedral_coeff(self, rest, raw, comment):
        self.set_bonded("dihedral", rest[0], rest[1:])

    def cmd_improper_coeff(self, rest, raw, comment):
        self.set_bonded("improper", rest[0], rest[1:])

    def set_bonded(self, kind, word, args):
        if self.data_file is None:
            stop(f"{kind}_coeff comes before read_data")
        style = self.bonded_style[kind]
        if style is None:
            stop(f"{kind} coefficients are given before {kind}_style")
        if style == "hybrid":
            style, args = args[0], args[1:]
        styles = BONDED_KINDS[kind]["styles"]
        if style not in styles:
            stop(f"{kind} style '{style}' is not supported (supported: {', '.join(sorted(styles))})")
        names = styles[style][1]
        if len(args) < len(names):
            stop(f"{kind}_coeff {word}: {len(names)} coefficients expected ({', '.join(names)})")
        coeffs = [number(a, f"{kind}_coeff {word}") for a in args[:len(names)]]
        for t in type_range(word, self.ntypes_bonded[kind], f"{kind} type"):
            self.bonded_coeff[kind][t] = (style, coeffs)

    # run settings ---------------------------------------------------------------------
    def cmd_neighbor(self, rest, raw, comment):
        self.skin = number(rest[0], "neighbor skin")

    def cmd_timestep(self, rest, raw, comment):
        self.timestep = number(rest[0], "timestep")

    def cmd_run(self, rest, raw, comment):
        self.nsteps += integer(rest[0], "number of steps in run")

    def cmd_thermo(self, rest, raw, comment):
        self.thermo = integer(rest[0], "thermo interval")

    def cmd_dump(self, rest, raw, comment):
        if len(rest) < 4:
            return
        every = integer(rest[3], "dump interval")
        if self.dump is None:
            self.dump = every
        elif every != self.dump:
            self.note(f"NOTE: several dump commands; the interval of the first ({self.dump}) was used")

    def cmd_kspace_style(self, rest, raw, comment):
        self.kspace = rest[0] != "none"

    def cmd_velocity(self, rest, raw, comment):
        if len(rest) >= 4 and rest[1] == "create":
            self.temperature = number(rest[2], "temperature in velocity")
            self.seed = integer(rest[3], "seed in velocity")

    def cmd_run_style(self, rest, raw, comment):
        if rest[0] == "verlet":
            self.respa = None
            return
        if rest[0] != "respa":
            stop(f"run_style {rest[0]} is not supported (verlet or respa)")
        nlevels = integer(rest[1], "number of respa levels")
        factors = [integer(w, "respa loop factor") for w in rest[2:1 + nlevels]]
        if len(factors) != nlevels - 1:
            stop(f"run_style respa {nlevels}: {nlevels - 1} loop factors expected")
        levels, words = {}, rest[1 + nlevels:]
        k = 0
        while k < len(words):
            key = words[k]
            if key in ("bond", "angle", "dihedral", "improper", "pair", "kspace"):
                levels[key] = integer(words[k + 1], f"respa level of {key}")
                k += 2
            elif key == "hybrid":
                given = []
                while k + 1 < len(words) and re.fullmatch(r"[0-9]+", words[k + 1]):
                    given.append(int(words[k + 1]))
                    k += 1
                k += 1
                if len(set(given)) != 1:
                    stop("run_style respa hybrid: the pair sub-styles are on different levels; "
                         "MD-MTK has one level for all pair forces")
                levels["pair"] = given[0]
            else:
                stop(f"run_style respa: the keyword '{key}' is not supported "
                     "(MD-MTK does not split the pair force into inner, middle and outer parts)")
        for key, level in levels.items():
            if not 1 <= level <= nlevels:
                stop(f"run_style respa: level {level} of {key} is outside 1..{nlevels}")
        self.respa = (factors, levels, nlevels)

    def input_settings(self):
        """Key/value pairs of input.json, in the order of the example files."""
        cutoffs = sorted({a[-1] for _, a in self.pair_style if a})
        if self.file_cutoff:
            cutoffs = [round(self.file_cutoff, 6)]
        inner = sorted({a[0] for s, a in self.pair_style if s.endswith("/mdf") and len(a) > 1})
        if not cutoffs:
            stop("no cutoff found in pair_style")
        if len(cutoffs) > 1 or len(inner) > 1:
            self.note("WARNING: pair_style has several cutoffs; MD-MTK has one cutoff and one MDF "
                      "distance, the largest of each was used")
        metal = self.units == "metal"
        out = [("Forcefield file", f'"{self.forcefield_name}"'), ("Config file", f'"{self.config_name}"'),
               ("Cutoff distance", fmt(cutoffs[-1]))]
        if inner:
            out.append(("MDF distance", fmt(inner[-1])))
        out.append(("Neighbor list skin", fmt(self.skin if self.skin is not None else 2.0)))
        if self.timestep is None:
            timestep = 1.0                              # LAMMPS default: 1 fs in both unit styles
        else:
            timestep = self.timestep * 1000.0 if metal else self.timestep
        out.append(("Timestep", fmt(timestep)))
        out.append(("Number of timesteps", str(self.nsteps)))
        if self.respa:
            factors, levels, nlevels = self.respa
            bond = levels.get("bond", 1)
            angle = levels.get("angle", bond)
            dihedral = levels.get("dihedral", angle)
            improper = levels.get("improper", dihedral)
            pair = levels.get("pair", nlevels)
            kspace = levels.get("kspace", nlevels)
            out.append(("respa", '{"loop factors" : ' + str(factors) + ', "levels" : '
                        + str([bond, angle, dihedral, improper, pair, kspace]) + "}"))
        temperature = self.temperature if self.temperature is not None else self.fix_temperature
        if temperature is None:
            temperature = 300.0
            self.note('WARNING: no temperature found (velocity ... create, or a fix with "temp"); '
                      '"Temperature" was set to 300')
        out.append(("Temperature", fmt(temperature)))
        out.append(("Print frequency", str(self.thermo)))
        out.append(("Dump frequency", str(self.dump or 0)))
        out.append(("Random number seed", str(self.seed if self.seed is not None else 12345)))
        if not self.kspace and not any(PAIR_STYLES[s][2] for s, _ in self.pair_style):
            out.append(("kspace", "false"))
        return out

    # constraints ----------------------------------------------------------------------
    def cmd_fix(self, rest, raw, comment):
        if len(rest) < 3:
            return
        style = rest[2]
        if "temp" in rest[3:-1] and self.fix_temperature is None:
            word = rest[rest.index("temp", 3) + 1]
            if re.fullmatch(r"[-+]?[0-9.]+([eE][-+]?[0-9]+)?", word):
                self.fix_temperature = float(word)
        if style.split("/")[0] == "rigid":
            stop(f"fix {' '.join(rest[:3])}: rigid bodies are not supported, only rigid three-site water "
                 "through fix shake or fix rattle")
        if style not in ("shake", "rattle"):
            return
        if self.shake is not None:
            stop("more than one fix shake / fix rattle")
        if rest[1] != "all":
            self.note(f"WARNING: fix {rest[0]} acts on group '{rest[1]}'; it was applied to all atoms")
        lists, current = {"b": [], "a": []}, None
        for w in rest[6:]:
            if w in ("b", "a", "t", "m", "mol", "kbond"):
                if w not in lists:
                    stop(f"fix {style}: the keyword '{w}' is not supported; MD-MTK constrains only "
                         "three-site water, given by its bond type (b) and angle type (a)")
                current = w
            elif current:
                lists[current].append(w)
        bond_types, angle_types = set(), set()
        for w in lists["b"]:
            bond_types.update(type_range(w, self.ntypes_bonded["bond"], "bond type in fix shake"))
        for w in lists["a"]:
            angle_types.update(type_range(w, self.ntypes_bonded["angle"], "angle type in fix shake"))
        if not bond_types or not angle_types:
            stop(f"fix {style}: both a bond type (b) and an angle type (a) are needed for rigid water")
        self.shake = (bond_types, angle_types)

    # ── results ──────────────────────────────────────────────────────────────────────
    def energy(self, name, value):
        return value * EV_TO_KCAL if (self.units == "metal" and name in ENERGY_PARAMETERS) else value

    def atom_types(self):
        """[(name, mass, charge)] for types 1..ntypes."""
        by_type = {}
        for t, _, _, _, q in self.atoms.values():
            by_type.setdefault(t, set()).add(q)
        result, used = [], set()
        for t in range(1, self.ntypes + 1):
            if t not in self.masses:
                stop(f"no mass for atom type {t}")
            if t in self.charges:
                charge = self.charges[t]
            else:
                found = sorted(by_type.get(t, {0.0}))
                if len(found) > 1:
                    stop(f"atoms of type {t} carry different charges ({found[0]} to {found[-1]}); "
                         "MD-MTK has one charge per atom type")
                charge = found[0]
            suggestion = self.names[0].get(t) or self.names[1].get(t) or self.names[2].get(t)
            name = self.ask_name(t, self.masses[t], charge, used, suggestion)
            used.add(name)
            result.append((name, self.masses[t], charge))
        return result

    @staticmethod
    def ask_name(t, mass, charge, used, suggestion=None):
        """Name of an atom type, from standard input; an empty answer takes the suggestion."""
        if suggestion in used or not re.fullmatch(r"[A-Za-z]\w*", suggestion or ""):
            suggestion = None
        offer = f" [{suggestion}]" if suggestion else ""
        while True:
            try:
                name = input(f"Name of atom type {t} (mass {fmt(mass)}, charge {fmt(charge)}){offer}: ").strip()
            except EOFError:
                stop(f"no name for atom type {t}: standard input ended")
            name = name or suggestion or ""
            if not re.fullmatch(r"[A-Za-z]\w*", name):
                print("  a name starts with a letter and has only letters, digits and _")
            elif name in used:
                print(f"  {name} is already the name of another type")
            else:
                return name

    def pair_potentials(self, types):
        """One (i, j, MD-MTK style, {parameter: value}) per pair of types."""
        charged = [abs(q) > 0.0 for _, _, q in types]
        if self.pair_style and self.pair_style[0][0] in MANYBODY_STYLES:
            style = self.pair_style[0][0]
            if self.threebody is None:
                stop(f"pair_style {style}: no pair_coeff command")
            if any(charged) and style == "sw":
                self.note("WARNING: there are charged atom types; MD-MTK computes their Coulomb "
                          "interaction, LAMMPS with pair_style sw does not")
            if any(charged) and style == "tersoff":
                self.note("WARNING: there are charged atom types; without a pair potential MD-MTK "
                          "computes no real-space Coulomb term for them. Set the charges to zero")
            if style == "tersoff":
                return []
            return [(i, j, style, {n: self.energy(n, v) for n, v in params.items()})
                    for (i, j), (style, params) in sorted(self.sw.items())]
        result = []
        for i in range(1, self.ntypes + 1):
            for j in range(i, self.ntypes + 1):
                short = self.pair_short.get((i, j))
                if short is None and i != j and self.pair_hybrid != "hybrid/overlay":
                    a, b = self.pair_short.get((i, i)), self.pair_short.get((j, j))
                    if a and b and a[0] == b[0] and PAIR_STYLES[a[0]][0] == "lj":
                        sigma = (math.sqrt(a[1][1] * b[1][1]) if self.pair_mix == "geometric"
                                 else 0.5 * (a[1][1] + b[1][1]))
                        short = (a[0], [math.sqrt(a[1][0] * b[1][0]), sigma])
                        self.note(f"NOTE: {types[i-1][0]}-{types[j-1][0]} has no pair_coeff; "
                                  f"mixed from the two types ({self.pair_mix})")
                    elif a or b:
                        stop(f"no pair_coeff for types {i} and {j}, and their styles cannot be mixed")
                coulomb = (i, j) in self.pair_coulomb or (short and PAIR_STYLES[short[0]][2])
                if charged[i-1] and charged[j-1] and not coulomb:
                    self.note(f"WARNING: {types[i-1][0]}-{types[j-1][0]} has no Coulomb term in LAMMPS; "
                              "MD-MTK always computes it from the charges")
                style, params = "coul", {}
                if short:
                    mdmtk, names, _ = PAIR_STYLES[short[0]]
                    values = dict(zip(names, short[1]))
                    zero = values.get("epsilon") == 0.0 or (values.get("A") == 0.0 and values.get("C") == 0.0)
                    if not zero:
                        style = mdmtk
                        params = {n: self.energy(n, v) for n, v in values.items()}
                result.append((i, j, style, params))
        return result

    def rigid_waters(self):
        """Take the constrained water molecules out of the bond and angle lists."""
        if self.shake is None:
            return [], []
        bond_types, angle_types = self.shake
        bonds = {}
        for term in self.terms.get("Bonds", []):
            bonds[frozenset(term[1:])] = term
        templates, waters, used_bonds = [], [], set()
        angles_left = []
        for term in self.terms.get("Angles", []):
            atype, h1, o, h2 = term
            if atype not in angle_types:
                angles_left.append(term)
                continue
            b1, b2 = bonds.get(frozenset((o, h1))), bonds.get(frozenset((o, h2)))
            if not b1 or not b2 or b1[0] not in bond_types or b2[0] not in bond_types or b1[0] != b2[0]:
                stop(f"angle {h1}-{o}-{h2} is constrained but its two bonds are not constrained bonds of "
                     "one type; MD-MTK constrains only whole three-site water molecules")
            if self.atoms[h1][0] != self.atoms[h2][0]:
                stop(f"constrained angle {h1}-{o}-{h2}: the two outer atoms are of different types")
            for kind, t in (("bond", b1[0]), ("angle", atype)):
                if t not in self.bonded_coeff[kind]:
                    stop(f"no coefficients for {kind} type {t}, needed for the rigid geometry")
            r_oh = self.bonded_coeff["bond"][b1[0]][1][1]
            theta = self.bonded_coeff["angle"][atype][1][1]
            if (r_oh, theta) not in templates:
                templates.append((r_oh, theta))
            waters.append([templates.index((r_oh, theta)) + 1, o, h1, h2])
            used_bonds.update((frozenset((o, h1)), frozenset((o, h2))))
        bonds_left = []
        for term in self.terms.get("Bonds", []):
            if frozenset(term[1:]) in used_bonds:
                continue
            if term[0] in bond_types:
                stop(f"bond {term[1]}-{term[2]} is constrained but is not part of a water molecule; "
                     "MD-MTK constrains only three-site water")
            bonds_left.append(term)
        self.terms["Bonds"], self.terms["Angles"] = bonds_left, angles_left
        return templates, waters

    def bonded_potentials(self, kind, key):
        """Potentials of the types still in use, and the terms renumbered to match."""
        terms = self.terms.get(key, [])
        ntypes = self.ntypes_bonded[kind]
        used = sorted({term[0] for term in terms})
        keep = used if self.shake else list(range(1, ntypes + 1))
        new_type = {t: n + 1 for n, t in enumerate(keep)}
        if terms and keep != list(range(1, len(keep) + 1)):
            self.note(f"NOTE: {kind} types renumbered after the rigid molecules were taken out: "
                      + ", ".join(f"{t} -> {new_type[t]}" for t in keep))
        for term in terms:
            term[0] = new_type[term[0]]
        potentials = []
        for t in keep:
            if t not in self.bonded_coeff[kind]:
                stop(f"no coefficients for {kind} type {t}")
            style, coeffs = self.bonded_coeff[kind][t]
            mdmtk, names = BONDED_KINDS[kind]["styles"][style]
            values = {n: self.energy(n, v) for n, v in zip(names, coeffs)}
            if style == "cvff":
                if values.pop("n") != 2:
                    stop("improper style cvff: MD-MTK has it only for n = 2")
                values["d"] = int(values["d"])
            potentials.append((mdmtk, values))
        return potentials


# ── writing ────────────────────────────────────────────────────────────────────────────
def fmt(value):
    if isinstance(value, int):
        return str(value)
    return repr(float(value))


def write_config(path, conv, waters):
    ids = sorted(conv.atoms)
    new_id = {aid: n + 1 for n, aid in enumerate(ids)}
    out = [f'  "Box length" : {conv.box:.6f}']
    rows = [f"{conv.atoms[a][0]:5d},{conv.atoms[a][1]:14.6f},{conv.atoms[a][2]:14.6f},{conv.atoms[a][3]:14.6f}"
            for a in ids]
    out.append('  "Positions"  : [\n' + ",\n".join(rows) + "]")
    counts = {}
    lists = [(key, conv.terms.get(key, [])) for key, _ in BONDED.values()] + [("Rigid waters", waters)]
    for key, terms in lists:
        if not terms:
            continue
        rows = [",".join(f"{x:7d}" for x in [term[0]] + [new_id[a] for a in term[1:]]) for term in terms]
        out.append(f'  "{key}"  : [\n' + ",\n".join(rows) + "]")
        counts[key] = len(rows)
    with open(path, "w") as f:
        f.write(" {\n" + ",\n".join(out) + "\n }\n")
    return counts, ids != list(range(1, len(ids) + 1))


def write_forcefield(path, types, pairs, threebody, bonded, templates):
    def block(key, entries):
        pad = " " * (len(key) + 6)
        return f'"{key}" : [' + (",\n" + pad).join(entries) + "]"

    blocks = [block("Atom type", [f'{{"Name" : "{n}", "Mass" : {fmt(m)}, "Charge" : {fmt(q)}}}'
                                  for n, m, q in types])]
    entries = []
    for i, j, style, params in pairs:
        text = f'{{"Pair": ["{types[i-1][0]}", "{types[j-1][0]}"], "pair_style": "{style}"'
        text += "".join(f', "{n}": {fmt(v)}' for n, v in params.items())
        entries.append(text + "}")
    if entries:
        blocks.append(block("Pair potential", entries))
    if threebody:
        blocks.append(block("Three-body potential", [
            f'{{"style": "{style}", "Elements": ["' + '", "'.join(types[t-1][0] for t in triplet) + '"]'
            + "".join(f', "{n}": {fmt(v)}' for n, v in params.items()) + "}"
            for style, triplet, params in threebody]))
    for kind, info in BONDED_KINDS.items():
        if bonded[kind]:
            blocks.append(block(info["key"], [
                f'{{"{info["tag"]}" : "{style}"' + "".join(f', "{n}" : {fmt(v)}' for n, v in values.items()) + "}"
                for style, values in bonded[kind]]))
    if templates:
        blocks.append(block("Rigid water", [f'{{"Name" : "water{n}", "r_OH" : {fmt(r)}, "theta_HOH" : {fmt(t)}}}'
                                            for n, (r, t) in enumerate(templates, start=1)]))
    with open(path, "w") as f:
        f.write("{\n" + ",\n".join(blocks) + "\n}\n")


def write_input(path, settings):
    width = max(len(key) for key, _ in settings) + 2
    lines = [f'  {chr(34) + key + chr(34):<{width}} : {value}' for key, value in settings]
    with open(path, "w") as f:
        f.write("{\n" + ",\n".join(lines) + "\n}\n")


def json_name(value):
    """Type of the file-name options: the name must end in .json."""
    if not value.endswith(".json") or os.path.basename(value) == ".json":
        raise argparse.ArgumentTypeError(f"'{value}': the file name must end in .json")
    return value


def main():
    parser = argparse.ArgumentParser(
        description="Convert a LAMMPS set-up into the three MD-MTK files: input, configuration "
                    "and force field. Without options they are input.json, config.json and "
                    "forcefield.json in the current folder.")
    parser.add_argument("lammps_input", metavar="LAMMPS_INPUT",
                        help="LAMMPS input file; its read_data command names the data file")
    parser.add_argument("-i", "--input", type=json_name, default="input.json", metavar="FILE.json",
                        help="MD-MTK input file to write (default: input.json)")
    parser.add_argument("-c", "--config", type=json_name, default="config.json", metavar="FILE.json",
                        help="configuration file to write (default: config.json)")
    parser.add_argument("-f", "--forcefield", type=json_name, default="forcefield.json", metavar="FILE.json",
                        help="force-field file to write (default: forcefield.json)")
    args = parser.parse_args()

    outputs = {"input": args.input, "config": args.config, "forcefield": args.forcefield}
    if len({os.path.abspath(path) for path in outputs.values()}) < 3:
        stop("the input, configuration and force-field files must be three different files")
    for path in outputs.values():
        folder = os.path.dirname(path) or "."
        if not os.path.isdir(folder):
            stop(f"{path}: the folder {folder} does not exist")
        if os.path.abspath(path) == os.path.abspath(args.lammps_input):
            stop(f"{path} is the LAMMPS input file")

    conv = Converter(args.lammps_input)
    # the input file names the other two relative to its own folder
    input_folder = os.path.dirname(os.path.abspath(args.input))
    conv.forcefield_name = os.path.relpath(os.path.abspath(args.forcefield), input_folder)
    conv.config_name = os.path.relpath(os.path.abspath(args.config), input_folder)
    conv.run()
    types = conv.atom_types()
    pairs = conv.pair_potentials(types)
    templates, waters = conv.rigid_waters()
    bonded = {kind: conv.bonded_potentials(kind, key)
              for kind, key in (("bond", "Bonds"), ("angle", "Angles"),
                                ("dihedral", "Dihedrals"), ("improper", "Impropers"))}
    settings = conv.input_settings()

    counts, renumbered = write_config(args.config, conv, waters)
    write_forcefield(args.forcefield, types, pairs, conv.threebody, bonded, templates)
    write_input(args.input, settings)

    # ── report ────────────────────────────────────────────────────────────────────────
    print(f"read     {args.lammps_input}, {conv.data_file}")
    print(f"written  {args.input}, {args.forcefield}, {args.config}")
    print(f"  units {conv.units}, atom style {conv.atom_style}, box length {conv.box:.6f}, {len(conv.atoms)} atoms"
          + "".join(f", {n} {key.lower()}" for key, n in counts.items()))
    print("  atom types: " + ", ".join(f"{n} (mass {fmt(m)}, charge {fmt(q)})" for n, m, q in types))
    print(f"  {args.input}: " + ", ".join(f"{key} {value}" for key, value in settings[2:]))
    if renumbered:
        conv.note("NOTE: the atom IDs were not 1..N and have been renumbered in increasing order")
    for note in conv.notes:
        print("  " + note)


if __name__ == "__main__":
    main()
