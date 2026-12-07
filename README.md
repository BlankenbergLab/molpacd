# MolPACD

**MolPACD** is the **Molecular Pore Aperture Cap Designer**. It repairs protein
structures before they are handed to a force field: it designs, adds, analyzes,
and removes molecular aperture caps, removes lipids packed inside protein
cavities, caps backbone chain breaks with ACE/NME, and pushes apart
near-coincident atoms that would stop energy minimization.

The first implementation is derived from the MemGen beta-barrel water-cap script,
but generalizes the workflow for PDB and mmCIF structures with configurable axes,
cap identity, and cap removal metadata.

## Install

From PyPI:

```bash
python -m pip install molpacd
```

From a local checkout:

```bash
python -m pip install .
```

For development:

```bash
python -m pip install -e ".[dev]"
```

With Conda, keep the environment local to the checkout:

```bash
conda env create -p .conda/molpacd-dev -f environment-dev.yml
conda run -p .conda/molpacd-dev python -m nox -s lint format mypy tests-3.13 build
```

Common development tasks are also available through `make`:

```bash
make env
make check
```

For documentation work:

```bash
make docs-deps
make docs-serve
```

## CLI

Analyze candidate apertures:

```bash
molpacd analyze input.pdb --json
```

Add caps to both apertures:

```bash
molpacd add input.pdb -o capped.pdb
```

Use a membrane-oriented z-axis and a fixed cap residue name:

```bash
molpacd add input.pdb -o capped.pdb --axis z --resname DUM
```

Use each aperture's inferred radius instead of sharing the larger radius:

```bash
molpacd add input.pdb -o capped.pdb --axis z --independent-radius
```

Remove MolPACD-generated caps:

```bash
molpacd remove capped.pdb -o decapped.pdb
```

Remove matching caps from a file without MolPACD metadata:

```bash
molpacd remove capped.pdb -o decapped.pdb --resname DUM --chain Z --force
```

MolPACD writes cap provenance metadata and uses it during removal so matching
non-cap atoms are not removed accidentally. If metadata is absent, or if you
override metadata values such as residue name, chain, or atom name, removal
requires `--force`.

Remove lipids packed inside a protein cavity (e.g. by packmol-memgen inside a
beta barrel interior):

```bash
molpacd remove-lipids packed.pdb -o cleaned.pdb
```

Report backbone chain breaks, then cap them with ACE/NME:

```bash
molpacd find-breaks input.pdb
molpacd cap-breaks input.pdb -o capped.pdb
```

Push apart near-coincident atoms before energy minimization:

```bash
molpacd relieve-overlaps packed.gro -o relieved.gro --report report.txt
```

## Repairing Chain Breaks

A structure with an unmodelled loop has two backbone ends that are far apart but
still numbered as neighbours. `tleap` does not see a gap: it sees consecutive
residues and makes a bond, logging

```
There is a bond of 8.736 angstroms between C and N atoms
...
Ignoring the warning from Unit Checking
```

and carries on. Energy minimization then pulls that bond to a normal length,
dragging the two ends of the protein together. The run completes and the
structure still looks reasonable, but whatever sits between those ends has moved
by several Angstrom.

`cap-breaks` writes an NME on the residue before each break and an ACE on the
residue after, so no bond can be made across the gap. Cap atoms are placed from
the peptide-bond internal coordinates (C-N length, the flanking angles and the
O-C-N-CA dihedral) measured on the structure's own intact residues, and the NME
follows the real psi of the residue it caps, which that residue's carbonyl oxygen
already fixes. The residue after the break has no preceding residue, so its ACE
may be turned freely; every orientation is scored for clearance and the one
nearest a helical backbone angle that leaves enough room is used, or a fixed
`--ace-phi` if you give one.

Cap hydrogens are not written: `pdb4amber`, `tleap` and equivalent tools build
them from the ACE and NME templates. A structure with no breaks passes through
unchanged, and capping an already capped structure is a no-op, so the command is
safe to leave in a pipeline.

## Galaxy

Galaxy tool wrappers for the repair operations live in
[GalaxyMemMD](https://github.com/thepineapplepirate/GalaxyMemMD)
(`cap_chain_breaks/`, `relieve_overlaps/`, `membrane_builder/`). They depend on
the `molpacd` Bioconda package rather than vendoring this code, so a wrapper and
the library it calls are pinned by version.

## Format Notes

MolPACD reads PDB and mmCIF files and writes minimal PDB/mmCIF outputs focused
on atom records plus MolPACD metadata. It preserves PDB header lines before the
coordinate section, but it does not attempt to reproduce every original record
or mmCIF category. Multi-model structures are not supported for analysis or cap
addition; split those structures into single-model inputs before running
MolPACD.

## Library

```python
from pathlib import Path

from molpacd import CapOptions, add_caps, read_structure, write_structure

structure = read_structure(Path("input.pdb"))
capped, result = add_caps(structure, CapOptions(axis="z", resname="DUM"))
write_structure(capped, Path("capped.pdb"))

print(result.resname, result.added_count)
```

## Development Checks

```bash
python -m nox
```

The nox sessions run tests, linting, formatting checks, type checks, and package
build validation. GitHub Actions runs the same checks on pushes and pull requests.

## Documentation

The project documentation is built with MkDocs:

```bash
make docs
```
