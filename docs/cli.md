# Command Line

MolPACD installs the `molpacd` command.

```bash
molpacd --help
molpacd --version
```

Use `--debug` before the subcommand when you need a traceback for unexpected
errors:

```bash
molpacd --debug analyze input.pdb
```

## Analyze

Analyze candidate apertures without writing a structure file.

```bash
molpacd analyze input.pdb --axis auto
molpacd analyze input.pdb --axis z --selection backbone --json
```

Shared analysis options:

- `--axis`: `auto`, `x`, `y`, `z`, or a 3-value vector such as `0,0,1`.
- `--selection`: `ca`, `backbone`, or `all`.
- `--sides`: `both`, `negative`, or `positive`.
- `--spacing`: cap lattice spacing in Angstrom.
- `--radius-scale`: scale inferred opening radii.
- `--window`: opening slice width in Angstrom.
- `--min-atoms`: minimum atoms per opening slice.

## Add

Add molecular aperture caps and write a capped structure.

```bash
molpacd add input.pdb -o capped.pdb --axis z
molpacd add input.cif -o capped.cif --axis 0,0,1 --resname DUM
```

Additional options:

- `--chain`: one-character chain identifier for cap atoms.
- `--resname`: 1-3 character cap residue name.
- `--atom-name`: cap atom name.
- `--element`: cap atom element.
- `--seed`: seed for automatic residue-name generation.
- `--min-clearance`: minimum distance from existing atoms before skipping a cap atom.
- `--shared-radius`: use the larger opening radius for all requested sides.
- `--independent-radius`: use each opening's own inferred radius.
- `--dry-run`: report the cap design without writing output.
- `--json`: write machine-readable JSON.

## Remove

Remove MolPACD-generated caps.

```bash
molpacd remove capped.pdb -o decapped.pdb
molpacd remove capped.cif -o decapped.cif --json
```

When metadata is absent, or when metadata values are intentionally overridden,
pass `--force` with explicit matching criteria:

```bash
molpacd remove capped.pdb -o decapped.pdb --resname DUM --chain Z --force
```

Additional options:

- `--resname`: cap residue name to remove.
- `--chain`: cap chain identifier to remove.
- `--atom-name`: cap atom name to remove.
- `--force`: allow removal by residue/chain/atom match when metadata is absent
  or overridden.
- `--json`: write machine-readable JSON.

## Remove Cavity Lipids

Remove lipids that packing tools (such as packmol-memgen) placed inside a
protein cavity, e.g. the interior of a beta barrel, instead of only in the
surrounding bilayer.

```bash
molpacd remove-lipids packed.pdb -o cleaned.pdb
molpacd remove-lipids packed.pdb -o cleaned.pdb --cavity-radius 8.0 --margin 2.0 --json
```

The cavity is estimated from the protein's CA atoms (falling back to all
protein atoms if none are found): a principal axis and center from PCA, and
an inner radius from the average backbone radius. Lipid residues (grouped by
chain and residue number, since a lipid is often stored as separate head/tail
fragment residues) whose center of mass falls inside that cavity, plus
`--margin`, are removed.

Lipid residue names are recognized from a bundled `lipid_fragments.json`
mapping full lipid names (e.g. `POPC`) to their head/tail fragment residue
names (e.g. `OL`, `PA`, `PC`). Additional options:

- `--cavity-radius`: override the automatically estimated inner radius, in
  Angstrom.
- `--margin`: additional margin added around the estimated cavity boundary
  (default: 2.0 Angstrom).
- `--lipid-fragments-json`: path to a `lipid_fragments.json` file overriding
  the bundled lipid fragment list.
- `--json`: write machine-readable JSON.

## Find Breaks

Report backbone chain breaks without changing the structure.

```bash
molpacd find-breaks input.pdb
molpacd find-breaks input.pdb --chain A --json
```

Options:

- `--max-bond`: longest C-N distance still treated as a peptide bond, in
  Angstrom (default `2.0`; a real peptide bond is about 1.33).
- `--chain`: restrict detection to one chain identifier.

The report also states whether the peptide geometry was measured from the
structure or taken from standard values, and over how many bonds.

## Cap Breaks

Write ACE/NME caps into every detected break.

```bash
molpacd cap-breaks input.pdb -o capped.pdb
molpacd cap-breaks input.pdb -o capped.pdb --ace-phi -63
molpacd cap-breaks input.pdb -o capped.pdb --min-clearance 3.5 --json
```

Options, in addition to those above:

- `--ace-phi`: fix the ACE orientation in degrees. Used as given, even if it
  leaves the cap crowded. Omit it to choose by clearance.
- `--min-clearance`: room an orientation must leave before it is acceptable, in
  Angstrom (default `3.0`). Among the orientations that clear it, the one nearest
  a helical backbone angle is used; if none do, the roomiest is used.

A structure without breaks is written out unchanged, and capping an already
capped structure adds nothing: ACE and NME are not amino acids, so the two sides
of a capped break are no longer neighbours.

## Relieve Overlaps

Push apart atoms of different residues that (almost) coincide, which otherwise
make the Lennard-Jones term diverge and stop energy minimization before it takes
a step.

```bash
molpacd relieve-overlaps packed.gro -o relieved.gro
molpacd relieve-overlaps packed.pdb -o relieved.pdb --report report.txt
molpacd relieve-overlaps packed.gro -o relieved.gro --min-distance 0.3 --json
```

Options:

- `--min-distance`: pairs closer than this are pushed apart to it, in Angstrom
  (default `0.5`, at most `1.0`, which is below the shortest bond between
  residues).
- `--max-passes`: pushing one pair apart can bring another together, so the
  search repeats (default `20`). The command fails rather than writing a
  structure that still overlaps.
- `--report`: also write the report to a file.

GRO and PDB are both accepted. Box vectors and `CRYST1` cells are honoured, so
pairs across a periodic boundary are found; a PDB without `CRYST1` is treated as
non-periodic. Only the coordinates of moved atoms are rewritten -- every other
character of the file is kept.
