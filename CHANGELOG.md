# Changelog

## 0.4.0 - 2026-12-07

- Added `cap-breaks` (`cap_chain_breaks`) and `find-breaks` (`find_chain_breaks`) to
  detect backbone chain breaks and write ACE/NME caps into them. Without caps, `tleap`
  bonds the two sides of an unmodelled loop across any distance, logs
  "There is a bond of N angstroms between C and N atoms", and minimization then drags
  them together, deforming the structure between them. Cap atoms are placed from the
  peptide-bond internal coordinates measured on the structure itself; the ACE orientation
  is chosen from a clearance scan. Capping is a no-op on structures without breaks and on
  structures already capped, so it is safe to leave in a pipeline.
- Added `relieve-overlaps` (`relieve_overlaps`) to push apart near-coincident atoms of
  different residues, which otherwise make the Lennard-Jones term diverge and stop energy
  minimization. Ported from the `relieve_overlaps` Galaxy tool, with PDB support added
  alongside GRO; GRO results are unchanged from that tool.
- Added `bond_angle`, `dihedral_angle` and `place_atom_nerf` to `molpacd.geometry`.
- Dropped Python 3.9. The `ubuntu-latest` runner image no longer provides it, and
  mypy 2.x refuses `python_version = "3.9"`, so it was no longer being tested or
  type-checked. `requires-python` is now `>=3.10`.
- Galaxy tool wrappers for these operations live in GalaxyMemMD and depend on the
  `molpacd` Bioconda package.

## 0.3.0 - 2026-09-30

- Added `remove-lipids` (`remove_cavity_lipids`) to detect and remove lipids
  packed inside a protein cavity (e.g. a beta barrel interior), ported from
  the standalone MemGen `remove_cavity_lipids.py` script. Lipid residues are
  recognized from a bundled `lipid_fragments.json`, optionally overridden
  with `--lipid-fragments-json`.

## 0.2.0 - 2026-07-29

- Added configurable cap inversion through the Python API and command-line interface.
- Updated the GitHub checkout action to its Node.js 24-based release.

## 0.1.0 - 2026-06-26

- Added safer cap-removal metadata with generated atom and residue ranges.
- Added stricter option validation for analysis and cap generation.
- Added explicit rejection of multi-model structures for analysis and cap addition.
- Added JSON output options for cap addition and removal.
- Added PyPI and TestPyPI publishing workflow using GitHub Trusted Publishing.
- Added PyPI installation instructions to the README and documentation.
- Expanded automated test coverage for release readiness.
- Added developer workflow, citation, contribution, and fixture provenance docs.
