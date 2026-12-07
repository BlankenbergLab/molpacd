# Galaxy Test Data

## `chain_break.pdb`, `chain_break_capped.pdb`

Derived from PDB entry `2IWW`, outer membrane protein G (the same structure as
`tests/data/2iww.pdb`). Residues 20-80 were kept and residues 40-60 deleted, which
leaves the two sides of the gap 41 A apart and still numbered as neighbours -- what a
disordered loop looks like to a structure builder. `chain_break_capped.pdb` is the
output of `molpacd cap-breaks` on it, with default options.

## `mini_popc.gro`, `mini_popc_overlap.gro`, `*_relieved.gro`

Copied unchanged from the `relieve_overlaps` tool in
`galaxycomputationalchemistry/galaxy-tools-compchem`, so that the port's results can be
compared against that tool's. `mini_popc_overlap.gro` is `mini_popc.gro` with a water
moved so that its oxygen coincides with a lipid carbon.

When adding new fixtures, record the source database, accession, relevant citation or
authors, and any truncation or preprocessing performed before committing the file.
