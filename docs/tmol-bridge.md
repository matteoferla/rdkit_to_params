# Rosetta to tmol conversion plan

The development branch supports standalone ligands. PyPI 1.3.10 has no converter. For native
generation from SMILES, use [tmol.ligand](https://github.com/RosettaCommons/tmol/tree/master/tmol/ligand).

## Why import an existing file?

A curated Rosetta residue may have named atoms, fitted charges, a deliberately
chosen atom tree and a restricted set of rotatable bonds. Starting again from
SMILES can change each of these. The historical tmol reader discarded polymer
connections and partial charges. Upstream [removed Rosetta compatibility](https://github.com/RosettaCommons/tmol/pull/513).

## First implementation

Use the [tested example](../README.md#export-a-standalone-ligand-to-tmol).
The optional dependency is pinned to tmol 1.1.0. That release has no
`geometry="keep"` argument. Recheck the preparation API before upgrading.

- A parsed file needs a named RDKit reference with explicit hydrogens and
  a 3D conformer. The reference supplies stereochemistry. Check it against
  the source structure before export. The bridge checks names, elements,
  named bonds, orders and declared formal charges. It does not infer an
  atom mapping from element names or try to align different naming schemes.
- tmol generates atom types and Cartesian bonded terms from a copy of the
  reference. Use a conformer consistent with the source ICOOR geometry.
  Editing an ICOOR alone does not refit bonded terms.
- The bridge restores the source tree, CHIs, proton samples and neighbour
  atom. It converts degrees to radians for ICOORs. Rosetta MM types,
  neighbour radius, comments and one-letter codes are not exported.
  CUT_BOND raises a warning because tmol handles ring closure separately.
- Unsupported headers, alternate charges, unknown atom types and polymer
  or covalent connections stop conversion. The writer requires a separate
  `.tmol` path. The in-memory method returns a tmol ligand preparation.

Native round trips and CPU scoring cover ethanol, acetate, ethylammonium
and toluene. These checks establish that the examples load and score.
They do not establish equivalence to Rosetta energies.

## Delivery and documentation

1. Standalone ligands are implemented. Expand coverage of stereochemistry,
   rare atom types and ring closures before broadening support.
2. Cover curated atom trees and frozen torsions. Verify which atoms move when
   each torsion changes. Document the name map and any unsupported features.
3. Add noncanonical polymers with explicit connection geometry and chirality,
   then covalent groups with cross-residue parameters. Test in connected poses.
4. Assess reverse conversion separately. Do not promise score equivalence.

For each supported route, publish an executable example alongside its tests.
Show the exact inputs, fields preserved, fields regenerated and expected
failures. Add the route to the README decision table and agent guidance only
when the corresponding public method exists.
