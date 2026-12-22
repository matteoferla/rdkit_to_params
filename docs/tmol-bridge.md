# Rosetta to tmol conversion plan

This is a proposal. The current release has no direct converter. For native
generation from SMILES, use [tmol.ligand](https://github.com/RosettaCommons/tmol/tree/master/tmol/ligand).

## Why import an existing file?

A curated Rosetta residue may have named atoms, fitted charges, a deliberately
chosen atom tree and a restricted set of rotatable bonds. Starting again from
SMILES can change each of these. The historical tmol reader discarded polymer
connections and partial charges. Upstream [removed Rosetta compatibility](https://github.com/RosettaCommons/tmol/pull/513).

## Proposed interface and boundaries

- Start with `Params.load` or an existing `Params` instance. Reuse its entries
  for import. Keep tmol optional and import it only when conversion is requested.
- Propose `p.to_tmol(reference_mol=...)` for an in-memory preparation and
  `p.dump_tmol(path, reference_mol=...)` for native YAML. Require a reference
  when the file leaves elements, bond orders or stereochemistry ambiguous.
- Map atoms by validated graph correspondence, preserve source names and
  charges, and reject ambiguous matches. Compare the resulting ICOOR parents,
  CHIs, proton sampling and connection records before writing. Explain each
  unsupported record or mismatch and leave the source untouched.
- Evaluate tmol's `prepare_single_ligand` with explicit hydrogens, supplied
  charges and `geometry="keep"` for atom typing and bonded parameters.
  Keeping coordinates alone does not guarantee the same atom tree or CHIs.
  Use tmol's writer and reload the output with its own reader.

## Delivery and documentation

1. Start with neutral, charged and aromatic standalone ligands. Test graph,
   charge and atom-name preservation, injection and finite scoring.
2. Cover curated atom trees and frozen torsions. Verify which atoms move when
   each torsion changes. Document the name map and any unsupported features.
3. Add noncanonical polymers with explicit connection geometry and chirality,
   then covalent groups with cross-residue parameters. Test in connected poses.
4. Assess reverse conversion separately. Do not promise score equivalence.

For each supported route, publish an executable example alongside its tests.
Show the exact inputs, fields preserved, fields regenerated and expected
failures. Add the route to the README decision table and agent guidance only
when the corresponding public method exists.
