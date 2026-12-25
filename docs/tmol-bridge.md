# Rosetta to tmol conversion

The experimental bridge targets tmol 1.1.0. For native
generation from SMILES, use [tmol.ligand](https://github.com/RosettaCommons/tmol/tree/master/tmol/ligand).

## Why import an existing file?

A curated Rosetta residue may have named atoms, fitted charges, a deliberately
chosen atom tree and a restricted set of rotatable bonds. Starting again from
SMILES can change each of these. The historical tmol reader discarded polymer
connections and partial charges. Upstream [removed Rosetta compatibility](https://github.com/RosettaCommons/tmol/pull/513).

## Standalone ligands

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
- Alternate charges, unknown records, Rosetta virtual ring shadows and NU
  sampling stop conversion. Preserve the original file for these features.

## Connected residues

Use the [connected examples](../README.md#export-connected-residues).
Both paths require atom types in the default tmol database. They use the
named reference coordinates for internal Cartesian bonded terms and the
Rosetta entries for partial charges, CHIs and the ICOOR tree.

- Internal alpha amino acids require a named N, CA, C and O, plus LOWER on N
  and UPPER on C. The exporter checks the L/D declaration against RDKit,
  maps the ports to down/up and borrows alanine backbone torsions and
  Ramachandran reference, mirrored for D. There is no Dunbrack reference.
  FIRST_SIDECHAIN_ATOM must identify a side-chain heavy atom. It and the
  finite Rosetta REFERENCE energy are omitted. Other numeric properties
  stop conversion. Terminal residues and specialised backbones are untested.
- A pair requires distinct names and one CONN1 dummy per ligand. tmol's
  MMFF94 lookup supplies the joining length and angles on both sides.
  Missing parameters stop export. This route does not fit charges or
  junction torsions, patch a protein side chain or support multiple links.
  Supply a bonded structure with matching names for pose construction.

## Validation and reverse conversion

[Integration tests](../tests/test_tmol.py) reload native files, inject the
database and score on CPU. Cases include charged ligands, both stereoisomers
of butan-2-ol, chloroethane, cyclobutane, toluene, L/D tripeptides and a
two-fragment ligand. Movement tests change named CHIs and check moving
and stationary atoms. No score equivalence with Rosetta is assumed.

A native file alone lacks the original Rosetta MM types, neighbour radius,
comments and ring sampling instructions. General reverse conversion would
have to invent these. Keep the original params file as the editing source.
For a charge update, validate the named graph and use the structured
[editing workflow](../README.md#edit-an-existing-params-file).
