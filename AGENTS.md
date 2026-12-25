# Editing Rosetta params

Read the tested workflow in [README.md](README.md#edit-an-existing-params-file) first.

- Start an edit with `Params.load(path)` or `Params.loads(text)`. Use the structured entries and `dump` or `dumps`. Avoid splitting columns, regex substitutions, global replacements and handwritten serialisers.
- For an atom rename use `p.rename_atom(old, new)`. Changing only `p.ATOM[i].name` leaves dangling references. Check external conformers, restraints and selectors separately.
- Look up atoms by stripped name within a residue. Verify chemical correspondence before moving data between molecules. Use `atom.partial` for partial charges, `p.CHARGE` for formal charges and `p.NET_FORMAL_CHARGE` for the residue total.
- Reserve `Params.from_smiles` and `Params.from_mol` for generation. Rebuilding a curated file can replace its atom tree, charges and torsions. Use `load_mol` or `load_smiles` for edits before a single `convert_mol()`.
- Inspect `p.OTHERS` and parse warnings. If a record lacks support, identify the missing contract and add a regression before extending the parser. Preserve the input file.
- Write a separate output, reload it and compare the intended change and preserved data. Check names, charge values, bonds, connections, ICOOR parents and CHI references as applicable. A successful parse alone does not establish Rosetta scoring compatibility.

For new user-facing operations, document a runnable example and test it. State which data are preserved, regenerated or unsupported, especially for format conversion.

For standalone tmol export, use `p.to_tmol()` or `p.dump_tmol("LIG.tmol")`
with the optional tmol dependency. A parsed file requires `reference_mol=`.
Check [conversion limits](docs/tmol-bridge.md) before exporting. Avoid
handwritten YAML and never rebuild a curated ligand from SMILES as a fallback.

For internal L/D alpha amino acids, retain LOWER and UPPER and check
terminal atom names. For two single-port ligand fragments use
`left.dump_tmol_pair(right, "pair.tmol")`. Follow the
[connected examples](README.md#export-connected-residues).
