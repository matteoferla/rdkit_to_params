# RDKit to params
Create or modify Rosetta params files (topology files) from scratch, RDKit mols or another params file.

[![Read the Docs](https://img.shields.io/readthedocs/rdkit-to-params)](https://rdkit-to-params.readthedocs.io/en/latest/index.html)
[![https img shields io pypi pyversions rdkit to params logo python](https://img.shields.io/pypi/pyversions/rdkit--to--params?logo=python)](https://pypi.org/project/rdkit-to-params)
[![https img shields io pypi v rdkit to params logo python](https://img.shields.io/pypi/v/rdkit--to--params?logo=python)](https://pypi.org/project/rdkit-to-params)
[![https img shields io pypi dm rdkit to params logo python](https://img.shields.io/pypi/dm/rdkit_to_params?logo=python)](https://pypi.org/project/rdkit-to-params)
[![https img shields io github license matteoferla rdkit_to_params logo github](https://img.shields.io/github/license/matteoferla/rdkit_to_params?logo=github)](https://github.com/matteoferla/rdkit_to_params/blob/main/LICENSE)
[![https img shields io github last commit matteoferla rdkit_to_params logo github](https://img.shields.io/github/last-commit/matteoferla/rdkit_to_params?logo=github)](https://github.com/matteoferla/rdkit_to_params)
[![https img shields io github commit activity m matteoferla rdkit_to_params logo github](https://img.shields.io/github/commit-activity/m/matteoferla/rdkit_to_params?logo=github)](https://github.com/matteoferla/rdkit_to_params)

## Choose the starting point

Install with `uv add rdkit-to-params` or `pip install rdkit-to-params`. The package
requires Python 3.10+ and installs RDKit. PyRosetta is optional for editing files.

| What you have | Start here | What you get |
|---|---|---|
| Existing Rosetta file | `Params.load("LIG.params")` | Editable entries, no RDKit molecule |
| Params text in memory | `Params.loads(text)` | The same entries, ready for `p.dumps()` |
| SMILES or a prepared RDKit molecule | `Params.from_smiles(smiles)` or `Params.from_mol(mol)` | Generated entries and `p.mol` |
| Molecule requiring changes before generation | `Params.load_mol(mol)` or `Params.load_smiles(smiles)` | Prepared molecule. Call `p.convert_mol()` after editing |
| PDB names and a SMILES template | `Params.from_smiles_w_pdbfile(path, smiles, name="LIG")` | Generated entries with mapped names |
| Standalone ligand or internal L/D alpha amino acid | `p.dump_tmol("LIG.tmol")` | Native tmol file using the named reference |
| Two ligand fragments with one attachment each | `a.dump_tmol_pair(b, "pair.tmol")` | Both fragments and their MMFF94 junction |

## Edit an existing params file

**Load the file, edit the entries, save a copy and reload it.** Regenerating
from SMILES can replace curated charges, atom names, torsions and internal
coordinates. Editing individual lines can leave references to the old atom.

Run the blocks below in order. For the example, copy
[the PHE fixture](https://github.com/matteoferla/rdkit_to_params/blob/main/tests/assets/official_PHE.params)
to a working directory as `PHE.params`. This is a file-editing exercise.
The output retains the PHE residue identity.

### Inspect and rename an atom

```python
from rdkit_to_params import Params

p = Params.load("PHE.params")
print([(a.name.strip(), a.rtype, a.partial) for a in p.ATOM])
print(p.CHI)
p.rename_atom("CB", "CX")
assert p.CHI[0].third.strip() == "CX"
assert p.CHI[1].second.strip() == "CX"
```

Use `rename_atom` so the library updates linked records including bonds,
torsions and ICOOR references. Assigning `atom.name` alone misses those
references. Choose a unique name of up to four characters. Use a temporary
unused name for swaps. External PDBs, rotamer files and constraints need
their own updates.

### Edit partial charges by atom name

This example transfers 0.01 charge units between two atoms to demonstrate
the API. Use validated values for real calculations.

```python
from math import fsum, isclose

atoms = {a.name.strip(): a for a in p.ATOM}
assert len(atoms) == len(p.ATOM)
total = fsum(a.partial for a in p.ATOM)
atoms["CX"].partial += 0.01
atoms["CG"].partial -= 0.01
```

The optional second ATOM charge is `atom.alternate_partial`. Per-atom formal
charges live in `p.CHARGE` and the whole-residue integer in
`p.NET_FORMAL_CHARGE`. Changing a partial charge does not update either.
When transferring charges between structures, verify the correspondence
using the molecular graph. Atom names alone can be misleading.

### Change one internal distance

Select the entry by its child atom. Here the example sets the CG–CX
distance to 1.500 Å. Check the parent first so that a different rooting
cannot silently redirect the edit. The reference atoms remain unchanged.

```python
cg, = (ic for ic in p.ICOOR_INTERNAL if ic.child.strip() == "CG")
assert cg.parent.strip() == "CX"
cg.distance = 1.500
```

### Save and verify

```python
p.dump("edited.params")
check = Params.load("edited.params")
saved_cg, = (ic for ic in check.ICOOR_INTERNAL if ic.child.strip() == "CG")
assert saved_cg.parent.strip() == "CX" and saved_cg.distance == cg.distance
assert isclose(fsum(a.partial for a in check.ATOM), total, abs_tol=1e-10)
assert {a.name.strip(): a.partial for a in check.ATOM} == {
    name: atom.partial for name, atom in atoms.items()
}
assert check.CHI[0].third.strip() == "CX"
```

For in-memory work use `check = Params.loads(p.dumps())`. Serialisation can
change whitespace, record order and comment placement. The default reader
warns about unrecognised headers and stores them in `p.OTHERS`. Use
`skip_unknown=False` to raise instead. Review opaque records separately
because their internal atom references cannot be updated automatically.

### Find the right entry

| Task | API |
|---|---|
| Inspect available headers | `p.fields` |
| Get a padded name for a reference | `p.get_correct_atomname("CX")` |
| Change the three-letter residue name | `p.NAME = "PHX"` also updates `p.IO_STRING[0].name3` |
| Read bond endpoints and order | `bond.first`, `bond.second`, `bond.order` in `p.BOND` |
| Inspect connections | `c.atom_name` and `c.connect_name` in `p.CONNECT`, including LOWER and UPPER |
| Inspect internal coordinates | `ic.child`, `ic.parent`, `ic.second_parent`, `ic.third_parent`, `ic.distance`, `ic.phi`, `ic.theta` in `p.ICOOR_INTERNAL` |
| Inspect dihedrals | `chi.index`, `chi.first`, `chi.second`, `chi.third`, `chi.fourth` in `p.CHI` |
| Add a residue property | `p.PROPERTIES.append("HYDROPHOBIC")` |
| Remove an optional singleton when present | `del p.ROTAMER_AA[0]` |

Python collection indices start at zero. Rosetta CHI numbers start at one.
After changing CHI order check `PROTON_CHI` and rotamer references. Changing
`NBR_ATOM` alone does not reroot the ICOOR tree.

## Generate a new residue

```python
from rdkit_to_params import Params

p = Params.from_smiles("CCO", name="ETH")
p.dump("ETH.params")
p.dump_pdb("ETH.pdb")
```

For an existing RDKit molecule, supply explicit hydrogens and the intended
protonation state. Use `Params.from_mol(mol, name="LIG")` to convert it in
one step. To transfer names from another molecule before generating entries,
use the staged route with your RDKit molecules `mol` and `template`.

```python
p = Params.load_mol(mol, name="LIG")
p.rename_from_template(template)
p.convert_mol()
p.dump("LIG.params")
```

For index-based naming use `p.rename_from_dict({0: "C1", 1: "C2"})` on the
prepared molecule. For a matched substructure use
`p.rename_by_substructure(query, names)` with names in query order.
The `from_*` methods already call `convert_mol()`. Calling it again rebuilds
entries and can discard direct edits.

For conformers, generate and align the conformations first. Use
`p.dump_pdb_conf("LIG_conf.pdb")` and `p.PDB_ROTAMERS.append("LIG_conf.pdb")`
before saving. PDB exports omit dummy atoms by default.

### Supply charges before conversion

Use `p.set_partial_charges_from_list(charges)` on a prepared molecule before
`p.convert_mol()`. The list follows RDKit atom order, including hydrogens and
connection dummies. The setter updates molecule properties. It does not
rewrite already generated ATOM entries.

Alternatively, when every atom already has a numeric RDKit property such as
`ESPCharge`, use `Params.from_mol(mol, name="LIG", pcharge_prop_name="ESPCharge")`.
Verify the exported charges against the source.

## Export a standalone ligand to tmol

For experimental tmol support on Python 3.12+, install with
`uv add 'rdkit-to-params[tmol]>=1.4.0'` or `uv pip install '.[tmol]'` from source. The base package does
not import tmol. For new molecules that only need tmol parameters, see
[tmol.ligand](https://github.com/RosettaCommons/tmol/tree/master/tmol/ligand).

```python
from rdkit_to_params import Params
from tmol.ligand import load_params_file

original = Params.from_smiles("CCO", name="ZXQ")
source = Params.loads(original.dumps())
source.dump_tmol("ZXQ.tmol", reference_mol=original.mol)
prepared, = load_params_file("ZXQ.tmol")
assert prepared.partial_charges == {a.name.strip(): a.partial for a in source.ATOM}
```

For a file, use `source = Params.load("LIG.params")` and supply the matching
named RDKit molecule with explicit hydrogens and a 3D conformer. A molecule-backed
object can use `original.to_tmol()` directly for an in-memory preparation.
Keep the reference and params atom names synchronised.

The exporter takes charges, ICOORs and CHIs from the Rosetta entries. tmol
generates its own atom types and Cartesian bonded parameters for standalone ligands.

## Export connected residues

For an internal alpha amino acid, keep both named connection dummies.
The terminal patches reserve H1, H2, H3 and OXT. Rename any collisions
before export so the entries and reference stay in sync.

```python
from rdkit_to_params import Params

residue = Params.from_smiles("*N[C@@H](CC)C(=O)*", name="XAB")
residue.rename_atom("H3", "HB1")
residue.dump_tmol("XAB.tmol")
```

For two ligand fragments, each star marks one end of the same single bond.
Supply both molecule-backed objects. The exporter joins copies to calculate
the junction parameters. Your input structure must declare the inter-residue
bond when building the tmol pose.

```python
from rdkit_to_params import Params

left = Params.from_smiles("*CCO", name="ZXA")
right = Params.from_smiles("*CCC", name="ZXB")
left.dump_tmol_pair(right, "pair.tmol")
```

Review the partial charges for the joined molecule. Fragment charges remain
as supplied. See the [conversion limits and validation tests](https://github.com/matteoferla/rdkit_to_params/blob/main/docs/tmol-bridge.md).

## More resources

- [API reference](https://rdkit-to-params.readthedocs.io/en/latest/rdkit_to_params.html)
- [Agent instructions](https://github.com/matteoferla/rdkit_to_params/blob/main/AGENTS.md)
- [Web interface](https://direvo.mutanalyst.com/params)

## Constraints

The self-standing class `Constraints` is for generating constraint files, which are a must with covalent attachments
in order to stop janky topologies.
The class is instantiated with a pair of SMILES, each with at least a real atom and with one attachment point,
the first is the ligand and the second is its peptide target. The names of the heavy atoms and the Rosetta residue "numbers".

```python
from rdkit_to_params import Constraints
c = Constraints(smiles=('*C(=N)', '*SC'), names= ['*', 'CX', 'NY', '*', 'SG', 'CB'], ligand_res= '1B', target_res='145A')
c.dump('con.con')
# individual strings can be accessed
c.atom_pair_constraint
c.angle_constraint
c.dihedral_constraint
c.custom_constraint # if you want to add your own before `str`, `.dumps`, `.dump`.
```

Do note that to make covalent links work in Rosetta, NGL and a few other places you need a LINK record, here is a f-string
for it:

    f'LINK        {target_atom: >4} {target_resn: >3} {p_chain[:1]} {target_resi: >3}                '+\
    f'{ligand_atom: >4} {ligand_resn: >3} {ligand_chain[:1]} {ligand_resi: >3}     1555   1555  1.8\n'

This is not to be confused with CCP4 REFMAC's `LINKR`, which are however easy to covert.
Alternatively, you can add it after importing the pose, _cf._ `pose.residue(lig_pos).connect_map`.

## Bond order
Rosetta `BOND` and `BOND_TYPE` records both appear in `params.BOND`.
A PDB export may lose bond orders. Given a PyRosetta `pose` and the
corresponding molecule-backed `params`, use the RDKit molecule as a template.

    
```python
import pyrosetta
from rdkit import Chem
from rdkit.Chem import AllChem

# pose to string
buffer = pyrosetta.rosetta.std.stringbuf()
pose.dump_pdb(pyrosetta.rosetta.std.ostream(buffer))
pdbblock = buffer.str()
# get the residue
mol = Chem.MolFromPDBBlock(pdbblock, proximityBonding=False, removeHs=False)
ligand = Chem.SplitMolByPDBResidues(mol, whiteList=[params.NAME])[params.NAME]
# fix bond order
template = AllChem.DeleteSubstructs(params.mol, Chem.MolFromSmiles('*'))
ligand = AllChem.AssignBondOrdersFromTemplate(template, ligand)
```

## Amino acids

A `*C(=O)C([*:3])[NH]*` molecule, where R3 is whatever sidechain is automatically converted into an amino acid.
Omitting the hydrogen on the amine is fine (implicit), so `*C(=O)C([*:3])N*` is also automatically accepted.
Likewise, a secondary amine like in proline, `*C(=O)C1CCCN1*`, is automatically determined to be an amino acid.
Omitting the double bond of the carboxyl will result in a hydroxyl backbones amino acid, which will behave like `C=[OH+]`
for properties, but without the partial charge.
The criterion for an amino acid is if the substracture `*NCC(~O)*` is matched (see `_aminoacid_override`).

However, `C(=O)C([*:3])[NH]` will be parsed as `[CH](=O)C([*:3])[NH]`, i.e. with a radical amine and an aldehyde.

Here is an example of making a sequence with a custom residue (without writing to file):
```python
import nglview as nv
from rdkit_to_params import Params
import pyrosetta

pyrosetta.init()
# make params
p = Params.from_smiles('CCCCC(N*)C(*)=O', name='NLE')
p.PROPERTIES.append('ALIPHATIC')
p.PROPERTIES.append('HYDROPHOBIC')
# p.test() would test it in isolation.

# add to pose
pose = pyrosetta.Pose()
rst = p.add_residuetype(pose)
pyrosetta.rosetta.core.pose.make_pose_from_sequence(pose, 'AX[NLE]A', rst)

# relax and show
scorefxn = pyrosetta.get_fa_scorefxn()
relax = pyrosetta.rosetta.protocols.relax.FastRelax(scorefxn, 15)
relax.apply(pose)
nv.show_rosetta(pose)
```

### Greek
In the amino acid case, the class attribute `greekification` changes the atomnames to CB, CD2 etc.
It is by default `True`. It is called during `fix_mol`, a step in `load_mol`/`load_smiles`,
so should be safe for rename methods.

### Reference Energy (ref_nc) for ncAAs
The class attribute `auto_ref` (default `True`, like `greekification`) adds
`NUMERIC_PROPERTY REFERENCE` during conversion for ncAAs. The value is estimated
from RDKit descriptors:

    ref ≈ −5.01 + 1.97 × MR/heavy − 1.28 × NOCount + 1.32 × NumHBD − 1.48 × |Charge|

With −2.8 REU for proline-like (aliphatic ring) residues (LOO R²=0.65, RMSE≈1.0).
Set `Params.auto_ref = False` to disable, or call `p.add_ref_energy()` manually.
Remember to enable `ref_nc` weight on your ScoreFunction.

### From RCSB PDB
The PDB has ligand definitions (chemical components) that can be downloaded
as a cif file.
If Gemmi is installed the function `chemcomp_to_mol` in `rdkit_to_params.mol_from_compchem_block`
can be used to download and convert a chemical component to an RDKit mol.
Note that not all PDB chemical components definitions are perfect and some manual fixing may be required.

## Terminal caps

To make a cap, there is a quick way:

```python
p = Params.from_smiles('*NCC', name='CAP', atomnames={1: ' N  ', 2: ' CA '})
p.make_C_terminal_cap(mainchain_atoms=['N', 'CA'])

p = Params.from_smiles('*C(=O)C', name='CAP', atomnames={1: ' C  ', 2: ' O  ', 3: ' CA '})
p.make_N_terminal_cap(mainchain_atoms=['C', 'CA'])
```

These methods also accept `connection_idx`, which is the Fortran-style index of the connection that will become a LOWER/UPPER.
i.e. if the cap is further connected but not as a polymer, say `*NCC*`.

Do note:

* `.test()` does not work on a terminal cap and will segfault
* `mainchain_atoms` will change Rosetta atom-types only if the name matches
* The code accepts only cases with 3 or more atoms (so a `*=O` cap is a no go and requires virtual atoms added manually)
    
## Geometry and sampling

For generic atom types use `Params.from_mol(mol, generic=True)`. Check that
the target residue type set recognises the assigned types. Automatic ring sampling
uses five- and six-membered non-aromatic rings. Other sizes retain CUT_BOND but
omit ADD_RING, NU and virtual shadow generation with a warning. With seven- and
eight-membered aliphatic conformer sets available for your score function, call
`p.add_ring_virtual_shadows(extended=True)` on the molecule-backed object.

Conversion retains backbone, mainchain, metal-binding and active-coordinate
metadata. For alpha amino acids it derives FIRST_SIDECHAIN_ATOM from emitted
heavy-atom order unless explicitly supplied. Glycine uses NONE.

### ICOOR atom tree

Rosetta represents each residue's geometry as an **internal-coordinate tree** (ICOOR).
Each ICOOR entry places a child using three reference atoms.

```
ICOOR_INTERNAL  <child>  <phi>  <theta>  <distance>  <parent>  <angle_ref>  <torsion_ref>
```

* **child** — the atom being placed (A4)
* **parent** — atom it is bonded to in the tree (A3); `atom_base(child) == parent`
* **angle_ref** (A2) — defines the bond angle A4-A3-A2
* **torsion_ref** (A1) — defines the dihedral A4-A3-A2-A1

The first three lines are special (bootstrap):

1. Root atom: self-referential (`child == parent`)
2. First neighbour: placed relative to root
3. Second neighbour: completes the initial coordinate frame

For generated alpha amino acids the initial frame is N, CA and C. Polymer connections extend this to:
N → CA → C → UPPER → O → LOWER.

For **ligands** the code searches for a valid heavy-atom triplet (root, parent, grandparent)
by rotating through the atom deque until one is found where each atom has at least one
unseen non-dummy neighbour. After the bootstrap, remaining atoms are added by BFS:
for each undescribed atom, find a described parent, then a described sibling of that parent,
then (if only one sibling) a described cousin. This guarantees the tree grows outward.

### CHI dihedrals

**CHI entries** define rotatable-bond dihedrals as four-atom quadruplets `a-b-c-d`.
Rosetta requires that `atom_base(c) == b` in the ICOOR tree — i.e. atom c's tree-parent
must be atom b. Likewise `atom_base(d) == c` is preferred.

For alpha amino acids the generator walks outwards from CA, skips backbone bonds
and allows rotation into a ring while excluding bonds within the ring.
For other ligands the search is **bond-centric**: iterate all mol bonds, keep those that are single bonds
between non-ring, non-dummy heavy atoms, then orient each bond `(b, c)` so that
`icoor_parent[c] == b`. Flanking atoms `a` and `d` are chosen preferring ICOOR children
and non-ring atoms. Bonds where neither orientation satisfies the constraint are skipped.

### PROTON_CHI

**PROTON_CHI** entries tell the packer to sample discrete rotamers for polar hydrogens
(hydroxyl, thiol, amine). Without them, OH/SH/NH torsions are never explored during
side-chain packing. A PROTON_CHI references an existing CHI by index — either one ending
in H (e.g. SER: `CA CB OG HG`) or one ending at the polar atom itself (e.g. LYS:
`CG CD CE NZ`). The sampling rules follow canonical Rosetta params:

| Group | Samples | Extra |
|-------|---------|-------|
| O-H / S-H | 18 × 20° | EXTRA 0 |
| N-H (1–2 H) | 0°, 180° | EXTRA 1 20 |
| N-H₃⁺ (≥3 H) | 60°, −60°, 180°, 0°, 120°, −120° | EXTRA 1 20 |

## Footnote

To save a ResidueType in PyRosetta to a params file, the command is:

```python
pyrosetta.rosetta.core.chemical.write_topology_file(residuetype, 'foo.params')  # noqa
```

## Legal Disclaimer
The author, Matteo Ferla, is not affiliated with either Rosetta or RDKit.

[![Matteo Ferla orcid](https://img.shields.io/badge/orcid-0000--0002--5508--4673-a6ce39?logo=orcid)](https://orcid.org/0000--0002--5508--4673)
[![Matteo Ferla googlescholar](https://img.shields.io/badge/google--scholar-gF--bp_cAAAAJ-success?logo=googlescholar)](https://scholar.google.com/citations?user=gF--bp_cAAAAJ&hl=en)
[![Matteo Ferla twitter](https://img.shields.io/twitter/follow/matteoferla?label=Follow&logo=twitter)](https://twitter.com/matteoferla) 
[![Matteo Ferla stackoverflow](https://img.shields.io/stackexchange/stackoverflow/r/4625475?logo=stackoverflow)](https://stackoverflow.com/users/4625475)
[![Matteo Ferla stackexchange](https://img.shields.io/stackexchange/bioinformatics/r/6322?logo=stackexchange)](https://bioinformatics.stackexchange.com/users/6322) 
[![Matteo Ferla googlemail](https://img.shields.io/badge/email-gmail-informational&logo=googlemail)](https://mailhide.io/e/Ey3RNO2G) 
[![Matteo Ferla Oxford](https://img.shields.io/badge/email-Oxford-informational&logo=googlemail)](https://mailhide.io/e/Y1dbgyyE)

## Migrating existing params files

Earlier readers could consume part of a partial charge as the MM type when fields
were separated by a single space. Re-read original files before converting them.
If an earlier conversion already changed the charge values, regenerate them from
the original molecule or charge source. Check per-atom values as well as totals.

Newly generated alpha amino acids use the peptide connection length of 1.328685 Å.
The generator leaves unspecified stereochemistry unassigned and no longer assumes
an alanine backbone template. Check custom scoring settings and regenerate rotamer
tables and torsion restraints if the atom tree or CHI numbering changes. Loading
an existing file preserves its explicit internal coordinates and torsions.

Atom names must be unique. A conflicting rename raises an error. Use a spare name
when swapping labels and verify atom correspondence from the molecular graph
before transferring charges or restraints between molecules.

D/L assignment uses the alpha hydrogen as a stereochemical reference. For a
specified chiral alpha centre with two non-hydrogen side chains, generation
raises `ValueError` because the generator cannot choose which substituent
defines the side chain. Unspecified and achiral centres remain unlabelled.
