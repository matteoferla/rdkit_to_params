"""Optional tmol adapter for Rosetta residues."""

from __future__ import annotations

import math
import warnings
from dataclasses import replace
from typing import TYPE_CHECKING

from rdkit import Chem
from rdkit.Chem import rdForceFieldHelpers

try:
    import attr
    from biotite.interface.rdkit import from_mol
    from tmol.database import ParameterDatabase
    from tmol.database.chemical import (
        Atom,
        ChiSamples,
        Connection,
        Icoor,
        RawResidueType,
        Torsion,
        UnresolvedAtom,
    )
    from tmol.ligand import NonStandardResidueInfo, prepare_single_ligand
    from tmol.ligand import write_params_file as write_params_file
    from tmol.ligand._connection_params import _connection_record
    from tmol.ligand._registry import LigandPreparation, _build_cartbonded_params
except ModuleNotFoundError as exc:
    raise ImportError(
        "Install rdkit-to-params[tmol] on Python 3.12+ to export tmol ligands"
    ) from exc

if TYPE_CHECKING:
    from rdkit_to_params import Params

_SUPPORTED = {
    "NAME",
    "IO_STRING",
    "AA",
    "TYPE",
    "ATOM",
    "BOND",
    "CHARGE",
    "NET_FORMAL_CHARGE",
    "CHI",
    "PROTON_CHI",
    "ICOOR_INTERNAL",
    "NBR_ATOM",
    "NBR_RADIUS",
    "CUT_BOND",
}


def _validate_reference(p: Params, mol: Chem.Mol) -> tuple[str, ...]:
    if not mol.GetNumConformers() or not mol.GetConformer().Is3D():
        raise ValueError("A 3D reference conformer is required")
    if not all(math.isfinite(v) for xyz in mol.GetConformer().GetPositions() for v in xyz):
        raise ValueError("Non-finite reference coordinates")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Expected a single connected ligand")
    names = []
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if not info or not info.GetName().strip():
            raise ValueError("Every reference atom needs a PDB atom name")
        if not atom.GetAtomicNum() or atom.GetTotalNumHs():
            raise ValueError("Use explicit hydrogen atoms and no connection dummies")
        names.append(info.GetName().strip())
    if (
        len(set(names)) != len(names)
        or len(p.ATOM) != len(names)
        or set(names) != {a.name.strip() for a in p.ATOM}
    ):
        raise ValueError("Reference and params must have identical unique atom names")
    elements = {t.name: t.element for t in ParameterDatabase.get_default().chemical.atom_types}
    # ↓ Rosetta-specific types absent from tmol’s default chemical database.
    elements.update({"aroC": "C", "Haro": "H"})
    indices = {name: i for i, name in enumerate(names)}
    for source in p.ATOM:
        symbol = mol.GetAtomWithIdx(indices[source.name.strip()]).GetSymbol()
        if elements.get(source.rtype.strip(), "").upper() != symbol.upper():
            raise ValueError(f"Unknown or mismatched element for {source.name} ({source.rtype})")
    formal = {c.atom.strip(): int(c.charge) for c in p.CHARGE}
    if len(formal) != len(p.CHARGE):
        raise ValueError("Duplicate CHARGE records")
    if p.NET_FORMAL_CHARGE and p.NET_FORMAL_CHARGE[0].charge != Chem.GetFormalCharge(mol):
        raise ValueError("Net formal charge differs from the reference")
    if not formal.keys() <= set(names) or any(
        name in formal and formal[name] != mol.GetAtomWithIdx(i).GetFormalCharge()
        for i, name in enumerate(names)
    ):
        raise ValueError("Atom formal charge differs from the reference")
    bonds = {
        frozenset((names[b.GetBeginAtomIdx()], names[b.GetEndAtomIdx()])): 4
        if b.GetIsAromatic()
        else int(b.GetBondTypeAsDouble())
        for b in mol.GetBonds()
    }
    if len(bonds) != len(p.BOND) or bonds != {
        frozenset((b.first.strip(), b.second.strip())): b.order for b in p.BOND
    }:
        raise ValueError("Reference bond endpoints or orders differ from params")
    return tuple(names)


def prepare(p: Params, mol: Chem.Mol | None) -> LigandPreparation:
    """Type a copy using tmol, retaining the source's explicit tree and sampling."""
    polymer = p.TYPE[0].body == "POLYMER"
    if not polymer and (p.TYPE[0].body != "LIGAND" or p.CONNECT):
        raise ValueError("Use dump_tmol_pair for two single-port ligands")
    if mol is None:
        raise ValueError("Supply reference_mol for a parsed params file")
    supported = _SUPPORTED | (
        {"CONNECT", "PROPERTIES", "FIRST_SIDECHAIN_ATOM", "NUMERIC_PROPERTY"} if polymer else set()
    )
    unsupported = [k for k in p.fields if k not in supported and getattr(p, k)]
    if unsupported or any(a.alternate_partial is not None for a in p.ATOM):
        raise ValueError(f"Unsupported ligand records or alternate charges: {unsupported}")
    if polymer:
        return _connected(p, mol, peptide=True)[0]
    names = _validate_reference(p, mol)
    if not p.NBR_ATOM or p.NBR_ATOM[0].body.strip() not in names:
        raise ValueError("NBR_ATOM must name a ligand atom")
    tree = _tree(p, set(names))
    torsions, samples = _torsions(p, {i.name: i.parent for i in tree})
    if p.CUT_BOND:
        warnings.warn(
            "CUT_BOND is Rosetta-specific. tmol determines ring closure independently.",
            stacklevel=3,
        )
    charges = {a.name.strip(): a.partial for a in p.ATOM}
    if not all(math.isfinite(v) for v in charges.values()):
        raise ValueError("Partial charges must be finite")
    reference = Chem.Mol(mol)
    Chem.Kekulize(reference, clearAromaticFlags=True)
    array = from_mol(reference, conformer_id=reference.GetConformer().GetId(), add_hydrogen=False)
    array.atom_name = list(names)
    info = NonStandardResidueInfo(
        res_name=p.NAME,
        component_type="NON-POLYMER",
        atom_names=names,
        elements=tuple(array.element),
        coords=array.coord,
        atom_array=array,
        partial_charges=charges,
        protonate=False,
        source_atom_order=tuple(a.GetIdx() for a in reference.GetAtoms() if a.GetAtomicNum() != 1),
    )
    prep = prepare_single_ligand(info, name_source=info)
    if prep.partial_charges != charges:
        raise ValueError("tmol changed atom names or partial charges")
    residue = attr.evolve(
        prep.residue_type,
        icoors=tree,
        torsions=torsions,
        chi_samples=samples,
        default_jump_connection_atom=p.NBR_ATOM[0].body.strip(),
    )
    return replace(prep, residue_type=residue)


def _tree(p: Params, names: set[str]) -> tuple[Icoor, ...]:
    """Translate Rosetta degrees to tmol radians and validate the rooted tree."""
    tree = tuple(
        Icoor(
            i.child.strip(),
            math.radians(i.phi),
            math.radians(i.theta),
            i.distance,
            i.parent.strip(),
            i.second_parent.strip(),
            i.third_parent.strip(),
        )
        for i in p.ICOOR_INTERNAL
    )
    if len(tree) != len(names) or {i.name for i in tree} != names:
        raise ValueError("Expected one ICOOR per atom")
    # ↓ tmol positions the first three rows directly, then builds frames in order.
    placed: set[str] = set()
    for index, i in enumerate(tree):
        frame = {i.parent, i.grand_parent, i.great_grand_parent}
        if not frame <= names:
            raise ValueError("Unknown ICOOR reference")
        if not all(math.isfinite(v) for v in (i.d, i.phi, i.theta)) or i.d < 0:
            raise ValueError("Invalid ICOOR geometry")
        if index == 0:
            if i.parent != i.name or i.d != 0:
                raise ValueError("First ICOOR must be the root")
        elif i.parent not in placed or i.d == 0:
            raise ValueError("Expected an earlier ICOOR parent and a positive distance")
        if index == 2 and {i.parent, i.grand_parent} != placed:
            raise ValueError("Third ICOOR must use both earlier atoms")
        if index >= 3 and (len(frame) != 3 or not frame <= placed):
            raise ValueError("ICOOR frame needs three distinct earlier atoms")
        placed.add(i.name)
    return tree


def _torsions(
    p: Params, parents: dict[str, str]
) -> tuple[tuple[Torsion, ...], tuple[ChiSamples, ...]]:
    """Keep source numbering, including a deliberately empty CHI list."""
    torsions = []
    for n, chi in enumerate(p.CHI, 1):
        atoms = [a.strip() for a in (chi.first, chi.second, chi.third, chi.fourth)]
        if int(chi.index) != n or not set(atoms) <= parents.keys():
            raise ValueError("Invalid CHI atom or numbering")
        if parents[atoms[2]] != atoms[1]:
            raise ValueError("CHI axis disagrees with ICOOR parent")
        torsions.append(Torsion(f"chi{n}", *(UnresolvedAtom(atom=a) for a in atoms)))
    samples = []
    for sample in p.PROTON_CHI:
        if (
            not sample.extra
            or not 1 <= sample.chi_index <= len(torsions)
            or sample.extra[0] != len(sample.extra) - 1
        ):
            raise ValueError("Invalid PROTON_CHI reference or EXTRA count")
        samples.append(
            ChiSamples(f"chi{sample.chi_index}", tuple(sample.samples), tuple(sample.extra[1:]))
        )
    return tuple(torsions), tuple(samples)


def _connected(p: Params, mol: Chem.Mol, *, peptide: bool) -> tuple[LigandPreparation, Chem.Mol]:
    ports = {"LOWER": "N", "UPPER": "C"}
    if not peptide:
        ports = {"CONN1": p.CONNECT[0].atom_name.strip()}
    if (
        len(p.CONNECT) != len(ports)
        or {c.connect_name: c.atom_name.strip() for c in p.CONNECT} != ports
    ):
        raise ValueError("Expected LOWER on N and UPPER on C")
    props = {v for entry in p.PROPERTIES for v in entry.values}
    if peptide and props not in ({"PROTEIN", "ALPHA_AA", "L_AA"}, {"PROTEIN", "ALPHA_AA", "D_AA"}):
        raise ValueError("Expected explicit L or D alpha amino acid")
    if any(not a.GetPDBResidueInfo() for a in mol.GetAtoms()):
        raise ValueError("Missing PDB atom name")
    if peptide:
        stereo = "@" if "D_AA" in props else "@@"
        query = Chem.MolFromSmarts(f"N[C{stereo}H]([!#1])C(=O)")
        labels = [a.GetPDBResidueInfo().GetName().strip() for a in mol.GetAtoms()]
        if not any(
            [labels[m[k]] for k in (0, 1, 3, 4)] == ["N", "CA", "C", "O"]
            for m in mol.GetSubstructMatches(query, useChirality=True)
        ):
            raise ValueError("Backbone names or chirality disagree with the reference")
    ref = Chem.RWMol(mol)
    seen = set()
    for a in reversed(list(ref.GetAtoms())):
        if a.GetAtomicNum():
            continue
        port = a.GetPDBResidueInfo().GetName().strip()
        if a.GetDegree() != 1 or a.GetBonds()[0].GetBondTypeAsDouble() != 1:
            raise ValueError("Expected a single bond to the connection dummy")
        if (
            port in seen
            or ports.get(port) != a.GetNeighbors()[0].GetPDBResidueInfo().GetName().strip()
        ):
            raise ValueError("Mismatched connection dummy")
        seen.add(port)
        a.GetNeighbors()[0].SetNoImplicit(True)
        ref.RemoveAtom(a.GetIdx())
    if seen != set(ports):
        raise ValueError("Missing connection dummy")
    ref.UpdatePropertyCache()
    names = _validate_reference(p, ref)
    if peptide:
        sidechain = {
            name
            for i, name in enumerate(names)
            if name not in {"N", "CA", "C", "O"} and ref.GetAtomWithIdx(i).GetAtomicNum() > 1
        }
        if p.FIRST_SIDECHAIN_ATOM and p.FIRST_SIDECHAIN_ATOM[0].body.strip() not in sidechain:
            raise ValueError("FIRST_SIDECHAIN_ATOM must name a side-chain heavy atom")
        if any(
            prop.tag != "REFERENCE" or not math.isfinite(prop.value) for prop in p.NUMERIC_PROPERTY
        ):
            raise ValueError(
                "Unsupported NUMERIC_PROPERTY. Only finite Rosetta REFERENCE is recognised"
            )
    if peptide and set(names) & {"H1", "H2", "H3", "OXT"}:
        raise ValueError("Use rename_atom() for H1/H2/H3/OXT before applying tmol terminal patches")
    if not p.NBR_ATOM or p.NBR_ATOM[0].body.strip() not in names:
        raise ValueError("Invalid NBR_ATOM")
    if any(not math.isfinite(a.partial) or a.alternate_partial is not None for a in p.ATOM):
        raise ValueError("Expected finite single partial charges")
    db = ParameterDatabase.get_default().chemical
    if any(r.name == p.NAME for r in db.residues):
        raise ValueError("Choose a unique tmol residue name")
    ala = next(r for r in db.residues if r.name == "ALA")
    types = {t.name for t in db.atom_types}
    atoms = tuple(Atom(a.name.strip(), a.rtype.strip()) for a in p.ATOM)
    if any(a.atom_type not in types for a in atoms):
        raise ValueError("Unknown tmol atom type")
    orders = {1: "SINGLE", 2: "DOUBLE", 3: "TRIPLE", 4: "AROMATIC"}
    bonds = tuple(
        (
            b.first.strip(),
            b.second.strip(),
            orders[b.order],
            ref.GetBondBetweenAtoms(
                names.index(b.first.strip()), names.index(b.second.strip())
            ).IsInRing(),
        )
        for b in p.BOND
    )
    tree = _tree(p, set(names) | set(ports))
    rename = {"LOWER": "down", "UPPER": "up"}
    tree = tuple(
        attr.evolve(
            i,
            **{
                k: rename.get(getattr(i, k), getattr(i, k))
                for k in ("name", "parent", "grand_parent", "great_grand_parent")
            },
        )
        for i in tree
    )
    torsions, samples = _torsions(p, {i.name: i.parent for i in tree})
    mirror = "D_AA" in props
    polymer = attr.evolve(ala.properties.polymer, sidechain_chirality="d" if mirror else "l")
    if not peptide:
        polymer = attr.evolve(
            polymer,
            is_polymer=False,
            polymer_type=None,
            backbone_type=None,
            mainchain_atoms=None,
            sidechain_chirality="NA",
        )
    rt = RawResidueType(
        is_ligand_fragment=not peptide,
        connections=ala.connections if peptide else (Connection("CONN1", ports["CONN1"]),),
        default_jump_connection_atom=p.NBR_ATOM[0].body.strip(),
        name=p.NAME,
        base_name=p.NAME,
        name3=p.NAME,
        io_equiv_class=p.NAME,
        atoms=atoms,
        atom_aliases=(),
        bonds=bonds,
        icoors=tree,
        torsions=ala.torsions + torsions if peptide else torsions,
        chi_samples=samples,
        properties=attr.evolve(ala.properties, is_canonical=False, polymer=polymer),
        one_letter_code=None,
        rama_reference="ALA" if peptide else None,
        dunbrack_reference=None,
        reference_mirrored=mirror,
    )
    coords = dict(zip(names, ref.GetConformer().GetPositions(), strict=True))
    return LigandPreparation(
        rt, {a.name.strip(): a.partial for a in p.ATOM}, _build_cartbonded_params(rt, coords)
    ), ref


def prepare_pair(first: Params, second: Params) -> list[LigandPreparation]:
    """Join named attachment atoms on a copy for tmol's MMFF94 junction lookup."""
    if first.NAME == second.NAME:
        raise ValueError("Use distinct residue names")
    preps: list[LigandPreparation] = []
    maps: list[dict[str, int]] = []
    adjacency: list[dict[str, list[str]]] = []
    joined = Chem.RWMol()
    for p in (first, second):
        if p.mol is None or p.TYPE[0].body != "LIGAND" or len(p.CONNECT) != 1:
            raise ValueError("Expected two single-port ligands with RDKit references")
        if any(getattr(p, k) for k in set(p.fields) - _SUPPORTED - {"CONNECT"}):
            raise ValueError("Unsupported connected ligand records")
        prep, ref = _connected(p, p.mol, peptide=False)
        preps.append(prep)
        offset = joined.GetNumAtoms()
        names = [a.GetPDBResidueInfo().GetName().strip() for a in ref.GetAtoms()]
        maps.append({n: offset + i for i, n in enumerate(names)})
        adjacency.append(
            {
                names[a.GetIdx()]: [names[b.GetIdx()] for b in a.GetNeighbors()]
                for a in ref.GetAtoms()
            }
        )
        joined.InsertMol(ref)
    left, right = (prep.residue_type for prep in preps)
    joined.AddBond(
        maps[0][left.connections[0].atom], maps[1][right.connections[0].atom], Chem.BondType.SINGLE
    )
    Chem.SanitizeMol(joined)
    props = rdForceFieldHelpers.MMFFGetMoleculeProperties(joined)
    if props is None:
        raise ValueError("MMFF94 unavailable for this junction")
    record = _connection_record(joined, props, left, right, maps, ("CONN1", "CONN1"), adjacency)
    return [replace(preps[0], connection_params=(record,)), preps[1]]
