"""Optional tmol adapter for standalone Rosetta ligands."""

from __future__ import annotations

import math
import warnings
from dataclasses import replace
from typing import TYPE_CHECKING

from rdkit import Chem

try:
    import attr
    from biotite.interface.rdkit import from_mol
    from tmol.database import ParameterDatabase
    from tmol.database.chemical import ChiSamples, Icoor, Torsion, UnresolvedAtom
    from tmol.ligand import NonStandardResidueInfo, prepare_single_ligand
    from tmol.ligand import write_params_file as write_params_file
except ModuleNotFoundError as exc:
    raise ImportError(
        "Install rdkit-to-params[tmol] on Python 3.12+ to export tmol ligands"
    ) from exc

if TYPE_CHECKING:
    from tmol.ligand._registry import LigandPreparation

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
    if p.TYPE[0].body != "LIGAND" or p.CONNECT:
        raise ValueError("Only standalone ligands are supported")
    if mol is None:
        raise ValueError("Supply reference_mol for a parsed params file")
    unsupported = [k for k in p.fields if k not in _SUPPORTED and getattr(p, k)]
    if unsupported or any(a.alternate_partial is not None for a in p.ATOM):
        raise ValueError(f"Unsupported ligand records or alternate charges: {unsupported}")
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
    parents = {i.name: i.parent for i in tree}
    roots = {name for name, parent in parents.items() if name == parent}
    if len(roots) != 1:
        raise ValueError("ICOOR tree requires exactly one root")
    for i in tree:
        if not {i.parent, i.grand_parent, i.great_grand_parent} <= names:
            raise ValueError("Unknown ICOOR reference")
        if not all(math.isfinite(v) for v in (i.d, i.phi, i.theta)) or i.d < 0:
            raise ValueError("Invalid ICOOR geometry")
    for child in names:
        seen: set[str] = set()
        while child not in roots:
            if child in seen:
                raise ValueError("Cycle in ICOOR tree")
            seen.add(child)
            child = parents[child]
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
