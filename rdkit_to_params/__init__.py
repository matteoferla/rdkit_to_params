"""
The main class here is ``Params``. All underscore base classes are not meant to be used standalone.
``Entries`` is the class for a list of entries of the same kind.
"""

from __future__ import annotations

########################################################################################################################
import logging
import os
import re
from pathlib import Path
from typing import TYPE_CHECKING
from warnings import warn

if TYPE_CHECKING:
    from tmol.ligand._registry import LigandPreparation

#################### base classes ######################################################################################
from rdkit_to_params._io_mixin import _ParamsIoMixin  # in turn inherits _ParamsInitMixin
from rdkit_to_params.entries import Entries as Entries
from rdkit_to_params.version import (
    __author__,
    __citation__,
    __date__,
    __email__,
    __license__,
    __version__,
)

__all__ = [
    "__author__",
    "__email__",
    "__date__",
    "__license__",
    "__version__",
    "__citation__",
    "Entries",
    "Params",
    "Constraints",
    "neutralize",
    "DummyMasker",
]

#################### pyrosetta #########################################################################################
# ↓ guard with find_spec so the mock from Fragmenstein does not trick the try/except
from importlib.util import find_spec as _find_spec

_has_pyrosetta = False
try:
    _has_pyrosetta = _find_spec("pyrosetta") is not None
except (ValueError, ModuleNotFoundError):
    pass  # ↑ ValueError when a mock with __spec__=None is already in sys.modules

if _has_pyrosetta:
    try:
        from rdkit_to_params._pyrosetta_mixin import _PoserMixin
    except ImportError as pyrosetta_error:
        warn(
            f"PyRosetta found but failed to import ({pyrosetta_error})",
            category=ImportWarning,
        )

        class _PoserMixin:  # type: ignore[no-redef]
            pass
else:
    warn(
        "PyRosetta is not installed — the ``test`` method will be unavailable",
        category=ImportWarning,
    )

    class _PoserMixin:  # type: ignore[no-redef]
        pass


#################### rdkit #############################################################################################
try:
    from rdkit import Chem

    from rdkit_to_params.constraint import Constraints
    from rdkit_to_params.rdkitside import DummyMasker, _RDKitMixin, neutralize
except ImportError as rdkit_error:
    warn(
        f"RDkit is required for ``from_mol`` stuff and ``Constraints`` (ImportError: {rdkit_error})",
        category=ImportWarning,
    )
    # Store the error for use in nested classes/functions
    _rdkit_import_error = str(rdkit_error)

    class Chem:  # type: ignore[no-redef]
        Atom = None

    class DummyMasker:  # type: ignore[no-redef]
        def __init__(self, *args, **kwargs):
            raise ImportError(
                f"RDkit is required for DummyMasker (ImportError: {_rdkit_import_error})"
            )

    class _RDKitMixin:  # type: ignore[no-redef]
        pass

    def neutralize(*args, **kargs):  # type: ignore[misc]
        raise ImportError(
            f"RDkit is required for `neutralize` (pH 7 charge correction) (ImportError: {_rdkit_import_error})"
        )


#################### main class ########################################################################################


class Params(_ParamsIoMixin, _RDKitMixin, _PoserMixin):  # type: ignore[misc]
    """
    Edit existing Rosetta params files or generate entries from an RDKit molecule.

    For an existing file, use the structured entries directly::

        p = Params.load("PHE.params")
        p.rename_atom("CB", "CX")
        p.dump("edited.params")
        checked = Params.load("edited.params")

    Use ``Params.loads(text)`` and ``p.dumps()`` in memory. A parsed file has
    no RDKit molecule. Use ``Params.from_mol(mol)`` or ``Params.from_smiles(smiles)``
    for generation. To change a molecule before generation, prepare it with
    ``load_mol`` or ``load_smiles``, then call ``convert_mol()`` once.

    Most uppercase headers are collections of entries, including singletons
    such as ``IO_STRING[0]``. Access the three-letter code through ``p.NAME``.
    Both bond headers share ``p.BOND``. Polymer and ligand connections share
    ``p.CONNECT``. Inspect unrecognised records in ``p.OTHERS``.

    Use ``rename_atom`` to update linked records. Edit ``atom.partial`` on
    ``p.ATOM`` for partial charges. Formal charges are separate entries.
    """

    log = logging.getLogger(__name__)

    @property
    def NAME(self):
        if len(self.IO_STRING):
            return self.IO_STRING[0].name3
        else:
            self.log.warning("Attempted access to empty IO_STRING/NAME")
            return "XXX"

    @NAME.setter
    def NAME(self, name):
        if len(self.IO_STRING) == 0:
            self.IO_STRING.append(f"{name} Z")
        else:
            self.IO_STRING[0].name3 = name

    @property
    def nbr(self):
        if self.NBR_RADIUS:
            return float(self.NBR_RADIUS[0].body)
        else:
            return float("nan")

    def to_tmol(self, *, reference_mol: Chem.Mol | None = None) -> LigandPreparation:
        """Prepare a standalone ligand or internal alpha amino acid using a named, explicit-H RDKit conformer."""
        from rdkit_to_params._tmol import prepare

        return prepare(self, reference_mol if reference_mol is not None else self.mol)

    def dump_tmol(self, path: str | Path, *, reference_mol: Chem.Mol | None = None) -> None:
        """Write a native tmol file after checking the ligand and its reference."""
        if Path(path).suffix.lower() != ".tmol":
            raise ValueError("Choose a .tmol output file to protect the Rosetta input")
        from rdkit_to_params._tmol import write_params_file

        write_params_file(self.to_tmol(reference_mol=reference_mol), Path(path))

    def dump_tmol_pair(self, partner: Params, path: str | Path) -> None:
        """Write two single-port ligands and their MMFF94 junction to one tmol file."""
        if Path(path).suffix.lower() != ".tmol":
            raise ValueError("Choose a .tmol output file")
        from rdkit_to_params._tmol import prepare_pair, write_params_file

        write_params_file(prepare_pair(self, partner), Path(path))

    def is_aminoacid(self):
        if len(self.TYPE) == 0:
            self.TYPE.append("LIGAND")
        return self.TYPE[0].body == "POLYMER"

    def validate(self):
        self.log.critical("This is not finished.")
        if "CANONICAL_AA" in self.PROPERTIES[0].values:
            assert self.AA != "UNK", "CANONICAL_AA property requires a AA type not UNK"
        if "METALBINDING" in self.PROPERTIES[0].values:
            assert len(self.METAL_BINDING_ATOMS) > 0, (
                "METALBINDING property requires METAL_BINDING_ATOMS"
            )
        assert os.path.exists(self.PDB_ROTAMERS.strip()), (
            f"PDB_ROTAMERS file {self.PDB_ROTAMERS} does not exist"
        )
        # etc.

    def get_correct_atomname(self, name: str) -> str:
        """
        Given a name, gets the correctly spaced out one as appears in the ATOM entry.
        To pad out a name use pad_name
        This has nothing to do with ``._get_PDBInfo_atomname`` which just returns the atom name from a ``Chem.Atom``.

        :param name: dirty name
        :return: correct name
        """
        name = name.upper()
        # find in atom.
        for atom in self.ATOM:
            if atom.name == name:
                return name
        else:
            for atom in self.ATOM:
                if atom.name.strip() == name.strip():
                    return str(atom.name)
            else:
                raise ValueError(
                    f"{name} is not a valid atom name (does not appear in the entries)"
                )

    def rename_atom(
        self, atom_or_atomname: str | Chem.Atom, newname: str, overwrite=True
    ) -> str | None:
        """
        rename an atom by atomname or Chem.Atom (the former just calls ``rename_atom_by_name`` as is just for legacy)

        calls ``rename_atom_by_name`` -> ``_rename_atom_in_entries``

        :param atom_or_atomname:
        :param newname:
        :return:
        """
        # sanity
        if newname is None:
            return None
        try:
            # is there a rdkit.Chem.Mol?
            if self.mol:
                atom = self.get_atom_by_name(newname)
                if isinstance(atom_or_atomname, str):
                    raise AssertionError(f"New name {newname} already exists")
                elif (
                    isinstance(atom_or_atomname, Chem.Atom)
                    and atom_or_atomname.GetIdx() != atom.GetIdx()
                ):
                    raise AssertionError(f"New name {newname} already exists")
                else:
                    pass  # already changed.
            else:
                # no rdkit.Chem.Mol means that it is not regenerated
                pass
            if len(self.ATOM) > 0:  # there are defi
                newname = self.get_correct_atomname(newname)
        except ValueError:
            pass  # absent
        # change.
        if isinstance(atom_or_atomname, str):  # atom name
            oldname = atom_or_atomname
            return self.rename_atom_by_name(oldname, newname)
        elif isinstance(atom_or_atomname, Chem.Atom):
            atom = atom_or_atomname
            oldname = self._get_PDBInfo_atomname(atom, throw=False)
            if oldname:
                return self.rename_atom_by_name(oldname, newname)  # alters entry & rdkit
            else:
                result = self._set_PDBInfo_atomname(
                    atom, newname, overwrite=overwrite
                )  # alters rdkit
                return str(result) if result else None
        else:
            raise TypeError(f"{type(atom_or_atomname)} is not a string or atom")

    def rename_atom_by_name(self, oldname: str, newname: str) -> str:
        """
        Change the atom name from ``oldname`` to ``newname`` and returns the 4 char ``newname``.

        :param oldname: atom name, preferably 4 char long.
        :param newname: atom name, preferably 4 char long.
        :return: 4 char newname
        """
        if newname is None:
            return None
        elif oldname == newname:
            return newname
        else:
            if self.ATOM and not self._is_connection_atom(oldname):
                candidate = self._validate_and_format_newname(newname).strip()
                if any(a.name.strip() == candidate and a.name.strip() != oldname.strip()
                       for a in self.ATOM):
                    raise ValueError(f"{newname} is already taken.")
            # rdkit mol
            if self.mol:
                atom = self.get_atom_by_name(oldname)
                newname = self.pad_name(newname.upper(), atom)
                for other in self.mol.GetAtoms():
                    info = other.GetPDBResidueInfo()
                    if (info and other.GetIdx() != atom.GetIdx()
                            and info.GetName().strip() == newname.strip()):
                        raise ValueError(f"{newname} is already taken.")
            else:
                newname = self.pad_name(newname)
            # params
            self._rename_atom_in_entries(oldname, newname)
            if self.mol:
                atom.GetPDBResidueInfo().SetName(newname)
            return newname

    def _rename_atom_in_entries(self, oldname, newname):
        """Rename an atom across all entry types. Refactored for lower complexity."""
        # ↓ Metadata can be staged between load_smiles() and convert_mol().
        if not self.ATOM:
            self._update_generic_entries(oldname, newname.strip())
            self._update_generic_list_entries(oldname, newname.strip())
            return None

        # Handle connection atoms (CONN, LOWER, UPPER, etc.)
        if self._is_connection_atom(oldname):
            if oldname.strip() == "CONN":
                return  # Nothing to do for CONN
            self._rename_connection_atom(oldname, newname)
            return

        # Handle regular atoms
        self._rename_regular_atom(oldname, newname)

    def _is_connection_atom(self, atomname: str) -> bool:
        """Check if atom name is a connection atom."""
        return atomname.strip() in ("CONN", "CONN1", "CONN2", "CONN3", "LOWER", "UPPER")

    def _rename_connection_atom(self, oldname: str, newname: str) -> None:
        """Rename a connection atom in CONNECT and ICOOR_INTERNAL."""
        # Update CONNECT entries
        for conn in self.CONNECT:
            if conn.connect_name.strip() == oldname.strip():
                conn.connect_name = newname
                break
        else:
            raise ValueError(f"{oldname} does not appear amid the connections")

        # Update ICOOR_INTERNAL entries
        for entry in self.ICOOR_INTERNAL:
            for key in "child", "parent", "second_parent", "third_parent":
                if getattr(entry, key) == oldname.rjust(5):
                    setattr(entry, key, newname.rjust(5))

    def _rename_regular_atom(self, oldname: str, newname: str) -> None:
        """Rename a regular atom across all entry types."""
        # Validate and format names
        oldname = self.get_correct_atomname(oldname)
        newname = self._validate_and_format_newname(newname)

        # Update ATOM list
        self._update_atom_list(oldname, newname)

        # Update various entry types
        self._update_bond_like_entries(oldname, newname)
        self._update_icoor_internal_5char(oldname, newname)
        self._update_connect_entries(oldname, newname)
        self._update_generic_entries(oldname, newname)
        self._update_generic_list_entries(oldname, newname)
        self._update_virtual_shadow_entries(oldname, newname)

    def _validate_and_format_newname(self, newname: str) -> str:
        """Validate new name length and format it."""
        if len(newname) > 4:
            raise ValueError(f"{newname} is too long.")
        if newname == "END":
            self.log.info(
                "I thing END may be an old keyword - What is ``ACT_COORD_ATOMS``?. BEST AVOID IT."
            )
        return self.pad_name(newname).upper()

    def _update_atom_list(self, oldname: str, newname: str) -> None:
        """Update atom name in ATOM list."""
        for atom in self.ATOM:
            if atom.name == oldname:
                atom.name = newname
                break

    def _update_bond_like_entries(self, oldname: str, newname: str) -> None:
        """Update atom name in BOND, CHI, NU, CUT_BOND, CHARGE entries."""
        entry_types = ("BOND", "CHARGE", "CHI", "CUT_BOND", "NU")
        atom_keys = ("first", "second", "third", "fourth", "atom")

        for entry_type in entry_types:
            for entry in getattr(self, entry_type):
                self._update_entry_atom_keys(entry, oldname, newname, atom_keys)

    def _update_entry_atom_keys(self, entry, oldname: str, newname: str, keys: tuple) -> None:
        """Update atom name in entry if it matches oldname in any of the keys."""
        for key in keys:
            if not hasattr(entry, key):
                continue
            current_value = getattr(entry, key)
            if current_value == oldname or current_value == oldname.strip():
                setattr(entry, key, newname)
                break

    def _update_icoor_internal_5char(self, oldname: str, newname: str) -> None:
        """Update atom name in ICOOR_INTERNAL (5-char padded names)."""
        for entry in self.ICOOR_INTERNAL:
            for key in ("child", "parent", "second_parent", "third_parent"):
                if getattr(entry, key).strip() == oldname.strip():
                    setattr(entry, key, newname.ljust(5))

    def _update_connect_entries(self, oldname: str, newname: str) -> None:
        """Update atom name in CONNECT entries."""
        for conn in self.CONNECT:
            if conn.atom_name.strip() == oldname.strip():
                conn.atom_name = newname

    def _update_generic_entries(self, oldname: str, newname: str) -> None:
        """Update atom name in generic text entries using regex."""
        entry_types = ("ATOM_ALIAS", "NBR_ATOM", "FIRST_SIDECHAIN_ATOM", "ADD_RING")
        pattern = r"(?<!\w)" + re.escape(oldname.strip()) + r"(?!\w)"

        for entry_type in entry_types:
            for entry in getattr(self, entry_type):
                if oldname.strip() in entry.body:
                    updated = re.sub(pattern, newname, entry.body)
                    if (entry.body == self._generated_sidechain_value
                            and entry is self._generated_sidechain_entry):
                        self._generated_sidechain_value = updated
                    entry.body = updated

    def _update_generic_list_entries(self, oldname: str, newname: str) -> None:
        """Update atom name in entries with list values."""
        entry_types = ("METAL_BINDING_ATOMS", "ACT_COORD_ATOMS", "MAINCHAIN_ATOMS")

        for entry_type in entry_types:
            for entry in getattr(self, entry_type):
                entry.values = [
                    newname if v.strip() == oldname.strip() else v for v in entry.values
                ]

    def _update_virtual_shadow_entries(self, oldname: str, newname: str) -> None:
        """Update atom name in VIRTUAL_SHADOW entries."""
        for entry in self.VIRTUAL_SHADOW:
            if entry.virtual_atom.strip() == oldname.strip():
                entry.virtual_atom = newname
            if entry.shadow_atom.strip() == oldname.strip():
                entry.shadow_atom = newname

    # ==== reference energy estimation ==================================================================================

    def estimate_ref_energy(self) -> float:
        """
        Estimate the ``ref_nc`` reference energy for a non-canonical amino acid
        from RDKit molecular descriptors.

        Formula (LOO R²=0.65, RMSE≈1.0 REU)::

            ref ≈ −5.01 + 1.97 × MR/heavy − 1.28 × NOCount + 1.32 × NumHBD − 1.48 × |Charge|

        With −2.8 REU correction for proline-like (aliphatic ring) residues.

        :return: estimated reference energy in REU
        :raises ValueError: if ``self.mol`` is None
        """
        if self.mol is None:
            raise ValueError("Cannot estimate ref energy without an RDKit mol (self.mol is None)")
        from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

        heavy = self.mol.GetNumHeavyAtoms()
        if heavy == 0:
            raise ValueError("Molecule has no heavy atoms")
        mr = Crippen.MolMR(self.mol)
        mr_per_heavy = mr / heavy
        no_count = Descriptors.NOCount(self.mol)  # Lipinski N+O count, not all heteroatoms
        num_hbd = rdMolDescriptors.CalcNumHBD(self.mol)
        formal_charge = abs(Chem.GetFormalCharge(self.mol))
        num_ali_rings = rdMolDescriptors.CalcNumAliphaticRings(self.mol)
        ref = -5.01 + 1.97 * mr_per_heavy - 1.28 * no_count + 1.32 * num_hbd - 1.48 * formal_charge
        if num_ali_rings > 0:
            ref -= 2.8  # proline-like correction
        return ref

    def add_ref_energy(self, ref_value: float | None = None) -> float:
        """
        Add (or replace) a ``NUMERIC_PROPERTY REFERENCE`` entry.

        :param ref_value: explicit value in REU; if None, calls ``estimate_ref_energy()``
        :return: the reference energy value written
        """
        if ref_value is None:
            ref_value = self.estimate_ref_energy()
            self.comments.append(
                "Estimated REF (ref_nc): -5.01 + 1.97*MR/heavy - 1.28*NOCount"
                " + 1.32*NumHBD - 1.48*|Charge| [-2.8 if aliphatic ring]"
                " (LOO R²=0.65, RMSE≈1.0 REU)"
            )
        # remove any existing REFERENCE entry
        self.NUMERIC_PROPERTY.data = [e for e in self.NUMERIC_PROPERTY.data if e.tag != "REFERENCE"]
        ref_value = round(ref_value, 3)
        self.NUMERIC_PROPERTY.append(f"REFERENCE {ref_value}")
        return ref_value

    # ==== extras for cap

    def _prep_for_terminal(self, mainchain_atoms: list[str] | None = None, connection_idx: int = 1):
        """
        p = Params.from_smiles('*C(=O)[C@@]1NC(=O)CC1', name='CAP', atomnames=[None, 'C', 'O', 'CA', 'N'])
        p.make_N_terminal_cap(mainchain_atoms=['C', 'O', 'CA', 'N'])
        import nglview as nv
        view = nv.show_rosetta(p.to_polymeric_pose(sequence='X[CAP]AA'))
        view.add_hyperball('*')
        view
        """
        assert connection_idx > 0, "Fortran counting the connection_idx"
        assert len(self.CONNECT) >= connection_idx, (
            "No attachment atom... without a connection it's a ligand"
        )
        self.TYPE[0] = "POLYMER"
        self.AA.append("UNK")
        self.PROPERTIES.append("TERMINUS")
        # deal with mainchain
        if mainchain_atoms is None:
            mainchain_atoms = []
        self.MAINCHAIN_ATOMS.append(mainchain_atoms)
        # correct rtype.
        expected = {"C": "CObb", "CA": "CAbb", "N": "Nbb", "H": "HNbb"}
        for atom_name in mainchain_atoms:
            if atom_name.strip() in expected:
                # rdkit.Mol
                if self.mol:
                    atom = self.get_atom_by_name(atom_name)
                    atom.SetProp("_rType", expected[atom_name.strip()])
                # entries
                for atom_entry in self.ATOM:
                    if atom_entry.name.strip() == atom_name.strip():
                        atom_entry.rtype = expected[atom_name.strip()]
                        break
                else:
                    raise ValueError(f"{atom_name} does not appear in the ATOM entries.")

    def _change_conn_for_terminal(self, connection_idx, new_name):
        """
        LOWER_CONNECT attaches to N
        UPPER_CONNECT attaches to C

        :param connection_idx:
        :param new_name:
        :return:
        """
        for conn in self.CONNECT:
            if conn.index == connection_idx:
                self.rename_atom(conn.connect_name, new_name)
                self.FIRST_SIDECHAIN_ATOM.append(conn.atom_name)
                conn.connect_type = f"{new_name}_CONNECT"
                conn.connect_name = new_name
                break
        else:
            raise ValueError("Why cannot find connect? CONNECT definitions are wrong.")

    def make_C_terminal_cap(self, mainchain_atoms=None, connection_idx=1):
        """
        Make current covalent compound into a C-terminal cap, aka. goes on the C-terminal end of the peptide.
        That is the compound has a N-terminus (UPPER)

        :param mainchain_atoms: mainchain atoms.
        :param connection_idx: Fortran indiced
        :return:
        """
        self._prep_for_terminal(mainchain_atoms, connection_idx)
        # self.VARIANT.append(['LOWER_TERMINUS_VARIANT'])
        self._change_conn_for_terminal(connection_idx, "LOWER")
        self.CONNECT.append(
            dict(
                atom_name="",
                index=len(self.CONNECT) + 1,
                connect_type="UPPER_CONNECT NONE",
                connect_name="UPPER",
            )
        )

    def make_N_terminal_cap(self, mainchain_atoms=None, connection_idx=1):
        """
        Make current covalent compound into a N-terminal cap, aka. goes on the N-terminal end of the peptide.
        That is the compound has a C-terminus (LOWER)
        LOWER_CONNECT attaches to N so should be None.


        :param connection_idx: Fortran indiced
        :return:
        """
        self._prep_for_terminal(mainchain_atoms, connection_idx)
        # self.VARIANT.append(['UPPER_TERMINUS_VARIANT'])
        self._change_conn_for_terminal(connection_idx, "UPPER")
        self.CONNECT.append(
            dict(
                atom_name="",
                index=len(self.CONNECT) + 1,
                connect_type="LOWER_CONNECT NONE",
                connect_name="LOWER",
            )
        )
