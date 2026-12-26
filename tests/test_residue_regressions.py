import math

import pyrosetta
import pytest
from rdkit import Chem

from rdkit_to_params import Params
from rdkit_to_params.constraint import Constraints
from rdkit_to_params.entries import ATOMEntry, UNKNOWNEntry


class TestResidueRegressions:
    def test_unknown(self) -> None:
        entry = UNKNOWNEntry.from_str("FOO bar baz")
        assert (entry.header, entry.body) == ("FOO", "bar baz")

    @pytest.mark.parametrize("charge", [-0.25, 0.25])
    def test_charge(self, charge: float) -> None:
        assert str(ATOMEntry("CA", "CAbb", "ABCD", charge)).endswith(f"ABCD   {charge:.7f}")

    def test_connections(self) -> None:
        p = Params.from_smiles("*N[C@@H](C)C(=O)*")
        assert {i.child.strip(): i.distance for i in p.ICOOR_INTERNAL
                if i.child.strip() in {"LOWER", "UPPER"}} == dict(LOWER=1.328685, UPPER=1.328685)

    @pytest.mark.parametrize(("alpha", "expected"), [
        ("[C@@H](C)", "L_AA"), ("[C@H](C)", "D_AA"), ("[C@@H](CS)", "L_AA"), ("C(C)", None),
    ])
    def test_properties(self, alpha: str, expected: str | None) -> None:
        p = Params.from_smiles(f"*N{alpha}C(=O)*")
        assert set(p.PROPERTIES[0].values) & {"L_AA", "D_AA"} == ({expected} if expected else set())
        assert not p.BACKBONE_AA

    @pytest.mark.parametrize(("smiles", "names"), [
        ("N[C@@H](Cc1ccccc1)C(=O)O", "N1 C1 C2 C3 C4"),
        ("c1ccccc1C[C@H](N)C(=O)O", "N1 C8 C7 C6 C5"),
        ("*N[C@@H](Cc1ccccc1)C(=O)*", "N CA CB CG CD1"),
    ])
    def test_phe(self, smiles: str, names: str) -> None:
        p = Params.from_smiles(smiles)
        assert [str(c).split()[1:] for c in p.CHI] == [
            [str(i + 1), *names.split()[i:i + 4]] for i in range(2)
        ]

    def test_glycine(self) -> None:
        p = Params.from_smiles("*NCC(=O)*")
        assert not set(p.PROPERTIES[0].values) & {"L_AA", "D_AA"}
        assert not p.CHI
        assert p.FIRST_SIDECHAIN_ATOM[0].body == "NONE"

    @pytest.mark.parametrize("value", ["-0.271139095475", "0.271139095475", "+1.23e-5"])
    @pytest.mark.parametrize("gap", [" ", "  ", "   ", "\t"])
    def test_atom_roundtrip(self, value: str, gap: str) -> None:
        entry = ATOMEntry.from_str(f"CX18 CH3 X{gap}{value}")
        assert entry.mtype.strip() == "X"
        assert entry.partial == float(value)
        assert ATOMEntry.from_str(str(entry)[5:]).partial == entry.partial

    @pytest.mark.parametrize("value", ["nan", "1.2junk", "1 2 3", "1e999"])
    def test_invalid_charge(self, value: str) -> None:
        with pytest.raises(ValueError):
            ATOMEntry.from_str(f" C1  CH3 X {value}")

    @pytest.mark.parametrize(("old", "new"), [("C1", "C2"), ("C2", "C1")])
    def test_collision(self, old: str, new: str) -> None:
        p = Params.from_smiles("CCO")
        for obj in (p, Params.loads(p.dumps())):
            before = obj.dumps()
            with pytest.raises(ValueError):
                obj.rename_atom_by_name(old, new)
            assert obj.dumps() == before
            if obj.mol:
                assert obj.get_atom_by_name(old)

    def test_formal_output(self) -> None:
        p = Params.from_smiles("CC(=O)[O-]")
        assert str(p.CHARGE[0]) == f"CHARGE {p.CHARGE[0].atom.strip()} FORMAL -1"

    def test_secondary_charge(self) -> None:
        entry = ATOMEntry.from_str(" N   Nbb  NH1  -0.6046255 -0.350")
        assert entry.partial == -0.6046255
        assert float(str(entry).split()[-1]) == -0.35

    @pytest.mark.parametrize("side", [
        "C", "CC(C)C", "C(C)C", "[C@H](C)CC", "CO", "[C@@H](O)C", "CS", "CCSC",
        "CCCC[NH3+]", "CCCNC(=[NH2+])N", "CC(=O)[O-]", "CCC(=O)[O-]", "CC(=O)N",
        "CCC(=O)N", "Cc1ccccc1", "Cc1ccc(O)cc1", "Cc1c[nH]cn1", "Cc1c[nH]c2ccccc12", "CC",
    ])
    def test_sidechains(self, side: str) -> None:
        p = Params.from_smiles(f"*N[C@@H]({side})C(=O)*")
        assert "L_AA" in p.PROPERTIES[0].values
        parents = {i.child.strip(): i.parent.strip() for i in p.ICOOR_INTERNAL}
        for chi in p.CHI:
            assert parents[chi.third.strip()] == chi.second.strip()
            assert chi.third.strip() not in {"CA", "N", "C"}
        if side in {"CC(=O)N", "CCC(=O)N"}:
            assert len(p.CHI) == side.count("C")
        for proton in p.PROTON_CHI:
            assert p.CHI[proton.chi_index - 1].fourth.strip().startswith("H")

    def test_proline(self) -> None:
        p = Params.from_smiles("*N1CCC[C@H]1C(=O)*")
        assert "L_AA" in p.PROPERTIES[0].values
        assert not p.CHI

    def test_coordinate_instance(self) -> None:
        p = Params.from_smiles("CCO")
        result = Constraints.make_coordinate_constraints(p.mol, "1A", "2A")
        assert isinstance(result, Constraints)
        assert result.coordinate_constraint.count("HARMONIC 0 1") == p.mol.GetNumAtoms()

    @pytest.mark.parametrize("stereo", ["@@", "@"])
    def test_polymer_motion(self, stereo: str) -> None:
        params = Params.from_smiles(f"*N[C{stereo}H](Cc1ccccc1)C(=O)*", name="ZFY")
        pose = Params.loads(params.dumps()).to_polymeric_pose()
        residue = pose.residue(2)
        assert residue.type().is_d_aa() == (stereo == "@")
        assert residue.nchi() == 2
        for conn in (residue.type().lower_connect(), residue.type().upper_connect()):
            assert conn.icoor().d() == pytest.approx(1.328685)
        for i in (1, 2):
            before = tuple(pose.residue(2).xyz("CD1"))
            pose.set_chi(i, 2, pose.chi(i, 2) + 30)
            assert tuple(pose.residue(2).xyz("CD1")) != pytest.approx(before)

    def test_empty_comment(self) -> None:
        p = Params.from_smiles("CCO")
        assert len(Params.loads("#\n" + p.dumps()).ATOM) == len(p.ATOM)

    def test_empty_inline_comment(self) -> None:
        p = Params.loads("TYPE LIGAND #\n")
        assert p.TYPE[0].body == "LIGAND"
        assert not p.comments

    def test_chlorine_alignment(self) -> None:
        p = Params.from_smiles("CCCl")
        assert p.rename_atom_by_name("CL1", "CL2") == "CL2 "
        assert p.get_correct_atomname("CL2") == "CL2 "

    def test_preconversion_collision(self) -> None:
        p = Params.load_smiles("CCO")
        with pytest.raises(ValueError):
            p.rename_atom_by_name("C1", "C2")
        assert p.get_atom_by_name("C1")

    def test_ambiguous_alpha(self) -> None:
        with pytest.raises(ValueError, match="alpha"):
            Params.from_smiles("*N[C@@](C)(Cc1ccccc1)C(=O)*")

    @pytest.mark.parametrize("value", [float("nan"), float("inf")])
    def test_precomputed_charge(self, value: float) -> None:
        mol = Params.load_smiles("CCO").mol
        mol.GetAtomWithIdx(0).SetDoubleProp("_GasteigerCharge", value)
        mol.GetAtomWithIdx(1).SetDoubleProp("_GasteigerCharge", 0.125)
        p = Params.from_mol(mol)
        assert [a.partial for a in p.ATOM][:2] == [0, 0.125]

    @pytest.mark.parametrize("size", [3, 4, 7, 8, 9, 12])
    def test_unsupported_ring(self, size: int) -> None:
        with pytest.warns(UserWarning, match="ADD_RING"):
            p = Params.from_smiles("C1" + "C" * (size - 1) + "1")
        assert p.CUT_BOND
        assert not p.ADD_RING and not p.NU and not p.VIRTUAL_SHADOW
        if size in {7, 8}:
            p.add_ring_virtual_shadows(extended=True)
            assert len(p.ADD_RING) == 1

    def test_metadata_survives(self) -> None:
        p = Params.load_smiles("*N[C@@H](Cc1ccc(F)cc1)C(*)=O", name="TST")
        p.BACKBONE_AA.append("PHE")
        p.MAINCHAIN_ATOMS.append("N CA C")
        p.METAL_BINDING_ATOMS.append("O")
        p.ACT_COORD_ATOMS.append("CG CZ END")
        keys = ("BACKBONE_AA", "MAINCHAIN_ATOMS", "METAL_BINDING_ATOMS", "ACT_COORD_ATOMS")
        expected = [str(getattr(p, k)) for k in keys]
        for _ in range(2):
            p.convert_mol()
            loaded = Params.loads(p.dumps())
            assert [str(getattr(loaded, k)) for k in keys] == expected
            assert loaded.FIRST_SIDECHAIN_ATOM[0].body == "CB"

    def test_aib_boundary(self) -> None:
        p = Params.from_smiles("*NC(C)(C)C(=O)*")
        assert p.FIRST_SIDECHAIN_ATOM[0].body == p.ATOM[4].name.strip() == "CB1"

    @pytest.mark.parametrize("size", [9, 12])
    def test_macrocycle_scores(self, size: int) -> None:

        with pytest.warns(UserWarning, match="ADD_RING"):
            p = Params.from_smiles("C1" + "C" * (size - 1) + "1", name="ZMG")
        pose = Params.loads(p.dumps()).to_pose()
        assert math.isfinite(pyrosetta.get_fa_scorefxn()(pose))

    def test_renamed_sidechain(self) -> None:
        p = Params.load_smiles("*N[C@@H](CC)C(=O)*")
        p.rename_atom("CB", "BX")
        p.convert_mol()
        assert p.FIRST_SIDECHAIN_ATOM[0].body == "BX"
        p.FIRST_SIDECHAIN_ATOM.append("CG")
        p.convert_mol()
        assert p.FIRST_SIDECHAIN_ATOM[0].body == "CG"

    def test_staged_metadata_rename(self) -> None:
        p = Params.load_smiles("*N[C@@H](CC)C(=O)*")
        p.METAL_BINDING_ATOMS.append("CB")
        p.FIRST_SIDECHAIN_ATOM.append("CB")
        p.rename_atom("CB", "BX")
        p.convert_mol()
        assert p.METAL_BINDING_ATOMS[0].values[0].strip() == "BX"
        assert p.FIRST_SIDECHAIN_ATOM[0].body.strip() == "BX"

    @pytest.mark.parametrize("first", ["CB1", "BX"])
    def test_reordered_aib(self, first: str) -> None:
        p = Params.from_smiles("*NC(C)(C)C(=O)*")
        if first != "CB1":
            p.rename_atom("CB1", first)
        order = list(range(p.mol.GetNumAtoms()))
        a, b = (p.get_atom_by_name(name).GetIdx() for name in (first, "CB2"))
        order[a], order[b] = b, a
        p.mol = Chem.RenumberAtoms(p.mol, order)
        p.convert_mol()
        assert p.FIRST_SIDECHAIN_ATOM[0].body == p.ATOM[4].name.strip() == "CB2"
        p.FIRST_SIDECHAIN_ATOM[0].body = first
        p.convert_mol()
        assert p.FIRST_SIDECHAIN_ATOM[0].body == first
