import pytest

from rdkit_to_params import Params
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
        assert not p.FIRST_SIDECHAIN_ATOM
