"""Exercise the optional bridge against tmol's real loader and database."""

import math
from importlib import import_module
from pathlib import Path

import pytest

from rdkit_to_params import Params

engine = pytest.importorskip("tmol")
tmol = import_module("tmol.ligand")
database = import_module("tmol.database")
torch = import_module("torch")
biotite = import_module("biotite.interface.rdkit")


class TestTmol:
    @pytest.mark.parametrize(
        "smiles",
        [
            "CCO",
            "CC(=O)[O-]",
            "Cc1ccccc1",
            "CC[NH3+]",
            "C[C@H](O)CC",
            "C[C@@H](O)CC",
            "CCCl",
            "C1CCC1",
        ],
    )
    def test_roundtrip(self, smiles: str, tmp_path: Path) -> None:
        original = Params.from_smiles(smiles, name="ZXQ")
        source = Params.loads(original.dumps())
        source.ATOM[0].partial += 0.01
        source.ATOM[1].partial -= 0.01
        before = source.dumps()
        path = tmp_path / "test.tmol"
        source.dump_tmol(path, reference_mol=original.mol)
        (prep,) = tmol.load_params_file(path)
        assert source.dumps() == before
        assert prep.partial_charges == pytest.approx(
            {a.name.strip(): a.partial for a in source.ATOM}
        )
        rt = prep.residue_type
        assert rt.name == "ZXQ"
        assert rt.default_jump_connection_atom == source.NBR_ATOM[0].body.strip()
        orders = {1: "SINGLE", 2: "DOUBLE", 3: "TRIPLE", 4: "AROMATIC"}
        assert {frozenset((a, b)): order for a, b, order, _ in rt.bonds} == {
            frozenset((b.first.strip(), b.second.strip())): orders[b.order] for b in source.BOND
        }
        assert {a.name for a in rt.atoms} == set(prep.partial_charges)
        assert {i.name: i.parent for i in rt.icoors} == {
            i.child.strip(): i.parent.strip() for i in source.ICOOR_INTERNAL
        }
        assert [(t.a.atom, t.b.atom, t.c.atom, t.d.atom) for t in rt.torsions] == [
            tuple(x.strip() for x in (c.first, c.second, c.third, c.fourth)) for c in source.CHI
        ]
        assert len(rt.chi_samples) == len(source.PROTON_CHI)
        for actual, expected in zip(rt.icoors, source.ICOOR_INTERNAL, strict=True):
            assert actual.d == pytest.approx(expected.distance)
            assert actual.phi == pytest.approx(math.radians(expected.phi))
            assert actual.theta == pytest.approx(math.radians(expected.theta))
        for actual, sample in zip(rt.chi_samples, source.PROTON_CHI, strict=True):
            assert actual.samples == tuple(sample.samples)
            assert actual.expansions == tuple(sample.extra[1:])
        db = tmol.inject_params_file(database.ParameterDatabase.get_default(), path)
        assert any(r.name == "ZXQ" for r in db.chemical.residues)

    def test_requires_reference(self) -> None:
        with pytest.raises(ValueError, match="reference_mol"):
            Params.loads(Params.from_smiles("CCO").dumps()).to_tmol()

    def test_mismatch(self, tmp_path: Path) -> None:
        p = Params.from_smiles("CCO")
        p.BOND[0].order = 2
        path = tmp_path / "untouched.tmol"
        with pytest.raises(ValueError, match="bond"):
            p.dump_tmol(path)
        assert not path.exists()

    @pytest.mark.parametrize(
        "smiles",
        [
            "CCO",
            "CC(=O)[O-]",
            "Cc1ccccc1",
            "CC[NH3+]",
            "C[C@H](O)CC",
            "C[C@@H](O)CC",
            "CCCl",
            "C1CCC1",
        ],
    )
    def test_scoring(self, smiles: str, tmp_path: Path) -> None:
        p = Params.from_smiles(smiles, name="ZXQ")
        path = tmp_path / "test.tmol"
        p.dump_tmol(path)
        array = biotite.from_mol(p.mol, conformer_id=0, add_hydrogen=False)
        array.res_name[:] = "ZXQ"
        array.hetero[:] = True
        device = torch.device("cpu")
        pose, context = engine.pose_stack_from_atom_array(
            array,
            ligand_params_files=[str(path)],
            device=device,
            return_context=True,
            optimize_hydrogens=False,
        )
        assert pose.coords.shape[1] == p.mol.GetNumAtoms()
        score = engine.beta2016_score_function(device=device, param_db=context.parameter_database)
        energies = score.render_whole_pose_scoring_module(pose)(pose.coords)
        assert torch.isfinite(energies).all()

    def test_element_mismatch(self) -> None:
        p = Params.from_smiles("CCO")
        p.ATOM[0].rtype = "OH"
        with pytest.raises(ValueError, match="element"):
            p.to_tmol()

    def test_invalid_tree(self) -> None:
        p = Params.from_smiles("CCO")
        p.ICOOR_INTERNAL[2].parent = "O1"
        with pytest.raises(ValueError, match="ICOOR"):
            p.to_tmol()

    def test_unknown_record(self) -> None:
        p = Params.from_smiles("CCO")
        p.OTHERS.append(["CUSTOM", "O1"])
        with pytest.raises(ValueError, match="OTHERS"):
            p.to_tmol()

    def test_frozen_torsion_and_renamed_atom(self, tmp_path: Path) -> None:
        p = Params.from_smiles("CCCO", name="ZXQ")
        p.rename_atom("O1", "OX")
        p.CHI.clear()
        p.PROTON_CHI.clear()
        path = tmp_path / "frozen.tmol"
        p.dump_tmol(path)
        (prep,) = tmol.load_params_file(path)
        assert not prep.residue_type.torsions
        assert "OX" in prep.partial_charges

    def test_never_overwrites_params(self, tmp_path: Path) -> None:
        p = Params.from_smiles("CCO")
        path = tmp_path / "source.params"
        p.dump(str(path))
        before = path.read_bytes()
        with pytest.raises(ValueError, match="tmol"):
            p.dump_tmol(path)
        assert path.read_bytes() == before

    def test_missing_neighbour(self) -> None:
        p = Params.from_smiles("CCO")
        p.NBR_ATOM[0].body = "ZZ"
        with pytest.raises(ValueError, match="NBR_ATOM"):
            p.to_tmol()

    def test_readme(self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        readme = (Path(__file__).parents[1] / "README.md").read_text()
        section = readme.split("## Export a standalone ligand to tmol", 1)[1]
        example = section.split("```python\n", 1)[1].split("\n```", 1)[0]
        monkeypatch.chdir(tmp_path)
        exec(compile(example, "README.md", "exec"), {})
        assert (tmp_path / "ZXQ.tmol").is_file()

    @pytest.mark.parametrize("stereo", ["@", "@@"])
    def test_peptide(self, stereo: str, tmp_path: Path) -> None:
        p = Params.from_smiles(f"*N[C{stereo}H](CC)C(=O)*", name="XAB")
        p.rename_atom("H3", "HB1")
        path = tmp_path / "xab.tmol"
        Params.loads(p.dumps()).dump_tmol(path, reference_mol=p.mol)
        db = tmol.inject_params_file(database.ParameterDatabase.get_default(), path)
        device = torch.device("cpu")
        pose = engine.extended_pose_stack_from_sequences("AX[XAB]A", param_db=db, device=device)
        score = engine.beta2016_score_function(device=device, param_db=db)
        assert torch.isfinite(score.render_whole_pose_scoring_module(pose)(pose.coords)).all()
        rt = pose.block_type(0, 1)
        assert rt.properties.polymer.sidechain_chirality == ("l" if stereo == "@@" else "d")
        moved = import_module("tmol.kinematics").set_named_torsions(pose, 0, 1, "chi1", 63.0)
        delta = (moved.coords - pose.coords).norm(dim=-1)[0]
        offset = pose.block_coord_offset[0, 1]
        assert delta[offset + rt.atom_to_idx["CG"]] > 0.01
        for atom in ("N", "CA", "C", "CB"):
            assert delta[offset + rt.atom_to_idx[atom]] < 1e-4

    def test_conflicting_charge(self) -> None:
        p = Params.from_smiles("CC(=O)[O-]")
        q = Params.loads(f"CHARGE {p.CHARGE[0].atom} FORMAL +1\n" + p.dumps())
        with pytest.raises(ValueError, match="Duplicate"):
            q.to_tmol(reference_mol=p.mol)

    def test_reserved_name(self) -> None:
        with pytest.raises(ValueError, match="rename_atom"):
            Params.from_smiles("*N[C@@H](CC)C(=O)*", name="XAB").to_tmol()

    def test_covalent_pair(self, tmp_path: Path) -> None:
        a = Params.from_smiles("*CCO", name="ZXA")
        b = Params.from_smiles("*CCC", name="ZXB")
        path = tmp_path / "pair.tmol"
        a.dump_tmol_pair(b, path)
        left, right = tmol.load_params_file(path)
        (junction,) = left.connection_params
        assert (junction.block_type1, junction.block_type2) == ("ZXA", "ZXB")
        assert len(junction.angle_parameters) == 6
        arrays = []
        for i, p in enumerate((a, b)):
            array = biotite.from_mol(p.mol, conformer_id=0, add_hydrogen=False)
            array = array[array.atom_name != "CONN1"]
            array.hetero[:] = True
            array.res_id[:] = i + 1
            array.res_name[:] = p.NAME
            array.coord[:, 0] += i * 3
            arrays.append(array)
        joined = arrays[0] + arrays[1]
        joined.bonds.add_bond(0, len(arrays[0]), 1)
        device = torch.device("cpu")
        pose, context = engine.pose_stack_from_atom_array(
            joined,
            ligand_params_files=[str(path)],
            device=device,
            return_context=True,
            optimize_hydrogens=False,
        )
        assert pose.inter_residue_connections[0, 0, 0, 0] == 1
        score = engine.beta2016_score_function(device=device, param_db=context.parameter_database)
        assert torch.isfinite(score.render_whole_pose_scoring_module(pose)(pose.coords)).all()

    def test_stereo_mismatch(self) -> None:
        p = Params.from_smiles("*N[C@@H](CC)C(=O)*", name="XAB")
        p.rename_atom("H3", "HB1")
        p.PROPERTIES[0].values[-1] = "D_AA"
        with pytest.raises(ValueError, match="chirality"):
            p.to_tmol()

    def test_ligand_motion(self, tmp_path: Path) -> None:
        p = Params.from_smiles("CCCO", name="ZXQ")
        p.rename_atom("O1", "OX")
        path = tmp_path / "motion.tmol"
        Params.loads(p.dumps()).dump_tmol(path, reference_mol=p.mol)
        array = biotite.from_mol(p.mol, conformer_id=0, add_hydrogen=False)
        array.res_name[:] = "ZXQ"
        array.hetero[:] = True
        pose = engine.pose_stack_from_atom_array(
            array,
            ligand_params_files=[str(path)],
            device=torch.device("cpu"),
            optimize_hydrogens=False,
        )
        rt = pose.block_type(0, 0)
        for chi, target, fixed in (("chi1", "OX", "C1"), ("chi2", "H8", "C2")):
            moved = import_module("tmol.kinematics").set_named_torsions(pose, 0, 0, chi, 87.0)
            delta = (moved.coords - pose.coords).norm(dim=-1)[0]
            assert delta[rt.atom_to_idx[target]] > 0.01
            assert delta[rt.atom_to_idx[fixed]] < 1e-4

    def test_missing_partner(self) -> None:
        with pytest.raises(ValueError, match="dump_tmol_pair"):
            Params.from_smiles("*CCO").to_tmol()

    def test_ring_shadows(self) -> None:
        with pytest.raises(ValueError, match="VIRTUAL_SHADOW"):
            Params.from_smiles("C1CCCCC1").to_tmol()

    def test_connected_examples(self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        readme = (Path(__file__).parents[1] / "README.md").read_text()
        section = readme.split("## Export connected residues", 1)[1]
        monkeypatch.chdir(tmp_path)
        for block in section.split("## ", 1)[0].split("```python\n")[1:]:
            exec(compile(block.split("\n```", 1)[0], "README.md", "exec"), {})
        assert len(tmol.load_params_file("XAB.tmol")) == 1
        assert len(tmol.load_params_file("pair.tmol")) == 2

    def test_peptide_metadata(self) -> None:
        p = Params.from_smiles("*N[C@@H](CC)C(=O)*", name="XAB")
        p.rename_atom("H3", "HB1")
        p.FIRST_SIDECHAIN_ATOM[0].body = "ZZ"
        with pytest.raises(ValueError, match="FIRST_SIDECHAIN_ATOM"):
            p.to_tmol()
        p.FIRST_SIDECHAIN_ATOM[0].body = "CB"
        p.NUMERIC_PROPERTY[0].tag = "CUSTOM"
        with pytest.raises(ValueError, match="NUMERIC_PROPERTY"):
            p.to_tmol()

    def test_bootstrap_order(self) -> None:
        p = Params.from_smiles("CCO")
        root = p.ICOOR_INTERNAL.pop(0)
        p.ICOOR_INTERNAL.insert(1, root)
        with pytest.raises(ValueError, match="ICOOR"):
            p.to_tmol()

    def test_forward_frame(self) -> None:
        p = Params.from_smiles("CCO")
        p.ICOOR_INTERNAL[3].third_parent = p.ICOOR_INTERNAL[-1].child
        with pytest.raises(ValueError, match="ICOOR"):
            p.to_tmol()
