"""Run the README editing workflow against the bundled Rosetta reference file."""
import re
from pathlib import Path

import pytest

from rdkit_to_params import Params


class TestDocumentation:
    def test_editing_workflow(
        self, official_phe_params: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        readme = (Path(__file__).parents[1] / "README.md").read_text()
        guide = readme.split("## Edit an existing params file", 1)[1].split("\n## ", 1)[0]
        examples = re.findall(r"```python\n(.*?)\n```", guide, re.DOTALL)
        assert examples
        monkeypatch.chdir(tmp_path)
        Path("PHE.params").write_bytes(Path(official_phe_params).read_bytes())
        namespace: dict[str, object] = {}
        for example in examples:
            exec(compile(example, "README.md", "exec"), namespace)
        before = Params.load("PHE.params")
        after = Params.load("edited.params")
        assert Path("PHE.params").read_bytes() == Path(official_phe_params).read_bytes()
        assert after.CHI[0].third.strip() == "CX"
        assert after.CHI[1].second.strip() == "CX"
        assert any(ic.child.strip() == "CX" for ic in after.ICOOR_INTERNAL)
        assert sum(a.partial for a in before.ATOM) == pytest.approx(sum(a.partial for a in after.ATOM))
        assert [a.alternate_partial for a in before.ATOM] == [a.alternate_partial for a in after.ATOM]
        assert len(before.BOND) == len(after.BOND)
        tree = {ic.child.strip(): ic for ic in after.ICOOR_INTERNAL}
        assert tree["CG"].distance == pytest.approx(1.5)
        for ic in before.ICOOR_INTERNAL:
            child = ic.child.strip()
            current = tree["CX" if child == "CB" else child]
            for key in ("parent", "second_parent", "third_parent"):
                reference = getattr(ic, key).strip()
                assert getattr(current, key).strip() == ("CX" if reference == "CB" else reference)
            if child != "CG":
                assert current.distance == pytest.approx(ic.distance)
