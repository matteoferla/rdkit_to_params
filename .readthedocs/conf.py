"""Build the user guide from the same Markdown that ships on PyPI."""
from pathlib import Path

import m2r2

project = "rdkit-to-params"
copyright = "2022, University of Oxford"
extensions = ["sphinx.ext.autodoc", "sphinx.ext.viewcode"]
html_theme = "sphinx_rtd_theme"
exclude_patterns = ["_build"]
source = Path(__file__).resolve().parent

for page, filename in (
    ("introduction", "README.md"),
    ("database_entries", "database_entries.md"),
    ("atom_types", "atom_types.md"),
):
    markdown = (source.parent / filename).read_text(encoding="utf-8")
    rst = m2r2.convert(markdown)
    if page == "introduction":
        for label, title in (("editing", "Edit an existing params file"), ("generation", "Generate a new residue")):
            rst = rst.replace(f"\n{title}\n", f"\n.. _{label}:\n\n{title}\n", 1)
    (source / f"{page}.rst").write_text(rst, encoding="utf-8")
