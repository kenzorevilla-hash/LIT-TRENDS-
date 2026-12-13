"""Builds AAN_NeuroOnc_Translation_v2.ipynb from the cell sources below.

Cells are separated by lines that start with '# %%' (code) or '# %% [markdown]'.
Run:  python build_notebook.py
"""
import json
import pathlib
import re

import nbformat

HERE = pathlib.Path(__file__).parent
SRC = (HERE / "notebook_source.py").read_text()
TERMS = json.loads((HERE / "data" / "search_terms_v2.json").read_text())


TOP5_KEYS = ["Neuro-oncology", "Vascular Neurology/Stroke", "Cognitive/Behavioral (Dementia)", "Movement Disorders", "Neuromuscular"]


def terms_block():
    lines = ["# Final v2 definitions for the 5 analysed subspecialties (one MeSH heading per line)", "SEARCH_TERMS = {"]
    for name in TOP5_KEYS:
        lines.append(f"    {name!r}: [")
        for t in TERMS[name]:
            lines.append(f"        {t!r},")
        lines.append("    ],")
    lines.append("}")
    lines.append("")
    lines.append("# Definitions used ONLY to rank subspecialties (Subspecialty Selection); built with the same audited-tree method")
    lines.append("RANKING_ONLY_TERMS = {")
    for name, terms in TERMS.items():
        if name not in TOP5_KEYS:
            lines.append(f"    {name!r}: {terms!r},")
    lines.append("}")
    return "\n".join(lines)


SRC = SRC.replace("# <<SEARCH_TERMS>>", terms_block())

cells = []
for chunk in re.split(r"^# %%", SRC, flags=re.M)[1:]:
    header, _, body = chunk.partition("\n")
    body = body.strip("\n")
    if header.strip() == "[markdown]":
        md = "\n".join(line[2:] if line.startswith("# ") else line.lstrip("#") for line in body.splitlines())
        cells.append(nbformat.v4.new_markdown_cell(md))
    else:
        cells.append(nbformat.v4.new_code_cell(body))

nb = nbformat.v4.new_notebook()
nb.cells = cells
nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
nb.metadata["language_info"] = {"name": "python"}
nb.metadata["colab"] = {"provenance": []}
out = HERE / "AAN_NeuroOnc_Translation_v2.ipynb"
nbformat.write(nb, out)
print("wrote", out, len(cells), "cells")
