"""Translate MetaCyc compound ids (seeds.txt, artefacts.txt) into draft-model metabolites.

Order of precedence, recorded for every match as `method`:
  1. manual   - a reviewed decision in config/manual_mapping.tsv (can also reject a match)
  2. metacyc  - the model metabolite's own metacyc.compound annotation
  3. metanetx - MetaCyc id -> MetaNetX id (chem_xref) == the model's metanetx.chemical
                annotation, after following MetaNetX's renamed ids (chem_depr)
Nothing else is tried: an id that none of these resolves is reported as unmatched.

Note: the model stores several ids in one annotation as a single ';'-joined string
(e.g. "OH;OXONIUM;WATER"), so annotations must be split before matching.
"""
from __future__ import annotations

import collections
import csv
from dataclasses import dataclass
from pathlib import Path

import cobra


def split_ids(value) -> list[str]:
    """Annotation value(s) -> list of single ids (handles lists and ';'-joined strings)."""
    values = [value] if isinstance(value, str) else list(value or [])
    return [part.strip() for v in values for part in str(v).split(";") if part.strip()]


@dataclass
class MetaNetX:
    metacyc_to_mnx: dict[str, str]
    renamed: dict[str, str]

    @classmethod
    def load(cls, directory: str | Path) -> "MetaNetX":
        directory = Path(directory)
        metacyc_to_mnx: dict[str, str] = {}
        with open(directory / "chem_xref.tsv") as fh:
            for line in fh:
                if line.startswith("metacyc.compound:"):
                    source, mnx = line.split("\t", 2)[:2]
                    metacyc_to_mnx[source.split(":", 1)[1]] = mnx
        renamed: dict[str, str] = {}
        with open(directory / "chem_depr.tsv") as fh:
            for line in fh:
                if not line.startswith("#"):
                    old, new = line.split("\t")[:2]
                    renamed[old] = new
        return cls(metacyc_to_mnx, renamed)

    def current(self, mnx_id: str) -> str:
        """Follow MetaNetX's renamed-id chain to the id used in this release."""
        seen = set()
        while mnx_id in self.renamed and mnx_id not in seen:
            seen.add(mnx_id)
            mnx_id = self.renamed[mnx_id]
        return mnx_id


def read_manual(path: str | Path) -> dict[str, tuple[str | None, str]]:
    """{metacyc_id: (model_name or None, reason)} from config/manual_mapping.tsv."""
    with open(path) as fh:
        rows = [line for line in fh if line.strip() and not line.startswith("#")]
    manual = {}
    for row in csv.DictReader(rows, delimiter="\t"):
        name = row["model_name"].strip()
        manual[row["metacyc_id"].strip()] = (None if name == "-" else name, row["reason"].strip())
    return manual


class Translator:
    def __init__(self, model: cobra.Model, metanetx: MetaNetX, manual: dict):
        self.model = model
        self.metanetx = metanetx
        self.manual = manual
        self.by_metacyc = collections.defaultdict(list)
        self.by_mnx = collections.defaultdict(list)
        self.by_name = collections.defaultdict(list)
        for met in model.metabolites:
            for x in split_ids(met.annotation.get("metacyc.compound")):
                self.by_metacyc[x].append(met)
            for x in split_ids(met.annotation.get("metanetx.chemical")):
                self.by_mnx[metanetx.current(x)].append(met)
            self.by_name[met.name].append(met)

    def translate(self, metacyc_id: str) -> tuple[list[cobra.Metabolite], str]:
        """Return (metabolites in the model, method or reason for no match)."""
        if metacyc_id in self.manual:
            name, reason = self.manual[metacyc_id]
            if name is None:
                return [], f"manual: not mapped ({reason})"
            hits = self.by_name.get(name, [])
            return (hits, "manual") if hits else ([], f"manual name '{name}' not in model")
        if self.by_metacyc.get(metacyc_id):
            return self.by_metacyc[metacyc_id], "metacyc"
        mnx = self.metanetx.metacyc_to_mnx.get(metacyc_id)
        if mnx is None:
            return [], "not in MetaNetX"
        mnx = self.metanetx.current(mnx)
        if self.by_mnx.get(mnx):
            return self.by_mnx[mnx], "metanetx"
        return [], f"MetaNetX {mnx} is not in the draft"

    def same_name_everywhere(self, metabolites: list[cobra.Metabolite]) -> list[cobra.Metabolite]:
        """All metabolites sharing a name with any of `metabolites` (= all compartments)."""
        names = {m.name for m in metabolites}
        return sorted({m for n in names for m in self.by_name[n]}, key=lambda m: m.id)
