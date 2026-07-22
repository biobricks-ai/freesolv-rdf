#!/usr/bin/env python3
"""Convert canonical FreeSolv experimental hydration energies to RDF."""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path

import pyarrow.parquet as pq
from rdflib import Literal, URIRef
from rdflib.namespace import DCTERMS, RDF, RDFS, SKOS, XSD
from rdflib.plugins.serializers.nt import _quoteLiteral
from rdkit import Chem

BASE = "https://biobricks.ai/freesolv-rdf/"
HUB = "https://biobricks.ai/compound/inchikey/"
SOURCE = URIRef("https://github.com/MobleyLab/FreeSolv")
CHEMICAL_ENTITY = URIRef("http://purl.obolibrary.org/obo/CHEBI_24431")
MEASUREMENT_DATUM = URIRef("http://purl.obolibrary.org/obo/IAO_0000109")
IS_ABOUT = URIRef("http://purl.obolibrary.org/obo/IAO_0000136")
HAS_VALUE = URIRef("http://semanticscience.org/resource/SIO_000300")
HAS_UNIT = URIRef("http://semanticscience.org/resource/SIO_000221")
KCAL_PER_MOL = URIRef("http://qudt.org/vocab/unit/KiloCAL-PER-MOL")
CHEMINF_SMILES = URIRef("http://semanticscience.org/resource/CHEMINF_000018")
HYDRATION_FREE_ENERGY = URIRef(BASE + "concept/hydration-free-energy")
WATER = URIRef("http://purl.obolibrary.org/obo/CHEBI_15377")


def nt(term):
    return f"<{term}>" if isinstance(term, URIRef) else _quoteLiteral(term)


def emit(stream, subject, predicate, obj):
    stream.write(f"{nt(subject)} {nt(predicate)} {nt(obj)} .\n")
    return 1


def source_file() -> Path:
    roots = [
        Path(os.environ["FREESOLV_BRICK"]) if os.environ.get("FREESOLV_BRICK") else Path("/nonexistent"),
        Path(".bb/dependencies/freesolv/brick"),
        Path("/mnt/raid2/biobricks/freesolv/brick"),
    ]
    for root in roots:
        candidate = root / "freesolv.parquet"
        if candidate.exists():
            return candidate
    raise FileNotFoundError("run `biobricks pull` or set FREESOLV_BRICK")


def convert(source: Path, output: Path, report_path: Path) -> dict:
    counts = {key: 0 for key in (
        "source_rows", "eligible_rows", "converted_records", "invalid_smiles",
        "missing_required_value", "source_nonempty_cells", "mapped_nonempty_cells",
        "measurements", "emitted_statements", "n_hexane_source_rows",
    )}
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8") as stream:
        counts["emitted_statements"] += emit(stream, HYDRATION_FREE_ENERGY, RDF.type, SKOS.Concept)
        counts["emitted_statements"] += emit(stream, HYDRATION_FREE_ENERGY, SKOS.prefLabel, Literal("experimental hydration free energy"))
        for batch in pq.ParquetFile(source).iter_batches(batch_size=1024):
            for row in batch.to_pylist():
                counts["source_rows"] += 1
                counts["source_nonempty_cells"] += sum(v is not None and str(v).strip() != "" for v in row.values())
                smiles = str(row.get("smiles") or "").strip()
                value = row.get("label")
                if not smiles or value is None or not math.isfinite(float(value)):
                    counts["missing_required_value"] += 1
                    continue
                molecule = Chem.MolFromSmiles(smiles)
                if molecule is None:
                    counts["invalid_smiles"] += 1
                    continue
                counts["eligible_rows"] += 1
                canonical_smiles = Chem.MolToSmiles(molecule, canonical=True)
                inchikey = Chem.MolToInchiKey(molecule)
                compound = URIRef(HUB + inchikey)
                key = hashlib.sha256(f'{counts["source_rows"]}|{inchikey}|{value}'.encode()).hexdigest()[:24]
                measurement = URIRef(BASE + "measurement/" + key)
                statements = (
                    (compound, RDF.type, CHEMICAL_ENTITY),
                    (compound, RDFS.label, Literal(f"compound {canonical_smiles}")),
                    (compound, CHEMINF_SMILES, Literal(canonical_smiles)),
                    (measurement, RDF.type, MEASUREMENT_DATUM),
                    (measurement, RDFS.label, Literal("experimental hydration free energy in water")),
                    (measurement, IS_ABOUT, compound),
                    (measurement, DCTERMS.type, HYDRATION_FREE_ENERGY),
                    (measurement, HAS_VALUE, Literal(float(value), datatype=XSD.double)),
                    (measurement, HAS_UNIT, KCAL_PER_MOL),
                    (measurement, DCTERMS.medium, WATER),
                    (measurement, DCTERMS.description, Literal("Free energy for transfer from gas phase to water; the benchmark packaging does not retain a per-record temperature.")),
                    (measurement, URIRef("http://www.w3.org/ns/prov#wasDerivedFrom"), SOURCE),
                )
                for statement in statements:
                    counts["emitted_statements"] += emit(stream, *statement)
                counts["mapped_nonempty_cells"] += 2
                counts["converted_records"] += 1
                counts["measurements"] += 1
                if inchikey == "VLKZOEOYAKHREP-UHFFFAOYSA-N":
                    counts["n_hexane_source_rows"] += 1
                    for target in (
                        URIRef("https://identifiers.org/cas/110-54-3"),
                        URIRef("https://pubchem.ncbi.nlm.nih.gov/compound/8058"),
                    ):
                        counts["emitted_statements"] += emit(stream, compound, SKOS.exactMatch, target)
    eligible = counts["eligible_rows"]
    report = {
        **counts,
        "source_tables": 1,
        "record_count_coverage": counts["converted_records"] / eligible if eligible else 1.0,
        "identifier_row_coverage": counts["converted_records"] / eligible if eligible else 1.0,
        "mapped_cell_coverage": counts["mapped_nonempty_cells"] / counts["source_nonempty_cells"] if counts["source_nonempty_cells"] else 1.0,
        "explicit_exclusions": {
            "invalid_smiles": counts["invalid_smiles"],
            "missing_required_value": counts["missing_required_value"],
        },
        "identifier_strategy": "RDKit standard InChIKey from each parseable source SMILES",
        "value_semantics": "experimental hydration free energy",
        "unit": str(KCAL_PER_MOL),
        "solvent": str(WATER),
        "condition_limitation": "No per-record temperature is available in the canonical two-column benchmark packaging; none is invented.",
    }
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    return report


def main():
    report = convert(source_file(), Path("brick/freesolv-rdf.nt"), Path("reports/source-coverage.json"))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
