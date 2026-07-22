import importlib.util
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
from rdflib import Graph, Literal, URIRef
from rdflib.namespace import SKOS, XSD

ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location("convert", ROOT / "stages" / "convert.py")
C = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(C)


def test_units_conditions_identifiers_and_exclusions(tmp_path):
    source = tmp_path / "source.parquet"
    pq.write_table(pa.Table.from_pylist([
        {"smiles": "CCCCCC", "label": 2.48},
        {"smiles": "not smiles", "label": 1.0},
    ]), source)
    output, coverage = tmp_path / "out.nt", tmp_path / "coverage.json"
    report = C.convert(source, output, coverage)
    assert report["source_rows"] == 2
    assert report["eligible_rows"] == report["converted_records"] == 1
    assert report["invalid_smiles"] == 1
    assert report["record_count_coverage"] == 1
    assert report["n_hexane_source_rows"] == 1
    graph = Graph().parse(output, format="nt")
    compound = URIRef(C.HUB + "VLKZOEOYAKHREP-UHFFFAOYSA-N")
    assert (compound, SKOS.exactMatch, URIRef("https://identifiers.org/cas/110-54-3")) in graph
    assert (None, C.HAS_VALUE, Literal(2.48, datatype=XSD.double)) in graph
    assert (None, C.HAS_UNIT, C.KCAL_PER_MOL) in graph
    assert (None, C.DCTERMS.medium, C.WATER) in graph


def test_complete_canonical_source(tmp_path):
    source = Path("/mnt/raid2/biobricks/freesolv/brick/freesolv.parquet")
    if not source.exists():
        return
    report = C.convert(source, tmp_path / "full.nt", tmp_path / "coverage.json")
    assert report["source_rows"] == 642
    assert report["converted_records"] == 642
    assert report["record_count_coverage"] == 1
    assert report["identifier_row_coverage"] == 1
    assert report["mapped_cell_coverage"] == 1
    assert report["n_hexane_source_rows"] == 1
