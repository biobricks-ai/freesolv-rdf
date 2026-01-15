#!/usr/bin/env python3
"""
Convert freesolv to RDF format.
Source: biobricks-ai/freesolv
FreeSolv contains experimental hydration free energies for 642 small molecules.
"""

from pathlib import Path
from rdflib import Graph, Namespace, Literal, URIRef
from rdflib.namespace import RDF, RDFS, XSD
import pandas as pd
import subprocess
import hashlib

# Namespaces
BB = Namespace("https://biobricks.ai/ontology/")
BRICK = Namespace("https://biobricks.ai/freesolv/")

def smiles_to_id(smiles):
    """Generate a stable ID from SMILES."""
    return hashlib.md5(smiles.encode()).hexdigest()[:12]

def main():
    brick_path = Path("brick")
    brick_path.mkdir(exist_ok=True)

    print("=" * 60)
    print("Converting freesolv to RDF...")
    print("=" * 60)

    # Install source brick
    print("\n  Installing freesolv source brick...")
    subprocess.run(["biobricks", "install", "freesolv"], check=True, capture_output=True)

    # Get assets
    import biobricks as bb
    assets = bb.assets("freesolv")

    # Create RDF graph
    g = Graph()
    g.bind("bb", BB)
    g.bind("freesolv", BRICK)

    # Load data
    df = pd.read_parquet(assets.freesolv_parquet)
    print(f"\n  Loaded {len(df):,} records")

    # Convert to RDF
    for idx, row in df.iterrows():
        smiles = row['smiles']
        label = row['label']  # Hydration free energy in kcal/mol

        entity_id = smiles_to_id(smiles)
        entity_uri = BRICK[f"compound_{entity_id}"]

        # Add compound
        g.add((entity_uri, RDF.type, BB.ChemicalEntity))
        g.add((entity_uri, BB.smiles, Literal(smiles)))

        # Add hydration free energy measurement
        if pd.notna(label):
            measurement_uri = BRICK[f"measurement_{entity_id}"]
            g.add((measurement_uri, RDF.type, BB.Endpoint))
            g.add((measurement_uri, BB.measuredCompound, entity_uri))
            g.add((measurement_uri, BB.hydrationFreeEnergy, Literal(float(label), datatype=XSD.float)))
            g.add((measurement_uri, BB.unit, Literal("kcal/mol")))
            g.add((entity_uri, BB.hasMeasurement, measurement_uri))

    print(f"\n  Total triples: {len(g):,}")

    # Serialize
    output_nt = brick_path / "freesolv.nt"

    print(f"  Writing {output_nt}...")
    g.serialize(destination=str(output_nt), format="nt")

    # Summary
    print("\n" + "=" * 60)
    print("Output files:")
    for f in sorted(brick_path.glob("*")):
        size_mb = f.stat().st_size / (1024 * 1024)
        print(f"  - {f.name}: {size_mb:.2f} MB")
    print(f"\nTotal triples: {len(g):,}")


if __name__ == "__main__":
    main()
