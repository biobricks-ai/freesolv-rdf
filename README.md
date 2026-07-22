# freesolv-rdf

Measurement-oriented RDF conversion of the canonical 642-record FreeSolv benchmark,
licensed CC BY 4.0. The source is distinct experimental hydration free-energy
evidence; fingerprint and train/test-packaged copies are treated as aliases.

Every eligible row becomes an experimental measurement attached to a standard
InChIKey compound hub. Values retain their native kcal/mol unit through QUDT, water
is explicit as the solvent medium, and provenance points to the upstream MobleyLab
FreeSolv database. The two-column benchmark does not retain per-record temperature,
so the graph records this limitation and does not invent a condition.

Run `uv run pytest` and `dvc repro` to test and rebuild the graph.
