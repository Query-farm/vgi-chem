<p align="center">
  <a href="https://query.farm">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="https://query.farm/media-kit/logo/wordmark-dark.svg">
      <img src="https://query.farm/media-kit/logo/wordmark-light.svg" alt="Query.Farm" width="300">
    </picture>
  </a>
</p>

<h1 align="center">Cheminformatics — Descriptors, Fingerprints & Substructure Search in DuckDB</h1>

<p align="center">
  <a href="https://github.com/Query-farm/vgi-chem/actions/workflows/ci.yml"><img src="https://github.com/Query-farm/vgi-chem/actions/workflows/ci.yml/badge.svg?branch=main" alt="CI"></a>
  <a href="https://github.com/Query-farm/vgi-chem/releases/latest"><img src="https://img.shields.io/github/v/release/Query-farm/vgi-chem?sort=semver&color=45632F" alt="Latest release"></a>
  <a href="https://query.farm/products/orchard/connectors/chem/"><img src="https://img.shields.io/badge/docs-Orchard-D9A441" alt="Documentation on Orchard"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue" alt="License: MIT"></a>
  <a href="https://query.farm/vgi/"><img src="https://query.farm/media-kit/shields/vgi-worker.svg" alt="vgi worker: query.farm" height="20"></a>
</p>

<p align="center"><b>vgi-chem</b> · a <a href="https://query.farm/vgi/">VGI</a> worker by <a href="https://query.farm">Query.Farm</a></p>

A [VGI](https://query.farm) worker that brings **cheminformatics** into
DuckDB/SQL. It computes **molecular descriptors, fingerprints + similarity,
substructure search, and InChI** from SMILES strings as plain SQL functions,
backed by [RDKit](https://www.rdkit.org/) (BSD-3-Clause) — the standard
open-source cheminformatics toolkit.

<p align="center">
  <a href="https://query.farm/products/orchard/connectors/chem/">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="https://query.farm/media-kit/products/orchard/orchard-banner-dark.png">
      <img src="https://query.farm/media-kit/products/orchard/orchard-banner-light.png" alt="Documentation and hosting on Orchard: every function and table with runnable examples; run it yourself or let Query.Farm host it" width="640">
    </picture>
  </a>
</p>

## Quick start

```sql
SET allow_extension_repositories = 'allowed';

CREATE EXTENSION REPOSITORY IF NOT EXISTS query_farm
    WITH PREFIX 'https://duckdb-extensions.query.farm';

INSTALL vgi FROM query_farm;
LOAD vgi FROM query_farm;

ATTACH 'chem' AS chem (
  TYPE vgi,
  LOCATION 'uvx --from git+https://github.com/Query-farm/vgi-chem@v0.5.0 vgi-chem-worker'
);

-- Molecular formula of aspirin.
SELECT chem.main.mol_formula('CC(=O)OC1=CC=CC=C1C(=O)O') AS formula;

-- Tanimoto self-similarity is exactly 1.0.
SELECT chem.main.tanimoto('CCO', 'CCO') AS sim;

-- Browse the built-in example molecules by molecular weight.
SELECT name, formula
FROM chem.main.example_molecules()
ORDER BY mol_weight
LIMIT 3;
```

## Documentation

- **[Orchard: Cheminformatics — Descriptors, Fingerprints & Substructure Search](https://query.farm/products/orchard/connectors/chem/)**: every function and table, with examples you can run, and setup for each way to run the worker (release binary, signed Docker image, or your own server).
- [Catalog reference](https://query.farm/products/orchard/connectors/chem/#catalog): the full list of functions and tables with their arguments and columns.
- [Executed notebooks](notebooks/README.md): worked analyses using the published worker.
- [What is VGI?](https://query.farm/vgi/): the protocol that connects workers like this one to DuckDB.

<p align="center">
  <a href="https://query.farm/vgi/"><img src="https://query.farm/media-kit/products/vgi/vgi-logo.png" alt="VGI: Vector Gateway Interface" width="160"></a>
</p>

## License

MIT, see [LICENSE](LICENSE). Written by [Query.Farm](https://query.farm).

Copyright 2026 Query Farm LLC - https://query.farm
