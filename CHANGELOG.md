# Changelog

## Unreleased — revision reproduction release

Prepared for the BIB revision. Not yet tagged; see `docs/REPRODUCTION.md` for
what is and is not covered.

### Added
- `kmad/e_agent/` — E-Agent with four deliverables: module definitions and
  automatic naming, module evaluation, parameter advice when a module does not
  qualify, and a report. Two modes: `manuscript` (default, Methods 2.6) and
  `extended` (adds an advisory composite score).
- `examples/smoke/` — a synthetic four-module fixture plus an over-split variant,
  with toy gene-set libraries. Runs in seconds, needs no third-party download
  and no torch.
- `tests/test_e_agent.py` — 30 checks, self-contained.
- `resources/resource_manifest.tsv` and `scripts/download_resources.py` —
  provenance, licence status and SHA-256 for every third-party resource, with a
  `--verify-only` mode.
- `docs/` — install, resources, tutorial, output schema, E-Agent reference,
  troubleshooting, reproduction mapping.

### Notes
- No third-party resource is redistributed here. The gene-set libraries, STRING
  and the BioBERT checkpoint each carry their own terms.
- E-Agent is advisory. It never re-clusters, re-runs a stage or edits a
  parameter; the primary analysis is a single forward pass.
