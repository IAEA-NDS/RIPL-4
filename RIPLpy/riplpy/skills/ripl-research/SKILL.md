---
name: ripl-research
description: Query, compare, and cite installed RIPL-3 or RIPL-4 data with RIPLpy. Use for nuclear masses, discrete levels, resonance parameters, photon strength, level densities, optical tables, or reproducible model comparisons.
license: BSD-3-Clause
---

# Query RIPL data

Use a configured RIPLpy MCP server or RIPLpy 1.x with a local RIPL installation.

1. Find the installation with `ripl_list_libraries`. Pass its name as `library` to list, describe, or query its datasets. In the shell use `riplpy doctor` and `riplpy catalog`. Use `ripl_describe_dataset` or `riplpy describe DATASET` to check the model, required selectors, fields, units, and axes.
2. Query the exact nuclide using a selector such as `68Ge` or integer Z and A. Specify A=0 only when the user wants a natural composition entry. Pick the dataset explicitly when comparing experimental and calculated values. On RIPL-3, the experimental MLO table is distinct from RIPL-4 SMLO.
3. Preserve source references and uncertainties. Use all fits when a nuclide has repeated measurements, and all rows when a level has several optical deformations. For spectra and level-density arrays, request relevant energy bounds. For spin-dependent densities, pass the source spin label as a string, such as `3/2`, and select parity when needed.
4. Use the returned citation to identify the release, dataset, model, relative filename, archive member when present, and record keys. Include the record reference when supplied and units on quantitative results. Retain the query manifest and verify it with `ripl_replay` or `riplpy replay manifest.json`. Replay fails with `result_changed` if the values differ. A `verification.result` of `not_recorded` means that the manifest predates this check, so only the source was verified. For `optical.index` and `optical.references`, `verification.references` reports the file that the reference numbers were checked against. Pass on any `warnings`. If they say that a file differs from the published one, do not rely on its values before the user has compared it with the RIPL original; `riplpy verify` checks the whole installation.

`not_in_release` means the catalog does not assign the dataset to that release. `missing_file` means the selected installation or partition lacks its source. `record_not_found` identifies a lookup with no matching record. JSON null represents an unreported field. Report these distinctions and suggest an alternative model only when it is relevant to the user's question.

Use `ripl_compare_records` or `riplpy compare` to preserve independent provenance for each side. For a quantitative comparison of atomic mass excess across one isotope chain, use `ripl_compare_chain`. Use `riplpy compare-chain --bundle DIRECTORY` from a shell to write cited tables and a figure. Reuse the returned checksum when paging, and follow the retry hints if a tool reports `result_too_large`.
