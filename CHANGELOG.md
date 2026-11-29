# Changelog

All notable changes to this project are recorded here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 0.2.0 - 2026-11-28

### Added

- Per-file fallback. `fetch`, `fetch_bytes`, `download` and `fetch_many` now read an accession that is in no bulk tar from EBI's per-file endpoint (`https://alphafold.ebi.ac.uk/files/`) instead of raising `NotInBulkSetError`. The file URL comes from the prediction API (`cifUrl`, `pdbUrl`), never from a guessed name, so entries named differently from `AF-<accession>-F1-model_v6` work and `download` names the file as EBI does. Requests carry the library's honest User-Agent, are paced at one per second across threads, honor `Retry-After` on 429 and 503, and retry timeouts and 5xx like the bulk reader. A 403 is reported, not worked around.
- `NotFoundError`, a subclass of `NotInBulkSetError`, for an accession or file that EBI answers 404 for.
- `pae(id)` and `confidence(id)`: the predicted aligned error and per-residue confidence JSON, parsed, from the per-file endpoint.
- A `fallback=` keyword on those functions, the `SCIGANTIC_ALPHAFOLD_PER_FILE_FALLBACK` environment variable (`0`, `false`, `no` or `off` disables) and `scigantic-alphafold get --no-fallback` to switch the fallback off.

### Changed

- The fallback is on by default, so `fetch` of an accession outside the bulk set now makes network requests where 0.1 failed offline with `NotInBulkSetError`. Set `SCIGANTIC_ALPHAFOLD_PER_FILE_FALLBACK=0` to keep the old behavior. The text of the `NotInBulkSetError` message changed.
- README: the per-file 403 seen on 2026-11-20 was, on 2026-11-28, a User-Agent block (403 for curl's default User-Agent, 200 for a descriptive one), not confirmed policy. The library no longer says it avoids the endpoint.

## 0.1.3 - 2026-11-22

- Removes a comma from a project URL label. PyPI rejected the 0.1.2 upload because of it, so 0.1.2 was never published.

## 0.1.2 - 2026-11-22

- README opens with what the package reads, adds a runnable example near the top and links the matching dataset pages. Project URLs and classifiers updated. No code changes.

## 0.1.1 - 2026-11-20

### Fixed

- On Windows, several processes using the library for the first time at once could fail with `IndexUnavailableError` ("Cannot read the index ... Permission denied") while one of them was moving the downloaded index into place. Opening the cached index now waits briefly for that rename to finish.

## 0.1.0 - 2026-11-20

First release.

### Added

- `fetch`, `fetch_bytes`, `download` and `fetch_many`: read single AlphaFold DB v6 structures (mmCIF or PDB) with one HTTP range request each against EBI's public bulk tars at `https://ftp.ebi.ac.uk/pub/databases/alphafold/v6/`.
- `locate`, `has`, `entries`, `tars` and `index_info`: answer from the offset index without a request to EBI.
- The offset index `index-v6.sqlite` (schema version 1), downloaded on first use from this repository's `index-v6` release and cached in `~/.cache/scigantic-alphafold`. `SCIGANTIC_ALPHAFOLD_INDEX` and `SCIGANTIC_ALPHAFOLD_CACHE` override the source and the cache directory. `refresh_index()` downloads it again.
- `NotInBulkSetError` for accessions outside the bulk set (Swiss-Prot plus 46 proteome tars) and `StaleIndexError` when a tar on the server no longer matches the index.
- `metadata()`: passthrough of EBI's prediction API, `https://alphafold.ebi.ac.uk/api/prediction/<qualifier>`. Returns `[]` for an accession with no prediction, raises `InvalidIdError` for input that is not an accession or model id, and raises `ApiError` for HTTP errors.
- `proteomes()`: passthrough of EBI's `download_metadata.json`, with `url`, `tax_id` and `reference_proteome` added to each row.
- The `scigantic-alphafold` command: `get`, `locate`, `info`, `refresh`, and the index builders `build-part` and `merge`.
- `examples/quickstart.ipynb`.

### Notes

- Coverage is the v6 bulk set only, coordinates only. There are no PAE files and no MSAs.
- No runtime dependencies. Python 3.10 or newer.
- Every request sends the User-Agent `scigantic-alphafold/<version> (+https://github.com/Scigantic/scigantic-alphafold)`.
