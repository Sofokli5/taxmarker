# nf-core/taxmarker: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.1.0 - [date]

### `Added`

- [#117](https://github.com/nf-core/taxmarker/pull/117) `--export_species_rank` gives the position of the species in a full lineage, for the `addSpecies()` export of taxonomies without rank prefixes (by @erikrikarddaniel, reviewed by @FelixKrueger)

### `Changed`

- [#132](https://github.com/nf-core/taxmarker/pull/132) The run warns when `--export_species_rank` is set without an export. When it is unset and no lineage has rank prefixes, the run warns which rank the `addSpecies()` export takes as the species (by @erikrikarddaniel)
- [#111](https://github.com/nf-core/taxmarker/pull/111) The Python code of local modules moved from the process scripts to files in `bin/` (by @erikrikarddaniel, reviewed by @nictru)

### `Fixed`

- [#120](https://github.com/nf-core/taxmarker/pull/120) A task that fails with an out-of-memory exit code after its last retry no longer ends the whole run and kills the tasks still running: the retry rule now stops retrying at `maxRetries`. The `sativa-epang` steps get two retries, so their memory request can grow to three times the first one. Fixes [#119](https://github.com/nf-core/taxmarker/issues/119) (by @erikrikarddaniel, reviewed by @FelixKrueger)
- [#118](https://github.com/nf-core/taxmarker/pull/118) With `--upstream GTDB`, genomes of a taxon without isolate genomes, such as phyla known only from MAGs, are no longer penalised for a SILVA classification that differs from their GTDB name, and a SILVA name identical to the GTDB name is never a mismatch. With `--min_weight 0` these taxa were removed entirely. Fixes [#116](https://github.com/nf-core/taxmarker/issues/116) (by @erikrikarddaniel, reviewed by @FelixKrueger)
- [#117](https://github.com/nf-core/taxmarker/pull/117) With `--export_species_rank` set, the `addSpecies()` export no longer writes the family and genus as a species name for lineages without rank prefixes whose deepest lineage stops at the genus; without the parameter the export is unchanged. Fixes [#104](https://github.com/nf-core/taxmarker/issues/104) (by @erikrikarddaniel, reviewed by @FelixKrueger)
- [#115](https://github.com/nf-core/taxmarker/pull/115), [#131](https://github.com/nf-core/taxmarker/pull/131) `--seqgrep` together with `--taxonomy` no longer stops with `Names in taxonomy but not in alignment`: rows of `--taxonomy` without a sequence in `--sequences` are now ignored, with a warning. Fixes [#103](https://github.com/nf-core/taxmarker/issues/103) (by @erikrikarddaniel, reviewed by @FelixKrueger, @Aaramis, @apeltzer, @piplus2)
- [#113](https://github.com/nf-core/taxmarker/pull/113) `--sequence_weights` IDs with characters that are replaced in sequence names, such as `~`, now match their sequences instead of silently getting the default weight of 1. Fixes [#102](https://github.com/nf-core/taxmarker/issues/102) (by @erikrikarddaniel, reviewed by @piplus2)
- [#110](https://github.com/nf-core/taxmarker/pull/110) RAxML-NG no longer aborts a tree search, tree evaluation or model selection on its start-up check for oversubscribed cores; before, only the divided tree search skipped that check (by @erikrikarddaniel, reviewed by @apeltzer)

## v1.0.0 - [2026-11-30]

Initial release of nf-core/taxmarker, created with the [nf-core](https://nf-co.re/) template.

### `Dependencies`

| Dependency   | Old version | New version |
| ------------ | ----------- | ----------- |
| biopython    |             | 1.84        |
| EMBOSS       |             | 6.6.0       |
| HMMER        |             | 3.4         |
| MAFFT        |             | 7.520       |
| MultiQC      |             | 1.35        |
| pigz         |             | 2.8         |
| Python       |             | 3.11        |
| RAxML-NG     |             | 2.0.3       |
| raxtax       |             | 1.6.0       |
| samtools     |             | 1.23.1      |
| sativa-epang |             | 0.10.2      |
| SeqKit       |             | 2.13.0      |
| VSEARCH      |             | 2.31.0      |
