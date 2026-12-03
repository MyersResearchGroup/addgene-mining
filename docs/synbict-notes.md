# SYNBICT: notes for the batch annotation (to add to the SYNBICT repo later)

Found while annotating the 533 target plasmids with the MoClo libraries (`-blastn -cir -np -m 1`).
Each item says where the code is and what to change.

## 1. Load the library once for many targets (already works; document it)

`sequences_to_features.py` builds the `FeatureLibrary` and the BLAST index once, then loops over the target files
(`for i in range(0, len(target_files))`, around lines 1000–1100). So one call with many `-t` values loads the
library once. Running one process per plasmid repeats the library load (about 3.5 s per process) every time.

Measured on 20 plasmids, same arguments:

| Mode | Time |
|---|---|
| One process per plasmid | about 3.8 s per plasmid (about 76 s for 20) |
| One process, 20 `-t` values | 15 s total (about 0.75 s per plasmid) |

The annotations were identical for all 20 plasmids (same components, ranges and referenced parts).

Suggestions:
- In the README, show a batch example with several `-t` files, or a directory, and `-o <output dir>`.
- Check that a failed target does not stop the rest of the batch. This was not tested.

## 2. Cache the BLAST index by library content (SeqImprove does this)

`-bi` rebuilds the index every time, and writes it (`test.*`) into the current directory. A rerun with the same library
rebuilds it again (about 20 s here).

SeqImprove (`apps/server/library_cache.py`) instead:
- keys each library by a SHA256 hash of its contents (`compute_file_hash`, `get_library_hash`);
- keeps the parsed documents and feature libraries in memory, with an LRU cap (`_touch_library`);
- caches built indexes through `IndexManager`, keyed by algorithm and library subset, and removes expired entries
  with a janitor (`prune_expired`).

Suggestion: store the built index under `<cache dir>/<library hash>/<algorithm>/`, and reuse it when the hash matches,
so `-bi` is only needed when the library changes.

## 3. `packaging` version breaks sbol2 (fix before others hit it)

With `packaging` 22 or later (this env has 26.3), annotating a target fails with
`AttributeError: module 'packaging.version' has no attribute 'NegativeInfinity'`. It comes from `sbol2` 1.4.1,
in `find_persistent_identity` (`sbol2/property.py`), called from `FeatureLibrary.make_variant_definition`.

Options:
- pin `packaging<22` in the SYNBICT requirements or the conda env; or
- replace `NegativeInfinity` with a local sentinel (a version-like object that compares less than every version).

We worked around it with a runner that adds the name back before calling `sequences_to_features`
(`scratchpad/synbict/run_s2f.py`). The environment was not changed.

## 4. Misleading warning

For every target that is annotated, the log also says
`Failed to annotate <file>, possibly no constructs found with minimum length 1`, but the annotations are written.
Suggestion: check whether the message refers to the construct-grouping step, and reword it or log it at a lower level.

## 5. Default minimum length silently skips short plasmids

`-m`/`--min_target_length` defaults to 2000 bp (README). Targets below it are meant to be skipped. We did not test
the default, so check whether a skip message is printed. In our set, 69 of 533 plasmids are under 2000 bp
(shortest 1591 bp), so the default would drop them. We used `-m 1`.
