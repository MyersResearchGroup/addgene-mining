# The Addgene JSON dump

The dump is one JSON object:

```json
{
  "plasmids": [ { ...plasmid... }, ... ],
  "updated": "2026-01-21 05:20:00",
  "version": "2.0"
}
```

## Plasmid fields

| Field | Notes |
|---|---|
| `id` | Addgene plasmid ID (for example `100000`). The page is `https://www.addgene.org/<id>/` |
| `name`, `description`, `depositor_comments` | Free text |
| `article` | `{id, pubmed_id, doi, url}`. **There is no title.** Every plasmid has an `article`. For unpublished deposits, `pubmed_id` and `doi` are empty |
| `cloning` | `backbone`, `vector_types` (list, e.g. `"Synthetic Biology"`, `"Bacterial Expression"`), `promoter`, sequencing primers |
| `inserts` | List of inserts: `name`, `species`, `entrez_gene`, `tags`, `mutation`, insert-level `cloning` |
| `sequences` | Four lists, described below |
| `bacterial_resistance`, `resistance_markers`, `growth_strain`, `growth_temp`, `plasmid_copy`, `origin` | Handling info |
| `tags`, `terms`, `pi`, `url`, `viral_ids` | Other |

## Sequences

`sequences` has four lists. Each entry is `{sequence, sequence_description}`.

| Key | Meaning | Plasmids with one |
|---|---|---|
| `public_addgene_full_sequences` | Full sequence from Addgene's own NGS | 116,598 |
| `public_user_full_sequences` | Full sequence uploaded by the depositor | 38,525 |
| `public_addgene_partial_sequences` | Sanger reads from Addgene | 53,248 |
| `public_user_partial_sequences` | Partial reads from the depositor | 38,286 |

A plasmid can have entries of several kinds. `extract_fasta.py` (and the Java `AddGene2SBOL` converter) prefer Addgene's full
sequence, then the depositor's full sequence. With that rule:

- 116,598 plasmids use the Addgene full sequence
- 25,952 use the depositor's full sequence
- 26,466 have no full sequence. They are left out of the FASTA

A few entries hold more than one full sequence (404 have two, 1 has three). Only the first one is exported.
Full Addgene sequences have a median length of 6,957 bp, a 90th percentile of 11,019 bp, and a maximum of 98,922 bp.

## Metadata useful for spotting circuits

No field marks a plasmid as a genetic circuit. Rough signals from the 2026-01-21 dump:

- `vector_types` contains `"Synthetic Biology"`: 12,735 plasmids
- Keyword hits in name, description or depositor comments: `inducible` 4,667; `sensor` 1,924;
  `recombinase` 1,025; `biosensor` 995; `feedback` 938; `circuit` 481; `optogenetic` 397; `AND gate` 63;
  `NOT gate` 36; `toggle` 28; `oscillat*` 17; `repressilator` 6

These signals are incomplete and noisy. Use them to check results, not to pre-filter
(see [circuit-annotation.md](circuit-annotation.md)).
