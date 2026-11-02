# Annotating plasmids and counting genetic circuits

**Status:** work in progress. This page records the planned workflow. The BLAST and circuit-calling steps are not
yet scripted in this repo.

Goal: estimate how many Addgene plasmids contain a genetic circuit.

## 1. Annotate every full sequence, without pre-filtering

Addgene has no field that marks a circuit. The `"Synthetic Biology"` vector type (12,735 plasmids) and keywords such as
`circuit` (481) would miss many circuits that are labelled as plain bacterial or mammalian expression vectors.
So annotate all 142,550 full sequences, and use the metadata only to check the results.

```bash
python3 extract_fasta.py addgene.json plasmids.fasta plasmids_meta.tsv
```

## 2. BLAST the parts library against the plasmids

Make the plasmids the database and the library the query. The library is small (thousands of parts) and the
plasmids are large (1.04 Gbp), so this direction is much faster than BLASTing 142K plasmids against the library.

```bash
makeblastdb -in plasmids.fasta -dbtype nucl -out addgene_db -parse_seqids
blastn -query parts.fasta -db addgene_db -outfmt "6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore" \
       -perc_identity 90 -qcov_hsp_perc 90 -max_target_seqs 1000000 -num_threads 8 -out hits.tsv
```

Notes:

- **Short parts** such as RBSs, operators and short promoters (under ~30 bp) need `-task blastn-short`, or an
  exact string search instead. With default settings they produce no hits or many random hits.
- Plasmids are circular. A part that spans the sequence start is split in two. Either append the first ~1 kb of each
  sequence to its end before building the database, or accept a few misses.
- `-max_target_seqs` must be large, because common parts (for example the AmpR promoter or pUC ori) hit most plasmids.
- 285 plasmids have exactly the same sequence as another plasmid (same `seq_md5` in `plasmids_meta.tsv`). Count circuits both per plasmid and per
  unique sequence.

## 3. Decide what counts as a circuit

This choice decides the final number, so write it down before counting. A workable definition:

> A plasmid contains a circuit if it has at least one **regulatory interaction**: a regulator CDS from the library
> (repressor, activator, sigma factor, recombinase, dCas9 plus a gRNA, etc.) **and** that regulator's cognate
> promoter or operator, driving some other transcriptional unit.

This needs a regulator → target-promoter map for the library (for example TetR → pTet, LacI → pLac, cI → pR, AraC → pBAD).
Possible levels to report:

- **Level 0**: only constitutive or simple inducible expression, so no circuit (an inducible reporter alone is not counted)
- **Level 1**: one regulatory edge between two transcriptional units, for example a sensor driving a regulator that drives an output
- **Level 2+**: several edges, feedback, or logic (toggles, oscillators, gates, cascades)

Watch out for common backbone elements. LacI/pLac and AraC/pBAD appear in many ordinary expression vectors. Unless an
extra regulatory layer sits on top of them, count them as induction systems, not circuits.

## 4. Multi-plasmid circuits

Many circuits are split across 2–3 plasmids that are co-transformed. These plasmids usually share an Addgene article.
To catch them, group plasmids by `article_id` and look for regulator/promoter pairs across the group, in addition to
looking within each plasmid.

## 5. Check the calls

- Compare against the metadata signals in [addgene-json.md](addgene-json.md#metadata-useful-for-spotting-circuits):
  most plasmids that mention a toggle, a gate or a repressilator should be called circuits
- Compare against papers known to use SBOL Visual (see [sbolvisual-intersection.md](sbolvisual-intersection.md))
- Check a random sample of calls by hand
