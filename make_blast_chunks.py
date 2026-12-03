"""Write BLAST query chunks for circular plasmids, extended past the origin.

Each plasmid of length L is written as its sequence followed by its first min(ext, L) bases, where ext is the
length of the longest library part. A part that spans the origin is then whole in one BLAST query.
fold_blast_hits.py maps the hits back to plasmid coordinates.

Usage: python3 make_blast_chunks.py plasmids.fasta parts.fasta out_dir n_chunks
Writes out_dir/chunk_<i>.fa (round-robin over plasmids) and out_dir/extension.txt (the extension length).
"""
import os
import sys


def longest_record(path):
    best, cur = 0, 0
    for line in open(path):
        if line.startswith(">"):
            best = max(best, cur)
            cur = 0
        else:
            cur += len(line.strip())
    return max(best, cur)


def read_records(path):
    rec_id, seq = None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if rec_id is not None:
                yield rec_id, "".join(seq)
            rec_id, seq = line[1:].split()[0], []
        else:
            seq.append(line)
    if rec_id is not None:
        yield rec_id, "".join(seq)


def main():
    plasmids, parts, out_dir, n_chunks = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    os.makedirs(out_dir, exist_ok=True)
    ext = longest_record(parts)
    outs = [open(os.path.join(out_dir, f"chunk_{i}.fa"), "w") for i in range(n_chunks)]
    n = 0
    for rec_id, seq in read_records(plasmids):
        seq = seq.upper()
        L = len(seq)
        e = min(ext, L)
        ext_seq = seq + seq[:e]
        # the id is the plasmid id without the addgene_ prefix, so hits can be joined to plasmids_meta.tsv
        pid = rec_id.replace("addgene_", "", 1)
        o = outs[n % n_chunks]
        o.write(f">{pid}\n")
        for i in range(0, len(ext_seq), 80):
            o.write(ext_seq[i:i + 80] + "\n")
        n += 1
    for o in outs:
        o.close()
    with open(os.path.join(out_dir, "extension.txt"), "w") as f:
        f.write(f"{ext}\n")
    print(f"wrote {n} plasmids in {n_chunks} chunks, extension {ext} bp -> {out_dir}")


if __name__ == "__main__":
    main()
