# A small synthetic transcriptome and reads for the salmon suite.
import os
import random
import tempfile

_dir = None


def tmp_path(name):
    global _dir
    if _dir is None:
        _dir = tempfile.mkdtemp(prefix="salmon-test-")
    return os.path.join(_dir, name)


def _rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def _wrap(name, seq):
    return ">%s\n%s\n" % (name, "\n".join(seq[i : i + 60] for i in range(0, len(seq), 60)))


def make_reference(prefix, seed):
    """Write PREFIX.genome.fa (3 chromosomes), PREFIX.tx.fa (2-3 isoforms per
    gene, both strands) and PREFIX.truth.tsv (transcript, chromosome,
    intergenic start, intergenic end of a gene-free window)."""
    rng = random.Random(seed)
    chroms = {"chr%d" % i: "".join(rng.choice("ACGT") for _ in range(60000)) for i in (1, 2, 3)}
    txs, free = [], []
    for c, seq in chroms.items():
        at = 1000
        g = 0
        while at < 50000:
            g += 1
            nex = rng.randint(3, 6)
            exons, p = [], at
            for _ in range(nex):
                L = rng.randint(80, 400)
                exons.append((p, p + L))
                p += L + rng.randint(200, 800)
            minus = rng.random() < 0.5
            for iso in range(rng.randint(2, 3)):
                keep = [e for i, e in enumerate(exons) if iso == 0 or i in (0, nex - 1) or rng.random() < 0.6]
                s = "".join(seq[a:b] for a, b in keep)
                if minus:
                    s = _rc(s)
                txs.append(("%s_g%d_t%d" % (c, g, iso), s))
            free.append((c, p + 100, p + 900))
            at = p + 1000
    with open(prefix + ".genome.fa", "w") as f:
        for c, s in chroms.items():
            f.write(_wrap(c, s))
    with open(prefix + ".tx.fa", "w") as f:
        for n, s in txs:
            f.write(_wrap(n, s))
    with open(prefix + ".free.tsv", "w") as f:
        for c, a, b in free:
            f.write("%s\t%d\t%d\n" % (c, a, b))
    # salmon collapses identical transcripts, so count distinct sequences
    return len({s for _, s in txs})


def _fq(f, name, s):
    f.write("@%s\n%s\n+\n%s\n" % (name, s, "I" * len(s)))


def make_reads(prefix, n, n_decoy, seed):
    """PREFIX_1.fq, PREFIX_2.fq: n pairs from transcripts, reverse stranded
    (read 1 antisense), fragments of N(250, 25) clipped to the transcript,
    reads of 75; then n_decoy pairs from intergenic windows. Read names are
    <source>:<fragment start>:<fragment length>, with source 'decoy' for
    intergenic pairs."""
    rng = random.Random(seed)
    txs, name = [], None
    with open(prefix + ".tx.fa") as f:
        seq = []
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    txs.append((name, "".join(seq)))
                name, seq = line[1:], []
            else:
                seq.append(line)
        txs.append((name, "".join(seq)))
    chroms, name = {}, None
    with open(prefix + ".genome.fa") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:]
                chroms[name] = []
            else:
                chroms[name].append(line)
    chroms = {k: "".join(v) for k, v in chroms.items()}
    free = [l.split("\t") for l in open(prefix + ".free.tsv").read().split("\n") if l]
    rl = 75
    with open(prefix + "_1.fq", "w") as f1, open(prefix + "_2.fq", "w") as f2:
        k = 0
        while k < n:
            t, s = rng.choice(txs)
            L = int(rng.gauss(250, 25))
            if len(s) < L or L < rl:
                continue
            p = rng.randint(0, len(s) - L)
            frag = s[p : p + L]
            nm = "%s:%d:%d" % (t, p, L)
            _fq(f1, nm, _rc(frag)[:rl])
            _fq(f2, nm, frag[:rl])
            k += 1
        for i in range(n_decoy):
            c, a, b = rng.choice(free)
            a, b = int(a), int(b)
            p = rng.randint(a, b - 300)
            frag = chroms[c][p : p + 250]
            _fq(f1, "decoy:%d:250" % i, _rc(frag)[:rl])
            _fq(f2, "decoy:%d:250" % i, frag[:rl])


def score_mapping(prefix, names, hits):
    """(transcript pairs whose source is among their hits, transcript pairs,
    decoy pairs flagged decoy or unmapped, decoy pairs, concordant hits on the
    source with the true fragment length, hits on the source, source hits with
    read 1 antisense)"""
    srcs = []
    with open(prefix + "_1.fq") as f:
        for i, line in enumerate(f):
            if i % 4 == 0:
                srcs.append(line[1:].strip())
    seqs, name = {}, None
    with open(prefix + ".tx.fa") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:]
                seqs[name] = []
            else:
                seqs[name].append(line)
    seqs = {k: "".join(v) for k, v in seqs.items()}
    found = total = dfound = dtotal = exact = onsrc = anti = 0
    for src, fh in zip(srcs, hits):
        t, p, L = src.rsplit(":", 2)
        if t == "decoy":
            dtotal += 1
            dfound += fh["decoy"] or len(fh["hits"]) == 0
            continue
        total += 1
        mine = [h for h in fh["hits"] if seqs.get(names[h["tx"]]) == seqs[t]]
        found += len(mine) > 0
        for h in mine:
            onsrc += 1
            exact += h["mates"] == 0 and h["fragLen"] == int(L) and h["pos"] == int(p)
            anti += not h["fwd"]
    return (found, total, dfound, dtotal, exact, onsrc, anti)


def score_single(prefix, names, hits):
    """For first mates mapped alone: (transcript reads whose source is among
    their hits, transcript reads, decoy reads flagged decoy or unmapped, decoy
    reads, hits on the source, source hits antisense, hits with no fragment
    length and mates 0)"""
    srcs = []
    with open(prefix + "_1.fq") as f:
        for i, line in enumerate(f):
            if i % 4 == 0:
                srcs.append(line[1:].strip())
    seqs, name = {}, None
    with open(prefix + ".tx.fa") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:]
                seqs[name] = []
            else:
                seqs[name].append(line)
    seqs = {k: "".join(v) for k, v in seqs.items()}
    found = total = dfound = dtotal = onsrc = anti = single = 0
    for src, fh in zip(srcs, hits):
        t = src.rsplit(":", 2)[0]
        if t == "decoy":
            dtotal += 1
            dfound += fh["decoy"] or len(fh["hits"]) == 0
            continue
        total += 1
        mine = [h for h in fh["hits"] if seqs.get(names[h["tx"]]) == seqs[t]]
        found += len(mine) > 0
        for h in mine:
            onsrc += 1
            anti += not h["fwd"]
            single += h["mates"] == 0 and h["fragLen"] == 0
    return (found, total, dfound, dtotal, onsrc, anti, single)


def single_positions(prefix, names, hits):
    """For first mates mapped alone: (hits on the source at the read's
    leftmost transcript position, hits on the source). Read 1 is the reverse
    complement of the fragment's last 75 bases, so it starts at p + L - 75."""
    srcs = []
    with open(prefix + "_1.fq") as f:
        for i, line in enumerate(f):
            if i % 4 == 0:
                srcs.append(line[1:].strip())
    seqs, name = {}, None
    with open(prefix + ".tx.fa") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:]
                seqs[name] = []
            else:
                seqs[name].append(line)
    seqs = {k: "".join(v) for k, v in seqs.items()}
    right = onsrc = 0
    for src, fh in zip(srcs, hits):
        t, p, L = src.rsplit(":", 2)
        if t == "decoy":
            continue
        for h in fh["hits"]:
            if seqs.get(names[h["tx"]]) == seqs[t]:
                onsrc += 1
                right += h["pos"] == int(p) + int(L) - 75
    return (right, onsrc)
