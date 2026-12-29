#!/usr/bin/env python3
"""Build plastanno/data/gene_ends.npz, the table read by plastanno/annotate/relatives.py.

    python3 scripts/build/build_gene_ends.py ACCESSIONS TAXONOMY.tsv RAWDATA_DIR OUT.npz \
            --forbidden FILE [FILE ...] [--per-genus 3] [--workers 32]

ACCESSIONS: one per line, the development set only. No genome named in a --forbidden file is
read; the script stops if one of them is among the accessions. TAXONOMY: accession, organism,
genus, family, order. At most --per-genus species of a genus are taken, drawn with a fixed seed.
"""
import argparse
import pathlib
import random
import sys
import warnings
from collections import Counter, defaultdict
from multiprocessing import Pool

import numpy as np

warnings.filterwarnings("ignore")
HERE = pathlib.Path(__file__).resolve().parents[2]
sys.path[:0] = [str(HERE), str(HERE / "scripts" / "build")]
from plastanno.annotate import relatives as R                                  # noqa: E402
from identity import canon, UNRESOLVED                                         # noqa: E402

SAME = {"psb30": "ycf12"}                      # one gene under two names

base = lambda a: a.strip().split(".")[0]


def read(job):
    from Bio import SeqIO
    acc, path = job
    try:
        rec = SeqIO.read(path, "genbank")
        seq = str(rec.seq).upper()
    except Exception as e:
        return acc, repr(e), [], 0
    out, seen, stops = [], set(), set()
    for f in rec.features:
        if f.type not in ("CDS", "tRNA", "rRNA") or f.location is None or \
                "pseudo" in f.qualifiers or "pseudogene" in f.qualifiers:
            continue
        name = canon(f.type, f.qualifiers)
        if name == UNRESOLVED:
            continue
        name = SAME.get(name.lower(), name)
        if f.type == "CDS" and inner_stops(f, rec):
            stops.add(name)
        P = f.location.parts
        if any("<" in str(p.start) + str(p.end) or ">" in str(p.start) + str(p.end) for p in P):
            continue
        try:
            parts = [(int(p.start), int(p.end), 1 if p.strand == 1 else -1) for p in P]
        except Exception:
            continue
        parts = R.whole(parts, len(seq))
        win = [R.window(seq, *b) for b in R.boundaries(parts)]
        if any(set(w) - set("ACGT") for w in win):
            continue
        if name in seen:                               # the other copy of the repeat
            continue
        seen.add(name)
        out.append((f.type + "|" + name.lower(), len(parts), sum(e - s for s, e, _ in parts), win))
    return acc, None, out, len(stops)


def inner_stops(f, rec):
    """Stop codons before the last codon. In a published CDS they are read through because
    RNA editing turns their U into C, as in ferns, hornworts and some lycophytes."""
    try:
        s = str(f.extract(rec.seq)).upper()
        k = int(f.qualifiers.get("codon_start", ["1"])[0]) - 1
    except Exception:
        return 0
    return 0 if (len(s) - k) % 3 else sum(s[i:i + 3] in ("TAA", "TAG", "TGA") for i in range(k, len(s) - 3, 3))


def from_record(path):
    """organism, genus, family, order from the head of a GenBank file."""
    org, lines, on = "", [], False
    with open(path) as fh:
        for l in fh:
            if l.startswith("  ORGANISM"):
                org, on = l[12:].strip(), True
            elif on and l.startswith("            "):
                lines.append(l.strip())
            elif on:
                break
    names = [x.strip(" .") for x in " ".join(lines).split(";")]
    end = lambda *e: next((x for x in names if x.endswith(e)), "")
    return org, org.split(" ")[0], end("aceae"), end("ales")


def save(out, chosen, genes, row, alias):
    """Write the table. chosen: (accession, species, genus, family, order, CDS with inner stops);
    row[gene]: [(number of the genome, number of exons, length, [windows])]."""
    ids, first, genome, exons, lengths, wid = {}, [0], [], [], [], []
    for g in genes:
        for i, n, length, win in row[g]:
            genome.append(i); exons.append(n); lengths.append(min(length, 65535))
            wid += [ids.setdefault(w, len(ids)) for w in win]
        first.append(len(genome))
    code = np.zeros(256, dtype=np.uint8)
    for k, ch in enumerate(b"ACGT"):
        code[ch] = k
    U = code[np.frombuffer("".join(ids).encode(), dtype=np.uint8).reshape(-1, R.WIDTH)]
    U = np.pad(U, ((0, 0), (0, -R.WIDTH % 4))).reshape(len(ids), -1, 4)
    packed = (U[:, :, 0] << 6) | (U[:, :, 1] << 4) | (U[:, :, 2] << 2) | U[:, :, 3]
    np.savez_compressed(out, genomes=np.array(["\t".join(c) for c in chosen]), genes=np.array(genes),
                        alias=np.array(["%s\t%s" % kv for kv in sorted(alias.items())]), first=np.array(first, dtype=np.int64),
                        genome=np.array(genome, dtype=np.uint16), exons=np.array(exons, dtype=np.uint8),
                        length=np.array(lengths, dtype=np.uint16),
                        wid=np.diff(np.array(wid, dtype=np.int64), prepend=0).astype(np.int32), packed=packed)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("accessions"); ap.add_argument("taxonomy"); ap.add_argument("rawdata"); ap.add_argument("out")
    ap.add_argument("--forbidden", nargs="+", required=True)
    ap.add_argument("--per-genus", type=int, default=3)
    ap.add_argument("--workers", type=int, default=32)
    a = ap.parse_args()
    want = {l.strip() for l in open(a.accessions) if l.strip()}
    for path in a.forbidden:
        clash = {base(x) for x in want} & {base(l) for l in open(path) if l.strip()}
        if clash:
            sys.exit("%d of the accessions are named in %s. STOP." % (len(clash), path))
    tax = {}
    for l in open(a.taxonomy):
        c = l.rstrip("\n").split("\t")
        tax[base(c[0])] = c[1:5]
    raw = pathlib.Path(a.rawdata)
    groups = defaultdict(lambda: defaultdict(list))
    for acc in sorted(want):
        org, genus, family, order = tax.get(base(acc)) or from_record(raw / (acc + ".gb"))
        genus = genus or org.split(" ")[0] or acc
        groups[genus][" ".join(org.split()[:2]) or acc].append((acc, org, genus, family, order))
    rng, chosen = random.Random(330), []
    for genus in sorted(groups):
        species = sorted(groups[genus])
        rng.shuffle(species)
        chosen += [rng.choice(groups[genus][s]) for s in species[:a.per_genus]]
    chosen.sort(key=lambda c: (c[4], c[3], c[2], c[0]))          # relatives side by side: packs better
    with Pool(a.workers) as pool:
        got = {x[0]: x for x in pool.imap_unordered(read, [(c[0], str(raw / (c[0] + ".gb"))) for c in chosen], chunksize=8)}
    lost = [(k, v[1]) for k, v in got.items() if v[1]]
    print("genera", len(groups), "genomes", len(chosen), "not read", len(lost), lost[:3])
    chosen = [c for c in chosen if not got[c[0]][1] and got[c[0]][2]]
    chosen = [c + (str(got[c[0]][3]),) for c in chosen]          # how many of its CDS have inner stops
    number = Counter(g for c in chosen for g, *_ in got[c[0]][2])
    genes = sorted(g for g, k in number.items() if k >= 10)      # rarer names are mostly misspelt
    row = defaultdict(list)
    for i, c in enumerate(chosen):
        for g, n, length, win in got[c[0]][2]:
            row[g].append((i, n, length, win))
    # the names Plastanno writes, where they are not the name of the table in capitals or small letters
    ours = [("CDS", x) for x in ("psbN", "ycf3", "ycf4", "clpP", "pbf1", "pafI", "pafII", "psbZ", "cemA", "ccsA", "petN", "ndhK")] \
        + [("rRNA", x) for x in ("rrn16", "rrn23", "rrn4.5", "rrn5")]
    products = {"M": "tRNA-Met", "fM": "tRNA-fMet", "I": "tRNA-Ile"}
    alias = {}
    for t, x in ours:
        alias[t + "|" + x] = t + "|" + canon(t, {"gene": [x]}).lower()
    for g in genes:
        if g.startswith("tRNA|"):
            alias.setdefault(g, g)
    for x in ("trnM-CAU", "trnfM-CAU", "trnI-CAU"):
        alias["tRNA|" + x] = "tRNA|" + canon("tRNA", {"gene": [x], "product": [products[x[3:-4]]]}).lower()
    save(a.out, chosen, genes, row, alias)
    print("genomes", len(chosen), "genes", len(genes), "rows", sum(map(len, row.values())),
          "file %.1f MB" % (pathlib.Path(a.out).stat().st_size / 1e6))
    print({k: v for k, v in alias.items() if k.split("|")[1].lower() != v.split("|")[1]})


if __name__ == "__main__":
    main()
