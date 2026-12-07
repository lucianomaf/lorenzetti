"""Second step of the free-running library: the block files -> the pieces of per_channel/. Three modes:

  plan   sums the number of hits of every channel over the blocks and cuts each subdetector into pieces of contiguous whole channels with at
         most <hits per piece> hits (a channel with more hits than that is a piece alone); writes support/per_channel_index.json (per
         subdetector, for each piece: file, first and last channel, number of channels and of hits) and the list of piece jobs
  split  first pass, one job per group of blocks: reads the hits of a group of consecutive blocks (one RDataFrame per subdetector for the
         whole group) and writes one temporary file with one tree "<subdetector>_<NNN>" per piece with hits in the group, the hits of that
         piece in the order of the blocks (block by block in the order of the global index, and inside a block by channel, event and time)
  join   second pass, one job per piece: reads the tree of the piece from every temporary file in group order, joins the hits with a stable
         sort by channel (inside a channel they stay in event and time order) and writes per_channel/<subdetector>_<NNN>.root with tree
         "channels" (channel, start, n) and tree "hits" (event, energy, time); checks the number of hits of every channel against the plan

Every job keeps only its own share of hits: a group of blocks in split, one piece in join. Reading each block once in its own RDataFrame,
as the pieces did before, compiled code in ROOT for every block and the memory of a piece grew to tens of GB.
Default hits per piece: 160 million, about 1 GB per file (about 6 bytes per hit after compression; 20 bytes per hit in memory).
Usage: python3 merge_pieces.py plan <block files list> <library folder> <pieces.csv> [hits per piece]
       python3 merge_pieces.py split <block files list> <library folder> <group number> <blocks per group> <temporary file>
       python3 merge_pieces.py join <temporary files list> <library folder> <subdetector> <piece number>
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as c  # noqa: E402


def reduce(ch, n):
    """sum of n per channel, in integers: (sorted channels, sums)"""
    o = np.argsort(ch, kind="stable")
    ch, n = ch[o], n[o]
    first = np.flatnonzero(np.r_[True, ch[1:] != ch[:-1]]) if len(ch) else np.zeros(0, np.int64)
    return ch[first], np.add.reduceat(n, first) if len(ch) else n


def counts(files, det, batch=500):
    """hits per channel over the blocks, summed batch by batch: memory stays at the channels with hits plus one batch of blocks,
    whatever the number of blocks (one concatenation of every block reached 39 GB with 20 000 blocks)"""
    u, n = None, None
    for i in range(0, len(files), batch):
        ch, k = ([u], [n]) if u is not None else ([], [])
        for f in files[i:i + batch]:
            t = c.read_tree(f, f"{det}_channels", ["channel", "n"])
            ch.append(t["channel"]), k.append(t["n"].astype(np.int64))
        u, n = reduce(np.concatenate(ch), np.concatenate(k))
    return (u, n) if u is not None else (np.zeros(0, np.uint64), np.zeros(0, np.int64))


def plan(files, lib, jobs_out, per_piece=160_000_000):
    per_piece = int(per_piece)
    index, jobs = {}, []
    for det in c.SUBDETECTORS:
        u, n = counts(files, det)
        pieces, start, acc = [], 0, 0
        for k in range(len(u)):
            if acc and acc + n[k] > per_piece:
                pieces.append((start, k))
                start, acc = k, 0
            acc += n[k]
        if len(u):
            pieces.append((start, len(u)))
        index[det] = []
        for j, (a, b) in enumerate(pieces):
            index[det].append({"file": f"{det}_{j:03d}.root", "first_channel": int(u[a]), "last_channel": int(u[b - 1]),
                               "n_channels": int(b - a), "n_hits": int(n[a:b].sum())})
            jobs.append((det, j))
        print(f"{det}: {len(u)} channels, {int(n.sum())} hits, {len(pieces)} pieces")
    os.makedirs(os.path.join(lib, "support"), exist_ok=True)
    c.dump_json(index, os.path.join(lib, "support", "per_channel_index.json"))
    with open(jobs_out, "w", newline="\n") as o:
        for det, j in jobs:
            o.write(f"{det},{j}\n")


COLUMNS = ("channel", "event", "energy", "time")


def split(files, lib, g, size, out):
    g, size = int(g), int(size)
    group = files[g * size:(g + 1) * size]
    assert group, f"group {g} is empty"
    index = json.load(open(os.path.join(lib, "support", "per_channel_index.json")))
    trees, nh = {}, 0
    for det in c.SUBDETECTORS:
        first = np.array([p["first_channel"] for p in index[det]], dtype=np.uint64)
        last = np.array([p["last_channel"] for p in index[det]], dtype=np.uint64)
        h = c.read_tree(group, det, COLUMNS)
        k = np.searchsorted(first, h["channel"], "right") - 1
        assert np.all(k >= 0) and np.all(h["channel"] <= last[np.maximum(k, 0)]), f"group {g}: {det} hit outside every piece"
        o = np.argsort(k, kind="stable")
        bounds = np.searchsorted(k[o], np.arange(len(first) + 1))
        for j in range(len(first)):
            s = o[bounds[j]:bounds[j + 1]]
            if len(s):  # a piece without hits in the group has no tree (ROOT does not write an empty array)
                trees[f"{det}_{j:03d}"] = {col: h[col][s] for col in COLUMNS}
        nh += len(k)
    c.snapshot(out, trees)
    print(f"group {g}: {len(group)} blocks, {nh} hits into {len(trees)} pieces")


def join(temporaries, lib, det, j):
    j = int(j)
    info = json.load(open(os.path.join(lib, "support", "per_channel_index.json")))[det][j]
    parts = {k: [] for k in COLUMNS}
    for f in temporaries:
        if f"{det}_{j:03d}" not in c.tree_names(f):
            continue  # no hit of the piece in this group
        h = c.read_tree(f, f"{det}_{j:03d}", COLUMNS)
        for k in COLUMNS:
            parts[k].append(h[k])
        del h
    ch = np.concatenate(parts.pop("channel"))
    o = np.argsort(ch, kind="stable")
    ch = ch[o]
    u, start, n = np.unique(ch, return_index=True, return_counts=True)
    assert len(u) == info["n_channels"] and int(n.sum()) == info["n_hits"], f"{det} piece {j}: channels or hits differ from the plan"
    assert u[0] == info["first_channel"] and u[-1] == info["last_channel"], f"{det} piece {j}: channel range differs from the plan"
    hits = {}
    for k in ("event", "energy", "time"):  # one column at a time, so that memory holds one unsorted copy at most
        hits[k] = np.concatenate(parts.pop(k))[o]
    assert np.all((np.diff(hits["event"]) >= 0) | (np.diff(ch) > 0)), "events out of order inside a channel"
    del o, ch
    out = os.path.join(lib, "per_channel", info["file"])
    os.makedirs(os.path.dirname(out), exist_ok=True)
    c.snapshot(out, {"channels": {"channel": u, "start": start.astype(np.int64), "n": n.astype(np.int64)}, "hits": hits})
    print(f"{info['file']}: {len(u)} channels, {int(n.sum())} hits from {len(temporaries)} temporary files")


if __name__ == "__main__":
    files = [r[0] for r in c.read_lines(sys.argv[2])]
    if sys.argv[1] == "plan":
        plan(files, *sys.argv[3:])
    elif sys.argv[1] == "split":
        split(files, *sys.argv[3:])
    elif sys.argv[1] == "join":
        join(files, *sys.argv[3:])
    else:
        sys.exit(__doc__)
