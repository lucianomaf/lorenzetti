"""Check of the free-running library against the FRHITS it came from, read again here without the code of the other steps.

Per channel: number of hits and sum of the energy over the events that enter the library (inclusive blocks: without the events marked with
a jet or a photon), from the FRHITS, against the same in the pieces of per_channel/. The number of hits must be equal; the energy sums
must agree within the float32 rounding of each hit (relative 1e-6 of the sum of |energy|). Also checks the number of events of each
sample (support/samples.json), that the events of the pieces are inside the library, that start and n of each piece tile its hits and
that every piece of the index exists.
Two passes, so that no job reads more than a group of FRHITS (one ROOT chain per group: one RDataFrame per file keeps about 2 MB per
file in PyROOT, tens of GB over a library): partial sums the hits, the energy and |energy| per channel of one group of rows of the input
list into a .npz; final adds the partial files and compares them with the pieces. Without a mode, both in sequence in one process.
Usage: python3 check_library.py partial <input list of make_support.py events> <group> <rows per group> <partial .npz>
       python3 check_library.py final <list of the partial files> <library folder> [folder or URL of the pieces, default <library>/per_channel]
       python3 check_library.py <input list> <library folder> [folder or URL of the pieces]
"""
import json
import os
import sys
import tempfile
import time

import numpy as np
import ROOT

PREFIX = {"tile": "TileCalHit", "emb": "LArHitEMB", "emec": "LArHitEMEC", "hec": "LArHitHEC", "fcal": "LArHitFCAL"}
READ_WAITS = (30, 60, 120, 240)  # seconds between the tries of a read (EOS fails a read now and then)


def rows_of(listing):
    return [ln.split(",") for ln in open(listing).read().splitlines() if ln and not ln.startswith("#")]


def read_chain(files, cols):
    """columns of CollectionTree over the files as one chain, and the first entry of each file in it"""
    for wait in READ_WAITS + (None,):
        try:
            ch = ROOT.TChain("CollectionTree")
            for f in files:
                ch.Add(f)
            n = ch.GetEntries()  # opens every file once, which fills the offsets
            off = ch.GetTreeOffset()
            first = np.array([off[i] for i in range(len(files) + 1)], dtype=np.int64)
            assert first[-1] == n, f"chain of {len(files)} files: {n} entries, offsets end at {first[-1]}"
            return ROOT.RDataFrame(ch).AsNumpy(cols), first
        except Exception as e:
            if wait is None:
                raise
            print(f"read of {len(files)} files from {files[0]} failed ({type(e).__name__}: {e}); trying again in {wait} s",
                  file=sys.stderr, flush=True)
            time.sleep(wait)


def partial(listing, g, size, out):
    g, size = int(g), int(size)
    rows = rows_of(listing)[g * size:(g + 1) * size]
    assert rows, f"group {g} is empty"
    cols = ["EventNumber"] + [f"{p}_{x}" for p in PREFIX.values() for x in ("cellID", "energy")]
    a, first = read_chain([r[4] for r in rows], cols)
    ev = np.asarray(a["EventNumber"], dtype=np.int64)
    use, n_sample = [], {}
    for k, (sample, _prod, _block, _seed, _frhits, marking) in enumerate(rows):
        veto = set()
        if marking != "-":
            for ln in open(marking).read().split("\n"):
                if ln.strip():
                    e, bits = (int(x) for x in ln.split())
                    if bits & 3:
                        veto.add(e)
        idx = [i for i in range(first[k], first[k + 1]) if int(ev[i]) not in veto]
        use += idx
        n_sample[sample] = n_sample.get(sample, 0) + len(idx)
    res = {"samples": np.array(sorted(n_sample)), "n_events": np.array([n_sample[s] for s in sorted(n_sample)], dtype=np.int64)}
    for d, p in PREFIX.items():
        cid = np.concatenate([np.asarray(a[f"{p}_cellID"][i]) for i in use] or [np.zeros(0)]).astype(np.int64).view(np.uint64)
        ch = cid if d == "tile" else cid >> np.uint64(32)
        en = np.concatenate([np.asarray(a[f"{p}_energy"][i]) for i in use] or [np.zeros(0)]).astype(np.float64)
        u, inv = np.unique(ch, return_inverse=True)
        res[f"{d}_channel"] = u
        res[f"{d}_hits"] = np.bincount(inv, minlength=len(u)).astype(np.int64)
        res[f"{d}_sum"] = np.bincount(inv, en, minlength=len(u))
        res[f"{d}_abs"] = np.bincount(inv, np.abs(en), minlength=len(u))
    np.savez(out, **res)
    print(f"group {g}: {len(rows)} files, {len(use)} events, " + ", ".join(f"{d} {int(res[d + '_hits'].sum())} hits" for d in PREFIX))


def final(partials, lib, pieces=None):
    pieces = pieces or os.path.join(lib, "per_channel")
    ref = {d: [[], [], [], []] for d in PREFIX}
    n_sample = {}
    for f in partials:
        z = np.load(f)
        for s, n in zip(z["samples"].tolist(), z["n_events"].tolist()):
            n_sample[s] = n_sample.get(s, 0) + n
        for d in PREFIX:
            for k, x in enumerate(("channel", "hits", "sum", "abs")):
                ref[d][k].append(z[f"{d}_{x}"])
    samples = json.load(open(os.path.join(lib, "support", "samples.json")))
    total = sum(s["n_events"] for s in samples)
    bad = [f"sample {s['name']}: {s['n_events']} events in the library, {n_sample.get(s['name'])} in the FRHITS"
           for s in samples if s["n_events"] != n_sample.get(s["name"])]
    index = json.load(open(os.path.join(lib, "support", "per_channel_index.json")))
    for d in PREFIX:
        u, inv = np.unique(np.concatenate(ref[d][0]), return_inverse=True)
        h, e, ea = (np.bincount(inv, np.concatenate(ref[d][k]).astype(np.float64), minlength=len(u)) for k in (1, 2, 3))
        h = np.rint(h).astype(np.int64)
        gc, gn, gs = [], [], []
        for info in index[d]:
            f = f"{pieces}/{info['file']}"
            tf = ROOT.TFile.Open(f)
            if not tf or tf.IsZombie():
                bad.append(f"missing piece {info['file']}")
                continue
            tf.Close()
            chn = ROOT.RDataFrame("channels", f).AsNumpy(["channel", "start", "n"])
            hit = ROOT.RDataFrame("hits", f).AsNumpy(["event", "energy"])
            ev, en = hit["event"], hit["energy"].astype(np.float64)
            if len(ev) and (ev.min() < 0 or ev.max() >= total):
                bad.append(f"{info['file']}: event index outside 0..{total - 1}")
            st, n = chn["start"], chn["n"]
            if len(n) and (st[0] != 0 or np.any(st[1:] != st[:-1] + n[:-1]) or st[-1] + n[-1] != len(ev)):
                bad.append(f"{info['file']}: start and n do not tile the hits")
            gc.append(np.asarray(chn["channel"], dtype=np.uint64))
            gn.append(np.asarray(n, dtype=np.int64))
            gs.append(np.add.reduceat(en, st) if len(st) else np.zeros(0))
            del hit, ev, en
        gc = np.concatenate(gc) if gc else np.zeros(0, dtype=np.uint64)
        gn = np.concatenate(gn) if gn else np.zeros(0, dtype=np.int64)
        gs = np.concatenate(gs) if gs else np.zeros(0)
        only_ref, only_lib = len(np.setdiff1d(u, gc)), len(np.setdiff1d(gc, u))
        repeated = len(np.unique(gc)) != len(gc)
        if only_ref or only_lib or repeated:
            bad.append(f"{d}: {only_ref} channels only in the FRHITS, {only_lib} only in the library"
                       + (", channels repeated in the pieces" if repeated else ""))
        _, i_ref, i_lib = np.intersect1d(u, gc, return_indices=True)
        dev = np.abs(gs[i_lib] - e[i_ref]) / np.maximum(ea[i_ref], 1e-30)
        worst = float(dev.max()) if len(dev) else 0.0
        nbad = int(np.count_nonzero((gn[i_lib] != h[i_ref]) | (dev > 1e-6)))
        if nbad:
            bad.append(f"{d}: {nbad} channels with a different number of hits or energy")
        print(f"{d}: {len(gc)} channels, {int(gn.sum())} hits; largest relative energy difference {worst:.2e}")
    print(f"{total} events: " + ", ".join(f"{s['name']} {s['n_events']}" for s in samples))
    print("CHECK OK" if not bad else "CHECK FAILED:\n  " + "\n  ".join(bad))
    return 1 if bad else 0


if __name__ == "__main__":
    if sys.argv[1] == "partial":
        partial(*sys.argv[2:6])
    elif sys.argv[1] == "final":
        sys.exit(final(open(sys.argv[2]).read().split(), *sys.argv[3:5]))
    else:
        out = os.path.join(tempfile.mkdtemp(), "partial.npz")
        partial(sys.argv[1], 0, len(rows_of(sys.argv[1])), out)
        sys.exit(final([out], *sys.argv[2:4]))
