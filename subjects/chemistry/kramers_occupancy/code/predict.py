"""Score the scalar screen frozen before the cross-species runs.

Screen (fixed in the logbook before any transfer result was read):
    scalar F1 < 0.80 and scalar 1 - F2 > 0.005  ->  predict F1 falls and F2 rises with SOC.
F1 = largest paired natural weight, F2 = sum of the two largest (two-hole exact).
Cases with a near-degenerate ground state or broken Kramers pairing are excluded.
"""
import json
from pathlib import Path
root = Path(__file__).resolve().parents[1]

def load(name="transfer"):
    rows = [json.loads(l) for l in (root / f"data_{name}.jsonl").read_text().splitlines()]
    return sorted(rows, key=lambda d: (d["job"][0] + d["job"][1], d["job"][2]))

def fid(v):
    w = sorted(v["weights"], reverse=True)
    return w[0], w[0] + w[1]

def score(rows, f1cut=.8, rcut=.005, verbose=True):
    tab = dict(TP=0, FP=0, FN=0, TN=0, EXCL=0)
    out = []
    for d in rows:
        a, b = d["values"]
        if min(a["gap"], b["gap"]) < 1e-6 or min(a["tr"], b["tr"]) < .999:
            tab["EXCL"] += 1
            out.append((d["job"], "EXCL", a["gap"], b["gap"]))
            continue
        (f1a, f2a), (f1b, f2b) = fid(a), fid(b)
        pred = f1a < f1cut and 1 - f2a > rcut
        obs = f1b < f1a and f2b > f2a
        key = ("T" if pred == obs else "F") + ("P" if pred else "N")
        tab[key] += 1
        out.append((d["job"], key, f1a, f1b, f2a, f2b))
    if verbose:
        for o in out:
            print(o[0], o[1], *[round(x, 6) for x in o[2:]])
    return tab

if __name__ == "__main__":
    print(score(load()))
