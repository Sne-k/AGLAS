"""Paired summary of study_baselines_final: mean, range and wins over fields."""
import csv, pathlib, statistics as st
here = pathlib.Path(__file__).parent / "results"
for u in (50, 80):
    d, notes = {}, set()
    for r in csv.DictReader(open(here / f"baselines_final_{u}.csv")):
        notes.add(r["note"])
        v = float(r["rms_M"] or "nan"), float(r["peak_M"] or "nan"), float(r["sat"] or "nan")
        d.setdefault((r["controller"], r["condition"]), {})[r["seed"]] = v
    print(f"== {u} m/s   errors: {notes - {''} or 'none'}")
    for k, s in d.items():
        a = [v[0] for v in s.values()]
        print(f"{k[0]:10s}{k[1]:22s} RMS {st.mean(a):6.2f} [{min(a):.2f}, {max(a):.2f}]"
              f"  peak {st.mean(v[1] for v in s.values()):6.1f}  sat {st.mean(v[2] for v in s.values()):5.1f} %  n={len(a)}")
    for c in ("no delay", "10 ms", "20 ms", "10 ms, not told", "10 ms, 8 modes, noise"):
        A = d[("adaptive", "10 ms" if c == "10 ms, not told" else c)]
        S = d[("scheduled", c)]
        diff = [A[k][0] - S[k][0] for k in S]
        print(f"  adaptive - scheduled, {c:22s} {st.mean(diff):+6.2f} +/- {st.stdev(diff):.2f}"
              f"   adaptive lower in {sum(x < 0 for x in diff)}/{len(diff)}")
