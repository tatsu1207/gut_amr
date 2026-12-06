#!/usr/bin/env python3
"""Kruskal-Wallis + Dunn (Benjamini-Hochberg) group comparisons, as the Methods promise.

The Methods have always declared "Kruskal-Wallis followed by Dunn's post-hoc test with
Benjamini-Hochberg correction" for alpha diversity and the physiological measurements, but until
rev. 10.47 no such value appeared anywhere in the Results: the alpha-diversity and SCFA paragraphs
carried group means only. This script computes them.

Policy, stated once and applied everywhere here: within each timepoint (alpha diversity) or on the
single endpoint measurement (SCFA), Kruskal-Wallis across all eight groups, then Dunn's test over
ALL 28 group pairs with Benjamini-Hochberg correction across those 28. Quoting a subset of pairs
does not change the correction - the whole family is always corrected.

Dunn's test is implemented here (scikit-posthocs is not installed): ranks are taken over the pooled
sample of the timepoint, and

    z_ij = (Rbar_i - Rbar_j) / sqrt( (N(N+1)/12 - T/(12(N-1))) * (1/n_i + 1/n_j) )

with the tie correction T = sum(t^3 - t) over tied groups, two-sided p from the normal distribution.

Inputs:  dada2_output/diversity/alpha_diversity.csv   (ARG experiment, 8 groups, >= 5,000 reads)
         ../Raw_data_bio-prameter.xlsx  sheet SCFA
Outputs: dada2_output/diversity/kw_alpha.tsv        -> sheet SD2h
         dada2_output/diversity/dunn_alpha.tsv      -> sheet SD2i
         dada2_output/diversity/kw_dunn_scfa.tsv    -> sheet SD2j
"""
import os
import itertools
import numpy as np
import pandas as pd
from scipy.stats import kruskal, rankdata, norm

H = os.path.dirname(os.path.abspath(__file__))
DIV = os.path.join(H, "dada2_output", "diversity")
XLSX = os.path.join(H, "..", "Raw_data_bio-prameter.xlsx")

GROUPS = ["CTL", "HFD", "AMX_CTL", "AMX_HFD", "CIP_CTL", "CIP_HFD", "ERY_CTL", "ERY_HFD"]
# display labels for the timepoints (the data keep the collection names)
TPLAB = {"T0h": "T0", "T6h": "T6h", "T24h": "T1", "T72h": "T3",
         "S72h": "R3", "SD7": "R7", "SD10": "R10", "SD14": "R14"}
TPORDER = ["T0h", "T6h", "T24h", "T72h", "S72h", "SD7", "SD10", "SD14"]


def bh(p):
    """Benjamini-Hochberg adjusted p values, order preserved."""
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    adj = np.empty(n, float)
    prev = 1.0
    for rank, i in enumerate(o[::-1]):
        k = n - rank
        prev = min(prev, p[i] * n / k)
        adj[i] = prev
    return adj


def dunn(df, value, by):
    """All-pairs Dunn test with tie correction; returns a DataFrame with BH-adjusted p."""
    sub = df[[value, by]].dropna()
    groups = [g for g in GROUPS if g in set(sub[by])]
    x = sub[value].to_numpy(float)
    r = rankdata(x)
    N = len(x)
    # tie correction
    _, counts = np.unique(x, return_counts=True)
    T = float(np.sum(counts ** 3 - counts))
    sigma2 = N * (N + 1) / 12.0 - T / (12.0 * (N - 1))
    rank_mean, n_of = {}, {}
    for g in groups:
        m = (sub[by] == g).to_numpy()
        rank_mean[g], n_of[g] = r[m].mean(), int(m.sum())
    rows = []
    for a, b in itertools.combinations(groups, 2):
        se = np.sqrt(sigma2 * (1.0 / n_of[a] + 1.0 / n_of[b]))
        z = (rank_mean[a] - rank_mean[b]) / se
        rows.append(dict(group_1=a, group_2=b, n_1=n_of[a], n_2=n_of[b],
                         z=round(z, 3), p_raw=2 * norm.sf(abs(z))))
    out = pd.DataFrame(rows)
    out["p_BH"] = bh(out["p_raw"])
    return out


# ---------------------------------------------------------------- alpha diversity
a = pd.read_csv(os.path.join(DIV, "alpha_diversity.csv"))
a = a[a.group.isin(GROUPS)]

kw_rows, dunn_rows = [], []
for metric in ("shannon", "observed_ASVs"):
    for tp in TPORDER:
        s = a[a.timepoint == tp]
        present = [g for g in GROUPS if g in set(s.group)]
        if len(present) < 3:
            continue                      # T6h: untreated groups only
        samples = [s.loc[s.group == g, metric].to_numpy(float) for g in present]
        Hstat, p = kruskal(*samples)
        kw_rows.append(dict(metric=metric, timepoint=TPLAB[tp], n_groups=len(present),
                            n_samples=len(s), H=round(Hstat, 2), df=len(present) - 1, p=p))
        d = dunn(s, metric, "group")
        d.insert(0, "timepoint", TPLAB[tp])
        d.insert(0, "metric", metric)
        dunn_rows.append(d)

kw = pd.DataFrame(kw_rows)
dn = pd.concat(dunn_rows, ignore_index=True)
kw.to_csv(os.path.join(DIV, "kw_alpha.tsv"), sep="\t", index=False)
dn.to_csv(os.path.join(DIV, "dunn_alpha.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------- cecal SCFA
raw = pd.read_excel(XLSX, "SCFA")
blocks = [("group", "value(μM)", "Acetate"),
          ("group.1", "value(μM).1", "Propionate"),
          ("group.2", "value(μM).2", "Butyrate")]
scfa_kw, scfa_dunn = [], []
for gcol, vcol, name in blocks:
    d = raw[[gcol, vcol]].dropna().copy()
    d.columns = ["group", "value"]
    d["group"] = d["group"].str.replace(r"^\d+_", "", regex=True)
    d = d[d.group.isin(GROUPS)]
    present = [g for g in GROUPS if g in set(d.group)]
    Hstat, p = kruskal(*[d.loc[d.group == g, "value"].to_numpy(float) for g in present])
    scfa_kw.append(dict(metabolite=name, n_groups=len(present), n_samples=len(d),
                        H=round(Hstat, 2), df=len(present) - 1, p=p))
    t = dunn(d, "value", "group")
    t.insert(0, "metabolite", name)
    scfa_dunn.append(t)

sk = pd.DataFrame(scfa_kw)
sd = pd.concat(scfa_dunn, ignore_index=True)
with open(os.path.join(DIV, "kw_dunn_scfa.tsv"), "w") as fh:
    fh.write("# Kruskal-Wallis across the eight groups\n")
    sk.to_csv(fh, sep="\t", index=False)
    fh.write("# Dunn post-hoc, all 28 pairs, Benjamini-Hochberg corrected within each metabolite\n")
    sd.to_csv(fh, sep="\t", index=False)

# ---------------------------------------------------------------- console summary
pd.set_option("display.width", 200)
print("=== Kruskal-Wallis, alpha diversity ===")
print(kw.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
print("\n=== Kruskal-Wallis, cecal SCFA ===")
print(sk.to_string(index=False, float_format=lambda v: f"{v:.3g}"))


def show(frame, label, pairs, key, keyval):
    print(f"\n=== Dunn (BH) {label} ===")
    for a_, b_ in pairs:
        m = frame[(frame[key] == keyval)
                  & (((frame.group_1 == a_) & (frame.group_2 == b_))
                     | ((frame.group_1 == b_) & (frame.group_2 == a_)))]
        for _, r in m.iterrows():
            # print the orientation the row is stored in, so the sign of z is unambiguous
            print(f"  {r.group_1:8s} vs {r.group_2:8s}  z = {r.z:7.3f}"
                  f"  p_raw = {r.p_raw:.2g}  p_BH = {r.p_BH:.2g}")


T3_PAIRS = [("AMX_HFD", "HFD"), ("AMX_CTL", "CTL"), ("CIP_HFD", "HFD"), ("CIP_CTL", "CTL"),
            ("ERY_HFD", "HFD"), ("ERY_CTL", "CTL"), ("AMX_HFD", "AMX_CTL")]
R14_PAIRS = [("AMX_HFD", "HFD"), ("AMX_CTL", "CTL"), ("AMX_HFD", "AMX_CTL")]
for metric in ("shannon", "observed_ASVs"):
    sel = dn[dn.metric == metric]
    show(sel, f"{metric} at T3", T3_PAIRS, "timepoint", "T3")
    show(sel, f"{metric} at R14", R14_PAIRS, "timepoint", "R14")

SCFA_PAIRS = [("AMX_HFD", "CTL"), ("AMX_HFD", "HFD"), ("AMX_CTL", "CTL"), ("AMX_CTL", "HFD"),
              ("AMX_HFD", "AMX_CTL"), ("CIP_CTL", "CTL"), ("ERY_CTL", "CTL"), ("ERY_HFD", "HFD"),
              ("ERY_CTL", "AMX_HFD"), ("ERY_HFD", "AMX_HFD")]
for name in ("Butyrate", "Acetate", "Propionate"):
    show(sd, name, SCFA_PAIRS, "metabolite", name)

print("\nwrote kw_alpha.tsv, dunn_alpha.tsv, kw_dunn_scfa.tsv to", DIV)
