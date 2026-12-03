"""rev 10.41 - Methods trim, 4,531 -> 4,474 words.

Six cuts, all duplication or empty phrasing; no replication detail removed.
Each replacement asserts its target occurs exactly once before editing.
Run against ~/vault/kjm/miseq/manuscript.txt.
"""
P = "/home/unnot/vault/kjm/miseq/manuscript.txt"
t = open(P).read()

def rep(o, n, tag):
    global t
    assert t.count(o) == 1, f"{tag}: {t.count(o)} occurrences, expected 1"
    t = t.replace(o, n)
    print("  ok", tag)

# rationale for the acclimation period, not a method
rep("and had an adaptation period of 2 weeks to reduce stress effects of changes in the living environment.",
    "and had a 2-week acclimation period.",
    "animals: drop acclimation rationale")

# the preceding sentence already lists what the 16S-Pipeline platform does;
# Cutadapt (ref. 24) and the ASV definition are kept so the reference is not orphaned
rep("Primers were removed using Cutadapt [24], and reads were quality-filtered, denoised, and merged to generate amplicon sequence variants (ASVs).",
    "Primers were removed with Cutadapt [24] and reads were denoised and merged into amplicon sequence variants (ASVs).",
    "16S: drop verbs already listed for the pipeline")

rep("The 48 excluded samples are listed in Supplementary Data 1. The 32 pre-diet samples were processed in the same DADA2 run and are listed in Supplementary Data 1; because they were sequenced",
    "The 48 excluded samples are listed in Supplementary Data 1, as are the 32 pre-diet samples, which were processed in the same DADA2 run; because they were sequenced",
    "16S: merge the two Supplementary Data 1 citations")

# the equal-division rule is stated in full earlier in the SAME paragraph, with Fig. 4B cited there.
# the no-summing rule is kept - that is the one the simple_class double-counting history depends on.
rep("are therefore not summed to give totals; where class composition is shown as a share of the total (Fig. 4B), such genes are divided equally among their classes. All read-level results reported here therefore use",
    "are therefore not summed to give totals. All read-level results reported here use",
    "resistome: drop duplicated division rule")

rep("Welch's t-test with Benjamini-Hochberg correction was applied to the CLR-transformed values, and effect sizes were calculated to quantify the magnitude of differences.",
    "Welch's t-test with Benjamini-Hochberg correction was applied to the CLR-transformed values, and effect sizes were calculated.",
    "stats: drop empty effect-size clause")

# kept the second sentence: it also states sidedness, which npj requires
rep("Statistical significance was defined as p < 0.05 unless otherwise stated. All tests were two-sided with a significance level of 0.05.",
    "All tests were two-sided with a significance level of 0.05.",
    "stats: drop duplicated significance threshold")

open(P, "w").write(t)
print("written")
