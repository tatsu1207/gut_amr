import sys
P = "/home/unnot/vault/kjm/miseq/manuscript.txt"
t = open(P).read()

def rep(old, new, tag):
    global t
    n = t.count(old)
    assert n == 1, f"{tag}: found {n} occurrences, expected 1"
    t = t.replace(old, new)
    print(f"  ok  {tag}")

# ---------------------------------------------------------------- line 60
# cut: sentence announcing a test whose results are reported in the next subsection
rep("amoxicillin-treated animals. Because the diet comparisons below are pairwise, dispersion was also tested directly for each ND versus HFD contrast (Supplementary Data 2). The group effect was strongest",
    "amoxicillin-treated animals. The group effect was strongest",
    "60a drop dangling dispersion-test sentence")
# split 361-word paragraph
rep("(R2 = 0.067-0.118). Because PERMANOVA can be driven by unequal dispersion",
    "(R2 = 0.067-0.118).\n\nBecause PERMANOVA can be driven by unequal dispersion",
    "60b paragraph split")

# ---------------------------------------------------------------- line 86
rep(", and its assembly placed 73 of 86 ARG-carrying ORFs in Escherichia, Morganella, and Proteus genomes. The Enterobacterales had receded by R3.",
    ". The Enterobacterales had receded by R3.",
    "86a drop ORF-placement clause")
rep("(Lactococcus 43%, Morganella 39%). AMX_HFD showed little change at T3",
    "(Lactococcus 43%, Morganella 39%).\n\nAMX_HFD showed little change at T3",
    "86b paragraph split")

# ---------------------------------------------------------------- line 94
# cut the third analysis in a paragraph announced as two; its own text calls one ratio meaningless
rep(" Expressing each antibiotic group at R14 as its excess over the untreated group of the same diet reduced the diet ratio for ciprofloxacin to 0.45 and left it at 1.52 for amoxicillin; for erythromycin both diets were within 0.011 copies/16S of their untreated controls, too close to zero for the ratio to be meaningful. Taken together,",
    " Taken together,",
    "94a drop excess-over-untreated ratios")

# ---------------------------------------------------------------- line 96
rep("and lincosamide led in seven, all of them HFD-fed groups, reflecting the Lactococcus lmrD signal described below.",
    "and lincosamide led in seven, all of them HFD-fed groups, reflecting the Lactococcus lmrD signal described below; the remaining three were led by minority classes.",
    "96a close the 14+7 of 24 arithmetic")
rep(" Of the remaining three, AMX_CTL at T3 was led by fluoroquinolone resistance genes because of the single Enterobacterales-dominated animal described above (without it, by lincosamide), AMX_HFD at R14 by the multidrug efflux genes of Escherichia, and the untreated ND group at T0, where total abundance was lowest, by genes of minor classes. In the amoxicillin groups,",
    "\n\nIn the amoxicillin groups,",
    "96b drop per-combination enumeration, split paragraph")

# ---------------------------------------------------------------- line 110
rep("followed by Coprobacillus (12.8) and Suilimivivens (9.9), compared with 6.5 for Acetatifactor",
    "against 6.5 for Acetatifactor",
    "110a per-MAG values already in Fig. 5B")
rep("the 93 Acetatifactor bins represent 12 species-level clusters, and counting one representative genome per cluster gives 78 ARGs for the genus. The ranking is nevertheless robust to dereplication, with Acetatifactor (78 ARGs in 12 representatives) and Roseburia_B (58 ARGs, 10 representatives) remaining the most",
    "the 93 Acetatifactor bins represent only 12 species-level clusters. The ranking is nevertheless robust to dereplication, with Acetatifactor (78 ARGs in 12 representatives) and Roseburia_B (58 ARGs, 10 representatives) still the most",
    "110b drop duplicated 78-ARG figure")
rep("not an artefact of redundancy. By RGI, Lactococcus ranked 39th",
    "not an artefact of redundancy.\n\nBy RGI, Lactococcus ranked 39th",
    "110c paragraph split (Lactococcus MAGs)")
rep("the rpoC hits most likely reflect the native Lactococcus sequence, and there is no evidence that they confer rifamycin resistance.",
    "the rpoC hits most likely reflect the native Lactococcus sequence rather than rifamycin resistance.",
    "110d compress rpoC caveat")
rep("is the 664-residue Lactococcus lactis protein, and its Strict cutoff is a BLASTP bitscore of 1,320. BLASTP scores the reference against itself at 1,363, but DIAMOND, the aligner used by RGI here, scores the same identical, full-length match at 1,249, below the cutoff, so under this configuration RGI cannot report lmrD as Strict however closely a sequence matches the reference.",
    "is the 664-residue Lactococcus lactis protein, with a Strict cutoff of 1,320 bits. BLASTP scores that reference against itself at 1,363, but DIAMOND, the aligner RGI used here, scores the same identical, full-length match at only 1,249, so in this configuration RGI cannot call lmrD Strict however closely a sequence matches the reference.",
    "110e compress bitscore mechanics")
rep("efflux gene by Lactococcus itself. The same annotation limitation is not specific to lmrD.",
    "efflux gene by Lactococcus itself.\n\nThe same annotation limitation is not specific to lmrD.",
    "110f paragraph split (general blind spot)")
rep("almost all of it from the single Enterobacterales-dominated sample described above). We therefore reconciled",
    "almost all of it from the single Enterobacterales-dominated sample described above).\n\nWe therefore reconciled",
    "110g paragraph split (top-20 reconciliation)")

open(P, "w").write(t)
print("written")
