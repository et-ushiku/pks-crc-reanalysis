# Two properties of the *pks* island reference that change how it should be measured

A short methods note on AM229678.1, the *Escherichia coli* IHE3034 colibactin
(*pks*) island sequence used as the mapping reference in metagenomic *pks* surveys.
Both properties below are in the reference itself, so they apply to any study that maps
to it, independently of cohort or pipeline. Neither is a new discovery: the first is a
published repeat whose consequence for read mapping has not been quantified, and the
second is a published observation about the reference's composition whose magnitude has
not been reported. What this note adds is the measurement, from 397 public stool
metagenomes.

**The two recommendations, before the evidence:**

1. **A coverage-breadth caller cannot reach breadth 1.0 on this reference.** A 1,287 bp
   sequence occurs twice, inside *clbK* and *clbJ*, at 99.845% identity. With 100 bp
   reads and a MAPQ filter, breadth stops near **0.95**; in 397 samples the highest
   value observed was **0.9607** and none exceeded 0.99. A breadth threshold set near
   1.0 rejects every true carrier. Read-count methods are affected very little.
2. **Do not use "reads mapped to the island" as a measure of island abundance.** Only
   **89.7%** of the 55,140 bp reference is *clb* gene; the other **5,709 bp** is
   intergenic and flanking backbone that ordinary island-free *E. coli* maps to. In 106
   samples with no island (breadth < 0.1) the median was **258** reads and the maximum
   **10,548**.

---

## 1. A 1,287 bp duplication inside *clbK* and *clbJ*

### 1.1 What it is

Two intervals of AM229678.1 carry the same sequence:

| Copy | Coordinates | Inside |
|---|---|---|
| A | 16,066–17,352 | *clbK* (14,619–21,084; 6,465 bp) |
| B | 21,719–23,005 | *clbJ* (21,094–27,595; 6,501 bp) |

**1,287 bp at 99.845% identity, the two copies 5,653 bp apart.** A read from the
interior of either copy aligns equally well to both, so an aligner reports MAPQ 0–1 and
a quality filter discards it.

### 1.2 What is already published, and one figure we could not reproduce

The repeat is **not ours**. Auvray *et al.* (2021) described twelve *E. coli* strains
carrying a 5,651 bp deletion that fuses *clbJ* and *clbK*, and attributed it to
"recombination between two copies of a 1480 bp homologous sequence located in *clbJ*
and *clbK*". Their deletion size and our spacing between equivalent positions agree to
2 bp, so this is unambiguously the same feature. Their only methodological caution
concerns assembly, not mapping.

We could not reproduce the **1,480 bp** extent against AM229678.1. Measured three ways:

| Method | Extent | Identity |
|---|---|---|
| Exact 30-mer matches | 16,066–17,352 (**1,287 bp**) | 99.845% |
| Windowed identity ≥ 98% | 16,063–17,354 (1,292 bp) | 99.613% |
| Windowed identity ≥ 70% | 16,039–17,375 (1,337 bp) | 97.532% |

Even relaxed to 70% windowed identity it does not reach 1,480 bp. An exhaustive 30-mer
scan of the whole reference finds 1,206 sequences occurring more than once, of which
**1,198 lie at a spacing of exactly 5,653 bp, and no other spacing between 5,000 and
6,500 bp exists** — so the repeat is not extended by an indel-shifted continuation. The
remaining duplicated *k*-mers are an 8 bp-period VNTR in the *clbB*–*clbR* intergenic
region, which Auvray *et al.* describe separately. We do not claim their figure is
wrong; they worked from their own hybrid assemblies and may have used a different
strain or a different definition of homology. **Anyone relying on 1,480 bp for
AM229678.1 should check it.**

The repeat also appears twice more, from inputs that share nothing with the scan above.
Independent megahit assemblies of two of our samples each collapsed it into a single
contig. In the second, `k119_2268`, contig bases 80–1366 — **1,287 bp** — align to the
reference at **16,066–17,352** and again at **21,719–23,005**, a spacing of **5,653 bp**:
the scan's figures reproduced without a single base of difference by a method that uses
no reference coordinates to find them.

### 1.2b Finding it in your own reference, whichever record you built it from

AM229678.1 is not the only reference in use. A pipeline may instead excise the island
from the IHE3034 **chromosome** assembly, **NC_017628.1**, which gives different
coordinates for the same sequence. The repeat is a property of the sequence, so it is
present either way, and it is worth locating in whatever record you actually map to.

A 30-mer scan finds it in about a second and needs no alignment tool: index every
30-mer of the reference, keep those occurring more than once, and histogram the spacings
between successive occurrences. The repeat appears as a single dominant spacing. On a
reference built as `NC_017628.1:2188827-2249594` with the island at 2,193,827-2,244,594
and 5 kb flanks, we get:

| | in that file (1-based) | in NC_017628.1 |
|---|---|---|
| copy A | 19,047-20,333 | 2,207,873-2,209,159 |
| copy B | 24,700-25,986 | 2,213,526-2,214,812 |

**1,287 bp, exactly 2 mismatched positions (99.845%), spacing 5,653 bp** - the same
figures as against AM229678.1, and both copies fall **inside** the island interval, not
in the flanks. The 30-mer statistics are identical too: 1,206 sequences occurring more
than once, 1,198 of them at spacing 5,653, the rest being the 8 bp-period VNTR in the
*clbB*-*clbR* intergenic region.

The "about two positions per copy differ" figure used in §1.3 is therefore exact: **two**.

**This measurement is not recomputable from the data shipped with this repository**,
because it needs an external sequence we do not redistribute. The arithmetic that links
the two coordinate frames is: the offset from AM229678.1 to NC_017628.1 is a constant
2,191,807, and the length 1,287 and spacing 5,653 are identical in both frames, which
`code/verify_numbers.py` does check.

**Note the consequence for a stricter filter.** The deficit below was measured at
MAPQ 20. A pipeline filtering at MAPQ 40 discards strictly more of the repeat, so its
ceiling is at or below the one reported here.

### 1.3 What it costs a breadth-based caller, measured

If both copies were lost entirely, breadth over the gene intervals would be
(49,431 − 2,574)/49,431 = **0.9479**. The measured loss is slightly smaller. In the 13
of 397 samples with island depth ≥ 10× (11.8× to 391.2×):

```
missing bases inside the duplication:  1,920 – 2,140   (mean 2,000)
samples with zero missing bases outside the duplication:  11 of 13
```

So **434–654 bp of the 2,574 does get covered (17–25%)**, and the loss is confined to
the two genes Auvray *et al.* named:

| Gene | Length | Mean breadth at ≥ 10× | Bases lost |
|---|---|---|---|
| ***clbK*** | 6,465 bp | **0.8065** | 1,251 (19.3% of the gene) |
| ***clbJ*** | 6,501 bp | **0.8450** | 1,007 (15.5% of the gene) |
| the other 16 *clb* genes | — | **0.9982** (mean) | 0.2% |

**The duplication cost is flat in depth and everything else is depth-limited.** That is
the practically useful statement: across samples spanning a 33-fold range of island
depth the loss inside the repeat varies by 11%, while below 2× island depth the median
loss outside the repeat runs to thousands of bases. A sample at breadth 0.95 has a
complete island and must not be read as 95% present.

The loss is **not symmetric**: *clbK*'s copy loses 97% of itself while *clbJ*'s loses
78%. Two mechanisms can rescue a read — overlapping an edge of a copy, so that the read
carries unique flanking sequence, or spanning one of the roughly two positions per copy
at which the copies differ. We have not determined which dominates, and the asymmetry is
not predicted by either on its own.

### 1.4 What it does not cost a read-count caller, measured

The duplication is often assumed to inflate per-gene read counts for *clbJ* and *clbK*
in pipelines without a mapping-quality filter. **It does not.** We mapped one carrier's
reads to the reference with bowtie2 in its default mode and counted:

| | |
|---|---|
| primary alignments | **16,442** |
| distinct read names | **16,442** |
| secondary / supplementary | **0 / 0** |

Equal to the last digit. One primary alignment per read means a repeat read is counted
**once**, placed arbitrarily at one of the two copies — so nothing is double-counted,
and the arbitrariness falls entirely on the *split* between the two genes, not on their
sum. The two copies received **384 and 405** reads unfiltered, within 5.5% of each
other, which is what arbitrary apportionment between near-identical sequences looks
like; MAPQ 20 then kept only **115 of those 789 (14.6%)**.

The filter is therefore the thing that creates a deficit, not the lack of one:

| gene | unfiltered | MAPQ ≥ 20 | lost |
|---|---|---|---|
| *clbK* | 1,904 | 1,560 | **18.1%** |
| *clbJ* | 2,042 | 1,665 | **18.5%** |
| the other 16 | — | — | 0.2–2.1%, median 1.2% |

One caveat on the word "preserved": unfiltered, *clbJ* + *clbK* carry 0.3043 reads/bp
against 0.3218 reads/bp for the three repeat-free genes over 4 kb (*clbN*, *clbH*,
*clbB*), so the sum is preserved **to about 5%, not exactly**. That residual is small
beside the ~19% a breadth method loses, which is the point: **the duplication is a
problem for coverage-based presence calling and barely touches read-count methods.** It
is a property of the reference that anyone calling presence from coverage has to know,
including us — we met it because of a design choice we made, not because other
pipelines are defective.

### 1.5 The cost is not a constant of the reference

The 19.3% and 15.5% figures are properties of the repeat **and of the read length**.
Every library in this study is short-read, 84–100 bp, against a 1,287 bp repeat; a read
long enough to span a copy and reach unique sequence on both sides resolves it outright.
We have no long-read data and therefore have not measured the dependence. What is
measured is that the loss is flat in *depth*, which is a different claim. Reported
breadth ceilings for this reference should state the read length they were obtained at.

---

## 2. A tenth of the reference is not island

### 2.1 What it is

AM229678.1 is **55,140 bp**. The 18 *clb* genes cover **49,431 distinct bases**, or
**89.7%**. The remaining **5,709 bp** is intergenic sequence and flanking backbone, and
is **not island-specific**: ordinary *E. coli* carries homologous sequence and maps to
it.

### 2.2 The background, measured

Among the **106** of our 397 samples that were island-negative (breadth over the gene
intervals < 0.1) and still had at least 50 reads mapped to the reference:

```
median breadth over the clb genes:        0.0018
median reads mapped to the reference:       258
maximum reads mapped to the reference:   10,548
```

The read count is not merely non-zero in island-free samples — **it reaches four
figures**. Any quantity of the form "reads mapped to the island" therefore contains a
term proportional to that sample's *E. coli* content, whether or not the island is
present. A correlation between such a quantity and *E. coli* abundance is in part a
correlation of *E. coli* with itself.

This matters for the detection rule as well as the abundance measure. A rule that calls
a sample positive on a small number of mapped reads will call island-free samples
positive at a rate set by their *E. coli* content, and *E. coli* content is not
distributed identically across study groups.

### 2.3 Already published, and that is the problem

The premise is in the literature. Blanco-Míguez *et al.* (2023), working on this same
cluster, state that "there are genes not belonging to the island distributed in the
inner part of the cluster", and handle it by requiring 20 of 23 genes to be detected
individually rather than by counting reads over the cluster. Breadth-based presence
calling over read counts is likewise standard in metagenomics methods work. **The gap
is not knowledge; it is that *pks* surveys still report island abundance as reads or
RPKM over the whole cluster.** What this note adds is how large the inherited background
is for this reference.

### 2.4 A trap inside the gene total

We fell into this one, so it is worth stating. Summing the 18 gene interval lengths
gives **49,455 bp**, and four adjacent pairs overlap — *clbQ*/*clbP* by 8 bp,
*clbN*/*clbM* by 4, *clbL*/*clbK* by 8, *clbG*/*clbF* by 4. The genes therefore cover
**49,431** distinct bases, 24 fewer, and the non-gene remainder is **5,709** rather than
the 5,685 that the interval sum implies.

**Summing BED interval lengths gives the total length of the features, not the number of
bases they cover**, and the two differ by exactly the overlap — which adjacent genes in
a compact operon routinely have. A pipeline whose breadth numerator comes from a
per-base walk, where each base is counted once, and whose denominator comes from the
interval sum, is using two different definitions of the same target. Ours did; the
effect on our breadths is at most 0.000952 and changes no call, but it is worth checking
with `bedtools merge` before using a sum as a denominator.

---

## 3. Recommendations

1. **Report breadth over the gene intervals, not reads over the reference.** If a read
   count is reported, restrict it to the gene intervals and say so.
2. **Never set a breadth threshold near 1.0.** On this reference, with short reads, the
   attainable maximum is about 0.96. State the read length alongside any breadth
   ceiling.
3. **Expect *clbK* and *clbJ* to be incomplete in every carrier** and do not treat their
   per-gene breadth deficit as evidence of a partial island. If per-gene calls are
   required, consider excluding these two, as at least one existing typing scheme does.
4. **Do not treat a low read count as presence.** Calibrate any read-count rule against
   samples that are negative by breadth: for this reference the island-free background
   is hundreds of reads and can exceed ten thousand.
5. **If you use a mapping-quality filter, say so**, because it changes which of the two
   problems above you have: without it the *clbJ*/*clbK* sum is about right and the
   split is arbitrary; with it the sum is short by about 18% in those two genes.
6. **Merge your gene intervals before dividing by their length.**
7. **Rarefy to a common depth before calling.** This is not specific to the reference,
   but the duplication is the only part of the loss that is depth-independent;
   everything else is depth-limited, so unrarefied comparisons let sequencing effort
   imitate carriage.

## 4. Limits

- Every measurement here is at **84–100 bp read length**, with bowtie2 in end-to-end
  mode and MAPQ 20. The breadth figures are not read-length-independent (§1.5).
- The read-count measurements in §1.4 are from **one** carrier sample, the only one in
  this study whose reads remained available for remapping. The alignment-count identity
  (16,442 = 16,442) is a property of the aligner's default mode and not sample-specific;
  the per-gene percentages are one sample.
- **BWA-MEM itself was not run.** Several published *pks* pipelines use it. One primary
  alignment per read is its documented default and the argument in §1.4 depends only on
  that, but we measured bowtie2.
- The per-gene and breadth figures come from 13 depth-saturated samples. 366 of our 397
  samples sit below 2× island depth, which is the ordinary situation for this target in
  stool metagenomes and the reason §3.7 matters.
- We did not determine which rescue mechanism explains the asymmetric loss between
  *clbK* and *clbJ* (§1.3).
- This note concerns measurement of the reference. It makes no claim about whether *pks*
  carriage is associated with disease. **Nothing here is a diagnostic test.**

## 5. Data and code

All figures in this note are recomputed from the shipped tables by
`code/verify_numbers.py`, which exits non-zero if any number in the prose disagrees with
the data. No sequencing reads are redistributed; all inputs are public accessions.

- **This note, citable on its own**: https://doi.org/10.5281/zenodo.24760795
  (all versions; this version is 10.5281/zenodo.24760796)
- Repository: https://github.com/et-ushiku/pks-crc-reanalysis (v1.0.0)
- The reanalysis this note is part of:
  https://doi.org/10.5281/zenodo.24759878 (all versions; v1.0.0 is
  10.5281/zenodo.24759879)
- Reference composition and the repeat: `code/verify_repeat.py`, `data/clb_genes.bed`
- Breadth and per-gene coverage: `data/depth_hist.tsv`, `data/missing_split.tsv`
- Island-free background: `data/per_sample.tsv`
- MAPQ comparison: `pipeline/mapq_split.sh`, `data/mapq_split.tsv`
- The repeat in assemblies: `data/kleborate/island_tiling.tsv`,
  `data/assembly_282_island.tsv`
- Longer discussion, and a record of claims this project withdrew: `PITFALLS.md`,
  `CORRECTIONS.md`, `CLAIMS.md`

## 6. References

- Auvray F, Perrat A, Arimizu Y, *et al.* Insights into the acquisition of the *pks*
  island and production of colibactin in the *Escherichia coli* population.
  *Microbial Genomics* 2021;7(5):000579. doi:10.1099/mgen.0.000579
- Blanco-Míguez A, *et al.* Targeted depletion of *pks*+ bacteria from a fecal
  microbiota using specific antibodies. *mSystems* 2023;8(3):e00079-23.
  doi:10.1128/msystems.00079-23
- Nooij S, Ducarmon QR, Laros JFJ, *et al.* Fecal Microbiota Transplantation Influences
  Procarcinogenic *Escherichia coli* in Recipient Recurrent *Clostridioides difficile*
  Patients. *Gastroenterology* 2021;161(4):1218–1228.e5.
  doi:10.1053/j.gastro.2021.06.009
