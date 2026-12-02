# pks island (colibactin) carriage and colorectal cancer: a reanalysis of 397 public stool metagenomes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24759878.svg)](https://doi.org/10.5281/zenodo.24759878)

**Carriage of the *pks* island is not significantly associated with colorectal cancer
across four public cohorts.** The direction is consistent (more carriers in CRC in
three of four cohorts) but the confidence interval includes 1.

| | |
|---|---|
| Samples | **397** stool metagenomes, 4 cohorts, 4 countries |
| Judgeable under pre-specified criteria | **167** |
| Pre-specified primary result | **Mantel-Haenszel OR 1.91, 95% CI 0.76-4.75, P = 0.166** |
| Heterogeneity | I2 = 17% |
| **Smallest difference this sample size could have found** | **OR ~3.3** for 80% power; at OR 2.0 the power is **31%** (`code/power.py`) |

This agrees in both direction and significance with the largest published analysis,
Piccinno et al. 2025 (*Nat Med*, 18 cohorts, 3,741 samples), which reports:

> Although not significant, the carriage of colibactin-producing genes by
> *E. coli* and *Klebsiella* spp. was increased in CRC

A result that does not reach significance at 3,741 samples will not reach it at 397.
**This is not evidence that there is no effect; it is evidence that any effect is small.**

The agreement is one of conclusions, not of methods. Their calls come from Anpan's
gene model, whose sample filter is a per-species k-means boundary fitted to the data
rather than a fixed threshold, so the two analyses cannot be compared on sensitivity
and we do not try. [METHODS.md](METHODS.md) sets out what their criterion actually is
and the three things about it we could not resolve from their text.

**This is not a diagnostic test and must not be used for clinical decisions.**

---

## Status: finished, 2026-12-02

**Archived with a DOI.** Cite
**[10.5281/zenodo.24759878](https://doi.org/10.5281/zenodo.24759878)**, which resolves
to the latest version; this version, v1.0.0, is 10.5281/zenodo.24759879. Zenodo holds
its own copy of the files, so the archive does not depend on this repository or this
account continuing to exist. The deposit is typed **Dataset**; `CITATION.cff` records
why, and it is not the type the metadata asked for at the time.

**The analysis is closed and so is the audit.** Nothing here is work in progress, and
nothing is abandoned either - the two are easy to confuse in a public repository, so
this says which.

The analysis is closed because 397 samples cannot answer the question: the design
needs a true odds ratio near **3.3** for 80% power, and a larger published analysis
(Piccinno et al. 2025, 3,741 samples) already reports the same direction and the same
non-significance. No rearrangement of these data will move OR 1.91.

The audit is closed because it converged. Five passes over this project's own prose
found, in order: an abundance column wrong by **14.93x**, a retracted **denominator**,
an **attribution** that had to be downgraded, and finally **adjectives and one stale
cross-reference**. [CORRECTIONS.md](CORRECTIONS.md) item 19 is the last pass and
explains why it is the last. 275 numbers in these documents are recomputed from
`data/` on every run, and the script now also checks that figure itself, because it
had gone stale three times.

**What would change any of this, and none of it is available here:** more samples;
long reads over the *clbJ*/*clbK* repeat, which would turn its coverage cost from a
constant into a read-length function (CLAIMS.md row 3); and a browser session able to
reach Nooij et al.'s Supplementary Figure 1, the one claim in this repository that
cannot be rechecked from anything shipped with it (PITFALLS.md item 11 records the
five routes that refused).

**If you read one file, read [NOTE.md](NOTE.md)** - a short methods note on the two
properties of the reference that matter to anyone else, with the recommendations first.
[PITFALLS.md](PITFALLS.md) is the longer version and has two further items. The null
result is not the contribution; the failure modes are, and CORRECTIONS.md item 19 is
the record of what happened when we audited that file last instead of first.

---

## What this adds

The negative result is a second, independent confirmation of something already
published, so its novelty is modest. Three other things came out of the work, in
descending order of how well they survived checking against the literature.

### 1. Who carries the island, measured instead of assumed

This is the part we would point a reader at first.

Carriers were examined in **23 positive samples** across two cohorts, by two methods
of unequal strength. All 14 CN-CRC positives were mapped to **six complete
Enterobacteriaceae genomes in a single competitive index** at MAPQ 20 - *E. coli*
IHE3034, *K. pneumoniae* HS11286, *C. freundii* CFNIH1, *C. koseri* BAA-895,
*E. cloacae* ATCC13047 and *K. aerogenes* KCTC2190 - so that reads from the genomes
compete and ambiguous ones are dropped; the readout is island depth divided by each
species' genome depth, from the same read set. The 9 DE-CRC positives were assessed
only by marker-gene density ratio, which can exclude a species but cannot establish
one. Full tables in [RESULTS.md](RESULTS.md).

| Finding | |
|---|---|
| **Cannot be assigned to any species** | **4 of the 14** measured against six genomes. *E. coli* and *K. pneumoniae* are both abundant and both ratios fit. In one control, *E. coli* sits at ratio 0.76 and Kp at 0.97, both with genome breadth above 0.7. The weaker marker-ratio method used on the other 9 cannot return this verdict at all, so it has no counterpart there. |
| Better explained by *K. pneumoniae* than *E. coli* | **3 of 23** (13%) - and **two of the three are controls**, which is the opposite of what a disease association predicts |
| Confirmed by assembly | 1, with the island and the *Klebsiella* chromosome on a single contig |
| **Abundance is not carriage** | Two samples carry *K. pneumoniae* at 16.7x and **109x** genome depth (breadth > 0.88) where the island nonetheless tracks *E. coli* |

**Species attribution of this island from stool reads failed outright in 4 of the 14
samples where we could attempt it properly (29%), and it failed precisely where two
Enterobacteriaceae are co-abundant.** We have not found a paper that reports what
fraction of its positives it could not assign.

What the literature does instead is default to *E. coli*:

- Nooij et al. 2021 found *pks* reads in donor samples with no detectable *E. coli*,
  **detected *Klebsiella*, *Enterobacter* or *Citrobacter* in 6 of 11 such samples**,
  and concluded *E. coli* was "in fact the host" on the grounds that pathogenic
  isolates are screened out of healthy donors. *K. pneumoniae* is a common commensal;
  pathogen screening does not exclude it.
- Their own Supplementary Figure 1 shows the 19 *clb* genes correlating with three
  *E. coli* single-copy markers at a **median of +0.02 over 57 pairs**, 24 of them
  negative, while the markers correlate with each other at 0.87 to 0.99. *pks*
  abundance does not track *E. coli* abundance in their data. (A single *pks*+ strain
  among several co-resident *E. coli* would also produce this, so it is not proof of
  another carrier - it is an absence of support for *E. coli*.)
- Terlouw et al. 2024 report that *K. pneumoniae*, *E. aerogenes* and *C. koseri* were
  "not detected in any of the stool samples (data not shown)" across 25 deep
  metagenomes. A pipeline that detects no *Klebsiella* attributes every island to
  *E. coli* by construction.

Quotations and sources for all three are in [PITFALLS.md](PITFALLS.md).

### 2. The whole analysis reproduces from 753 KB, and the shortcut is checked

The four cohorts are roughly 2.5 TB of FASTQ and none of it is needed, because every
call is a function of the per-gene depth histograms. The substitution is exact by
linearity of expectation, and it is also checked against FASTQ that really was
subsampled and remapped. Details and commands in
[the next section](#reproducing-the-result-without-the-raw-data).

### 3. Four measurements on this reference, mostly with published antecedents

[PITFALLS.md](PITFALLS.md) describes four ways *pks* detection from stool metagenomes
goes wrong. **An earlier version of this README claimed none of the four was
documented anywhere. That was wrong**, and the file now names and quotes the
antecedents; see [CORRECTIONS.md](CORRECTIONS.md) items 9, 10 and 11. Items 3 and 4
are in substance anticipated by Nooij et al. 2021, which already subsamples to a
common depth and already excludes marker genes after finding homology-driven uneven
coverage in them. **Item 1 turned out to be a pitfall for breadth-based calling,
which is our own method, and barely affects read-count methods** - we had that
backwards twice. What is left is a set of measurements:

1. **A ~1,290 bp duplication caps breadth at ~0.95.** In AM229678.1 the same 1,287 bp
   appears at 16,066-17,352 (in *clbK*) and 21,719-23,005 (in *clbJ*), 99.845%
   identical; those reads are discarded at MAPQ 20. At >= 10x island depth the loss is
   confined to those two genes - breadth 0.8065 for *clbK*, 0.8450 for *clbJ*, against
   0.9982 for the other 16. The repeat was published by Auvray et al. 2021 as
   "1480 bp", which we cannot reproduce at any identity threshold.
2. **The 55,140 bp reference contains 5,709 bp that is not *clb* gene sequence**, so
   island-negative samples still accumulate reads on it. Across the **106** samples
   with breadth below 0.1 and at least 50 reads mapped, the median is **258 reads**
   (maximum 10,548) at a median breadth of 0.0018.
3. **A marker-gene density ratio carries a ~1.9x systematic offset**, decomposed as
   1.115 (= 55140/49455) x 1.14 (marker fragment edge loss) x ~1.50 (residual). Usable
   for exclusion, not attribution. This is the only one of the four for which we found
   no published antecedent.
4. **Breadth is depth-limited below ~10x island coverage**; 29 of the 42 positive
   samples sat below it. In one cohort the between-group depth difference is P = 1.5e-14, so
   calling on raw data would find more carriers in the cancer group for a purely
   technical reason.

## Reproducing the result without the raw data

The four cohorts total roughly 2.5 TB of FASTQ. You do not need it.

Every call in this analysis is a function of the per-position depth over the 18 *clb*
genes, and the expected breadth after rarefying to a fraction `f` is

```
E[breadth] = mean_i [ 1 - (1-f)^d_i ]
```

which depends only on the *multiset* of depths, not their order. So this repository
ships the depth histograms (753 KB) instead of the reads:

```
python3 code/analyse.py          # pure stdlib, no scipy, under a second
python3 code/verify_rarefy.py    # checks the analytic rarefaction against
                                 # actually rarefied reads (5 runs, 2 samples)
python3 code/verify_extra.py     # recomputes the figures that used to be
                                 # uncheckable: the depth split, the ratio offset,
                                 # the regression, the carrier table, the junction,
                                 # the strain typing, the island contigs
python3 code/verify_claims_ledger.py  # checks CLAIMS.md's structure
python3 code/verify_repeat.py    # recomputes the duplication from AM229678.1
                                 # (the only script that needs network)
```

This recomputes breadth from `data/depth_hist.tsv`, checks it against the stored
per-sample values, rarefies every sample to 20M reads, applies the pre-specified
abundance gate, and prints the per-cohort tables and the meta-analysis. It reproduces
the headline numbers above exactly.

The formula is exact by linearity of expectation, but a derivation is not a check. For
two samples we also rarefied the FASTQ for real with `seqtk sample`, remapped, and
recomputed breadth; `verify_rarefy.py` puts the two side by side. The largest gap over
five runs is **0.0211**, which is smaller than the **0.0182** spread between three
different seeds at the same depth, and **all five calls agree**. See
[METHODS.md](METHODS.md) for the table and for what this check does not settle.

## Contents

| Path | What it is |
|---|---|
| [RESULTS.md](RESULTS.md) | **The carrier analysis** (all 14 positives against six genomes), plus every result table per cohort and pooled |
| [METHODS.md](METHODS.md) | Pipeline, reference, pre-specified thresholds, rarefaction derivation |
| [PITFALLS.md](PITFALLS.md) | The four measurements above, what was already published about each, and a worked example in a published study |
| [CORRECTIONS.md](CORRECTIONS.md) | Every claim we made and later had to withdraw, and why |
| [NOTE.md](NOTE.md) &nbsp;[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24760795.svg)](https://doi.org/10.5281/zenodo.24760795) | **A short methods note on the two properties of the reference that have reuse value**, written for people detecting *pks* from stool metagenomes rather than for readers of this project. Items 1 and 2 of PITFALLS.md only, with the recommendations first. `python3 code/make_note_html.py` renders it as a single printable file |
| [CLAIMS.md](CLAIMS.md) | **What each claim rests on, and what that evidence rules out.** One row per load-bearing claim, graded A-D. The middle column is "what alternative does this exclude", because four of the corrections were a correct number that excluded nothing |
| `CITATION.cff`, `.zenodo.json` | Citation metadata. GitHub renders the first as a "Cite this repository" button; the second is read by Zenodo if a release is archived there for a DOI |
| `data/depth_hist.tsv` | Per-sample, per-gene depth histograms - **the reproducible dataset** |
| `data/per_sample.tsv` | 397 rows: total reads, **reads mapped to the island reference**, breadth, genes called, call, *E. coli* %, *K. pneumoniae* % (**NA where that species was never measured** - see CORRECTIONS.md item 7) |
| `data/missing_split.tsv` | Uncovered bases split inside/outside the duplication |
| `data/clb_genes.bed` | The 18 gene intervals on AM229678.1 |
| `code/analyse.py` | Reproduces the primary result from `data/` alone |
| `code/verify_numbers.py` | Recomputes 289 of the numbers written in these documents from `data/` and exits non-zero if any disagrees |
| `code/verify_claims_ledger.py` | Checks the mechanical parts of CLAIMS.md: that every row's "what it excludes" column is filled, every grade is A-D, and every cited file and CORRECTIONS item exists. It cannot check whether a row is honest |
| `code/verify_marker_scaling.py` | Measures the one assumption behind the abundance columns against an independent index that does not use marker length |
| `data/kleborate/island_tiling.tsv` | The island contigs laid out on the island reference, with the overlap at each junction |
| `data/kleborate/island_locus.tsv` | The insertion containing the island, tiled on a reference ruler, with each contig's *Klebsiella* chromosome alignments |
| `data/kleborate/contig_read_depth.tsv` | Per-contig read depth from mapping the reads back to the whole assembly, beside megahit's `multi` |
| `data/kleborate/contig_links.tsv` | Read pairs whose two mates land on different contigs, counted against assigned partners only |
| `data/island_ratio_scale.tsv` | The island/species depth ratio for all 14 carriers, with which species are excluded, and which samples calibrate the ratio's scale |
| `data/power_curve.tsv` | Power against true odds ratio for this design, from 20,000 simulations per point with a fixed seed |
| `data/assembly_282_island.tsv` | The 8 contigs of `cancer_ERR1018282` that hit the island reference, with each hit split into *clb* gene bases and non-island flanking bases - the split that stops two *Klebsiella* chromosome contigs being read as carriers |
| `data/mapq_split.tsv` | Reads per *clb* gene with and without the MAPQ 20 filter, the primary-vs-distinct-name counts that show no read is counted twice, and how the repeat's two copies fill |
| `code/verify_rarefy.py` | Compares the analytic rarefaction against actually rarefied reads; largest gap 0.0211, all 5 calls agree |
| `code/verify_extra.py` | Recomputes the DE-CRC depth difference, the density-ratio offset, the depth-adjusted regression, the carrier table, the assembly junction, the strain typing, and whether the island contigs belong to that genome |
| `code/verify_repeat.py` | Fetches AM229678.1 from ENA and recomputes the duplication - the only script here that needs network access |
| `data/carrier_six_genomes.tsv` | The six-genome measurement behind the carrier table: covered bases and summed depth per species per sample |
| `data/marker_counts.tsv` | Raw marker read counts per sample per SGB, with each marker set's length and fragment count - what the abundance columns are computed from, and what the length-scaling check needs |
| `data/assembly_alignment.tsv`, `data/assembly_junction_depth.tsv` | The contig that carries both the *Klebsiella* chromosome and the island, and the read depth across their junction |
| `data/kleborate/` | The Kleborate typing of the one assembly-confirmed *K. pneumoniae* carrier, both runs, which contig went in which bin and why, and each island contig's non-island portion and coverage depth |
| `data/clb_in_six_genomes.tsv` | Which of the six reference genomes carry a *clb* island of their own, by exact 40-mer sharing - needed to read the contig assignment |
| `data/rarefy_check_hist.tsv` | Depth histograms from 5 runs where the FASTQ really was subsampled and remapped |
| `code/make_*.py` | How everything in `data/` was generated from the working tree; seven generators, listed in [code/README.md](code/README.md) |
| `pipeline/` | The mapping and download scripts, for anyone starting from FASTQ |

## Data sources

All sequence data is public, from the European Nucleotide Archive. Nothing in this
repository redistributes reads.

| Cohort | Study | ENA |
|---|---|---|
| FR-CRC (40) | Zeller et al. 2014, *Mol Syst Biol*, French cohort | PRJEB6070 |
| AT-CRC (109) | Feng et al. 2015, *Nat Commun* | PRJEB7774 |
| CN-CRC (128) | Yu et al. 2017, *Gut* | PRJEB10878 |
| DE-CRC (120) | Wirbel et al. 2019, *Nat Med* (82) + Zeller et al. 2014 German cohort (38) | PRJEB27928, PRJEB6070 |

Reference: *E. coli* IHE3034 *pks* island, GenBank **AM229678.1** (55,140 bp).

## Limitations

- **No covariates.** We did not adjust for age, sex or study, which Piccinno 2025
  does. Our cohorts are compared as strata, not as a covariate-adjusted model.
- **Direction is unstable.** With 6-8 positives per cohort the pooled direction
  changes when the analysis is varied. In CN-CRC the odds ratio moves from 0.85
  (unrarefied) to 2.13 (rarefied). Neither is significant; the honest statement is
  "no significant difference", not "fewer in cancer" or "more in cancer".
- **The carrier analysis rests on 14 samples and one assembly.** Of the three
  *K. pneumoniae* attributions, only one is confirmed by linkage on a single contig;
  the other two rest on coverage ratios, which are consistent with carriage but do not
  prove it, and their FASTQ was deleted after measurement so the check cannot be run
  now. The "4 of 14 unassignable" figure is a property of these cohorts at these
  depths, not a constant. We also read one sample as *Klebsiella* on abundance alone
  before measuring it, and were wrong (CORRECTIONS.md item 8).
- **We detect sequence, not function.** Auvray et al. 2021 found that **16 of 109**
  *pks*-positive *E. coli* strains (15%) had lost genotoxicity through mutations in
  *clbB* or *clbD* or a *clbJK* fusion, while mostly still producing small amounts of
  island-derived metabolites. A metagenomic positive call means the genes are present,
  not that colibactin is made. Nothing in this analysis can distinguish a functional
  island from a broken one, and a 15% inactive fraction would dilute any real
  association toward the null.
- **No wet-lab work.** No isolates, no PCR, no colibactin measurement.
- One operator, one analysis, no independent replication of the code.

## Related work by the same author

[et-ushiku/crc-microbiome-reproduction](https://github.com/et-ushiku/crc-microbiome-reproduction)
reanalyses the same kind of public stool metagenomes for a different question:
whether the **community as a whole** separates CRC from control. It does, at a
leave-one-study-out mean AUC of 0.82 over 9 cohorts and 824 people.

Put beside the present result, the pair says something worth stating plainly: **the
community-level signal is real and reproducible, and the carriage of this one island
is not where it lives.** A single mobile element, even one with a demonstrated
mutational mechanism, is not the thing that distinguishes these groups. Neither result
is a screening test, and the limitations in both repositories should be read before
either number is quoted.

## License

Code: MIT (see [LICENSE](LICENSE)).
Documentation and derived data tables: CC BY 4.0.

Underlying sequence data belongs to the original studies and remains under their terms.
