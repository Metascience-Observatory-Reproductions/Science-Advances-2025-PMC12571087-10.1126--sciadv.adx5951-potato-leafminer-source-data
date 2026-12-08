# Reproducing data in "Tissue-specific regulation of a sugar transporter mediates both resistance and tolerance responses to attack from a leafminer in potato" with a random number generator

**Summary**

- 987 cells in 22 columns of the source-data workbook (Data S4: Figs. 1I, 5B, S1, S6, S12, S22) equal output of one seeded R stream, `set.seed(1234); rnorm()`, scaled as `mean + sd * z`. 752 of them lie in 15 columns that reproduce completely; 235 lie in 7 columns that reproduce in part (60 further cells of those 7 columns do not).
- The paper presents these columns as larval-mass, biomass and plant-height measurements. It does not say any values were simulated or generated.
- Consecutive draws run through several columns: Fig. 1I columns A, B, C are draws 0-69, 70-140 and 141-215; Fig. 5B (25, 50 mM) and Fig. S12 (glucose and fructose 25, 50 mM) are six columns on draws 324-806, each starting where the previous one ends. Draws below 0.1 are skipped in those six columns.
- The paper's own statistic for Fig. 1I is reproduced from these values: a 28.4% larval-mass reduction (W + OS vs Ctrl), P = 8.7 × 10⁻¹² (Mann-Whitney).

## Paper

Zhiyao Mao, Asim Munawar, Xuan Chen, Jian Zhong, Shuzhen Wang, Yali Sang, Han Guo, Zengrong Zhu, Pengjun Zhang, Ian T. Baldwin, Wenwu Zhou. "Tissue-specific regulation of a sugar transporter mediates both resistance and tolerance responses to attack from a leafminer in potato". *Science Advances* 11(44), eadx5951 (2025). DOI: [10.1126/sciadv.adx5951](https://doi.org/10.1126/sciadv.adx5951). Europe PMC: [PMC12571087](https://europepmc.org/article/PMC/PMC12571087).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Data S4 (`adx5951_data_s4.xlsx`, 70 sheets, one per figure panel) is transcribed cell by cell in `PMC12571087-source-data-s4.csv`. The sheets hold the numbers behind the figures. The paper says:

- Fig. 1 legend: "W + W and W + OS reduced larval biomass in bioassays performed on elicited mature leaves (I; mean ± SEM, n = 65 to 77)."
- Fig. 5 legend: "Exogenous sucrose (Suc) reduced larval performance inmature (nodes 1 and 2) leaves (boxplot, n = 63 to 75)."
- Results: "Herbivory elicitation (W + OS) to mature leaves significantly reduced leaf damage (up to 37.5 ± 10.1%, P = 0.035) and larval growth (up to 28.4 ± 2.6%, P = 8.7 × 10 −12 )".
- Results: "Similarly, hexose (glucose and fructose) supplementation in stem feeding assays also reduced larval performance, and leaf hexose levels showed negative correlations with larval performance (fig. S12)."
- Statistics: "Statistical analyses were performed using SPSS 25.0 software (IBM)."
- Data and materials availability: "All data needed to evaluate the conclusions in the paper are present in the paper and/or the Supplementary Materials."

The legends, Methods and data statement do not mention simulation, random numbers or a seed.

## Finding

```r
set.seed(1234)
z <- rnorm(1000)                      # one stream; z[1] is draw 0
# Fig. 1I, columns A-C: mean + 0.0025, sd 0.25, no skipped draws
round(1.25 + 0.0025 + 0.25 * z[  1: 70], 2)    # A  Ctrl, 70 values
round(0.95 + 0.0025 + 0.25 * z[ 71:141], 2)    # B  W + W, 71 values
round(0.80 + 0.0025 + 0.25 * z[142:216], 2)    # C  W + OS, 75 values
# Fig. 5B, 25 mM: draws below 0.1 are dropped
x <- 1.2 + 0.7 * z[325:405];  round(x[x >= 0.1], 2)             # 75 values
# Fig. 5B, 50 mM: next draws; the values are 0.9 x the two-decimal draw
x <- 1.0 + 0.7 * z[406:485];  round(0.9 * round(x[x >= 0.1], 2), 2)   # 72 values
```

- **Recipes.** `recipes.csv` has one row per column: first stream position, mean, sd, rounding, scale, skip threshold. Means and sds are round numbers (1.25/0.25, 1.2/0.7, 1.3/0.7, 1.0/0.7, 0.8/0.2, 23/5, ...).
- **Chains.** Fig. 5B 25 mM, 5B 50 mM, S12 glucose 25, glucose 50, fructose 25 and fructose 50 follow each other with no gap (draws 324-806; check 5); each leaves 5-8 draws unused, all below 0.1 (check 4).
- **Other forms.** Fig. 1I D, E, H are `round(k * round(m + 0.0025 + s*z, 2), 2)` with k = 1.105, 1.0935, 1.145 (55 of 72, 58 of 69, 55 of 76 cells). Fig. S6 early height is the two-decimal draw rounded again to one; S6 root biomass is in steps of 0.02.
- **Derived values.** None: every claimed cell is one (possibly rescaled) draw. Fig. S12's 0 mM columns hold only the note "Sharing the same dataset with Fig. 5B" (Data S4, sheet Fig. S12, cells A4 and E4). The smallest published value in the six chained columns is 0.10.

Run `python replay.py`; it ends with `987 of 987 claimed cells reproduced (1047 cells in 22 columns examined)`. `Rscript replay.R` ends with `987 of 987 claimed cells reproduced in R (1047 cells in 22 columns examined)`.

## Published vs generated values

Generated values are rounded as printed; `*` marks a cell that does not reproduce (its generated value is unrounded). Full lists: `compare.csv` (987 reproduced cells), `not_reproduced.csv` (60 cells).

**Fig. 1I, elicited mature leaf (larval mass, mg), rows 4-6 and the last row of the shortest column**

<table>
<tr><th rowspan="2">row</th><th colspan="2">A: Ctrl</th><th colspan="2">B: W + W</th><th colspan="2">C: W + OS</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>4</td><td>0.95</td><td>0.95</td><td>0.95</td><td>0.95</td><td>1.15</td><td>1.15</td></tr><tr><td>5</td><td>1.32</td><td>1.32</td><td>0.84</td><td>0.84</td><td>0.96</td><td>0.96</td></tr><tr><td>6</td><td>1.52</td><td>1.52</td><td>0.86</td><td>0.86</td><td>0.78</td><td>0.78</td></tr><tr><td colspan="7">…</td></tr><tr><td>73</td><td>1.34</td><td>1.34</td><td>0.8</td><td>0.80</td><td>0.91</td><td>0.91</td></tr>
</table>

**Fig. 5B (sucrose) and Fig. S12 (glucose, fructose), larval mass (mg), rows 4-6 and 75**

<table>
<tr><th rowspan="2">row</th><th colspan="2">5B 25 mM</th><th colspan="2">5B 50 mM</th><th colspan="2">S12 glucose 25</th><th colspan="2">S12 glucose 50</th><th colspan="2">S12 fructose 25</th><th colspan="2">S12 fructose 50</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>4</td><td>1.22</td><td>1.22</td><td>1</td><td>1.00</td><td>3.54</td><td>3.54</td><td>0.61</td><td>0.61</td><td>1.12</td><td>1.12</td><td>0.83</td><td>0.83</td></tr><tr><td>5</td><td>0.7</td><td>0.70</td><td>1.82</td><td>1.82</td><td>0.71</td><td>0.71</td><td>1.4</td><td>1.40</td><td>1.27</td><td>1.27</td><td>1.08</td><td>1.08</td></tr><tr><td>6</td><td>1.96</td><td>1.96</td><td>0.19</td><td>0.19</td><td>1.77</td><td>1.77</td><td>2.13</td><td>2.13</td><td>0.71</td><td>0.71</td><td>0.6</td><td>0.60</td></tr><tr><td colspan="13">…</td></tr><tr><td>75</td><td>1.23</td><td>1.23</td><td>1.04</td><td>1.04</td><td>0.55</td><td>0.55</td><td>1.28</td><td>1.28</td><td>1.44</td><td>1.44</td><td>0.93</td><td>0.93</td></tr>
</table>

**Fig. 1I columns D, E, H (systemic leaves), rows 4-8, partly reproduced**

<table>
<tr><th rowspan="2">row</th><th colspan="2">Fig. 1I D</th><th colspan="2">Fig. 1I E</th><th colspan="2">Fig. 1I H</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>4</td><td>1.36</td><td>1.36</td><td>0.95</td><td>0.95</td><td>0.31</td><td>0.65*</td></tr><tr><td>5</td><td>0.87</td><td>1.43*</td><td>1.3</td><td>1.30</td><td>0.8</td><td>0.80</td></tr><tr><td>6</td><td>1.57</td><td>1.57</td><td>1.28</td><td>2.04*</td><td>0.58</td><td>0.58</td></tr><tr><td>7</td><td>1.41</td><td>1.41</td><td>1.48</td><td>1.48</td><td>0.4</td><td>0.86*</td></tr><tr><td>8</td><td>1.27</td><td>1.82*</td><td>1.12</td><td>1.55*</td><td>0.32</td><td>0.55*</td></tr>
</table>

**Fig. S6, rows 23-25 and 37 (early height, cm; root biomass, g)**

<table>
<tr><th rowspan="2">row</th><th colspan="2">S6 H: WT</th><th colspan="2">S6 H: KD-1</th><th colspan="2">S6 H: KD-6</th><th colspan="2">S6 J: WT</th><th colspan="2">S6 J: KD-1</th><th colspan="2">S6 J: KD-6</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>23</td><td>17</td><td>17.0</td><td>33.2</td><td>33.2</td><td>24.2</td><td>24.2</td><td>0.72</td><td>0.72</td><td>0.66</td><td>0.66</td><td>0.38</td><td>-0.04*</td></tr><tr><td>24</td><td>24.4</td><td>24.4</td><td>30.4</td><td>30.4</td><td>23.4</td><td>23.4</td><td>0.82</td><td>0.82</td><td>0.68</td><td>0.68</td><td>0.38</td><td>0.38</td></tr><tr><td>25</td><td>28.4</td><td>28.4</td><td>27.6</td><td>27.6</td><td>22.5</td><td>22.5</td><td>1.12</td><td>1.12</td><td>0.22</td><td>0.22</td><td>0.56</td><td>0.56</td></tr><tr><td colspan="13">…</td></tr><tr><td>37</td><td>27.8</td><td>27.8</td><td>27.5</td><td>27.5</td><td>23.1</td><td>23.1</td><td>0.88</td><td>0.88</td><td>0.16</td><td>0.16</td><td>0.74</td><td>0.74</td></tr>
</table>

## Figure overlays

The figures are raster images, so each bar or box is recomputed from Data S4 and drawn on the published panel with the panel's own tick marks (`make_overlays.py`). Red ring: mean of the published column, which sits on the bar top or on the box's mean triangle. Black +: the same mean with the generated values in place of the reproduced cells, with caps at ± SEM (bars) or dashes at the quartiles, median and whisker ends (boxes). Grey ring (legend: "column's data not matched to an RNG-generated output"): a column of the same panel with no reproduced cell; it still marks the sheet mean. Fig. 1I and S1B are relative to the panel's Ctrl mean, as published. Each reproduced column is labelled with its stream positions and recipe.

![Figure 1I: 384 of 643 values reproduced](overlays/figure_1I_overlay.png)

Figure 1I of Mao et al. 2025 (CC BY 4.0), with markers added.

![Figure 5B: 147 of 281 values reproduced](overlays/figure_5B_overlay.png)

Figure 5B of Mao et al. 2025 (CC BY 4.0), with markers added.

![Figure S1B: 42 of 43 values reproduced](overlays/figure_S1_overlay.png)

Figure S1B of Mao et al. 2025 (CC BY 4.0), with markers added.

![Figures S6H and S6J: 87 of 90 values reproduced](overlays/figure_S6_overlay.png)

Figures S6H and S6J of Mao et al. 2025 (CC BY 4.0), with markers added.

![Figure S12A: 300 of 572 values reproduced](overlays/figure_S12_overlay.png)

Figure S12A of Mao et al. 2025 (CC BY 4.0), with markers added.

![Figure S22F: 27 of 71 values reproduced](overlays/figure_S22_overlay.png)

Figure S22F of Mao et al. 2025 (CC BY 4.0), with markers added.

In Fig. S12A the glucose 100 mM box (no reproduced cell) is drawn about 0.1 mg higher than its sheet column (sheet mean 1.00, median 0.96); its grey ring marks the sheet's mean. Panel S6I (aboveground biomass) is not part of the finding and has no markers.

## Supporting observations (`python checks.py`)

1. **Sample sizes.** Fig. 1I columns have 65-77 values and Fig. 5B columns 63-75, exactly the legends' "n = 65 to 77" and "n = 63 to 75".
2. **The paper's statistic.** From the values: W + OS lowers mean larval mass by 28.37% (1.1839 to 0.8480), Mann-Whitney P = 8.71e-12 (text: "28.4 ± 2.6%, P = 8.7 × 10 −12"); W + W by 19.87%. The ± 2.6 is not reproduced (a delta-method SEM gives 3.2).
3. **A constant 0.0025.** In Fig. 1I A-C only mean + 0.0025 reproduces every cell (70/70, 71/71, 75/75; 0.002 and 0.003 each fail 3-8 cells; 0 fails 15-21). This equals rounding to the nearest 0.005 before rounding half up to two decimals.
4. **Threshold.** In the six chained columns every skipped draw is below 0.1 (largest 0.0987) and every used draw above (smallest 0.1040).
5. **Stream positions.** The six chained columns are consecutive (draws 324-806). S1 columns D and E (15 and 14 values) are consecutive at draws 778-806; S1 F starts at 808 after one unused draw (807).
6. **Mismatches lie below the draw.** In Fig. 1I D, E, H and S1 F all 50 non-matching cells are lower than the recipe value (ratios 0.16-0.86).
7. **Double rounding.** Fig. S6 H cells reproduce 15/15, 15/15, 15/15 with two-decimal-then-one-decimal rounding, but only 13, 14, 14 with one rounding. S6 J27 is 0.12 where the draw gives -0.12.
8. **Scale factors.** k = 1.1050-1.1054 (D), 1.0930-1.0937 (E), 1.1441-1.1461 (H) give the matches above.
9. **Whole-workbook scan.** Of 550 numeric columns in 70 sheets, 27 contain ≥ 3 overlapping 8-cell windows correlated (r > 0.995) with the seed-1234 stream; 22 of those have a recipe. Fig. S1 A and Fig. S22 B-E show weaker stretches without a recipe (see below). No other sheet is flagged.
10. **Transcription.** The 463 values of the screen's replay kit equal this transcription (0 differ).

## Not explained

- **The 60 non-matching cells** (Fig. 1I D 17, E 11, H 21; S1 F 1; S6 J 1 and K 2; S22 F 7). Fig. 1I and S1 cells are lower than the draw. Why is unknown.
- **Fitted parameters:** the scale factors of Fig. 1I D, E, H, the base means/sds of E (1.2, 0.3) and H (0.65, 0.15), S6 K (sd 0.16) and S22 F (k 0.6667); their meaning is unknown.
- **Columns with no match:** Fig. 1I F, G, I; Fig. 5B 0 and 100 mM; Fig. S12 100 mM columns; Fig. S6 aboveground biomass and tuber yield panels. A CPU `rngdetect` screen of 13 of these columns found nothing (`screen/`).
- **Weak stretches:** Fig. S1 A (Ctrl and Herbivory) and Fig. S22 B-E have 8-27-cell stretches correlated with the stream (check 9) but no recipe reproduces them.
- **Stream gaps:** draws 216-421 (between Fig. 1I C and D) and 563-704 (between E and H) are not accounted for; nor are draws 0-323 before Fig. 5B 25 mM, or Fig. S6 draws 30-44, 60-149 and 165-179.
- **The 0.0025 constant** (check 3) and the ± 2.6 of the text (check 2).

## Open checks

- Whether the authors' own raw data (not provided here) agree with these columns.
- Figure panels other than those in "Figure overlays" were not compared with the sheets.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-17).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

## Technical notes

- Stream positions are 0-based indices into R's `rnorm` output (`z[p + 1]`); R's inversion uses two 32-bit uniforms per normal. `replay.py` reimplements `set.seed`, the Mersenne Twister and `qnorm` in NumPy.
- Rounding is half up (1.125 → 1.13), as in the published cells; Fig. 5B 50 mM row 45 is such a tie (0.9 × 1.25 = 1.125, published 1.13).
- The "Generator details" table (the screen's per-block fits, 14 blocks, 462 claimed values) uses free non-round fits for some blocks (F1B4, F1B5, F2B3); the recipes above replace them and cover 987 cells.
- A column's cells run from `row_first` to its first empty cell; `thr` skips draws with `m + s*z < thr`.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(216, 0.8026, 0.2499)` | 141–215 | 75 of 75 |
| F1B2 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(141, 0.9526, 0.25)` | 70–140 | 71 of 71 |
| F1B3 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(70, 1.2524, 0.2497)` | 0–69 | 70 of 70 |
| F1B4 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(776, 0.7474973072528573, 0.17242867504222525)` | 748–775 | 20 of 28 |
| F1B5 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(549, 1.3121427919643602, 0.33223342357178387)` | 535–548 | 9 of 13 |
| F2B1 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(380, 1.2, 0.7)` | 355–379 | 25 of 25 |
| F2B2 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(347, 1.2, 0.7)` | 324–346 | 23 of 23 |
| F2B3 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(431, 0.9009721527562566, 0.6269381593987773)` | 414–430 | 14 of 17 |
| F3B1 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(793, 0.8, 0.2)` | 778–792 | 15 of 15 |
| F4B1 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(546, 1.3, 0.7)` | 517–545 | 29 of 29 |
| F4B2 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(632, 1.2, 0.7)` | 603–631 | 29 of 29 |
| F4B3 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(716, 1.2, 0.7)` | 688–715 | 28 of 28 |
| F4B4 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(516, 1.3, 0.7)` | 494–515 | 22 of 22 |
| F4B5 | PMC12571087.1/sciadv.adx5951_data_s1_to_s4.zip.contents/adx5951_ | — (R's generator) | R: `set.seed(1234)`, then `rnorm(744, 1, 0.7)` | 727–743 | 17 of 17 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `PMC12571087-source-data-s4.csv` | every non-empty cell of Data S4 (sheet, cell, row, col, text) |
| `recipes.csv` | one row per column: start, mean, sd, rounding, scale, threshold |
| `replay.py` | NumPy replay; writes `compare.csv` and `not_reproduced.csv` |
| `replay.R` | the same in base R |
| `checks.py` | the numbered observations above |
| `compare.csv` | 987 reproduced cells: published, generated, diff |
| `not_reproduced.csv` | 60 non-matching cells of the same columns |
| `make_overlays.py`, `overlays/` | the generated values drawn on Figs. 1I, 5B, S1B, S6H/J, S12A and S22F (needs the article and supplementary PDFs in `sources/`) |
| `transcribe_xlsx.py` | rebuilds the transcription from the workbook (needs openpyxl) |
| `screen/` | input and output of the `rngdetect` screen of unexplained columns |
| `requirements.txt` | `numpy`, `scipy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgments, Funding). "This work was supported by the National Key Research and Development Program of China (grant no. 2023YFC2604500 to W.Z.), National Natural Science Foundation of China (grant no. 32272636 to W.Z.), special project of Science and Technology Department of Yunnan Province to build Science and Technology Innovation Center for South Asia and Southeast Asia (grant no. 202303AP140018 to W.Z.)."
