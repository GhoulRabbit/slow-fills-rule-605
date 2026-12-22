# Replicating the Rule 605 calculations

The unit of observation is a reporting code, month, symbol, lot flag and order-notional band, restricted to the ordinary market-order code `MXXNN`. Seven reporting codes over three months yield 21 separate reports. Each calculation uses the executed shares for a single reporting code and month. The panel is a set of public files selected for study. It supplies neither a national market sample nor independent replications of order flow.

## Run the replication

Use 64-bit Python 3.12 in a fresh environment. The tested versions are Python 3.12.14, NumPy 2.3.5 and SciPy 1.15.3. Run these commands in the directory containing `sources.csv`. Leave Python assertions enabled.

```console
python -m pip install -r requirements.txt
python acquire.py raw
python study.py raw reproduced
python verify.py reproduced
python audit.py raw --tables reproduced
python multicut.py raw
python clocks.py raw reproduced
python clock_lp.py raw
python sweep.py raw reproduced
python paircut.py raw
python check_extensions.py reproduced
```

The original ZIP files total 521,155,192 bytes. The programs read their text members in memory streams. They leave the published reference directory `results/` intact when invoked as above. With the original archives already present, replace the acquisition command by `python acquire.py raw --check-only` for an offline checksum pass. No API key, brokerage account or private data are required.

Three shorter checks work without downloading the files. `python verify.py` tests the published CSVs and the 50 numeric rows in the six tables of `tables.tex`. `python check_extensions.py` checks the conditional clocks and the 11 additional rows in `clock_results.tex` and `screen_results.tex`. `python audit.py --synthetic-only` runs the constructed LPs. To print the body rows again, run `python verify.py --print-rows`. The three table files and `clock_projection.tex` are direct inputs of the manuscript. Compile the manuscript twice with XeLaTeX to resolve references.

## Original data and version control

Each entry of [sources.csv](sources.csv) gives the public URL, archive length, SHA-256 of the compressed file, and SHA-256 of its single text report. The executable URL list in [acquire.py](acquire.py) matches those 21 links only. Source reports remain with their publishers. The script verifies existing files, resumes partial transfers and checks both digests before publishing a new archive. It uses a temporary file with suffix `.zip.part` and an atomic hard link in the same directory. The destination filesystem must support hard links. If an existing final file fails verification, the script stops and preserves it. Archive revisions or withdrawn public links may prevent a byte-for-byte replay. A different publisher version must be identified separately.

The August IBBD transfer requests the byte ranges 0 through 18,776,202 and 18,776,203 through 28,705,666 on a clean acquisition. A partial file resumes at its current length. A server that ignores a range and returns the entire object must match the saved prefix before any bytes are appended. The final digests govern acceptance.

The [SEC adopting release](https://www.sec.gov/files/rules/final/2024/34-99679.pdf) describes the execution measures. The [approved plan](https://www.sec.gov/files/rules/sro/nms/2025/34-103939-appendix.pdf), Section VI(a) and Exhibit A, gives the rounding rule, reporting codes, timing boundaries and units. The [staff questions and answers](https://www.sec.gov/rules-regulations/staff-guidance/trading-markets-frequently-asked-questions/frequently-asked-questions-rule-605-regulation-nms) discuss partial fills in Example 27-1, executed-share weighting in Question 37 and the numerator of the summary net price measure in Question 38. Exhibit A of the plan gives the order-notional codes. The [Interactive Brokers disclosure page](https://www.interactivebrokers.com/en/general/about/IBKR-IBBD-Reports.php) identifies IBBD. The manifest selects the IBBD detailed files.

## Computed quantities

1. [extract.py](extract.py) reads the report header and checks the selected field names. The eight timing counts occupy fields 14 through 21 in the one-based plan. The three price quantities are fields 37, 40 and 42. The class mean times in milliseconds are fields 39, 41 and 44. Per-share improvement and adverse amounts in dollars are fields 38 and 43. Within a report, the key combines symbol, lot flag and order-size band. The order-size code groups dollars of notional value.
2. [precision.py](precision.py) rereads the original fields at fixed decimal precision. It checks equality of the timing and price totals in millionths of a share. For every positive price subset, including the full support, it tests the strict total-time inequalities with a one-day auxiliary cap and half a millionth of a millisecond of rounding slack. The baseline has an unbounded last bin. The program also checks the spread identity and the two reported execution-location fields. The main command calls this module directly.
3. [bounds.py](bounds.py) projects the feasible set for each cutoff. Late means at or after that cutoff. Shares are divisible, the reported price and time volumes are fixed in the baseline, and average times lie in the closure of their six-place rounding intervals. Conditional dollar amounts may differ across early and late executions subject to the stated ratio bound. Positive net shortfall means adverse dollars exceed improvement dollars. The interval endpoints are pointwise in the cutoff. Separate cutoffs may require different latent allocations.
4. [study.py](study.py) aggregates the cellwise extrema within each report. The one-second results include a coarsening of the price groups and a different coarsening of the time bins. The latter replaces eight bins by two while retaining all three price-specific means. The dollar sign crossings use 32 bisection steps on [1, 100] for each of the three IBBD reports, with a checked bracket narrower than 2.31 × 10⁻⁸ before display rounding.
5. [verify.py](verify.py) checks row counts, keys, accounting identities, nesting across assumptions, cash signs, the independent sample partitions and exact correspondence to the numeric TeX rows. With a second result directory it compares all fields to the published tables by key. It reports byte identity separately. For floating-point fields the comparison permits an absolute difference of 10⁻⁶ or a relative difference of 2 × 10⁻¹², whichever is larger. Identifiers and integer fields require equality. Minor changes in text line endings can change file hashes while preserving the fields.

6. [clocks.py](clocks.py) implements the theorem on conditional clocks. [clock_lp.py](clock_lp.py) checks the projection and all six opposing corners against an allocation LP.
7. [sweep.py](sweep.py) uses integer breakpoints and an independent reader on the IBBD reports. It computes the selection screens and verifies the original one-second full-sample bounds. [paircut.py](paircut.py) uses this separate projection to check the two-horizon relaxation with rational arithmetic.
8. [check_extensions.py](check_extensions.py) compares the three supplementary CSVs and verifies the new table rows. Use `--print-rows` to regenerate the lines. Checks on sums, nesting, critical brackets and partitions run in both modes.

## Reference tables

| File | Rows | Content |
|---|---:|---|
| [reports.csv](results/reports.csv) | 21 | Panel totals and one-second information and perturbation checks |
| [horizons.csv](results/horizons.csv) | 147 | All seven cutoffs for every report |
| [precision.csv](results/precision.csv) | 21 | Strict feasibility, spread and execution-location diagnostics |
| [subsamples.csv](results/subsamples.csv) | 39 | Thirteen IBBD selections or cap treatments in each month |
| [sensitivity.csv](results/sensitivity.csv) | 69 | Twenty-three ratio values per IBBD report at one second |
| [clocks.csv](results/clocks.csv) | 78 | Two clock rules, 13 allowances per IBBD report |
| [clock_roots.csv](results/clock_roots.csv) | 18 | One-second critical brackets for the composition comparison and two dollar floors |
| [screens.csv](results/screens.csv) | 81 | Within-month selection and symbol-deletion screens from the integer sweep |

In `horizons.csv`, `ms` is the cutoff in milliseconds. `late`, the fields ending in `_late_lo` and `_late_hi`, and `excess_lo` and `excess_hi` are share counts. `pct_late` uses all executed volume. The mix, Fréchet and sharp percentages use late volume. Mix reweights each cell's outside fraction by its late share count. The two excess fields subtract that benchmark count from the outside-count endpoints. The fields beginning with `dmin` and `dmax` are dollar bounds, with the numerical suffix denoting the ratio parameter. `slow_mix_money` allocates each cell's net dollars pro rata by time-group volume.

In `reports.csv`, `all_short` is adverse dollars less improvement dollars. `absolute_residual` sums absolute spread residuals divided by two in share-dollar units. `bad` counts spread discrepancies beyond the six-place tolerance. `over_covered` counts cells whose executed total exceeds covered quantity by over half a millionth of a share. `overage` sums the positive differences in these cells. `positive_tail` counts cells with any execution at or above five minutes.

`mark_lo` uses the upper time budget of the improved and at-quote shares. `two_lo` and `two_hi` pool those two price classes while retaining the timing histogram. `binary_lo` and `binary_hi` instead retain three price classes and use only the one-second time split. The same two-bin calculation gives `binary_cash_lo`, `binary_cash_hi` and `binary_pivot`. The pivot fields are filled only for IBBD. In `sensitivity.csv` all endpoint fields, including those prefixed `binary_`, are dollar amounts. The full calculation uses all eight bins. The `no_means_` columns drop the timing moments.

The clock check expands each mean interval by one millisecond on either side at fixed masses. The joint outer check adds half a millionth of a share to the error radius on each timing quantity and each positive price quantity. It adds half a millionth of a dollar to the uncertainty on each class-average amount. Volumes and unit amounts stay nonnegative. Zero price categories remain empty. The outer bound on Mix allows its cell weights, outside fractions and total to vary. These checks preserve the recorded timing-bin structure and do not simulate reclassification of every fill caused by timestamp error.

In `subsamples.csv`, dollar bounds use a ratio of four. The two size groups split at $20,000 of order notional. The two lot groups distinguish the ROUND flag from all others. The order-count threshold is 100 covered orders in a cell. The symbol exclusion uses the top twenty by late volume within each month, resolving ties by symbol. `whole` restricts the displayed price and timing margins to whole numbers. `reconcile` applies the spread test. `covered_reconcile` also excludes excess over covered quantity. `no_tail` removes cells with any five-minute-or-later volume. `cap24h` retains every cell but imposes a one-day endpoint on the final bin. The `gross` field records all-time net shortfall for the selection.

## Independent checks

[audit.py](audit.py) rereads original ZIPs by field name and compares 903 basic aggregates and Fréchet endpoints with the supplied result directory. It uses SciPy's HiGHS dual simplex to optimize over unobserved price-by-time allocations. It separately solves every sampled empirical LP with an integer tableau in millionths of a share and half-millionths of a millisecond. The checker verifies primal and dual feasibility against the original integer matrix and the equality of their objectives. It tests the two opposite corners by exact cross multiplication. The full audit also exercises empty classes, endpoint ties, an infeasible example, a limiting open tail, invalid caps and known random feasible allocations.

The empirical check takes the two cells with the largest total and late volumes within each report, then samples from volume-based groups with fixed seed 605142 and removes duplicates. This selects 201 distinct cells across 21 reports, including 47 with a positive open tail. Seven cutoffs and ten objectives yield 14,070 empirical LPs, each checked by both methods. There are 2,560 additional synthetic and boundary LPs. The [reference log](audit.txt) separates numerical solver residuals from discrepancies between the formulas and the exact empirical solutions. This tests the formulas on a stratified selection. The strict aggregate feasibility pass covers all 1,666,338 positive cells.

The reference run was repeated from the 21 verified archives in a separate directory with fresh script copies and no extracted-data cache. The original five CSVs were byte-identical, covering 5,763 fields. The original 50 numeric table rows matched. The three additional CSVs have a separate checker. The comparison verifies reproduction of these calculations. Finer price or order constraints and changes to the reporting model can alter the attainable set.

## Several horizons

[multicut.py](multicut.py) reads the three original IBBD archives and checks the two-horizon score against [multicut.txt](multicut.txt) to cents. At each of five illustrative ratios, it sums the separate lower bounds at one and ten seconds. A share waiting at least ten seconds counts twice. The combined score measures exposure at two horizons and should not be used as realized cash flow.

The program charges each improved share for the first 1,000 milliseconds and the next 9,000 milliseconds if it reaches the corresponding cutoff. It solves the relaxed gain problem by pricing time, verifying feasibility of the implied fractions and checking the primal objective against its dual bound. The correction raises the floor according to equation (12). The resulting joint floor is conservative. The exact convex program also enforces the other classes' time budgets and the full histogram simultaneously. The five ratios, including 4.25 for the sign example in August, illustrate sensitivity after inspecting these data.

The check in [paircut.py](paircut.py) uses the rational formula for the budget-constrained improvement shares at one and ten seconds. Integer dollar products are divided with downward rounding to 10⁻¹² dollars. For n cells, the separate total, correction and joint bound each lie within 2n × 10⁻¹² dollars of the computed result. Both endpoints of each enclosing interval round to the same cent.

## Errors in class-specific waits

`eta` is a fraction in [0,1] applied to each price class in each cell, by executed shares. The affected mass can be chosen after observing all waits. `under` allows an affected wait in the mean to be anywhere from zero to its actual value. `replace` permits any value from zero to 86,400,000 milliseconds. Both experiments cap actual waits at one day, keeping the histogram and class-specific volumes and unit amounts fixed. At eta = 0 the comparison is with the one-day cap, which is slightly tighter than the open tail. At eta = 1 the replacement rule recovers the elementary margin bounds. Understatement still requires the actual row times to be high enough.

The calculation omits cells with zero late volume and assigns fixed price allocations directly when all shares are late or one price class is occupied. It uses the two sums of positive parts in the proof, separately for each pair of bin endpoints. A 28-step bisection starts at 0 and 1 whenever a crossing exists. `clock_roots.csv` gives the two tested endpoints and values before display rounding. The target is either the lower count minus its composition reference in shares (`excess`) or the net shortfall floor in dollars (`floor4`, `floor5`). `nonpositive_at_zero` means no positive floor at the reference. `positive_throughout` means even the largest allowance preserves a positive floor. A critical allowance measures sensitivity. The data offer no estimate of the actual error frequency.

The independent LP uses two nonnegative mass variables per class and time entry. Marked row totals equal eta times the class quantities. Columns sum to the histogram. For each row the unmarked lower-endpoint contribution must be no larger than the upper reporting allowance. Unmarked upper endpoints plus the maximum possible marked contribution must reach the lower allowance. Maximizing each ordered coordinate difference and both signs of each coordinate gives twelve objectives per rule. The program checks 64 constructed cases and 48 report cells. Each IBBD month contributes eight cells with a positive final bin and eight without, drawn from mixed cells with both early and late executions. The stream for the constructed cases and the data draw starts at NumPy seed 320115. The acceptance limit is 2 × 10⁻⁷ of cell mass. The largest observed error was below 3 × 10⁻¹².

## Integer sweep and screens

The independent sweep reads raw text at one-millionth of a share, one-millionth of a dollar and half-millionth of a millisecond. It sorts each side of a cut by endpoints. Each step moves the last unit of early volume used in the current ordered allocation into the next available late interval. The slope changes when either interval runs out. A common denominator divisible by every positive endpoint difference permits integer comparisons throughout. With three classes the program enumerates vertices of the resulting polygon. The two-bin solution separately maximizes improved volume followed by at-quote volume under their time budgets. For a one-second cut an upper mean m milliseconds on a class of size q permits up to min(q, qm/1000) late shares. The error from downward division for each difference of two dollar products is less than 10⁻¹² dollars per cell.

In `screens.csv` the columns `min4` and `min5` are full-histogram dollar floors at the indicated amount ratios. `bin4` and `bin5` use a single time split. `gain5` is the difference before rounding for export. `late_pct_kept` divides selected late volume by full-sample late volume. `gap_pct` subtracts the selected sample's own Mix in percentage points. All selections are within month. `one_to_99_large` selects cells with fewer than 100 covered orders in size bands of at least $20,000. `other_cells` is its complement. `both` requires the spread check and executed volume at most covered volume. `remove_f5_1` drops the symbol with the largest contribution to `min5` and `remove_b5_1` drops the smallest contribution to `bin5`. The suffix counts symbols removed. Ties use symbol order. Ranking by the tested statistic is a worst-case deletion exercise. The file also reports splits by count, lot flag, midpoint and size. Sample comparisons are descriptive.
