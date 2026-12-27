# Replication guide for version 2.0

## Scope and inputs

The population here is the IBBD broker-dealer report for each of October and November 2026. The order type is `MXXNN`, ordinary market orders. Only cells with positive timed volume enter the sums. A cell is keyed by the period, symbol, lot-size flag and notional size band. Share totals, including fractional shares, are the published quantities. No sample of individual orders is available. No brokerage account, token or paid market feed is needed.

- [Publisher's index](https://www.interactivebrokers.com/en/general/about/IBKR-IBBD-Reports.php)
- [October ZIP](https://www.interactivebrokers.com/ibbd605Reports/IBBD.202610.zip) and [November ZIP](https://www.interactivebrokers.com/ibbd605Reports/IBBD.202611.zip)
- [Rule 605](https://www.law.cornell.edu/cfr/text/17/242.605), [definitions in Rule 600](https://www.law.cornell.edu/cfr/text/17/242.600), [plan and field layout](https://www.sec.gov/files/rules/sro/nms/2025/34-103939-appendix.pdf) and [SEC staff FAQ](https://www.sec.gov/rules-regulations/staff-guidance/trading-markets-frequently-asked-questions/frequently-asked-questions-rule-605-regulation-nms)

The input files are obtained directly from the publisher. The archive does not redistribute the broker's ZIPs. [sources.csv](sources.csv) specifies the byte length and SHA-256 of each ZIP and its one pipe-delimited text member. These identify the particular reports analyzed. If the publisher changes a file, the validation step stops. Use a previously retained matching copy to reproduce this version. Keep any changed report as a separate vintage.

## Clean run

Use a clean checkout or an extracted source archive. Run the following commands at its root. Use a new destination for every run. The only writes are to the working directories you specify. Do not disable Python assertions.

```sh
python -B reproduce.py ../reports ../run-v2 --download
```

With `--download`, only missing reports are requested from the publisher. For an offline run, put the two matching ZIPs in the reports directory under their original names, then omit the flag.

```sh
python -B reproduce.py ../reports ../run-offline
```

Core calculations require Python 3.11 or newer and the standard library. To repeat the additional floating-point comparison, install the versions in [requirements.txt](requirements.txt) in a Python 3.12 environment and add `--scipy`.

```sh
python -m pip install -r requirements.txt
python -B reproduce.py ../reports ../run-checked --scipy
```

The checked run used CPython 3.12.14, NumPy 2.3.5 and SciPy 1.18.1 on 64-bit Windows. The optional SciPy results check the exact calculation. They do not supply numbers to the tables. The program regenerates every CSV, `tables.tex` and `index.html` from the two inputs, compares each byte sequence with the distributed reference, and prints file hashes. The [check record](REPRODUCED.txt) gives the counts and errors. Use source files with their original line endings.

To rebuild the paper with the new tables, copy `paper.tex` into the new run directory and execute the following commands there. The build uses XeLaTeX, Times New Roman and TeX Gyre Termes Math. We used TeX Live 2024. PDF creation dates and font subset names may vary.

```sh
xelatex -no-shell-escape -halt-on-error paper.tex
xelatex -no-shell-escape -halt-on-error paper.tex
```

## Input fields

Columns are numbered from one. The parser checks all 55 field names and their order, report identity, date, uniqueness of cell keys and nonempty active measurements.

| Columns | Use |
|---|---|
| 2–7 | Reporting code, period, symbol, lot flag, order-size band, order type |
| 10, 12, 13 | Covered shares and two execution-location fields used as diagnostics |
| 14–21 | Eight executed-share bins starting at 0, 0.1, 1, 10, 1,000, 10,000, 30,000 and 300,000 milliseconds |
| 32–34 | Mean midpoint, quoted spread and effective spread |
| 37, 40, 42 | NBBO improved, at-quote and outside share volumes I, A, W |
| 38, 43 | NBBO mean gain and loss p, r |
| 39, 41, 44 | NBBO mean waits for I, A, W in milliseconds |
| 45, 47, 48 | Displayed-price improved, at-price and outside volumes J, B, V |
| 46, 49 | Displayed-price mean gain and loss s, t |

The three ways of counting volume must agree exactly. We use this common volume T in all main calculations. In each positive cell columns 12 and 13 each equal T. We never add them. In some cells T exceeds column 10. The effective-spread identity with an extra rounded mean is also a separate screen. These issues and the resulting sample restrictions appear in the paper. The two reports have different collection histories for the odd-lot comparison. The analysis is descriptive.

Mass is stored in millionths of a share. Mean inputs are converted directly from decimal strings to integers. Baseline half-unit radii are 0.0000005 milliseconds and $0.0000005 per share. Sign-magnitude and quoted-spread lower endpoints are clipped at zero. Effective spread is signed. The default product unit is half a trillionth of a dollar. The identity calculation uses quarter-trillionths. Optimizations and sums retain rational values before display rounding. All public output amounts are dollars or shares as specified by the field names. TeX tables sometimes scale these units by one million.

## Calculation and output map

| Program in `code/` | Calculation | CSV files in `results/` |
|---|---|---|
| `sources.py` | Source verification, parsing and strict feasibility of time and price margins | Input manifest in the package root |
| `study.py`, `projections.py`, `exact.py` | Time projections, two-group formula, full joint programs, dollar and disclosure envelopes | `reports`, `timing`, `binding`, `variation`, `caps`, `critical`, `grouping`, `stocks`, `bands`, `design`, `locations` |
| `subsets.py` | Every binary partition on positive cells, including nonconsecutive bins | `arbitrary`, `arbitrary_cells` |
| `hierarchy.py` | Best discrepancy by group count within each positive cell | `hierarchy`, `hierarchy_cells` |
| `common.py` | All common partitions, exact checks on dense synthetic cells | `common`, `common_all` |
| `score.py` | Independent dual prices, score selection and the sharp examples | `score` |
| `strict.py` | Positive slack witnesses for zero discrepancies | `strict` |
| `stress.py` | Enlarged clock and price intervals | `stress` |
| `spread.py` | Joint effective-spread screen and six-objective linear checks | `spread` |
| `ramps.py` | Pooled-clock certificate and loss-only comparison | `ramps`, `ramp_cells` |
| `audit.py`, `examples.py` | Expanded independent primal, disclosure and nested-margin checks | Console output |
| `tables.py`, `page.py` | Manuscript rows and stand-alone interactive page | `tables.tex`, `index.html` in run root |

### Reading the fields

- `reports` gives volumes, signs, gross amounts, net intervals and baseline consistency flags. `old` and `new` use displayed amounts directly. `over` is the lower excess at one spread in the baseline model. The `spread_check` label is a simple rounding check of the NBBO identity in isolation. The exact joint intersection and screened bounds are in `spread`.
- `timing` uses the cutoff in milliseconds. E means the early complement to the late group in that file. `binding` and `hierarchy_cells` contain the positive full discrepancies only. A zero in these files is a zero at the displayed precision. All classification decisions are made before rounding. `first_hit` is the first group budget giving positive discrepancy. `first_sharp` is the first reproducing the full amount.
- Read partition strings as text to preserve initial zeros. The per-cell labels follow the occupied bins in increasing order. For example `00122` joins the first two and final two occupied bins into two pairs, leaving the middle alone. A blank optimizer string means the maximum is zero. A stored optimum for a larger budget may use fewer groups. The `best_bins` field in `arbitrary_cells` lists the original one-based bin numbers on one side.
- Common labels always cover all eight bins. In `common` the objective is the sum of discrepancies (`usd`), the number of positive discrepancies (`hit`) or the number reproducing the sharp positive value (`sharp`). Ties favor higher dollars, hits, sharp counts, then consecutive partitions. Remaining ties use enumeration order. The final two columns evaluate the chosen rule in each month. The full listing in `common_all` allows other comparisons.
- `strict` separates automatic zero cases from exact slack checks. `k2` and `k3` count partitions checked in cells missed at the respective group budget. `stress` screens are computed using baseline rounding diagnostics. `spread` labels `all`, `volume`, `common` and `common_cap` refer to the joint identity screen, added volume check, their intersection with the simpler NBBO check, and removal of cells with a forced one-spread excess. The middle two samples coincide here.
- `bands` contains the two endpoint counts by order-size band and the cumulative uncertainty radii. `design` gives worst errors in percentage points. `locations` reports adjacent prefix indices, with 0 for the origin. The exact weight on the right endpoint is `weight_n / weight_d`. `critical` gives rational cap thresholds. The `score` numerators and denominators are in the default product unit, prior to conversion to dollars.

## Screened discrepancy check

The separate final check reads the generated files, matches the reported examples back to the original observations and applies the joint screen in the paper. The simpler and joint screens select the same positive cells in the last sample of these reports. The check tests that equality on the data and verifies that the independently summed displayed values agree with the rational totals to their CSV rounding precision.

    python -B code/screen_check.py ../reports ../run-checked/results

## Independent checks

The integer tableau verifies feasibility of both primal and dual solutions and equality of objectives. The separate expanded program in `audit.py` builds all six transition counts in each occupied bin. It uses four explicit dollar allocations and four deviation variables per group. The sample includes every cell missed by two groups, every cell requiring five groups to reach its sharp amount, and systematic selections from both the positive and full populations. HiGHS checks the normalized expanded systems with the optional flag. The disclosure check exhausts subsets of targets independently of the interval procedure.

The full time resolution here is eight bins. The implementation evaluates all 4,140 partitions for the common-rule analysis by collapsing away empty bins in each cell. It also compares every binary projection in the positive cells with an exact joint program. The theoretical polynomial bound for a single cell is proved in the manuscript. The empirical calculation uses direct enumeration on small supports and a separate score check at recovered dual prices.
