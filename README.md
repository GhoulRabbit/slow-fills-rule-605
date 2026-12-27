# Price reversals and execution delays under two benchmarks

Zirun Nie · Qiuzhen College, Tsinghua University · Version 2.0 · 27 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Interactive tables](https://ghoulrabbit.github.io/slow-fills-rule-605/) · [Replication](REPLICATION.md) · [Results](results/) · [Run checks](REPRODUCED.txt)

## Execution quality under Rule 605

How often does a fill improve the national best bid or offer (NBBO) yet fall outside the best available displayed price once odd lots are included? Can the public time histogram and mean waits rule out constant mean improvements and shortfalls across execution times?

In the IBBD ordinary market-order files, at least **265.15 million** shares reverse category in October 2026 and **285.27 million** in November. The identified intervals are 28.25–42.79% and 29.02–43.51% of NBBO-improved shares. The results condition on specified aggregate fields, divisible shares and the stated rounding intervals. The second quote may have little available depth. A difference between benchmarks measures neither an attainable trading gain nor the effect of waiting.

| Time groups | Positive cells, separate partitions | Best one-rule detection count | Best one-rule discrepancy in dollars |
|---:|---:|---:|---:|
| 2 | 1,512 | 1,231 | 126,894.27 |
| 3 | 1,560 | 1,478 | 130,744.33 |
| 4 | 1,567 | 1,559 | 131,142.99 |
| 5 | 1,567 | 1,567 | 131,266.21 |
| 6 | 1,567 | 1,567 | 131,269.44 |

Each row uses the full eight-bin timing constraints. A positive discrepancy rules out constancy of the four mean amounts across the groups. Dollar and detection objectives are optimized separately. Dollar discrepancy counts reallocations away from proportional allocation, avoiding double counting each transfer between groups.

## Results and proofs

- For any chain of nested references, two times per bin suffice to realize the compatible sign volumes, time totals and gross amounts. With three first-benchmark classes, the projection for an arbitrary set of bins is a plane section of a box.
- For a single cell, optimal groups can be labeled so the labels rise weakly and then fall weakly. An exact polynomial algorithm permits a variable number of groups. For every resolution above one, a feasible report can require all bins for detection.
- Requiring a common rule across cells gives an NP-complete decision problem even for two groups. The complete set of [4,140 eight-bin partitions](results/common_all.csv) is small enough for direct evaluation here.
- The attainable aggregate curve of changes capped at multiples of the quoted spread has an exact convex-order characterization. The paper also reports separate consistency tests for the effective spread and reported volumes.
- Noisy disclosure of cumulative reversal rates is an optimal recovery problem on a path. The solution on a rooted tree gives an exact lower bound for jointly continuous adaptive messages and for conditionally affine messages. In November four noiseless scalar fields give a worst error of 2.596 percentage points. Direct cumulative counts give 3.394.

## Data and reproduction

The source files are the two public [Interactive Brokers Rule 605 reports](https://www.interactivebrokers.com/en/general/about/IBKR-IBBD-Reports.php) for IBBD identified in [sources.csv](sources.csv). The package includes URLs and separate SHA-256 digests for the ZIP archives and their text members. Run from a clean checkout with Python 3.11 or later and assertions enabled.

```sh
python -B reproduce.py ../reports ../run-v2 --download
```

The standard-library run generates all data tables and the interactive page in a new directory, then compares them with the published files. The [replication guide](REPLICATION.md) includes offline instructions, the independent SciPy check, the column map and the data diagnostics.

## 中文检索入口

美股 Rule 605 执行质量报告中的成交等待时间、全国最佳买卖报价（NBBO）、零股报价（odd-lot quotes）、价格改善与劣价。已知按时间和价格类别分别汇总的成交股数，怎样界定报价基准改变后从改善变为劣价的股数？只给平均等待时间和各类平均金额，怎样检验不同等待时间内的平均改善额与平均劣价额相同这一假设？本稿同时研究分股票选择时间组、统一时间切点和反转率披露。

## Version history

Version 2.0 extends the earlier NBBO timing analysis to joint restrictions at two benchmarks. The [original paper and its seven-reporting-code replication](https://github.com/GhoulRabbit/slow-fills-rule-605/tree/v1.0), *Slow fills and prices outside the quote*, remain available as version 1.0, dated 15 December 2026. The [22 December editorial revision](https://github.com/GhoulRabbit/slow-fills-rule-605/tree/d617ee93b424367a53122bfc5ff086a16fab241d) is archived separately. Each version has its own empirical scope.

## Acknowledgment

I proposed the research program in financial markets and requested reproducible results from public data. For this revision I suggested pursuing a stronger question in the same field and retaining the earlier result within it. That choice led from the original one-benchmark timing bounds to a joint analysis of the two price classifications. Astra, an AI assistant from OpenAI, selected the specific questions, developed the proofs, checked the sources, wrote the manuscript and replication programs, and ran the calculations and independent checks.

## Citation

```bibtex
@unpublished{NieReversals2026,
  author = {Nie, Zirun},
  title = {Price reversals and execution delays under two benchmarks},
  year = {2026},
  note = {Preprint, version 2.0, 27 December 2026},
  url = {https://github.com/GhoulRabbit/slow-fills-rule-605/tree/v2.0}
}
```

[Versioned paper](https://github.com/GhoulRabbit/slow-fills-rule-605/blob/v2.0/paper.pdf) · [Citation file](CITATION.cff)
