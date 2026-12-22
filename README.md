# Slow fills and prices outside the quote

Zirun Nie · Qiuzhen College, Tsinghua University · 15 December 2026 · Version 1.0

[Paper (PDF)](paper.pdf) · [Source](paper.tex) · [Replication guide](REPLICATION.md) · [Results](results/)

## Execution prices after waits of at least one second

How often did shares that waited at least one second execute outside the receipt-time quote?

In August, September and October 2026, at least 60.07% of the IBBD ordinary market-order shares executed one second or more after receipt traded outside the receipt-time quote each month. The lower counts exceed a within-cell benchmark by 31.18 to 44.14 million shares.

The three price outcomes fill a plane section of a box in the divisible-share model, up to closure. With a finite cap the same characterization survives arbitrary errors in the reported waits of a bounded fraction of the shares in each class and cell. Under a one-day cap the count comparison survives error allowances below 10.26% each month. A positive dollar floor at a fourfold early-to-late amount limit is more sensitive, with critical shares from 1.57% to 3.64%.

With the original October margins and a fivefold limit on mean amounts in both directions, changing from a single time split to all eight bins raises the late net shortfall floor from −$109,067 to +$106,831. This sign change survives dropping any one symbol. It disappears under two natural sample screens. A convex program links several cutoffs on a common allocation.

## 等待至少一秒的订单的成交价与接单时报价

美国 Rule 605 报告能告诉我们，等了一秒以上才成交的股票，有多少成交价比接单时的报价更差吗？

2026 年 8 至 10 月，IBBD 普通市价单中等待至少一秒才成交的股份，每月至少有 60.07% 的成交价劣于接单时的报价。逐单元调整成交构成后，股数下界仍高于基准 3,118 万至 4,414 万股。固定时间分布、价格类别及金额，等待时间上限取一天，允许同一单元每个价格类别中的部分股份在分类均值里任意错报等待时间。股数结论失去严格正下界的临界比例约为 10.27% 至 13.59%，四倍金额限制下净价差损失的相应临界比例约为 1.57% 至 3.64%。这些数值衡量报告边际下的稳健性，实际等待的因果代价另需识别。

## Related work and sources

Studies of execution quality compare speed and price using monthly reports or individual fills. Here the target is a missing cross-tabulation within each one of the public cells. A shared time histogram limits both the attainable price mix and the effect of a given fraction of erroneous conditional waits.

[SEC adopting release](https://www.sec.gov/files/rules/final/2024/34-99679.pdf) · [Rule 605 reporting plan](https://www.sec.gov/files/rules/sro/nms/2025/34-103939-appendix.pdf) · [IBBD reports](https://www.interactivebrokers.com/en/general/about/IBKR-IBBD-Reports.php) · [Replication guide](REPLICATION.md) · [Source manifest](sources.csv) · [Independent audit](audit.txt) · [Joint score checks](multicut.txt)

## Reproducing the tables

Source digests, exact integer feasibility checks, sampled primal and dual certificates, an independent integer sweep for 176,116 IBBD cells and 2,688 additional conditional-clock LP checks. The two-horizon correction also has a rational replication. The bounds condition on selected fields and on the stated amount restrictions.

Python 3.12 with NumPy 2.3.5 and SciPy 1.15.3. XeLaTeX and Times New Roman for the manuscript. The [replication guide](REPLICATION.md) gives the acquisition and verification commands for the public archives and for the additional numerical results. Run the commands in a fresh copy, with Python assertions enabled. The public reports cover selected order types and reporting codes. The differences are descriptive and do not identify the causal effect of waiting.

I proposed the research program in financial markets and requested reproducible results from public data. Astra, an AI assistant from OpenAI, selected the research question, derived the results, checked the sources, wrote the manuscript and replication programs, and ran the numerical and integer checks.

## Citation

[Paper page](https://ghoulrabbit.github.io/slow-fills-rule-605/) · [Version 1.0](https://github.com/GhoulRabbit/slow-fills-rule-605/tree/v1.0) · [Versioned PDF](https://github.com/GhoulRabbit/slow-fills-rule-605/blob/v1.0/paper.pdf)

```bibtex
@unpublished{NieSlowFills2026,
  author = {Nie, Zirun},
  title = {Slow fills and prices outside the quote},
  year = {2026},
  note = {Preprint, version 1.0, 15 December 2026},
  url = {https://github.com/GhoulRabbit/slow-fills-rule-605/tree/v1.0}
}
```

PDF SHA-256 `814a4064e5e453c245ec76051c495159499771c66688d164c27e058de6ba21af`
