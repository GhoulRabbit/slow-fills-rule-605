"""Render a stand-alone paper page with exact choices from the common-rule audit."""
from pathlib import Path
from csv import DictReader
import json
import sys

TEMPLATE=r'''<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Price reversals and execution delays under two benchmarks · Zirun Nie</title>
<meta name="description" content="Rule 605 execution quality, NBBO price improvement and odd-lot quotes. Sharp reversal bounds, tests for constant mean amounts by execution time and optimal reporting cutoffs.">
<meta name="citation_title" content="Price reversals and execution delays under two benchmarks">
<meta name="citation_author" content="Nie, Zirun">
<meta name="citation_publication_date" content="2026/12/15">
<meta name="citation_pdf_url" content="https://ghoulrabbit.github.io/slow-fills-rule-605/paper.pdf">
<link rel="canonical" href="https://ghoulrabbit.github.io/slow-fills-rule-605/">
<style>
:root{color:#171e29;background:#fff;--ink:#143e58;--soft:#f2f6f8;--line:#cfdae0}
*{box-sizing:border-box}
body{max-width:49rem;margin:clamp(1rem,5vw,4rem) auto;padding:0 clamp(1rem,5vw,2rem);font:1.115rem/1.6 Georgia,"Times New Roman",serif}
h1,h2{line-height:1.16;text-wrap:balance;font-weight:600}h1{font-size:clamp(2rem,5.5vw,2.8rem);letter-spacing:-.025em;margin:0 0 .42em}
h2{font-size:1.45em;margin:1.45em 0 .46em}p{margin:.45em 0 .91em}a{color:var(--ink);text-underline-offset:3px}nav{display:flex;flex-wrap:wrap;gap:.3rem 1.3rem;border-block:1px solid var(--line);padding:.8rem 0}
header p,.sub,nav,label,select,.fig{font:1rem/1.55 system-ui,sans-serif}.sub{font-size:.94rem;color:#384957}
.box{background:var(--soft);padding:1rem 1.15rem;border-block:1px solid var(--line);margin-top:1em}
.controls{display:flex;flex-wrap:wrap;gap:.7rem 1rem;align-items:end}label{flex:1 1 auto;font-size:.88rem}
select{display:block;width:100%;margin:.2rem 0 0;background:white;color:var(--ink);border:1px solid #90a5b1;border-radius:3px;padding:.3rem .45rem}
label:focus-within,select:focus-visible{outline-color:var(--ink)}
#cuts{margin:1em 0 .55em;color:var(--ink);font-size:1.22em;font-weight:bold;line-height:1.4}
.fig{display:grid;grid-template-columns:1fr auto;gap:.22rem 1rem;align-items:center;font-variant-numeric:tabular-nums}
.fig b{text-align:right}.track{grid-column:1/-1;background:#d4e0e5;height:.36rem;margin:0 0 .58rem}.track span{display:block;background:#225b66;height:100%}
.box p:last-child{margin-bottom:0}pre{font:1rem/1.55 Georgia,serif;white-space:pre-wrap;overflow-wrap:anywhere}
[lang=zh-CN]{line-height:1.85}footer{border-top:1px solid var(--line);margin:1.75em 0 3em;padding-top:.2rem}
@media(max-width:30rem){.box{padding:.8rem}.fig{font-size:.87rem;gap:.18rem .4rem}select{font-size:1rem}}
</style>
</head>
<body>
<main>
<header>
<h1>Price reversals and execution delays under two benchmarks</h1>
<p>Zirun Nie · Qiuzhen College, Tsinghua University<br>Version 2.0 · 27 December 2026 · First posted 15 December 2026</p>
<nav aria-label="Paper files"><a href="paper.pdf">Paper (PDF)</a><a href="paper.tex">Source</a><a href="https://github.com/GhoulRabbit/slow-fills-rule-605/blob/v2.0/REPLICATION.md">Replication</a><a href="https://github.com/GhoulRabbit/slow-fills-rule-605/tree/v2.0">Repository</a><a href="#citation">Citation</a></nav>
</header>
<section>
<h2>Price improvement at two quotes</h2>
<p>A buy at $20.02 beats a national best offer of $20.03 and misses a displayed odd lot at $20.01. How often must such reversals occur when only aggregate execution reports are available?</p>
<p>In the October and November 2026 IBBD market-order reports, at least <strong>265.15 million</strong> and <strong>285.27 million</strong> shares move from improved to outside. The lower bounds are 28.25% and 29.02% of NBBO-improved volume. Displayed depth can be small. The figures measure a change of benchmark and do not quantify a realizable trading gain.</p>
</section>
<section>
<h2>Common execution-time cutoffs</h2>
<p>Can average improvements and shortfalls stay constant across time groups within each report cell? Keeping the full published clock constraints, the eight-bin test rejects constancy in 1,567 cells. In 55 of these, every split into two groups admits exact constancy.</p>
<div class="box">
<div class="controls">
<label>Sample<select id="sample"><option value="both">Both months</option><option value="202610">October</option><option value="202611">November</option></select></label>
<label>Groups<select id="groups"><option>2</option><option>3</option><option selected>4</option><option>5</option><option>6</option><option>7</option><option>8</option></select></label>
<label>Maximize<select id="goal"><option value="usd">Dollar discrepancy</option><option value="hit">Cells detected</option><option value="sharp">Sharp values</option></select></label>
</div>
<div aria-live="polite" aria-atomic="true">
<p id="cuts">1 s · 10 s · 300 s</p>
<div class="fig">
<span>Dollar discrepancy</span><b id="usd">$131,142.99</b><div class="track"><span id="usdbar"></span></div>
<span>Cells detected</span><b id="hit">1,500 / 1,567</b><div class="track"><span id="hitbar"></span></div>
<span>Sharp values</span><b id="sharp">1,406 / 1,567</b><div class="track"><span id="sharpbar"></span></div>
</div></div>
<p class="sub">Bars compare the chosen rule with all eight bins. A sharp value reproduces the full positive discrepancy for that cell. Dollar discrepancy counts reallocations of reported amounts across groups relative to proportional allocation.</p>
</div>
<p>With four groups across both months, moving the last cutoff from 300 to 30 seconds gives up $172.04 in the discrepancy bound and detects 59 additional cells.</p>
<p>The single-cell optimum has labels that rise weakly and then fall weakly in time. It can be found in polynomial time for a variable group budget. A common partition across cells gives an NP-complete decision problem already with two groups. The <a href="results/common_all.csv">full list of 4,140 partitions</a> covers the eight reported bins.</p>
</section>
<section>
<h2>Reporting reversal rates by order size</h2>
<p>The unresolved cumulative counts form a Lipschitz path once the public midpoints are subtracted. In November, four weighted combinations of adjacent prefix counts limit the worst error across eight cumulative rates to 2.596 percentage points. The best four direct prefix counts give 3.394 points. The paper establishes exact bounds for noisy measurements on a rooted tree.</p>
<p><a href="results/design.csv">Errors by budget and noise</a> · <a href="results/locations.csv">Exact weights</a> · <a href="results/bands.csv">Size bands</a></p>
</section>
<section>
<h2>Data and scope</h2>
<p>The study uses ordinary market-order cells in two <a href="https://www.interactivebrokers.com/en/general/about/IBKR-IBBD-Reports.php">Interactive Brokers Rule 605 reports</a>. It conditions on selected public fields under a divisible-share model with rounding intervals. Separate checks address the effective spread, execution quantities and sensitivity to time and price errors.</p>
<p><a href="sources.csv">Source manifest</a> · <a href="REPRODUCED.txt">Reproduction checks</a> · <a href="https://github.com/GhoulRabbit/slow-fills-rule-605/tree/v1.0">Version 1.0, Slow fills and prices outside the quote</a></p>
<p lang="zh-CN">美股 Rule 605 执行质量报告只公布了等待时间和成交价格分类的汇总数。引入零股报价后，有多少原本优于全国最佳买卖报价（NBBO）的成交转为劣价？各时间组的平均改善额和平均劣价额能否相同？本文给出反转股数的精确界，比较逐个单元选取时间分组与全体共用一套切点的效果，并研究按订单金额披露累计反转率的方法。</p>
</section>
<footer>
<h2 id="citation">Citation</h2>
<pre>Zirun Nie. Price reversals and execution delays under two benchmarks. Preprint, version 2.0, 27 December 2026. https://github.com/GhoulRabbit/slow-fills-rule-605/tree/v2.0</pre>
<p><a href="CITATION.cff">Citation file</a> · <a href="https://github.com/GhoulRabbit/slow-fills-rule-605/blob/v2.0/paper.pdf">Versioned PDF</a></p>
<p class="sub">The paper’s acknowledgment describes the author’s research choices and Astra’s work on the proofs, manuscript and replication.</p>
</footer>
</main>
<script>
"use strict";
const rows=__DATA__;
const el=id=>document.getElementById(id);
const count=new Intl.NumberFormat("en-US",{maximumFractionDigits:0});
const money=new Intl.NumberFormat("en-US",{style:"currency",currency:"USD"});
const labels=["0.1 ms","1 ms","10 ms","1 s","10 s","30 s","300 s"];
function render(){
 const [s,k,o]=["sample","groups","goal"].map(id=>el(id).value);
 const [p,usd,hit,sharp]=rows[s+"-"+k+"-"+o];
 const [,total,n]=rows[s+"-8-usd"];
 const cuts=labels.filter((_,i)=>p[i]!==p[i+1]);
 el("cuts").textContent=cuts.join(" · ");
 el("usd").textContent=money.format(usd);
 el("hit").textContent=count.format(hit)+" / "+count.format(n);
 el("sharp").textContent=count.format(sharp)+" / "+count.format(n);
 for(const [id,f] of [["usd",usd/total],["hit",hit/n],["sharp",sharp/n]])el(id+"bar").style.width=(100*f)+"%";
}
for(const id of ["sample","groups","goal"])el(id).addEventListener("change",render);
render();
</script>
</body>
</html>
'''
def generate(folder):
    data={}
    with (Path(folder)/'common.csv').open(encoding='ascii') as f:
        for x in DictReader(f):
            if x['groups']=='1':continue
            key='-'.join(x[j] for j in ('sample','groups','objective'))
            p=x['partition']
            assert p==''.join(sorted(p)) and len(set(p))==int(x['groups'])
            data[key]=[p,x['usd'],int(x['hit']),int(x['sharp'])]
    assert len(data)==3*7*3
    return TEMPLATE.replace('__DATA__',json.dumps(data,separators=(',',':'),sort_keys=True))

if __name__=='__main__':
    Path(sys.argv[2]).write_text(generate(sys.argv[1]),encoding='utf8',newline='\n')
