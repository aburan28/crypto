//! Render the conditional m8 coordinate-incidence route as an explanatory SVG.
//! The numbers are model arithmetic from REPORT.md, not measured run data.
use std::env;
use std::fs;

fn main() {
    let path = env::args().nth(1).expect("output SVG path");
    let svg = r###"<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="760" viewBox="0 0 1200 760" role="img" aria-labelledby="title desc">
<title id="title">Conditional m8 Dickson coordinate-incidence route</title>
<desc id="desc">A factor base makes signed two-point lists. A missing output-sensitive Dickson incidence oracle filters two translated four-sum sides, which meet at a full elliptic point. The selected M61 B=16384 model has 136.9 million pair-list entries and about 69.8 million raw filter outputs per side.</desc>
<defs>
  <marker id="arrow" markerWidth="10" markerHeight="10" refX="8" refY="5" orient="auto"><path d="M0 0L10 5L0 10Z" fill="#354a67"/></marker>
  <style>
    .bg{fill:#f7f9fc}.title{font:700 27px sans-serif;fill:#17243a}.sub{font:16px sans-serif;fill:#3a4e69}
    .box{fill:#fff;stroke:#879bb2;stroke-width:2;rx:12}.missing{fill:#fff3d5;stroke:#a66a00;stroke-width:3;stroke-dasharray:9 6;rx:12}
    .head{font:700 19px sans-serif;fill:#17243a}.detail{font:15px sans-serif;fill:#344760}.small{font:13px sans-serif;fill:#50627b}
    .line{fill:none;stroke:#354a67;stroke-width:2.5;marker-end:url(#arrow)}.band{fill:#e9f0f8;rx:10}
  </style>
</defs>
<rect class="bg" width="1200" height="760"/>
<text class="title" x="42" y="50">Conditional m8 Dickson incidence route</text>
<text class="sub" x="42" y="77">E40 / M61; B = 16,384; L = 8,275 rational x columns. All counts below are uniform-model arithmetic.</text>

<rect class="box" x="42" y="114" width="277" height="124"/>
<text class="head" x="62" y="146">Signed factor base</text>
<text class="detail" x="62" y="177">L = 8,275 columns; both signs</text>
<text class="detail" x="62" y="202">n = 4 C(L,2) = 136.9m pairs</text>
<path class="line" d="M319 176H377"/>

<rect class="missing" x="378" y="113" width="390" height="125"/>
<text class="head" x="398" y="146">Missing Report_T oracle</text>
<text class="detail" x="398" y="177">A+B in T_K; Q-C-D in T_K</text>
<text class="detail" x="398" y="202">O~(n + hits), including Q shift</text>
<path class="line" d="M768 176H825"/>

<rect class="box" x="826" y="114" width="330" height="124"/>
<text class="head" x="846" y="146">Exact point intersection</text>
<text class="detail" x="846" y="177">Disjoint eight labels; signs replayed</text>
<text class="detail" x="846" y="202">Known-log rows, then target Q</text>

<path class="line" d="M991 238V277"/>
<rect class="box" x="826" y="278" width="330" height="100"/>
<text class="head" x="846" y="310">Rank, solve, descend</text>
<text class="detail" x="846" y="339">All remain unmeasured obligations</text>

<rect class="band" x="42" y="278" width="720" height="102"/>
<text class="head" x="62" y="309">Finite model at the best listed base</text>
<text class="detail" x="62" y="339">K = 2^33; raw hits about 69.8m per side</text>
<text class="small" x="62" y="360">Pair list alone: 2.04 GiB at 16 bytes per point, before labels or indices.</text>

<text class="head" x="42" y="437">Modelled n + sixfold raw hits per side</text>
<text class="small" x="42" y="462">Filter K is chosen at the first dyadic size with at least L expected directed incidences; no rank guarantee.</text>
<rect x="190" y="490" width="904" height="37" rx="6" fill="#b8c9dc"/><text class="detail" x="42" y="515">B 4,096</text><text class="detail" x="958" y="515">4,150m</text>
<rect x="190" y="541" width="123" height="37" rx="6" fill="#b8c9dc"/><text class="detail" x="42" y="566">B 8,192</text><text class="detail" x="328" y="566">567m</text>
<rect x="190" y="592" width="45" height="37" rx="6" fill="#288b7a"/><text class="detail" x="42" y="617">B 16,384</text><text class="detail" x="248" y="617">207m</text>
<rect x="190" y="643" width="121" height="37" rx="6" fill="#b8c9dc"/><text class="detail" x="42" y="668">B 32,768</text><text class="detail" x="326" y="668">555m</text>
<text class="small" x="42" y="722">Explanatory visual only. The oracle has not been built; the toy target-index control is unrun (checkpoint gate blocked).</text>
</svg>"###;
    fs::write(path, svg).expect("write SVG");
}
