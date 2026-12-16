# What does a rejected P-61 model cost?

15 December 2026 · [PR #8407](https://github.com/isogeny-labs/crypto/pull/8407) · [Proof map](PROOF_MAP.md) · [pcc:unverified]

**A candidate with no chance of selection can still change the cold cost.** Setup samples the full population. Online work samples the distribution conditional on acceptance. The distinction matters when those two populations have different sizes. [pcc:unverified]

The [population estimates](../p61_interval_moments_20261215/REPORT.md) kept every candidate. The [retry model](../p61_interval_flow_20261215/REPORT.md) required a positive hit rate for every online model. We connect them by constructing a cost account for each candidate, including an empty online account for each zero weight. The expected charges sum to the value of the event model. [pcc:unverified]

![Dropping the rejected candidate before computing setup would give 582 instead of 585. All costs in this illustration are artificial.](population.png)

[Control data and proofs](Controls.lean) · [Source diagram](population.svg) · [pcc:unverified]

**What this establishes.** The [family theorem](Charges.lean#L103) now derives one cube-root cost bound from population inequalities, a fixed counting rate and local work bounds. It no longer needs a supplied cost book or separate bounds on the five expected phase totals. Applying those remaining assumptions to a real program is still open. [pcc:unverified]

## The two populations

Fix $h\ge32$ and a nonempty list of $N$ candidates. Write $z$ for the indicator of lifts at zero and $f_i$ for the signed nonzero lift count. The [interval model](../p61_interval_m7_20261215/REPORT.md) uses
$$
n(f)=f/2+z+1,\qquad J(f)=\prod_{j\in\{0,2,4,5,6,7,8\}}(f-j)
$$
for the active branch $f>8$, with $J$ set to zero otherwise. Set $W(f)=J(f)^2/n(f)$ and $W_*=W(h)$. The intended selection weight is $w_i=W(\min(f_i,h))$. The Lean theorem uses the sufficient inequalities below and the earlier [Fits](../p61_interval_moments_20261215/Moments.lean#L108) conditions. It does not require equality to this formula at every small $f_i$. [pcc:unverified]

For uniform proposals, accept occurrence $i$ with probability $w_i/W_*$. Put $D=\sum_i w_i$. The overall acceptance probability $\alpha$ and the conditional mass $\pi_i$ of a retained occurrence satisfy
$$
\alpha N W_* = D,\qquad
\pi_i=w_i/D,\qquad
\alpha\pi_i=\frac{1}{N}\frac{w_i}{W_*}.
$$
Both $D$ and $W_*$ are positive under the [hypotheses](Population.lean#L222). The first-moment inequality $\sum_i f_i\ge119hN/120$ yields $1/\alpha\le12$ via [#8400](../p61_interval_moments_20261215/REPORT.md). The [individual coin check](Population.lean#L279) also needs $0\le w_i\le W_*$. The aggregate acceptance alone cannot guarantee this. [pcc:unverified]

**Positive weights.** Let $S_i$ count successful targets, $r$ be the group order and $s_i=S_i/r$. The supplied collision estimate implies $S_i>0$ on positive weight. Hence $1/s_i=r/S_i$. Each positive occurrence enters the online list once with its original multiplicity and row count. Equal entries can have separate probability mass. [pcc:unverified]

**Zero weights.** Keep a record with mass zero, the original row count and empty online accounts. Its formal wait field is $r/S_i$ to match the earlier list type. Lean defines division by zero as zero. No cancellation occurs here and no actual draw uses that field. Each such candidate still counts in $N$. [pcc:unverified]

## From trial rates to the full cost

Let $F$ be the initial charge, $t$ the price per setup trial, $d$ the base price per draw and $e$ the extra price per hit. Let $m$ price one matrix attempt and $q$ one verification. For a retained model use $b_i$ for the matrix success rate and $v_i$ for the final exit rate. Verification failure restarts collection on that same model. Put $B_i=\pi_i/v_i$. [pcc:unverified]

| Phase | Expected starts | Expected exits | Price per start | Extra per exit |
|---|---:|---:|---:|---:|
| Setup, all candidates | $1/\alpha$ | $1$ | $t$ | $0$ |
| Draws on $i$ | $n_iB_i/s_i$ | $n_iB_i$ | $d$ | $e$ |
| Matrix on $i$ | $B_i/b_i$ | $B_i$ | $m$ | $0$ |
| Verification on $i$ | $B_i$ | $\pi_i$ | $q$ | $0$ |

For each row with starts $a$, exits $x$, base $d'$ and extra $e'$, the [account](Population.lean#L20) charges $(a-x)d'$ on failures and $x(d'+e')$ on exits. The sum is $ad'+xe'$. These are assigned prices. Equating them to actual conditional machine costs would require an additional argument. [pcc:unverified]

The corresponding event price per draw is $d+s_i e$. Dividing by $s_i$ gives $d/s_i+e$. [Adding the accounts](Population.lean#L264) gives
$$
F+\frac t\alpha+
\sum_{i:w_i>0}\frac{\pi_i}{v_i}
  \left[n_i\left(\frac d{s_i}+e\right)+\frac m{b_i}+q\right].
$$
The first two terms are paid before online work starts. This is the exact expected charge at fixed rates. [pcc:unverified]

The earlier trial bounds require $b_i,v_i\ge1/2$. If matrix probabilities can change with the history but stay above $b_i$, the expression bounds each finite prefix satisfying [Flow.Prefix](../p61_interval_flow_20261215/Flow.lean#L386). Other probabilities stay fixed, and the actual local mean prices must fit the assigned prices. The existence of one consistent execution with these properties remains an external condition. [pcc:unverified]

## From encoded lengths to a common bound

Take $h^7\le p<(h+1)^7$, $L$ the binary width of $p$ and $H=h+1$. Write $P_k=(L+1)^k$. The external premise is a single function $T$ bounding a count at each full encoded length, with one constant $C$ such that
$$\forall \ell,\qquad T(\ell)\le C\,2^{\lfloor\ell/42\rfloor}.$$
The [pinned statement](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L109_CountChallenge.lean) and [separate proof](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Final.lean) motivate this premise at fixed arity. This project does not import that proof. [pcc:unverified]

A [frame](Charges.lean#L7) contains four reduced integers and a prefix length bounded by $7(\operatorname{width}(H)+1)$. Its full length counts the five integer widths including $p$, five separators and the prefix. The [length theorem](../p61_interval_expectation_20261215/Interval.lean#L74) in #8397 gives $T(\ell)\le2CH$ for each frame. No monotonicity assumption is needed. A list of at most one plus the maximum prefix length has at most $21(L+1)$ entries. [pcc:unverified]

For each of $d,e$ separately require a bounding list with price at most
$$ A\left(H+\sum_{\ell\ {\rm in\ list}}T(\ell)\right)P_k .$$
Empty lists and repetitions are allowed. It is enough to exhibit a dominating list. The records provide no trace validation. In particular these two independent caps do not establish the number of calls. The [bound](Charges.lean#L45) on either price becomes $(A+42AC)H P_{k+1}$. Require $t\le AHP_k$ and $F,m,q\le AH^2P_k$. [pcc:unverified]

Together with the population conditions this gives the local prices used in [the book proof](Population.lean#L310). The earlier growth theorem absorbs the fixed polynomial factor. For fixed $k,A,T$ satisfying the rate there is one $K$ such that for every allowed input an integer $U$ bounds the fixed expected charge and every permitted finite prefix, with $U^3\le Kp$. This order of quantifiers allows an unknown $C$ and $K$. [pcc:unverified]

## What the controls distinguish

The [fixtures](Controls.lean) use $h=32$, $z=1$ and $p=r=2^{35}$ as arithmetic sizes. These are synthetic records, with no primality or curve interpretation. The empty candidate has $f=S=w=0$. The high candidate has $f=64$, $n=34$, $S=r/2$ and $w=W_*$. A middle candidate has $f=32$, $n=18$, the same $S$ and the same $w$. Both active candidates use $5040 f^7$ as the collision allowance with zero residual. [pcc:unverified]

Set $(F,t,d,e,m,q)=(1,3,2,4,5,7)$. The high candidate uses $b=v=1/2$. The middle candidate uses $b=v=1$. Both have $s=1/2$. The online charge is 578 on the high candidate and 156 on the middle one. [pcc:unverified]

| Full list | Expected setup trials | Online mean | Total with startup |
|---|---:|---:|---:|
| Empty, high | 2 | 578 | 585 |
| Empty, high, middle, middle | $4/3$ | $890/3$ | $905/3$ |

**Removing a rejection.** With only the high model in the accepted list, verification is entered twice, matrix trials four times and draws 136 times in expectation. There are 68 retained hits. Charging setup only once gives 582 and violates the acceptance equation. **Removing a repeated entry** in the second list instead gives $745/2$ and changes both terms. [pcc:unverified]

**Oversized coin.** An artificial $f=28$ record uses twice the top weight. This sits below the range where Fits requires equality. With one empty and two high entries the aggregate acceptance is one. The individual coin has value two and fails the cap. The [negative example](Controls.lean#L114) tests this logical distinction only. [pcc:unverified]

**Frame boundary.** With $T=1$, $A=1$, $k=0$, the overhead is 33. The two original prices fit even an empty list. A separate [boundary test](Controls.lean#L151) uses 50 copies of a 98-bit record to reach 83. It excludes 84 for every permitted list. Unit cost is a test input. [pcc:unverified]

## What remains for P-61

The [specialization](Charges.lean#L115) uses $p=2^{61}-1$, $h=420$, $z=1$ and supplied order $r=2305843010027268529$. The following obligations determine whether the family bound applies to the proposed interval calculation. [pcc:unverified]

- **Population.** The [input type](Population.lean#L222) requires the lift mean, the weight identities and caps, and local collision and coverage inequalities. It also requires $r\le256h^7$ and an unweighted mean residual at most $R\le28\cdot4^7h^7$. These geometric premises still need separate justification. [pcc:unverified]
- **Probability.** Show that uniform proposals and conditional transitions match the record, including the matrix floor and the verification rule. For the [identity-miss formula](../p61_interval_flow_20261215/Adaptive.lean#L159) also require $S_i\le r-1$. The present cost theorem allows $S_i=r$. [pcc:unverified]
- **Work.** Supply a correct count implementation and charge all costs, including one-time construction, setup retries, misses, prefixes, witness replay, relation handling, matrix trials and verification. Validate the length and simulation bounds on that implementation. [pcc:unverified]

The [literal branch study](../p61_interval_cost_20261215/REPORT.md) reports a lower bound above $3.77\cdot10^{30}$ source steps per call for the specified proof program. The interval estimate from [#8400](../p61_interval_moments_20261215/REPORT.md) and [#8402](../p61_excluded_fibers_20261215/REPORT.md) remains 971,057 to 65,988,417 expected calls under their assumptions. Neither quantity measures wall time. The [original Dickson question](https://github.com/isogeny-labs/crypto/pull/5289) and a verified cold comparison against matched Pollard rho remain open. [pcc:unverified]

**Offline reproduction.** Use Lean 4.35.0, Bash, GNU tools and the [pinned inputs](sources.sha256). Run these commands in the study directory. No S3 or network is needed. [pcc:unverified]

~~~sh
sha256sum -c SHA256SUMS
./replay.sh --fresh
~~~

[Audit](audit.log) · [Axiom output](axioms.log) · [Replay](replay.sh) · [Report renderer](render.sh) · [pcc:unverified]
