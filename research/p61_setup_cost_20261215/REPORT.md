# What one cold start costs in the interval model

The [population bound](../p61_interval_population_20261215/REPORT.md) starts with an accepted distribution. We now construct it from a finite list and separate the expected charge for a cold start from the charge after acceptance. An exact arithmetic control gives **11 units for setup and 5287/48 online**. These are synthetic prices. A verified P-61 solve and a matched Pollard rho timing remain open. [pcc:unverified]

**Which entries count?** Let $N$ count the raw positions, including repeats and zeros. Position $i$ has weight $0\le w_i\le W$, where $W$ is the common clipping bound. Write $Z=\sum_i w_i$. Propose a uniform position and keep it with probability $w_i/W$. Under the family hypotheses the mass bound gives $Z>0$. The constructed law has [pcc:unverified]

$$
\text{acceptance per test}=\frac{Z}{NW},\qquad
\text{mass of retained position }i=\frac{w_i}{Z}.
$$

The family lists each nonzero field element once, so $N=q-1$ for field size $q$. Different positions can induce identical records. For a label set of size $h$ put $x=\min(f_i,h)$, where $f_i$ counts signed letters. The [clipping rule](../p61_word_energy_20261215/Weights.lean) uses $w_i=J(x)^2/(x/2+z+1)$ with $J(x)=x(x-2)(x-4)(x-5)(x-6)(x-7)(x-8)$ and subtraction truncated at zero. Setting $x=h$ gives $W$. [pcc:unverified]

A zero costs proposal opportunities and contributes no online term. Positive occurrences keep their mass, rows and rates. Identical records share rates. The [induction](Preparation.lean) uses the full denominator even on a suffix of zero mass. It constructs the law as a mathematical object. An implementation must still sample it. [pcc:unverified]

**Rows and targets.** Opposite signed letters pair without fixed points. Thus the alphabet size $f_i$ is even and $n_i=f_i/2+z+1$ is integral for $z$ equal to zero or one. With $r$ the full curve order, there are exactly $r-1$ affine targets. A table listing $S_i$ of them has $S_i+1\le r$. A positive weight implies $S_i>0$. The model assigns hit probability $S_i/r$ to a uniform group draw. Infinity consumes a failed draw. The target set may strictly contain the restricted word image. Identifying it with actual successful queries is a separate obligation. [pcc:unverified]

**Cold setup.** Write $b$ for a one-time charge and $t$ for each setup test. The expected number of tests is $NW/Z\le 12$. Thus setup costs $b+tNW/Z$. The one-time fee is paid once even when the first proposal fails. [pcc:unverified]

## Retries and the online charge

Let $d$ price a draw and $a$ the additional witness work on a hit. A matrix trial costs $l$ and a verification costs $c$. For occurrence $i$ let $m_i,v_i$ be the respective conditional success probabilities, both at least one half. A matrix failure retries the matrix. A verification failure recollects the rows on the same retained occurrence. Under these fixed rates the [online mean](Families.lean) is [pcc:unverified]

$$
\frac{1}{Z}\sum_{i:w_i>0}
 \frac{w_i}{v_i}\left[n_i\left(d\frac{r}{S_i}+a\right)
  +\frac{l}{m_i}+c\right].
$$

**A check by first-step equations.** Use weights $(0,2,2,4)$ and cap 4. Each repeated entry has three rows and rates $(1/4,1/2,3/4)$ for hit, matrix and verification. The last has five rows and rates $(1/2,2/3,4/5)$. The fees $(b,t,d,a,l,c)$ are $(7,2,3,5,11,13)$. The [Rust control](checks.rs) solves the 19-state linear system for 19 reward columns in exact rationals. It checks every equation and compares the start values to the geometric formulas. [Lean](SetupChecks.lean) checks the retained law separately. The short row counts test accounting only. They cannot arise at positive clipped weight in the family. [pcc:unverified]

![Synthetic accounting control with retries](setup.png)

The [counts](checks.csv) are $73/8$ misses, $41/8$ hits, $109/48$ matrix trials and $31/24$ checks. Adding setup gives $5815/48$. Removing the zero lowers setup to 10 with no online change. Removing one duplicate and renormalizing leaves setup at 11 but changes the total to $4307/36$. Neither deletion preserves the cold mean. [pcc:unverified]

## What the family bound establishes

The [joint theorem](Synthesis.lean) uses one abstract arity-seven counting machine with a finite alphabet. Its bound on input length $n$ is $C\,2^{\lfloor n/42\rfloor}$. The P-61 encoding gives at most $512C$ steps **per framed query**. Neither the constant nor an elapsed time is supplied. The upstream [diagnostic](../p61_interval_rate_20261215/dependencies.log) distinguishes the admitted challenge from its proved solution. [pcc:unverified]

Fix the two parameters of the [price assumptions](../p61_interval_population_20261215/Charges.lean). A single $K$ then works for every admissible family with field size $q$ and label count $h\ge32$ satisfying $h^7\le q-1$ and $q<(h+1)^7$. The theorem also requires the signed family data, binary $z$, both Hasse estimates, [local splitting](../p61_last_coordinate_20261215/DERIVATION.md) and the supplied rates. The order bound $r\le256h^7$ uses at most two ordinates per abscissa. The two Hasse estimates enter the lift mean. [pcc:unverified]

There is an integer $U$ with $U^3\le Kq$ bounding the sum of setup and online means. The fixed-rate mean is a limit of finite expected charges with $b$ added separately. The same ceiling covers finite expected charges with permitted increases in matrix success and decreases in local prices. Individual runs may cost more. [pcc:unverified]

**What remains.** The prices allow dominating lists of frames, even empty lists. The shared clock alone gives no correspondence between a table and actual machine calls. The family permits general finite fields, while the counting interpretation requires a prime field. A complete result still needs the curve-specific table and sampling argument, local geometry, rank and verification guarantees, implementation costs and a cold comparison. The original [#5289](https://github.com/isogeny-labs/crypto/pull/5289) question remains separate. [pcc:unverified]

**Replay.** Keep the sibling directories together. With Git, Lean 4.35.0, Rust and GNU/Linux, run the following in this directory. The [script](replay.sh) checks hashes, revisions, arithmetic, compilation, axioms and kernel replay. No S3 access is needed. [pcc:unverified]

~~~sh
lake exe cache get
./replay.sh
~~~
