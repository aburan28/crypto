# How many signed collisions fit at one parameter?

**At most 8,192 projected events can share an ordered label tuple and a parameter.** This bound needs no polynomial factorization. Two facts used as assumptions in [the earlier argument](../p61_last_coordinate_20261215/Slots.lean) now follow from the [interval tables](../p61_interval_targets_20261215/TargetFamily.lean). The two seven-term sums agree on one curve, and a point determines its final signed letter when the label is fixed. [pcc:unverified]

![The seven left signs and six right signs determine the event.](scale.png)

**What we count.** Each event comes from two ordered words with the same restricted table output. Remove pairs whose fourteen positions, with the right word negated, admit a complete matching into opposite letters. Fix all fourteen labels and the parameter $a$. Keep both lists of normalized ordinates. Count distinct projected events once even when they have several representatives. [pcc:unverified]

**Why thirteen signs suffice.** For a fixed label $X$, a normalized ordinate $y$ satisfies $y^2=(aX)^3+A(aX)+B$. Choose one event as a reference in a nonempty sample. At each position the ordinate is the reference value or its negative. Equality of the first thirteen choices gives equality of the corresponding thirteen points. Cancel the first six right points from the common sum. The final label is fixed, and the final point determines the ordinate. This proves the [injection](LocalInput.lean) into $2^{13}$ possibilities, even if a choice equals its negative. [pcc:unverified]

## What happens when the scale changes?

Let $E$ be the original curve with coefficients $A,B$ and $E_u$ the curve with coefficients $u^4 A,u^6 B$, for $u\ne 0$. The [inverse scaling map](ScaleLaw.lean) sends infinity to infinity and sends affine points by [pcc:unverified]

$$
D_u(X,Y)=(X/u^2,Y/u^3),\qquad a=1/u^2.
$$

The proof checks secants, tangents, opposite points and infinity. The slope on the scaled curve is divided by $u$. For an allowed word its seven-term sum therefore maps to the sum of its normalized letters on $E$. A letter with label $X$ and normalized ordinate $y$ represents the point $(aX,y)$. [pcc:unverified]

Equal outputs in a restricted table give [equal sums](../p61_interval_targets_20261215/TrueCollisions.lean) on $E_u$. Take any representative of a projected event. Apply $D_u$ to its equality. Both sides now depend only on the projected data. The argument needs no preferred choice between $u$ and $-u$. Moreover, normalization commutes with negating an ordinate and is injective at the chosen scale. Any opposite pairing after projection would lift back to the original pair. The [transfer proof](Transfer.lean) therefore preserves the exclusion of fully paired events. [pcc:unverified]

**Scope.** The field has prime order $p$. The interval is $1,\ldots,h$ with $h\ge32$, $h^7\le p-1$ and $p<(h+1)^7$. The table construction assumes an elliptic curve, an affine seed for default values, $B\ne0$ and a root-free cubic in the base field. The bound concerns the restricted words used for the coverage argument. Other words can witness acceptance by the full count. [pcc:unverified]

**Across parameters.** Write $N_i$ for the number of distinct parameters appearing for label tuple $i$. Summing the individual bounds gives at most $8192N_i$ events. A bound on the number of scales above each parameter does not bound $N_i$. For example, $N_i\le14$ would suffice for the previous target of $114688$. We have no proof of that restriction and the multiplicity argument does not require it. [pcc:unverified]

## Remaining hypotheses and independent checks

The [local input](LocalInput.lean) requires one nonzero prefix form per label tuple with the prescribed degree limits. At each occupied parameter it requires a product of 4,096 linear factors matching the shifted form modulo $(X-a)^{4096}$. The number of permanent factors must equal the trailing degree $k$. Every event must select a factor that vanishes at $a$ and is outside this permanent set. [pcc:unverified]

**Conditional conclusion.** With these data, the existing root multiplicity proof gives at most $2(57344-k)$ events over all parameters for the tuple. We supply the group interpretation and the two group proofs. Constructing the forms and proving these local factor properties remain open. In particular, excluding a complete pairing does not by itself classify permanent factors. The population consequence also takes two Hasse estimates and a rate record. [pcc:unverified]

**Arithmetic controls.** The [Rust program](controls.rs) enumerates every affine root on each scaled curve for all nonzero scales. Independent enumeration on the original curve checks the inverse, signs and recovery of the letter at fixed parameter. The last column counts failures of the intentionally wrong ordinate $Y/u^2$. [pcc:unverified]

| $(p,A,B)$ | Scaled roots | Sign fixed | Wrong power fails |
|:---------:|-------------:|-----------:|------------------:|
| $(7,1,1)$ | 24 | 0 | 16 |
| $(13,1,1)$ | 204 | 12 | 160 |
| $(13,6,6)$ | 180 | 36 | 120 |
| **Total** | **408** | **48** | **296** |

The [controls](controls.csv) include zero ordinates deliberately. These small curves test coordinate identities outside the large interval hypotheses. Lean checks the addition law and the event bound. No timing or P-61 extrapolation enters either check. [pcc:unverified]

**Replay.** Keep sibling directories together. Use Lean 4.35.0, Git, Rust and GNU/Linux. Public dependencies suffice. The [proof map](PROOF_MAP.md) explains the trust checks. Run the following in this directory. [pcc:unverified]

~~~sh
lake exe cache get
./replay.sh
~~~
