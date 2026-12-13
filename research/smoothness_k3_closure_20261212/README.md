# How far can two simultaneous changes take a K3 dictionary?

[Report and chart](REPORT.pdf) · [Traversal](closure.rs) · [Layer costs](records/layers.tsv) · [Class frequencies](records/frequency.tsv) · [Replay](replay.sh)

**Exactly 2,288,496 feasible dictionaries of size 34 are reachable from the first signed repair by changing one or two classes at a time.** A cover of size at most 33 must introduce at least three new classes relative to every one of them. In particular a cover of size 33 shares at most 30 classes with any vertex. The global minimum stays **28–34**. [pcc:unverified]

## Scope

The [signed repairs](../smoothness_k3_partition_20261212/records/signed.txt) and [support reconstruction](../smoothness_k3_top_20261212/check.rs) use 272 signed factors, 5,504 free genuine triple classes through height 14 and no genuine pair additions. Pay once per height-16 class up to sign across all fibres. Retain the original minimum lift heights, all signs and ties, and words of up to two letters with repetition. The 2,728 minimizing labels for 4,274 targets form 2,137 residual orbits. All 386,926 singleton and 356,240 joint supports enter the traversal. Fixed points, infinity, singular fibres and nonimages remain separate. There is no filter on the 176 forced choices or either mixed-count case. [pcc:unverified]

The [count restrictions](../smoothness_k3_frontier_20261212/) still apply if a size-28 cover exists. With [13 on fixture 8](../smoothness_k3_eight_min_20261212/) and zero on fixtures 5 and 7, the sum over resolved fixtures with separate dictionaries stays 41–47. Fixtures 1, 2, 3 and 6 remain unresolved. No general smoothness or speed claim follows. [pcc:unverified]

## Exhausting the exits

Start from the first repair and close under every feasible single swap. This reproduces the [prior component](../smoothness_k3_exchanges_20261212/) of 1,002,144 vertices. From each new layer collect all previously unseen destinations of simultaneous exchanges of two classes for two. Close those under single swaps and repeat until there are no exits. A vertex in layer d requires at least d simultaneous moves when single swaps are free. [pcc:unverified]

Let D be a visited dictionary and let an exit remove p and q and insert x and y. The dictionary obtained by dropping p alone and inserting both newcomers contains the destination. So the pair repairs every row lost by removing p. The same holds for q. If x alone repairs the loss of p, the path through D without p plus x reaches the destination by two valid single swaps. It cannot be a new exit. The other three combinations work the same way.

For each deletion use the [profile pricer](../smoothness_k3_exchanges_20261212/exchange.rs) to enumerate all single repairs and every pair that repairs the loss with neither member sufficient alone. This includes genuine joint hits. Profiles depend only on the deleted slot, its lost rows and surviving potential partners on those rows. The [build script](build.sh) reuses the original reader, pricer and tests. [pcc:unverified]

For each candidate incoming pair mark all old classes it can repair in some profile. Two marks must co-occur in some dictionary of this layer. This first filter may combine evidence from different dictionaries. The traversal next requires both marks from deletions in the same vertex. For each remaining unseen destination the reader recomputes coverage from scratch using singleton bitsets and joint edges with both ends present. All accepted states are checked again using incident supports when dequeued.

## Why the size-33 obstruction extends

Every deletion loses coverage. A smaller cover obtained with no newcomer would permit a deletion. One newcomer would permit a single swap followed by a deletion. Both are excluded throughout the component. With two newcomers at least three old classes must be dropped. Neither newcomer alone can repair any such deletion, since that swap would leave at most one newcomer relative to the next vertex. Thus the same irredundant pair must appear at least three times in one vertex. The traversal stops with an error if it encounters a third occurrence. None occurred. [pcc:unverified]

## Checks and costs

The [ten layers](records/layers.tsv) contain 111,202,464 directed single swaps and 77,808,864 deletion tests. Of 64,510,416 double matches, 54,437,136 required direct checks. There were 3,074,016 valid directed exits to 689,040 distinct seeds for later layers. The exit count omits moves within or back to already known layers. [pcc:unverified]

An [independent stream reader](orbits.rs) checks sorted unique vertices and the [support reflection](../smoothness_k3_frontier_20261212/reflection.rs). All vertices occur in [two-element orbits](records/orbits.tsv). Every reflected class pair has equal frequency. Of the 454 classes used, eight occur at every vertex, including both endpoints of forced choice 15. This is a property of this component only. [pcc:unverified]

Run `bash replay.sh` here with the [earlier dependencies](../smoothness_k3_frontier_20261212/README.md). The default reconstructs the earlier inputs. Use a fresh `EXPORT_DIR` to keep the results or set `PRIOR_DIR` to the absolute path of a regenerated frontier export. The sorted binary output concatenates 34 little-endian unsigned 16-bit IDs per dictionary. Compare its [digest](EXPORTS.sha256) and all ledgers. [pcc:unverified]

The first traversal took 373.2 seconds. The overflow-checked comparison took 464.4 seconds and produced an identical 155,617,728-byte stream. The separate orbit check took 2.8 seconds on the second stream. These measurements exclude compilation and prior studies. Seven tests cover the inherited profile logic, a graph edge crossing machine words, a necessary joint insertion and malformed binary inputs. [pcc:unverified]

The [session log](../../docs/session-logs/2026-12-12.md) includes separate numerical pilots. Lean and research-kb MCP were unavailable.
