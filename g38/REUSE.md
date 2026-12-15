# Paying for correlated closures

## From support to an adaptive lower bound

Condition on the common lists on the [good event](PROOF.md), guest seeds for initial guests, signs, padding and fixed data. Keep the original product of the fresh draws. Regard the primary demands u (or u₁,u₂⁰) as the point inputs to an adaptive tree. Their joint distribution is a product, each marginal point mass ≤(1+δ²)/r. The actual second demand may be u₂¹=u₂⁰+p(G)−u₁. The tree may test polynomials for zero in all the primary coordinates, charging their total degrees along a path, at least one per test. Write D for the path budget. Allow S other bits of information, **including** arbitrary dependence of the choices of tests or output on the underlying free word addresses, their sums, or the realized branch beyond the tested coordinates. The leaf must identify the used closing addresses and their demand identities. Conditioning the primary inputs on what the other bits reveal would invalidate the product estimate.

For constant probability of one verified projection put k=floor(N/(2b¹⁶⁰)), or cN rounded down with c small in the one-choice anchored designs. Then

    S/k + log₂(1+D/k) ≥ b − O(log b).                              (4)

Select one qualifying demand in each of k distinct contributing packets by [support](SUPPORT.md). Union over ≤binom(L,k)3^k selections. For a fixed selection hold fixed every other primary input, leaving u in a single attempt, u₁ if the first demand was selected, and u₂⁰ for either second demand. The remaining inputs are independent, each selected closing word identifies the corresponding input exactly, even on the fed branch, and no support event was conditioned upon. Remove input infinities at once for O(L/r) loss.

For each padded side transcript of S bits fix the tree, including any coins. Order its successful leaves zero-child first. A representative input for each leaf is enough. Multiply the tests taking their nonzero branch on that path. Each product is nonzero there and zero at every earlier representative by the first divergence. These polynomials are linearly independent on the k points' product domain. After replacing ordinate squares by cubics their span has dimension ≤2^k binom(k+2D,k). Thus success is at most

    o(1) + binom(L,k) 3^k 2^(S+k) binom(k+2D,k) ((1+δ²)/r)^k.

This is the [G33 triangular argument](../g33/ADAPTIVE.md) with different independent inputs and fresh side information. It gives (4) since L/k=poly(b). At S=O(k log b), queries expanding at most N^d poly(b) degree each require at least rN/(N^d poly(b)) queries. At S=o(kb), polynomially many in N require d≥(1−o(1))ℓ. A branching computation directly on all the sampled addresses may easily exceed S. These bounds price expanded tests, with no Boolean edge implication.

## Simultaneous closures as a linear system

A separate model permits an arbitrary incidence schedule on reused components. Take M independent latent group elements u_i, each the sum of two fresh **full** words from the lists. Store the actual incidence vector A_i* of those words once and use it at every appearance. For example in (3) take h=4K+2 with fixed K≥1. At each test use K of the latent entries and one closing half from each side. Let A count the latent entries in the tests, B count shared closing halves, H give the signed tags, and z list the actual half sums. The simultaneous validity condition is

    A u + B z = H T + 1 κ,             κ=h(y+C)−X_D.              (5)

For fixed B and A, arbitrary z are permitted in the necessary tests below. Each chosen closing vertex must ultimately have an actual address and indexed incidence vector Z_i*. The reduced augmented matrix is

    [ A A* + B Z* + 1 c  |  H ],       c=D−h(P_C+Y).

Definitions must be reused consistently. Multiple address choices with the same physical sum but different incidences require separate vertices. This applies to any roles by using a single vertex per reused incidence, even a half used in both roles. The model also permits more general coefficients in (5) when the formal rows are the same linear combination, and each B row sum is the same nonzero field element. For the quantitative claims take the lists and public data independent of u, and the latent draws independent of random targets. A common offset depending on targets is harmless when canceled.

**Price of address choices.** For a family of at most 2^S templates, including postselected positions, and at most (2N)^D joint address options per template fixed before u, existence with rank A≥a has probability ≤

    2^S (2N)^D ((1+δ²)/r)^a.

Condition on all nonpivot u values and fix z, tags and offsets independently of u. A pivot minor determines a inputs. This proves the bound by union, even with arbitrary overlap between menus. Thus constant success requires S+D log₂(2N)≥a(b−O(1))−O(1). For a independent demands from the tested laws one may also use their primary inputs directly. Selecting k packets, one prospective demand per packet, costs log₂ binom(L,k)+k log₂ 3=O(k log b) at the preceding scales. With at most N^O(1) choices of a partial search per demand, fixed in advance, total extra log count is o(kb). A joint menu then needs (1−o(1))kℓ free slots. Even if choosing the edges of a graph over v≤N^O(1) closing halves costs v^(2k) options, choosing their actual addresses costs at most (2N)^(jv) options. It follows that v≥(2−o(1))k for independent demands. This last count allows a search to assign the closing halves to roles after seeing the answers. A tiny menu computed *from* the fresh data has to charge that dependence or use a different model.

**Price of rank beyond the reused halves.** Now remove every cap on the address choices. Let

    Δ = rank[B | A | H] − rank B.

Take independent uniform targets subject to the original exclusions. In a family of at most 2^S schedules specified before u and T, the probability some valid schedule has Δ≥d is at most

    (1+O(1/r)) 2^S ((1+δ²)/r)^d.

Indeed multiply (5) by a matrix whose rows span ker Bᵀ. It kills the constant as well. The remaining constraints on (u,T) have rank Δ. Pivot and use the independent marginal bounds before excluding zero and repeated targets. For fixed targets use Δ_A=rank[B|A]−rank B instead. Since 1 belongs to im B the rank of the entire reduced augmented matrix is at most rank B+Δ. At Δ=0 every row dependence of B is an **exact** dependence after reduction, including in the tags. This explains how a large number of verified closures can add zero independent constraints. The result bounds increments of rank. A tag projection could still lie in the remaining rows.

## Unrestricted postselection of short cycles

The following bound avoids paying a global S for choosing a graph. Use the bipartite half model with M≤N poly(b) latent entries and fixed K, with independent uniform targets as above. Choose all graph vertices, edges, roles within the two sides and labels after seeing everything. Fix 0<ε<1 and put g₀=floor((1−ε)ℓ/K). With high probability **every alternating cycle of length ≤g₀ contributes the zero reduced augmented row**, including parallel edges. This statement is uniform even over unseen possible closing vertices.

Along an even cycle the alternating sum kills B and constants. Any nonzero formal sum of A or H would give a nontrivial equation on (u,T), costing O(1/r). For length t only (4 M^K)^t label strings need to be counted. There is no factor for the choices of closing addresses because they canceled. Summing through g₀ costs r^(−ε+o(1)). When both sums are formally zero the actual A* and Z* terms vanish as well. For fixed T the same conclusion holds provided there is no nonzero alternating tag vector of that length annihilating T. For arbitrary fixed T the latent coefficients must still balance. For an unoriented graph the cancellation proof holds on even closed walks, including repetitions. The following sparsity estimate uses bipartiteness.

Process edges in any order, discarding an edge when it would close a cycle of length ≤g₀ in the kept graph. Each discarded reduced row is in the span of earlier rows. The remaining graph on v vertices has girth >g₀ and thus at most v(1+v^(1/t)) edges for t=floor(g₀/2)≥1. Indeed if it has e edges, repeatedly delete vertices of degree <e/v with this threshold held fixed. A nonempty subgraph remains for e>0. Its breadth-first tree through depth t has no repeated vertex and has at least (e/v−1)^t last-level vertices when e/v>1. This gives the estimate. If all cycles are generated by short ones, a spanning forest already spans the augmented rows. No deletion guarantee follows from keeping just that forest.

A full rectangle can be forced by combining two matched left contributions and two matched right contributions at a single tag. It gives four valid rows, at most three independent and no projected tag. Conversely a short arithmetic progression of positive targets permits the same rectangle with tags T₁,T₂,T₂,T₃ and T₁+T₃=2T₂. Equal latent incidences then cancel and the four rows project immediately. The [literal example](cycles38.py) builds the halves and all equations explicitly. This escape spends an exceptional target relation. It does not give one on typical independent inputs. Long cycles, value-dependent latent decompositions with different incidence records, and computations accessing entire fresh inputs remain outside different parts of these results.
