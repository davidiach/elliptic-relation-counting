# Entropy-sensitive exact simulation of nondeterministic computations

29 November 2026. Research follow-up to Carmen Strassle and Bernardo Subercaseaux, [Simulating Nondeterministic Turing Machines in Subexponential Deterministic Time, arXiv:2611.11832v1](https://arxiv.org/abs/2611.11832v1), and the public proof of the Boolean tensor-contraction theorem in OpenAI's October 25, 2026 manuscript. Repository main reviewed at `83492bad3b3770218534683ea69f260022a43780`.

**Scope and assurance.** The direct epoch compiler, canonical state codecs, exact coefficient packing and interface-size lower bound below are elementary unconditional statements. The fast simulation and weighted-contraction bounds inherit the correctness of the public contraction recursion, with its resource inequalities rechecked under explicitly modified parameters. This is a proof-level extension, not a black-box application of Theorem D.1 outside its statement, and not an independent validation of the ETH refutation or of a formal proof export. We do not improve unrestricted NTIME simulation, prove a generic small-entropy memory invariant, or establish a new discrete-logarithm result. Independent proof and priority review remain outstanding. All tests are synthetic computation or finite-network controls.

## Abstract

A time-based Cook–Levin reduction charges for tape data even when successive local computations share only a small amount of information. We give a direct, parsimonious compiler for ordinary multitape nondeterministic machines using overlapping three-block windows. Reused block states can be encoded by any supplied injective, efficiently decodable codec; initialization and dead final writes require no shared memory wires. Sparse-change codecs and exact variation profiles give entropy-sensitive interface bounds.

To use these interfaces for exact counting, we extend the resource analysis of the public contraction recursion: arbitrary original entry-evaluation time is charged multiplicatively, the maximum degree may be any fixed sublinear power, the initial modulus may have s^(1+eta) bits for a fixed eta>0, and polynomial arithmetic length is charged explicitly. A signed binary-polynomial encoding then yields exact integer-weighted contraction and marked generating functions with polynomial-bit input coefficients at the same subexponential wire exponent. For a fixed multitape machine whose reused length-b windows have at most k changed cells per transmitted block at the specified epoch scale, this gives a polynomial-space exact accepting-path count in time

    poly(T) * 2^O(sqrt(T(k+1)) (log T)^(1/4))

for k<=T^kappa, any fixed kappa<1, conditional on the public recursion. It also yields the complete distribution of the number of binary choices made on accepting paths. The sparse-interface promise is essential.

## 1. Source-pinned contraction extension

Use the public source at OpenAI/math commit `3344da59991ed94f9ba711217b29c1d760badfa6`:

- [Theorem statement and network interface](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex).
- [Contraction proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex). Below, line references and equation labels refer to this exact 620-line proof file.

We use log base two; constants may depend on fixed exponents and the fixed linear edge and polynomial vertex bounds. Define

    B(P,ell) = (Z / 2^P Z)[V] / (V^ell).

### Theorem 1 (entry-oracle, precision and degree extension)

Assume the correctness of the source contraction recursion, including its packing, deformation, integral evaluation, tapered Hermite recovery and child-network identities. Fix 0<delta<1. Choose a fixed rational

    epsilon = min(1/(128*1024), delta/192, (1-delta)/8),
    eta = epsilon/2.

Let a bipartite Boolean network have O(s) edges, at most poly(s) vertices, maximum degree at most ceil(s^(1-delta)), and tensor entries in B(P0,ell), with 1<=P0<=s^(1+eta). Here ell>=1 is a numeric parameter; work polynomial in ell is charged, not merely work polynomial in its bit length. Original entry routines, supplied by descriptions of total length L_desc, take at most tau bit operations and S_entry working bits each (including evaluation at their creation precision and writing the entry). Then the contraction can be computed in

    (1+tau) * (s+ell+L_desc)^O(1) * 2^O(s/sqrt(log s))

bit operations, with working space

    S_entry + (s+ell+L_desc)^O(1).

A fixed finite range of small s is handled by direct summation. The bound is uniform in P0, ell and the entry descriptions; the constants are not claimed practical. The choice delta=1/10 permits the degree guard in the stated original theorem.

### Proof of the changed estimates

No change to the algebraic recursion is made. Use the source's symbols lambda=ceil(log s), r=64, H=ceil(s/floor(sqrt(lambda))), u_d=floor(epsilon lambda/2^d), a_d=2 sum_{j<=d} u_j, L_pack=2^a, D_arr=r^(2a), and replace its degree cap by Delta=ceil(s^(1-delta)). A child has fewer than M/8 edges under the packet construction. Consequently every active path has

    H < M <= C s 8^(-d),
    d <= (log lambda)/6 + O_C(1),
    u_d = Theta_C(lambda/2^d) >= lambda^(4/5)

for sufficiently large s, with constants also depending on epsilon. Floors are absorbed since the last displayed lower bound tends to infinity. The source uses these estimates in its equation tensor-parameter-bounds (lines 79–112). As a_d<=4 epsilon lambda, the three packing inequalities still hold:

    2 D_arr^2 Delta = O(s^(1-delta+96 epsilon)) = o(H),
    L_pack D_arr = O(s^(52 epsilon)) = o(H),
    2 L_pack <= Delta eventually.

Indeed 96 epsilon<=delta/2, 52 epsilon<1, and 4 epsilon<1-delta. The original smallness bounds L_pack,D_arr<=s^(1/1000) remain valid eventually. Thus the packing proof still applies; every new packet tensor has at most 2 L_pack ports, while retained degrees are unchanged. The interpolation polynomial degree M(2 L_pack-1) remains below s^4, so the same degree-4 lambda unramified extension supplies the interpolation points.

The source's Hermite lemma (lines 250–268) gives child precision

    p_t = p + 8 h D_t + 8 M(a+1),   h=ceil(3M/u)<=4M/u,
    D_t = 2^(a-i), i=v2(t)<u

at every retained node. It allows every positive p, not just p=O(s). Replace the first inequality in tensor-precision-bound (lines 348–368) by

    p <= P0 + s lambda^O(1) 2^(a_(d-1)),

where a_(-1)=0. This follows exactly as in the source by summing earlier precision increments, since M<=Cs, D_t<=2^a, and there are O(log lambda) ancestors. At any active node,

    D_t >= 2^(a_(d-1)+u_d),
    D_t >= 2^u_0.

For the second inequality, at d=0 use a_0=2u_0; for d>=1 use a_(d-1)>=2u_0. Since M>H and u_d<=lambda,

    P0 / (M D_t/u_d)
      <= O(lambda^(3/2) s^eta 2^(-u_0))
      = o(1).

Here u_0=floor(epsilon lambda) and eta=epsilon/2. The inherited term is absorbed as in the source because 2^u_d dominates any fixed power of lambda. The additive 8M(a+1) is also absorbed. We obtain exactly the second precision estimate needed there:

    p_t = O(M D_t/u_d).

All precisions remain polynomial in s. In particular, even P0=s log^c(s) for any fixed c is admissible eventually. This argument is asymptotic; the finite-parameter verifier includes conservative root-precision comparisons that fail at smaller scales.

The weighted mode budget (tensor-mode-budget, lines 443–476) and its partition count now give exp(O(sqrt(M p_t/D_t)))=exp(O(M/sqrt(u_d))) as before. Multiplying child counts down the O(log lambda) levels gives

    exp(O(s/sqrt(lambda)))   total calls,

because at depth d the exponent is O((s/sqrt(lambda)) (sqrt(2)/8)^d), plus polynomial branching factors. This geometric sum is unchanged by the new initial precision. No assumption on the numerical values of the input tensors was used.

The other change is an explicit accounting of entry calls and polynomial length. The source's coefficient ring arithmetic (lines 8–72) uses the bases of the unramified extension and truncated polynomial ring; it is polynomial in s,p,ell. Hermite recovery operates by scalar multipliers and coefficientwise exact division, and interpolation is in the deformation variable T, whose degree is independent of ell (lines 250–345). Its common denominators depend on the scalar nodes, not on ell. The same arithmetic and correctness identities hold for arbitrary finite positive ell, charging numeric ell. No nonunit polynomial is inverted in the V ring. In particular larger ell changes polynomial arithmetic and storage factors, not the packet count or interpolation degrees.

At a leaf at most 2^H assignments are summed. Each newly created packet entry is evaluated by the source's direct enumeration in exp(O(L_pack log s)) time with polynomial working space, times polynomial arithmetic overhead. This cost is exp(o(s/sqrt(log s))) because L_pack<=s^(1/1000). Retained original tensors are evaluated from their immutable original descriptions at their creation precision. The source explicitly avoids nesting these entry routines (lines 531–554). Thus the number of original calls per leaf is at most 2^H poly(s), and their cost is at most tau times that number. All other work per recursion call is polynomial in s,ell,L_desc apart from the already charged enumerations; see lines 557–618. There is no additional factor tau per recursion depth. Summing over the call tree proves the stated time. A depth-first traversal retains polynomial-size descriptions, accumulators and interpolation data along a stack of O(log lambda) levels; a single original entry evaluation uses at most S_entry further bits. This proves the space statement. QED, conditional on the cited algebraic recursion.

This is a local resource extension of a published proof, not a reconstruction or formal verification of the whole proof. In particular, no proof is given for a maximum degree s^(1-o(1)), and the constants may deteriorate arbitrarily as delta tends to zero. A one-time choice of fixed delta is required.

## 2. Exact weights and generating functions without a linear output-precision charge

Consider a Boolean network with M=O(s) edges and the degree guard of Theorem 1. Each tensor entry is an integer polynomial in a marker X,

    F_v(y,X) = sum_{j=0}^{D_v} c_(v,j)(y) X^j,
    |c_(v,j)(y)| < 2^B_v,  B_v>=1.

The marker is optional: D_v=0 yields scalar signed weights. Let D=sum_v D_v, K=1+sum_v(B_v-1), and define

    ell = K(D+1),
    P = M + 2 + sum_v ceil(log(B_v(D_v+1))).

Every non-isolated vertex is incident to an edge, so at most 2M such vertices occur. Isolated factors may be evaluated separately and multiplied into the final polynomial; charge their output bit lengths and arithmetic cost explicitly.

**Theorem 2 (digit-packed exact marked contraction).** If P<=s^(1+eta), the exact marked contraction

    Z(X) = sum_{y in {0,1}^M} prod_v F_v(y|v,X)

is computable within the time and space bounds of Theorem 1 with the numeric ell above and original entry-evaluation cost enlarged by polynomial digit-encoding work. In particular, if all non-isolated B_v,D_v<=s^c for a fixed c, then P=O(s log s) and ell=poly(s), so the exponent is O(s/sqrt(log s)), irrespective of the polynomial total output bit length.

Proof. For a signed integer c of bit length at most B_v, choose d_i in {-1,0,1} to be sign(c) times the binary digits of |c|, giving c=sum_i d_i 2^i. Encode the entry by

    G_v(y,V)= sum_{j=0}^{D_v} sum_{i=0}^{B_v-1} d_(v,j,i)(y) V^(i+Kj).

Across a product the digit index is at most K-1, so no digit index can spill into the next marked coefficient. The entire product degree is at most ell-1. Each coefficient of the packed contraction is a sum of at most

    2^M prod_v [B_v(D_v+1)]

signed unit terms. This is strictly below 2^(P-1); the bound is valid without nonnegativity. Contract the G_v over B(P,ell). No term of interest is truncated. Recover every coefficient as its unique symmetric integer residue in [-2^(P-1),2^(P-1)), then for each marker index j evaluate its digit polynomial at 2:

    [X^j] Z(X) = sum_{i=0}^{K-1} 2^i [V^(i+Kj)] Z_packed(V).

Distributivity gives the identity and the coefficient bound guarantees exact lifting. All encoding, decoding and evaluation are polynomial in the displayed numeric lengths, P and the original descriptions. QED.

Consequences:

- Scalar integer weights, including negative weights and large counts, are allowed without making the modulus precision equal to the answer's bit length.
- For any positive integer modulus m, use integer representatives and reduce the recovered scalar or polynomial modulo m. In particular the modulus may have polynomial bit length in s. No assumption that the original 2-adic proof works directly in odd characteristic is needed.
- Polynomial quotient rings of the form (Z/mZ)[X]/(f) with monic f and polynomially bounded degrees are handled by contracting unreduced polynomial products and reducing at the end. The result is an ordinary ring-homomorphism argument, not a claim about arbitrary black-box coefficient rings.
- A fixed number of bounded integer markers can be combined by mixed-radix packing with a degree radix larger than each total possible marked exponent, at polynomial cost in the numeric output-grid size. Exponentially large output grids are not hidden.

The ordinary unweighted decision shortcut (local existential projection) is simpler, but is not parsimonious for counts. The direct residue test is also invalid if private multiplicities overflow the modulus: a nonzero integer count can have residue zero. The verifier exhibits a count 2^129 which is zero modulo 256 and is recovered exactly by the digit encoding.

## 3. General exact interface calculus

A supplied description consists of a family of patterns. Each pattern lists local computation modules, bit-valued interface variables, and local private choices. A shared variable may occur in several modules; enforce its equality with a path or tree of bounded-degree equality tensors, costing O(number of incidences) edges. For a point-to-point communication graph, each interface variable is already a wire; subdivide each edge with a degree-two equality tensor to obtain a bipartite graph, preserving the contraction and at most doubling edge count. Zero-length interfaces require no wires.

For fixed incoming and outgoing interface bits, a local module has an explicitly evaluable integer count of its valid private choices (or a marked polynomial weighting them). Sum private choices locally. If the pattern family is a disjoint partition of the global computations, the global exact count is the sum of the pattern contractions. The identity follows by exchanging finite sums; local choices multiply for each consistent interface labeling. For decision, disjointness is unnecessary but existential projection can be used instead.

Let W denote the total number of shared Boolean incidences (or twice the number of point-to-point Boolean wires), Delta the largest local interface arity after equality gadgets, and R an upper bound on the binary logarithm of the number of patterns. Let L be a polynomial-time constructible description per pattern, and local entry bounds be tau and S_entry. Compute the marked precision P of Theorem 2, after adding any equality gadgets and omitting isolated factors. Choose an integer s>=2 satisfying

    W=O(s),  Delta<=ceil(s^(1-delta)),  P<=s^(1+eta).

These are explicit numerical guards, not inferred from a small interface alone. For fixed rational exponents, integer powers and comparisons suffice to choose s by rounding or doubling. Then the exact aggregate count has time

    2^R (1+tau) poly(s+ell+L) 2^O(s/sqrt(log s)),

with space S_entry+poly(s+ell+L) plus polynomially many bits for the aggregate output, assuming patterns are streamed with polynomial workspace and their construction cost is charged. If local costs vary, the maximum can be replaced by an actual sum of these per-pattern time bounds. A disconnected pattern can also be contracted componentwise, multiplying its exact outputs. This calculus is an immediate consequence of Theorems 1–2 plus ordinary finite-sum elimination. Its importance is a compiler that makes W small without leaving a hard global condition inside an entry.

## 4. Direct epoch compiler on the original multitape machine

Fix a machine with a constant D_tape number of two-way tapes, constant state set, alphabet size A>=2, initial public tape contents (input and blanks), and at most two labeled transitions at a step. A deterministic step has exactly one transition. Distinct labels count as distinct paths even when their resulting configurations coincide. Fix a time bound T>=input length, an integer 1<=b<=T, and r=ceil(T/b). Head positions start at zero; halting accepting and rejecting states are padded by a unique deterministic absorbing transition. This preserves the number of accepting paths rather than adding dummy nondeterministic choices. The final epoch has at most b steps.

Divide each tape into intervals [jb,(j+1)b-1]. Enumerate the coarse head indices at the starts of all epochs. Between two successive epoch starts a head moves at most b cells, so its block index changes by -1,0,or 1. There are at most 3^(D_tape(r-1)) patterns, constructed in polynomial time per pattern. This fact does not require block-respecting normalization.

Given a pattern, epoch i knows the three blocks j-1,j,j+1 on each tape, where j is the coarse index at the start of that epoch. Every cell visited or written during the epoch lies in these windows, because every head moves by at most one per step. Its exact starting offset and finite control are communicated from epoch i-1. At epoch one they are hardwired. At a nonfinal epoch, require the ending coarse head indices to equal those of the next epoch and communicate their exact offsets and finite control. At the final epoch require acceptance; no final control output is needed.

For each tape separately and each block separately, connect consecutive epochs whose three-block windows contain that block. On each such edge carry the block's contents after the earlier epoch and before the later epoch. A block's first occurrence receives its public initial contents. A block's final occurrence has no memory output. No unmentioned cell can change between consecutive occurrences. There are E<=3D_tape(r-1) memory edges in all, since each epoch has 3D_tape windows and at least 3D_tape distinct blocks occur across the entire computation. The number of control bits transmitted on adjacent-epoch edges is at most

    (r-1) (ceil(log |Q|)+D_tape ceil(log b)).

Each memory state is transmitted only once per link, not as a full global configuration.

For the local tensor entry, decode all incoming states, simulate the actual machine for the epoch length, compare all specified outgoing memory and control data, check the prescribed coarse movement, and test acceptance at the final epoch. Sum over the actual private choices. Invalid states/codes have value zero. Polynomial(T) work per path and polynomial(T) space suffice by straightforward tape simulation and depth-first branching; the total local time is at most poly(T) 2^b. The tensor can record a polynomial in X where each genuine binary decision adds one to its degree. Such a local polynomial has degree <=b and each coefficient at most 2^b, so B_v=b+1 suffices. There are no hidden guessed transition or circuit wires in this local evaluator.

**Parsimonious compiler lemma.** For a fixed pattern, the contraction equals the exact marked count of the original paths realizing that pattern and satisfying all supplied interface-code guards.

Proof. Each valid path uniquely determines its coarse pattern, its offsets/control, and every transmitted block state. Injective canonical codes give a unique labeling of all wires. Its epoch choices give a unique term in the local product. Conversely, from a labeling and one valid local path per epoch, induct chronologically: the actual window contents at the start of an epoch equal those supplied, because first occurrences are initialized and any other block has not been touched since its preceding occurrence. The control/offset edges enforce the actual head positions. The local simulation and ending guards therefore concatenate to a genuine global path. At the end the path accepts. These maps are inverse on paths and preserve the marked binary-decision count. Summing over disjoint patterns proves the lemma. Zero-bit singleton codecs do not create a choice. A block not transmitted after its last window occurrence is dead information and imposes no restriction on later states. QED.

The uncompressed compiler has O(T) shared bits, maximum local arity O(b), O(T/b) modules, and O(T) total private choice bits if materialized. Each private choice can be encoded by a b-bit label string, requiring unused suffix bits to be zero when an epoch has fewer genuine choices; this is a parsimonious circuit-CSP of density at most two (private bits appear once, interface bits at most twice). A uniform polynomial-size local Boolean circuit can be obtained by unrolling the elementary finite computation. Thus the circuit-CSP transfer structure of Strassle–Subercaseaux is recovered directly on the original machine. We make no claim of a new sharper quasilinear 3-CNF compiler here; their use of Pippenger–Fischer addresses circuit size separately. Our local predicate can instead remain implicit with the stated time and space charges.

The same lemma holds for a supplied codec on each memory edge: it must canonically encode and decode a specified admissible set of states, with its numeric bit lengths and evaluation costs charged. Guards enforce membership on each transmitted state. We do not claim that arbitrary reachable state sets have such codecs or that they can be learned efficiently.

## 5. Sparse memory codecs and activity profiles

For a length-b block with public initial content x, allow states at Hamming distance at most k from x. The cardinality and a sufficient bit length are

    C(b,k,A) = sum_{j=0}^min(k,b) binom(b,j)(A-1)^j,
    c(b,k,A) = ceil(log C(b,k,A)).

For an exact-distance guard k, replace the sum by the single binomial term. A canonical lexicographic rank/unrank algorithm scans positions and tries the A alphabet symbols in order, counting legal suffix completions using the same binomial formula with the remaining distance budget. Rank and unrank are inverse; unused codes are rejected. All binomial counts have O(b log A) bits and are computed in polynomial bit time in b and log A (here A is fixed). No table with C(b,k,A) entries is built. For k=0, the state is hardwired. For k>=1, standard binomial bounds give c=O(1+k log(e b/k)+k log(A-1)+log(k+1)), and the simpler bound O((k+1)log(b+2)) suffices below.

Uniform cap k on each memory edge gives, up to fixed constants,

    W <= E c(b,k,A) + O(r log(b+2)),
    Delta <= O(c(b,k,A)+log(b+2)).

We use W for the number of shared wires in this and subsequent asymptotic formulas (twice this count is the incidence convention of section 3; all constant factors are immaterial). Every module has at most 3D_tape incoming and 3D_tape outgoing memory links.

There is a more refined exact profile construction. Given a pattern, enumerate the nonnegative distances k_e on its E memory links, each <=b, with sum <=V (and optionally cap each k_e). Use the exact-distance codec on link e. Each path has one actual distance profile, so the subproblems are disjoint for exact counting. The number of profiles is bounded by

    min((b+1)^E, binom(V+E,E)).

Enumerate by bounded compositions with polynomial delay in T and polynomial working space; no exponential list need be stored. For a profile with total v>0, concavity of x log(e b/x) and the binomial bound give

    sum_e ceil(log[binom(b,k_e)(A-1)^k_e])
       <= E + v log(e b E/v) + v log(A-1).

For v=0 take the last two terms to be zero. If E=0 no profile choices or memory wires occur. When V<=bE, replacing v by V is a valid upper bound since the right side is increasing on that interval. Add the control bits. This gives a total-variation entropy parameter rather than a uniform worst-block cap, at the explicitly charged cost of enumerating profiles. The maximum individual module arity and precision must still pass Theorem 1. One may take the minimum of the uniform-cap and profile-based algorithms; a large number of profiles can eliminate the benefit.

If a bound J on the number of nonzero coarse moves is known, enumerate only patterns with at most J changed positions across all tape/epoch transitions. The number is at most

    P_J = sum_{j=0}^min(J,D_tape(r-1)) binom(D_tape(r-1),j) 2^j.

A support of changed positions and their signs specifies the pattern uniquely. This can be combined with the variation profiles, with all pattern and profile work charged in R. If the bounds are not known, the respective restricted algorithm counts only paths satisfying its guards. It cannot certify that no other paths exist.

## 6. Sparse-memory simulation consequence

Let k=k(T) be a supplied, polynomial-time computable nonnegative integer with k<=T^kappa for a fixed kappa<1. Choose an integer scale

    b = Theta(sqrt(T(k+1)) (log(T+2))^(1/4)),

rounded within constant factors and capped at T for the finite small regime. Such a scale can be found by integer powers and comparisons. For large T, k<=b=o(T). Define the path property at this specified scale: every memory block that is transmitted to another epoch in its three-window chain differs from its publicly initialized content in at most k cells at the transmission. The property is imposed at the actual interfaces of section 4, not at every individual machine step. Arbitrary local scratch changes are allowed if they disappear before a required transmission or occur on a block's last use.

**Theorem 3.** Conditional on Theorem 1's source recursion, the exact number of accepting paths of length at most T satisfying this property, and their distribution by number of binary decisions, can be computed deterministically in

    poly(T) 2^O(sqrt(T(k+1)) (log T)^(1/4))

bit time and poly(T) working space. If every accepting path satisfies the property, this counts all accepting paths and decides acceptance. For decision alone it suffices that every input having an accepting path has a property-satisfying accepting path. This latter promise does not suffice for counting all paths.

Proof. Set

    s = Theta(r (k+1) log(T+2))

with a sufficiently large fixed factor to cover all wires including subdivision, and choose fixed rational delta with

    0<delta<(1-kappa)/(1+kappa).

The arity Delta=O((k+1) log(T+2)) is o(s^(1-delta)), since

    s = Theta(sqrt(T(k+1)) (log T)^(3/4))

and the ratio is bounded, up to logarithms, by
T^((kappa(1+delta)-(1-delta))/2), which tends to zero. This is the reason for the sublinear-power degree extension; using only the original 9/10 guard gives the more restrictive kappa<9/11.

Each local marked polynomial has bit bound b+1 and degree b. Because s is at least a constant times sqrt(T) asymptotically, these bounds are polynomial in s. The digit-packed precision is O(s log T)=O(s log s), within Theorem 1's guard eventually. Numeric polynomial length and entry descriptions are polynomial in T, and entry time tau<=poly(T) 2^b with polynomial workspace. The coarse-pattern cost is 2^O(r), and r=O(T/b)<=O(b). Finally

    s/sqrt(log s)
       = O((T/b+1)(k+1)sqrt(log T))
       = O(b).

Theorem 2, the disjoint-pattern lemma and the above costs prove the time and space claim. The aggregate output has at most T+1 bits per coefficient (there are at most 2^T binary-labeled paths), and at most T+1 coefficients, so storing it is polynomial in T. QED.

For k=O(1) the exponential term is 2^O(sqrt(T) (log T)^(1/4)); for k<=T^kappa it is at most 2^O(T^((1+kappa)/2) (log T)^(1/4)). These are improvements over applying the unrestricted T/sqrt(log T) exponent to the same promised computations. They are **not** an improved exponent for arbitrary multitape machines. A straightforward unconditional interface enumeration gives time poly(T) 2^O(R+b+W) by evaluating all interface labels. If the sparse-state cap is guaranteed at the alternative scale b=Theta(sqrt(T(k+1)log T)), this elementary route gives exponent O(sqrt(T(k+1)log T)); compared with that tailored baseline the contraction improves a fourth-root logarithmic factor in the exponent. The power improvement over the time-only general theorem is mainly due to the memory-state compression itself, not a stronger worst-case contractor. Standard configuration-graph methods may give superior bounds on some low-space families; no lower bound on their general performance is asserted.

For arbitrary computations take uncompressed states and b=ceil(sqrt(T)), giving W=O(T), Delta=O(sqrt(T)), tau<=poly(T)2^O(sqrt(T)), and P=O(T log T). This recovers the ordinary conditional T/sqrt(log T) exponent with exact marked counts and polynomial space, but does not improve the unrestricted result. The refinement is useful precisely when shared-state entropy is genuinely below the full tape-volume budget.

## 7. A necessary information bound and the remaining frontier

There is an elementary barrier to a universal replacement of every length-b state by o(b) bits without assumptions. Let C be a set of N possible states. Consider two modules, one writing an arbitrary x in C, the other testing equality to an independently specified y in C. An exact count representation across a w-bit interface, with arbitrary rational local weights, writes the N-by-N identity matrix as

    I[x,y] = sum_(m in {0,1}^w) f_x(m) g_y(m).

Its rank is N, while the right side has rank at most 2^w. Hence w>=ceil(log N). For a nonnegative existential interface the same bound follows by diagonal rectangle covers: every nonempty rectangle contained in the diagonal contains only one diagonal point. Taking C to be the full alphabet block gives w>=b log A; taking the sparse Hamming ball gives w>=log C(b,k,A), matching the codec up to rounding. This is a lower bound for a prescribed exact one-interface factorization, not for all algorithms or all compilers that rearrange computations.

The most important open directions are now explicit:

1. A uniform compiler that reduces shared-state entropy for an interesting larger class of computations without assuming the corresponding invariants.
2. Compression of state **equivalence classes with respect to all future local tests**, rather than only sparse changes relative to initialization. The information bound indicates that preserving all distinguishable states is the issue. A known quotient with a canonical codec is usable, but computing it may be expensive.
3. Reducing the cost of local path counting below full epoch enumeration, or finding a controlled multiscale partition where several independent local solvers are composed without hiding state materialization.
4. Extending the contraction proof to larger initial precision or less-than-polynomial degree gaps with a uniform explicit bound, and independently checking the inherited recursion.

No inference is made that small witness length alone implies small interface entropy. In particular, a general polynomial-time compiler producing O(B) shared bits with suitably cheap local entries for every arbitrary polynomial-size verifier on B private input bits would itself yield a much stronger circuit-SAT result. The present compiler is a structural and parameterized theorem, not such a general compiler.

## 8. Reproduction and sources

Run `node research/entropy_sensitive_simulation/verify.mjs` (Node.js 18+), or `node verify.mjs` in this directory, with exact BigInt arithmetic. The script verifies the unconditional identities with explicit finite contractions and a frontier dynamic program, not the asymptotic contraction algorithm. It checks 80 sparse-codec parameter choices and 1,526 exact rank/unrank cases; 40 signed marked networks and 14,303 packed modular coefficients; 546 independent odd-modulus coefficient comparisons; 72 full-tape versus compiled-frontier path-distribution comparisons, 594 enumerated coarse patterns and 354 exact-weight profile branches. The full-tape reference computes repeated-window distances separately from the compiler's memory-link construction. It checks duplicate labeled transitions, live-memory cap rejection, dead final writes, and the nonzero-count modular overflow example. A normalized parameter check tests 31 conservative root-precision inequalities and deliberately retains two finite settings that fail the sufficient bound. The inequalities are not executions on enormous machines. Two complete runs in a JavaScript runtime produced byte-identical transcripts. There is no implementation or empirical benchmark of the underlying subexponential contractor.

An initial test version used correlated low bits of a linear congruential generator, producing vacuous weighted-zero fixtures. This was detected and corrected; the current verifier asserts nontrivial coefficient and residue counts. The earlier residue sanity check was also replaced with an independently computed modular contraction. The corrected finite suite is reproducible, but finite checks do not prove the conditional asymptotic result.

References:

- Strassle and Subercaseaux, [arXiv:2611.11832v1](https://arxiv.org/abs/2611.11832v1), Theorems 1–3, Lemma 2.1, and the block configuration construction in sections 3–5.
- OpenAI, [public quantitative-reduction source](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex), [public quantitative-contraction proof](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex). Theorem 1 is explicitly derived from this source version.
- Pippenger and Fischer, [Relations among complexity measures](https://doi.org/10.1145/322123.322138), JACM 1979, for the classical circuit-simulation ingredient used by the source paper.
- Hopcroft, Paul and Valiant, [On time versus space](https://doi.org/10.1145/322003.322015), JACM 1977, for the classical block/time-space context.
- Kalyanasundaram, Lipton, Regan and Shokrieh, [Improved simulation of nondeterministic Turing machines](https://doi.org/10.1016/j.tcs.2011.05.018), TCS 2012, for the earlier general simulation question.
- Kourtis et al., [Fast counting with tensor networks](https://doi.org/10.21468/SciPostPhys.7.5.060), 2019, for the classical exact-counting tensor network representation.

The basic ideas of tensor-network counting, information-set interfaces, enumerative coding, polynomial coefficient packing, and configuration simulation are classical. The claimed contributions here are the specified source-level parameter extensions, their exact weighted composition, the direct parsimonious window compiler and its sparse-interface tradeoff. No claim of independent priority, practical speedup, or machine-checked proof is made. The main elliptic-relation manuscript and its complexity claims are unchanged.
