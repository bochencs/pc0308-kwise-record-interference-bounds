# Sharp Operational Interference Ceilings and Asymptotic Polynomial Rates Under $k$-Wise Independent Redundant Binary Records

## 1. Question and related results

How much can a test on the accessible lab distinguish a coherent superposition from the corresponding mixture, given calibration data on inaccessible binary records? We use Born probabilities on the accessible algebra. Single-run outcome selection and a derivation of the Born rule remain open.

The optimization has two forms. Aggregate error and pair disagreement give a finite score-grid envelope (2). Product calibration on every set of at most $k$ sites gives the sharp asymptotic maximum (3). The construction places a small amount of probability across an entire reflected cluster, so both conditional laws contribute to the leading affinity.

**Records and objectivity.** Zurek (arXiv:0903.5082) treats redundant information; Korbicz, P. Horodecki & R. Horodecki (arXiv:1305.3247) study state broadcasting. Brandão, Piani & Horodecki (arXiv:1310.8640, Thms 1–2) approximate most fragment channels by preparation after a common measurement. Qi & Ranard (arXiv:2001.01507, Thm 1) treat fixed-size regions outside an exclusion set. Here the readout quality is specified by calibration. For strong quantum Darwinism and spectrum broadcast structure, see Le & Olaya-Castro (arXiv:1803.08936) with arXiv:2101.09186 and arXiv:2101.10756 on the distinction between conditional pairwise and joint independence.

Shared apparatus errors are analyzed in arXiv:2610.07568. For record affinity, product suppression and a related triangle and Cauchy–Schwarz bound on probability sum-rule violations, see arXiv:2610.09845, Eqs. (32), (35), (37)–(39). Here the objective is the maximum accessible trace distance for prescribed record data.

**Moment methods.** Nishiyama's unrestricted mean/variance result is specialized in §3. For limited independence, atom bounds, Krawtchouk kernels and the odd-to-even reduction for the AND event, see arXiv:0801.0059, Eqs. (1.1)–(1.3), and arXiv:1201.3261, Thm 7. See also arXiv:2407.18688, §2, and arXiv:2609.25595, Thm 1, on the all-ones objective and extremal supports. In §4 the reflection $J\mapsto n-J$ pairs two whole laws, rather than optimizing one atom.

## 2. Operational reduction

The branch vectors $u_+,u_-$ are orthogonal unit vectors in the joint space $L\otimes E$ of a finite-dimensional accessible lab and a finite-dimensional lost environment. They can always be the images of orthogonal inputs under an isometry (extend orthonormal bases to implement it unitarily). Compare the coherent superposition with amplitudes $\sqrt p,e^{i\theta}\sqrt{1-p}$ to the incoherent mixture of those same branches and weights, $0<p<1$. Write $D=\tfrac12\|\rho_L-\rho_L^{\rm mix}\|_1$ and $V=D/\sqrt{p(1-p)}$. For any two-outcome test, the probability difference is at most $D$, attained by projecting onto the positive part of the traceless difference: in its eigenbasis each effect has diagonal entries in $[0,1]$. Thus $V$ measures an operational difference, not an assumed collapse probability.

Suppose a fixed joint POVM on $E$ reads $n$ signs $X_i$; separate local measurements on distinct fragments suffice. Denote the conditional string laws by $P,Q$, and put $S=\sum_i X_i/n$. For **any** grouping of strings into outcomes $y$,

$$V\le B(P_y,Q_y):=\sum_y\sqrt{P_y(y)Q_y(y)}. \tag{1}$$

Indeed insert the grouped effects $M_y$ into the partial trace of $|u_+\rangle\langle u_-|$. With $v_{s,y}=(I\otimes\sqrt{M_y})u_s$ the contribution is $\operatorname{tr}_E|v_{+,y}\rangle\langle v_{-,y}|$. Expand in an environment basis: the sum of the norms of the resulting rank-one terms is at most $\|v_{+,y}\|\|v_{-,y}\|$ by Cauchy–Schwarz (a rank-one matrix has one singular value equal to the product of vector norms). Sum and apply the triangle inequality to the two adjoint cross terms. This also covers mixed ready states by adjoining a purification, or by retaining its purifying register in $E$ with identity effects.

**Exact attainment for any laws.** Use lab branch flags $|s\rangle$ and environment states $\sum_x\sqrt{P_s(x)}|x\rangle$ with $P_+=P,P_-=Q$. The reduced difference has eigenvalues $\pm\sqrt{p(1-p)}B(P,Q)$ on the flags. If diagonal conditional fragment states are desired, also copy $x$ coherently to an accessible lab register: the difference is then a direct sum of two-by-two blocks with off-diagonal magnitudes $\sqrt{p(1-p)P(x)Q(x)}$. This still attains (1) for strings. Uniformity within each count class also gives equality for the score grouping. The flag witnesses have an ideal pointer on both calibration branches.

**Distance to every flag-block-diagonal state.** On the witness space take the phase-matched flag swap

$$W=(e^{-i\theta}|+\rangle\langle-|+e^{i\theta}|-\rangle\langle+|)\otimes I_{\mathrm{copy}},$$

with a one-dimensional copy space for pure flags. It is Hermitian and squares to the identity, hence has operator norm one. For any flag-block-diagonal state $\tau$, including arbitrary coherences within each block, $\operatorname{Tr}(W\tau)=0$. On $\rho_L$ the two cross terms each contribute $D$. Trace-norm duality gives

$$\tfrac12\|\rho_L-\tau\|_1\ge\tfrac12|\operatorname{Tr} W(\rho_L-\tau)|=D.$$

Dephasing the flag attains equality.

## 3. Exact finite envelope from individual and pair data

Let $n\ge2$, orient the labels so $a=(E_P S-E_Q S)/2\ge0$, and let $q=(E_P S^2+E_Q S^2)/2$. With balanced calibration, mean bit error is $(1-a)/2$ and mean disagreement of distinct bits is $n(1-q)/(2(n-1))$, by expanding the square. No exchangeability or independence is assumed.

Let $R=\{|2j/n-1|:0\le j\le n\}$. Choose adjacent $r_0,r_1\in R$ bracketing $\sqrt q$, and nonnegative weights $w_i$ summing to one with $\sum w_i r_i^2=q$. At a node just use that node. The data are feasible exactly when $q$ is in the closed interval $[0,1]$ for even $n$ or $[1/n^2,1]$ for odd $n$ and $0\le a\le A=\sum w_i r_i$. The maximum is

$$V_* = \inf_{t\ge0}\left[\sum_i w_i\sqrt{1+t^2r_i^2}-ta\right]. \tag{2}$$

For $0<a<A$ the unique optimizer solves $a=\sum_i w_i t r_i^2/\sqrt{1+t^2r_i^2}$, and $V_*=\sum_i w_i/\sqrt{1+t^2r_i^2}$. At $a=0$ take $t=0$; at $a=A>0$ take the limit $t\to\infty$, leaving exactly the weight at zero.

**Proof.** Group by signed score. At each score $s$ write $m_s=(P_s+Q_s)/2$, $d_s=(P_s-Q_s)/(P_s+Q_s)$, ignoring zero masses (here the subscripts denote score probabilities). Normalization gives $\sum_s m_sd_s=0$. Then $a=\sum m_s s d_s$, $q=\sum m_s s^2$, and (1) bounds $V$ by $\sum m_s\sqrt{1-d_s^2}$. For each term,

$$\sqrt{1-d_s^2}+tsd_s\le\sqrt{1+t^2s^2}$$

by the unit-vector dot product. On the squared grid the piecewise-linear interpolants of $\sqrt{1+t^2 z}$ and $\sqrt z$ are concave: successive secant slopes decrease by rationalizing the differences. The line of the segment containing $q$ therefore majorizes all nodes. Averaging the two majorants proves (2) as an upper bound and $a\le E_m|S|\le A$. To attain, give $m$ mass $w_i/2$ at both signs of each radius (merge at zero), and set $d_s=ts/\sqrt{1+t^2s^2}$. The laws $m_s(1\pm d_s)$ normalize by symmetry. The displayed optimizer equation increases continuously from zero to $A$ if $A>0$, since each nonzero-radius derivative is positive. All inequalities are equalities, including the limiting cases, by spreading each mass uniformly over its count class and using §2. When $A=0$ both laws concentrate at zero. This proves feasibility and optimality.

**Continuous comparison.** Nishiyama (arXiv:2010.13548, Thm 1, Eq. (8)) gives the unrestricted mean/variance Hellinger bound. Average the pair with its swapped reflection: $P'=(P+Q^{\rm ref})/2$, $Q'=(Q+P^{\rm ref})/2$. Joint concavity of the geometric mean gives $B(P,Q)\le B(P',Q')$. The new means are $\pm a$ and both variances are $q-a^2$. Thus for $q>0$ Nishiyama's bound specializes to

$$B(P,Q)\le\sqrt{1-a^2/q}.$$

The same expression follows by replacing the interpolant in (2) with $\sqrt{1+t^2q}$ and minimizing. On a continuous score domain the single radius $\sqrt q$ attains it. Equation (2) instead respects the allowed radii.

**Strict example.** For $n=4$, $P(-1/2,0,1/2)=(1,10,9)/20$ in score order and $Q$ its reflection, $a=1/5,q=1/8,t=8/3,V_*=4/5$. Ignoring the grid replaces the interpolant by $\sqrt{1+t^2q}$ and gives $\sqrt{1-a^2/q}=\sqrt{17}/5$ for these data. Thus $4/5<\sqrt{17}/5$. With only $a$ specified, entirely shared errors (support $S=\pm1$) attain $\sqrt{1-a^2}$ for every $n$; there is no redundancy exponent from marginal quality alone.

## 4. Sharp rate when all small record sets look independent

**Sharp $k$-wise-independent redundancy–interference theorem.** Fix an integer $k\ge2$ and $0<b<1$, independent of $n$. In each branch every subset of at most $k$ signs has product law of mean $+b$ or $-b$, respectively. Put $h=\lfloor k/2\rfloor$, $\sigma=\sqrt{1-b^2}$, and

$$C_k=h!\left(\frac{\sigma}{2b}\right)^{2h}
\begin{cases}1&k=2h,\\(1-b)/(1+b)&k=2h+1.\end{cases}$$

Then the maximum over all such branch preparations and readouts is

$$\boxed{\displaystyle V_{n,k}= (2\sqrt{C_k}+o(1))n^{-h/2}.} \tag{3}$$

The maximum exists by continuity of affinity on the compact feasible string-law pairs and §2. The same maximum holds asymptotically if one additionally requires that each conditional reduced state of up to $k$ lost fragments be the corresponding product of diagonal qubit states. There is no assumption that a global product state exists. Under full conditional independence the exact maximum instead is $\sigma^n$, by factorizing (1) and using §2. For $k=1$ it is $\sigma$ by §3. The statement is not uniform in $k$ or in $b$ approaching either endpoint.

### Moment facts used in the proof

Under $P$, $Z=\sqrt n(S-b)/\sigma$ has the first $k$ moments of the standardized independent sum, since repeated factors in each monomial involve at most $k$ distinct sites. Conversely a count law matching those moments, made uniform at fixed count $J=n(1+S)/2$, has the required marginals: the probability of plus signs at $j$ specified positions is $E[(J)_j]/(n)_j=((1+b)/2)^j$ for $j\le k\le n$, using falling factorials. Expanding products of complementary indicators gives every pattern.

For each fixed degree the independent standardized moments tend to Gaussian moments. In expanding a power of the sum of independent centered variance-one signs, any singleton index kills a term. After division by $n^{d/2}$, terms using fewer than $d/2$ indices vanish (bounded summands). Only pair partitions survive for even $d$, giving $d!/(2^{d/2}(d/2)!)$; odd limits vanish. These are the moments of the normalized density proportional to $e^{-z^2/2}$ by integration by parts. Write $G$ for this probability law.

For completeness define $H_j=(-1)^j e^{z^2/2}(d/dz)^j e^{-z^2/2}$. The recursion $H_{j+1}=zH_j-H_j'$ makes them monic with parity $j$. Integrating by parts $j$ times gives $E_G H_j f=E_G f^{(j)}$ for polynomials, since Gaussian tails kill boundary terms. Thus $E_G H_j^2=j!$ and lower degrees are orthogonal.

### Upper bound

Take $\eta=n^{-1/8}$ and $I_\pm=\{|S\mp b|\le\eta\}$. For large $n$ these intervals are disjoint. Under $P$ the nonnegative polynomial

$$T=H_h(Z)^2\times\begin{cases}1&k\text{ even},\\(1-S)/(1-b)&k\text{ odd}\end{cases}$$

has degree at most $k$ and expectation $h!+o(1)$, since in the odd case the factor is $1-\sigma Z/((1-b)\sqrt n)$. On $I_-$, uniformly, $T/n^h$ tends to $(2b/\sigma)^{2h}$ times $1$ or $(1+b)/(1-b)$ by monicity. Hence $P(I_-)\le(C_k+o(1))n^{-h}$; reflection gives the same bound on $Q(I_+)$. Outside both intervals each law has mass $O(n^{-h}\eta^{-2h})=O(n^{-3h/4})$ by its centered $2h$ moment. On each of these three regions the affinity is at most the square root of the product of its two masses by Cauchy–Schwarz. Summing proves the upper bound. All estimates depend only on the prescribed moments, so they apply to the supremum.

**Odd factor by binomial tilting.** Write $p_b=(1+b)/2$. For $k=2h+1$ tilt $P$ by

$$\frac{1-S}{1-b}=\frac{n-J}{n(1-p_b)}.$$

This is a probability reweighting. For every polynomial of degree at most $2h$, multiplying by the tilt uses only the prescribed moments. Since $(n-j)\binom nj=n\binom{n-1}j$, the tilted moments of $J$ match $\mathrm{Bin}(n-1,p_b)$ through degree $2h$. On $I_-$ the score $2J/(n-1)-1$ is $-b+O(\eta+1/n)$, so the even Hermite estimate gives tilted mass at most $(C_{2h}+o(1))n^{-h}$. Undoing the tilt there multiplies by $(1-b)/(1+b)+o(1)$, yielding $C_{2h+1}$.

### Matching construction, including the odd-order boundary cost

We need positive central weights with room for small corrections. For $j\ge1$ there is a symmetric positive law $G_j$ on the $j$ roots of $H_j$ matching $G$ through degree $2j-1$. Indeed if fewer than $j$ distinct real sign changes existed, multiplying $H_j$ by the product of the corresponding linear factors would give a nonzero polynomial of constant sign with zero integral by orthogonality, impossible. Thus the roots are real and simple. Assign each root the integral of its degree-$(j-1)$ Lagrange cardinal polynomial. Divide any polynomial of degree at most $2j-1$ by $H_j$: the quotient term integrates to zero and the remainder interpolates exactly. Applying this to the squared cardinal polynomials proves strict positivity; symmetry follows by reflection. Since $H_j^2$ is monic and vanishes at the nodes, the degree-$2j$ moment deficit is $j!$.

For a root $z$ the cardinal polynomial is $\ell_z(x)=H_j(x)/[(x-z)H_j'(z)]$. Integrating $\ell_z H_{j-1}$ gives $(j-1)!/H_j'(z)$ by its leading coefficient and orthogonality, or the quadrature weight times $H_{j-1}(z)$ by exactness. Since $H_j'=jH_{j-1}$ by differentiation of the recursion, the weight is $j!/H_j'(z)^2$.

Fix $0<\delta<1$. Let the distinct nodes $z_i$ and positive masses $w_i$ be those of $(1-\delta)G_{k+1}+\delta G_h$, merging duplicates. There are at least $k+1$ nodes. Through degree $k$ these moments are Gaussian except at $2h$, where the deficit is $\delta h!$ (odd moments vanish). Round $b+\sigma z_i/\sqrt n$ to the nearest score $s_i$; for large $n$ these are distinct, interior and positive. Write $z_{i,n}=\sqrt n(s_i-b)/\sigma=z_i+O(n^{-1/2})$.

Build the plus law as follows:

1. Put $u w_i$ at $-s_i$, where $u=\delta C_k n^{-h}$.
2. For odd $k$ put additional mass $u(2b/(1-b))^{2h+1}$ at $S=1$.
3. Put corrected masses $v_{i,n}$ at $s_i$ so that the first $k$ standardized moments, **including mass at degree zero**, are exactly the independent ones.

To justify step 3 set $D_0=2b/\sigma$, $D_1=(1-b)/\sigma$. The added standardized locations are $-D_0\sqrt n-z_{i,n}$ and, in the odd case, $D_1\sqrt n$. Their moment contributions below $2h$ tend to zero. At $2h$ the limit is $\delta C_k D_0^{2h}$ times $1$ or $1+D_0/D_1$, exactly $\delta h!$. For odd $m=2h+1$, setting $R=D_0/D_1$, the leading terms cancel exactly because the positive endpoint mass at $S=+1$ contributes the second term in

$$u n^{m/2}(-D_0^m+R^mD_1^m)=0.$$

The next term is a constant times $\sum w_i z_{i,n}=O(n^{-1/2})$ by symmetry before rounding; the remaining terms are $O(n^{-1/2})$ since the nodes are bounded. Thus residual target moments converge to those of the central law. Start at weights $w_i$, fix all but any $k+1$ of them, and solve for corrections on those $k+1$ using the Vandermonde matrix of powers $0,\ldots,k$ of their rounded standardized nodes. Its limit is invertible because a degree-$k$ polynomial vanishing at $k+1$ distinct nodes is zero. By the determinant formula for the inverse the corrections tend to zero. All masses are positive eventually and the zeroth equation normalizes the law. This is an exact lattice construction, not Gaussian approximation of the marginal constraints.

Take $Q$ to be the reflection and spread uniformly within counts. The two reflected clusters contribute $2\sqrt u\sum_i\sqrt{w_i v_{i,n}}=(2+o(1))\sqrt u$ to the affinity. The extra endpoint has no reflected partner. Section 2 realizes that affinity, with the copied-register version giving diagonal product marginals as claimed. For each fixed $\delta$ the scaled liminf is at least $2\sqrt{\delta C_k}$; take $\delta\uparrow1$ **after** the liminf. This proves (3).

### Meaning and limits

For $b=1/2$, pairwise-independent records permit $V\sim\sqrt{3/n}$ at the optimum; three-wise independence reduces this to $1/\sqrt n$, not to an exponential. A rare, collectively wrong record with probability of order $n^{-h}$ contributes interference at its **amplitude** scale. The factor for odd $k$ is the cost of compensating the odd moment at the most distant available endpoint on the other side.
