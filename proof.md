# Exposure in a two-site Rydberg gate

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

18 December 2026. Equal contributions as problem proposers. Partial results for review.

**Open question of Zhao et al.** [1, p. 11]. Can site-resolved pulses beat the certified exposure floor for an exact controlled-$Z$ (CZ) gate with a global drive? We use perfect blockade, a separate unit amplitude cap at each atom, arbitrary optical phase and unlimited finite duration. In units of the inverse peak Rabi frequency the comparison is strictly against
$$
 B=2.931287735220.                                                    \tag{1}
$$
This is [1, Theorem 2], not a conjecture about the optimum of the global model.

![The shaded region shows where the bound rules out beating the global floor. On the right the two single-input curves almost coincide; their laser phases differ by a nonconstant amount.](exposure.png){width=100%}

**Results.** We extend the companion-state method of [1, Appendix B] to two independent site controls. The relaxed instantaneous minimizer is symmetric, even with asymmetric populations allowed. This gives a weighted exposure bound with constant $2.480079367706997\ldots$ and rules out beating (1) by sequential illumination. Beating (1) requires over 47.44% of the exposure while both lasers are on.

We also prove an equivalence useful for checking a positive answer. For any strict cost target it suffices to look for equal-duration frames with both lasers at full strength and nine adjustable phases. A finite contraction certificate is sufficient and, with unrestricted search and precision, exists whenever a better continuous pulse exists. This makes a positive answer searchable in principle. It does not give a test for nonexistence.

Our example certifies a nonsymmetric gate below 2.936 but above (1). The main question is unresolved.

\newpage

## 1. The physical controls and an overlap inequality

Both atoms have a dark level $|0\rangle$ and a driven pair $|1\rangle,|r\rangle$. For inputs 10 and 01 denote the single-atom ground and excited amplitudes by $(g_j,r_j)$, $j=1,2$. For input 11 write $(G,b_1,b_2)$ in the basis $|11\rangle,|r1\rangle,|1r\rangle$. The two optical fields $u_j$ are complex, $|u_j|\le1$, and time has been scaled by the common per-site cap $\Omega_{\max}$. The equations are
$$
 2i\dot g_j=\bar u_j r_j,\quad 2i\dot r_j=u_jg_j,\qquad
 2i\dot G=\bar u_1 b_1+\bar u_2 b_2,\quad 2i\dot b_j=u_jG.             \tag{2}
$$
Initially $g_1=g_2=G=1$ and the four excited amplitudes vanish. They must vanish again at some finite $T$, with $G=-g_1g_2$ there. Input 00 is unchanged. These are the conditions for CZ up to local diagonal phases; there are no extra control terms. The same two fields drive the single-atom sectors and the respective arms of the last system. Assigning an independently programmable third field to that system would change the problem [1, Theorem 4].

Write
$$
 p_j=|r_j|^2,\quad s=p_1+p_2,\quad w=\sqrt{p_1p_2},\quad
 y=|b_1|^2+|b_2|^2,\quad c=(s+y)/4,\quad C=\int_0^T c\,dt .
$$
Thus $C$ is the integrated Rydberg population averaged over all four inputs, including 00. In physical time it is $\Omega_{\max}T_R$. See [2, Eq. (27)] for the decay interpretation. Put $m=(|u_1|^2+|u_2|^2)^{1/2}/\sqrt2$.

**Theorem 1.** For any bounded measurable pair of fields satisfying (2) and exact closure,
$$
 \int_0^T m c\,dt \ \ge L,\qquad
 2.48007936770699709 < L < 2.48007936770699710 .                     \tag{3}
$$
Here $L$ is precisely the scalar integral in [1, (B5)–(B6)]. We prove below that the extra asymmetry cannot lower that particular relaxation, and enclose the integral.

**Comparison state.** Embed the blockaded state as $(G,b_1,b_2,0)$ and compare with the product of the two single-atom states evolving without blockade. Their overlap
$$
 z=\bar Gg_1g_2+\bar b_1 r_1 g_2+\bar b_2 g_1 r_2
$$
starts at 1 and ends at $-1$. Differentiation cancels everything except the missing coupling through $|rr\rangle$:
$$
 \dot z=-\tfrac i2 r_1 r_2(\bar b_1\bar u_2+\bar b_2\bar u_1).
$$
For $q=\operatorname{Re} z$, Cauchy–Schwarz yields
$$
 |\dot q|\le mw\sqrt{y/2},\qquad
 |q|\le \Gamma=\sqrt{(1-s+w^2)(1-y)}+\sqrt{(s-2w^2)y}.              \tag{4}
$$
The second estimate uses the separate lengths of the product state's ground and singly excited parts. In particular $|q|\le\sqrt{1-w^2}$ and $2w\le s\le1+w^2$.

## 2. Why the extra population variable does not help

At level $\xi\in[0,1)$ let $f(\xi)$ be the minimum of
$$
 F(w,s,y)=\frac{s+y}{2\sqrt2\,w\sqrt y},\qquad
 0<w\le1,\quad 2w\le s\le1+w^2,\quad 0<y\le1,\quad\Gamma\ge\xi .      \tag{5}
$$
The minimum exists: $F$ diverges as $y\to0$ by $s\ge2w$, and as $w\to0$ by $s+y\ge2\sqrt{2wy}$. Feasibility follows by taking $s=2w$, $y=2w/(1+w)$ and $w$ sufficiently small. The objective is the cost per unit progress from (4), after weighting by $m$.

**Claim.** Every minimizer has $s=2w$, hence $p_1=p_2$. For $\xi=0$ this follows directly by reducing $s$, and then minimizing at $w=y=1$; $f(0)=3/(2\sqrt2)$. Take $0<\xi<1$. Then $0<w<1$. Suppose $s>2w$. We first treat $s<1+w^2$, $y<1$. At a minimum $\Gamma=\xi$ or we could reduce $s$. Put
$$
 A=\frac{\sqrt{1-y}}{2\sqrt{1-s+w^2}},\qquad
 D=\frac{\sqrt y}{2\sqrt{s-2w^2}}.
$$
Then $\Gamma_s=D-A$, $\Gamma_w=2w(A-2D)$ and $\Gamma_y=1/(4D)-1/(4A)$. The gradient never vanishes; if $A=D$ then $\Gamma_w\ne0$. Therefore $\nabla F=\lambda\nabla\Gamma$ for a positive multiplier ($F_s>0$), so $D>A$. Comparing the $w$ and $s$ derivatives gives
$$
 s+y=2w^2\,\frac{2D-A}{D-A}>4w^2 .
$$
But comparing the $y$ and $s$ derivatives gives
$$
 s-y=\frac{y}{2AD}=2\frac{D}{A}(s-2w^2)>2(s-2w^2),
$$
a contradiction.

If $s=1+w^2$ and $y<1$, reducing $s$ by $\epsilon$ gains order $\sqrt\epsilon$ in the first term of $\Gamma$, losing only order $\epsilon$ in the second. If $s<1+w^2$ and $y=1$, take $y'=1-\epsilon^2$ and $s'=s-k\epsilon$ with small fixed $k>0$. The first-order gain in $\Gamma$ is positive for small $k$ and $F$ decreases.

At the joint corner $s=1+w^2$, $y=1$, use
$$
 w'=w-k\epsilon,\quad s'=1+(w')^2-\epsilon,\quad
 y'=1-(1-w^2)\epsilon.
$$
The right derivative of $\Gamma$ at zero times $2\sqrt{1-w^2}$ is $2wk-w^4$. The derivative of $F$ times $2\sqrt2\,w$ is
$$
 -1+w^2(1-w^2)/2+k(2/w-w).
$$
At $k=w^3/2$ the latter is $-1+w^2(3-2w^2)/2<0$. Choose $k$ slightly larger so that $\Gamma$ increases and $F$ decreases. All these perturbations respect the slack lower boundary $s>2w$ for sufficiently small $\epsilon>0$. This proves the claim.

## 3. Exact reduction of the remaining minimum

Write $x=w$, $s=2x$. Now
$$
 F=\frac{2x+y}{2\sqrt2\,x\sqrt y},\qquad
 \Gamma=(1-x)\sqrt{1-y}+\sqrt{2x(1-x)y}.
$$
For $0<\xi<1$ the minimizing pair has $0<x,y<1$. Indeed $x=1$ is infeasible. At $y=1$ one could reduce $y$ by $\epsilon^2$ and increase $x$ by $k\epsilon$, for sufficiently small fixed $k>0$, using the gain $(1-x)\epsilon$ in $\Gamma$ and $F_x<0$. Also $\Gamma=\xi$ by $F_x<0$. The only zero of $\Gamma_y$ at fixed $x$ is $y=2x/(1+x)$, where the value is $\sqrt{1-x^2}$ and $\Gamma_x<0$. Thus the gradient is regular. The multiplier is positive. If $y\le 2x/(1+x)$, then $F_y<0$ but $\Gamma_y\ge0$, impossible.

Use the variables
$$
 t=\frac{x}{1-x},\qquad R=\sqrt{\frac{(1-x)y}{2x(1-y)}}>1,
 \qquad y=\frac{2tR^2}{1+2tR^2}.
$$
Stationarity requires $2y^2\Gamma_y+x(y-2x)\Gamma_x=0$. After dividing by $\sqrt{1-y}$ the left side factors as
$$
 \frac{2t^2R^3}{(1+t)^2(1+2tR^2)}(t^2-a t-b),\quad
 a=2R-\frac1R-\frac1{R^2},\qquad
 b=2R-3+\frac1R+\frac1{R^2}-\frac1{R^3}.                            \tag{6}
$$
Both coefficients vanish at 1 and strictly increase above it. For $b$, multiply its derivative by $R^4$ to get $2R^4-R^2-2R+3>0$. Hence there is a unique positive root $t=t(R)$ and it strictly increases from zero to infinity.

The level at this point,
$$
 Q(R)=\frac{1+2tR}{(1+t)\sqrt{1+2tR^2}},                              \tag{7}
$$
strictly decreases from 1 to 0. In fact its partial derivative in $R$ at fixed $t$ has the sign of $1-R$. The partial derivative in $t$ has the sign of
$$
 -(R-1)^2+R^2t(2R-3-2Rt)<0,
$$
since $t\ge a\ge R-1$. The endpoint limits follow from (6). Thus for each $\xi$ exactly one candidate remains and, by existence, it is the minimum. Only the instantaneous problem is solved here.

**Integration.** The nondecreasing $f$ is integrable: take $x=\sqrt{1-\xi^2}$, $y=2x/(1+x)$ to see that
$$
 f(\xi)\le\frac{2+x}{2\sqrt{x(1+x)}} .
$$
For the tail bound used below one may instead use $f(\xi)\le(1-\xi)^{-1/4}$ when $\xi$ is sufficiently close to 1, as we detail next.

Indeed $(2+x)^2/[4(1+x)]=1+x^2/[4(1+x)]\le9/8$, and $(9/8)^2<1+\xi$ for $\xi\ge1/2$. Thus the tail bound holds on that entire half-interval. From (4), $mc\ge f(|q|)|\dot q|$ wherever $|q|<1$. At $|q|=1$ the derivative vanishes almost everywhere. Integrate using the primitive of the truncated function $\min(f(|q|),M)$, then take $M\to\infty$. Travel from $1$ to $-1$ costs at least
$$
 L=2\int_0^1 f(\xi)\,d\xi ,                                           \tag{8}
$$
regardless of backtracking. This proves the analytic part of (3).

## 4. Certified evaluation and consequences

Here are the details needed to evaluate (8) without singular endpoint derivatives. Set $R=1+v^4/(1-v)^2$, $0<v<1$, and
$$
 M=(1-v)^2+v^4,\quad S=(1-v)/\sqrt M,\quad l=S^2=1/R,
 \quad T_0=t/R=v^2 H .
$$
Dividing (6) by $R^2v^4$ gives $H^2-\alpha H-\beta=0$, where
$$
 \alpha=v^2(2+2l+l^2)/M,\qquad \beta=l(2-l+l^3)/M.
$$
Take the positive root. With $W=l^3+2T_0$ we have
$$
 Q=\frac{(l^2+2T_0)S}{(l+T_0)\sqrt W},\quad
 v f(Q)=\frac{l^3+l+3T_0}{2\sqrt H\sqrt W}.
$$
For $D=v^{-1}d/dv$, use $DS=-v^2(2-v)/M^{3/2}$ and $DT_0=2H+vH'$. All denominators and square-root arguments in these formulas, including the discriminant, stay strictly positive on the closed interval. **bound.py** integrates $-2(v f(Q))DQ$ from zero to one using complex balls with branch checks and 128-bit working precision. It encloses (8) as stated in (3). The symbolic identities are checked by **algebra.py**.

**independent.py** uses positive real operations instead, with $R_i=1+(i/(n-i))^2$, $n=65536$, $0<i<n$. Monotonicity supplies rectangle bounds in $\xi$ down to zero. For $Q(R_1)<\xi<1$ we use zero and the integrated tail bound $8(1-Q(R_1))^{3/4}/3$ including the factor two. The resulting independent enclosure is $2.4800540<L<2.4801047$.

**Two consequences.** Let $\eta=C^{-1}\int_{\{u_1u_2\ne0\}} c\,dt$. Since $m\le1/\sqrt2$ outside that set,
$$
 C\left[\eta+\frac{1-\eta}{\sqrt2}\right]\ge L.
$$
For purely sequential illumination this gives $C\ge\sqrt2 L>3.50736187$. If $C<B$ then
$$
 \eta>\frac{\sqrt2 L/B-1}{\sqrt2-1}>0.47445564 .
$$
This statistic weights by exposure, not time. A second constraint survives even if the weaker beam is never quite off. Jensen's inequality applied with weight $c/C$ and $\max_j |u_j|\le1$ gives
$$
 \frac1C\int_0^T c\min(|u_1|^2,|u_2|^2)\,dt
 \ \ge\ 2(L/C)^2-1 .
$$
In particular any pulse with $C<B$ must have both field magnitudes simultaneously above $0.6570193$ on a set of positive exposure.

## 5. Equal frames and nine adjustable phases

**Theorem 2.** For any fixed positive rational target $b_*$, the following statements are equivalent:

1. Some bounded measurable controls as in (2) implement exact CZ with $C<b_*$.
2. Some smooth controls do so.
3. There is an exact full-strength piecewise constant pulse with finitely many equal-length frames, positive terminating-decimal duration, and $C<b_*$. The nine real closure equations have an invertible Jacobian in nine individual frame phases, holding all other parameters fixed.
4. The strict certificate inequalities in section 6 hold for some terminating-decimal packet at target $b_*$.

All durations are finite but unrestricted. The statement concerns existence, not every near-minimizer. The number of frames and working precision may be arbitrarily large. In particular it does not impose a slew limit, a specified time horizon or a bound on the number of phase changes.

**A short regular loop.** Use the group $\mathcal G=SU(2)\times SU(2)\times SU(3)$ of propagators, acting on the left. Write $A(\phi)$ for the skew-Hermitian generator of (2) with $u_j=e^{i\phi_j}$. Its negative is obtained by adding $\pi$ to both phases. The real span of the generators and also that of the phase derivatives $\partial_j A$ is the four-dimensional space of drive quadratures: choose either real or imaginary drive along either site, zero at the other. This is a statement about spans only.

These quadratures generate the full Lie algebra. In the last block label the ground basis vector by 0 and the excited vectors by 1,2. The two quadratures for site $j$ give the skew-Hermitian off-diagonal pair on $0j$, tied to the corresponding pair in the $j$th two-level block. Brackets across sites vanish in the two-level blocks and give both off-diagonal directions on 12 in the last block. Bracketing those pure directions with the original drives isolates both pairs on 01 and 02 there. Within each pair the bracket gives the diagonal difference times $i$. Subtraction now isolates the two $su(2)$ algebras. These assertions also follow directly from $E_{ab}E_{cd}=\delta_{bc}E_{ad}$ for matrix units.

For every $\delta>0$, the vectors
$$
 \operatorname{Ad}_{P^{-1}}(\partial_j A(\phi)),\qquad
 \operatorname{Ad}_U X=UXU^{-1},
$$
span this 14-dimensional algebra when $P$ ranges over full-strength pulse words of total duration less than $\delta$. Indeed the span is closed in finite dimension. Differentiate conjugations by arbitrary products of short exponentials at zero, taking one-sided mixed differences. The span contains all iterated brackets with generators, starting with the four quadratures, hence the whole algebra.

Choose 14 independent such vectors, with their words $P$ arbitrarily short. For each, run $P$, a short frame of generator $A(\phi)$ and duration $\tau$, its exact inverse, and $P^{-1}$ (reverse order and negate). This loop equals the identity. Vary only the indicated phase in the forward frame, keeping its inverse frame fixed. The derivative of the loop divided by $\tau$ tends to the corresponding displayed vector, since $e^{-\tau A}\partial_j e^{\tau A}=\tau\partial_j A+O(\tau^2)$. Concatenation gives an identity word of arbitrarily small total duration with surjective phase derivative, for sufficiently small positive $\tau$.

**Nine coordinates.** Use the real and imaginary parts of $r_1,r_2,b_1,b_2$ and $\operatorname{Im}\chi$ where $\chi=G\overline{g_1g_2}$. Select the CZ branch by $\operatorname{Re}\chi<0$. At a CZ endpoint, the eight off-diagonal variations of the three ground columns control the eight transverse coordinates, and a traceless diagonal phase in the third block varies $\operatorname{Im}\chi$ independently. Thus an appended regular loop gives rank nine at that endpoint. Choose nine independent phase columns.

**From a measurable solution to equal frames.** Append such a loop so short that $3/4$ times its duration fits inside the strict cost margin. Its nominal endpoint is unchanged. Approximate the original pulse by full-strength finite words. For clarity, average the two controls on each small interval of length at most $h$. Each average lies in a disk and is a convex combination of two opposite unit phases. Taking the product of the two combinations realizes both averages with at most four full-strength subframes. The integral of the generator is unchanged on each interval. Bounded generators give $O(h_i^2)$ endpoint error on an interval of length $h_i$ by the integral equation, and the errors add by unitarity. Inside an interval the trajectories move by $O(h)$. Thus both propagators and exposures converge on the fixed finite horizon.

The appended loop depends smoothly on its nine parameters and the incoming propagator. The implicit function theorem corrects the nearby endpoint exactly, with parameters converging to the original ones, retaining rank, the branch sign and the strict margin. Fix one resulting finite word. The same theorem allows small changes of all its frame lengths, with phase corrections. Approximate these lengths by positive multiples of a single decimal mesh and split accordingly. The derivative in each old phase is the sum of the new derivatives on its subframes. Thus the individual columns still span and nine of them suffice. This proves 1 implies 3.

**From frames to smooth controls.** In each frame of length $h$ use a common smooth envelope multiplying both fields, between zero and one, of area $h$, on an interval of length $h+\epsilon$. Take it flat to all orders at zero at the two ends. For example use a central unit plateau of length $h-\epsilon$ and two smooth steps of length $\epsilon$, each with mean $1/2$ and flat at the junctions, for $0<\epsilon<h$. This just reparametrizes the frame by the integrated envelope, preserving its endpoint exactly. The cost increase is bounded by $3\epsilon/4$ per frame since the excess integrates $c$ times one minus the envelope. Choose $\epsilon$ sufficiently small. Thus 3 implies 2, and 2 implies 1. This argument only uses smoothness of the complex fields; phase at zero intensity is irrelevant.

## 6. A verifier with nine free phases

The packet stores a duration $T$, $n$ phase pairs in radians (frame length $h=T/n$), nine distinct phase offsets in the flattened array and a positive radius $\rho$. All real inputs are terminating decimals. Denote the nine selected coordinates by $p$, their listed values by $p_0$, and the real residual vector from section 5 by $F(p)$. Use the closed maximum-norm ball of radius $\rho$ about $p_0$. Norms on matrices below are induced maximum norms.

**Center propagation.** In a sector with $k=1,2$ bright atoms use the unit phase column $v=(e^{i\phi_j})/\sqrt k$ restricted to them, $\nu=\sqrt{k}/2$ and $c_0=\cos(\nu h)$, $s_0=\sin(\nu h)$. The exact frame propagator is
$$
 U=\begin{pmatrix} c_0 & -i s_0 v^\dagger\\ -i s_0 v & I+(c_0-1)vv^\dagger\end{pmatrix}.
$$
The phase derivative at one site is $i[P_j,U]$ for its excited-state projector $P_j$, by diagonal conjugation. A frame entering with ground amplitude $g$ and excited vector $e$ contributes the integral of
$$
 1-|\cos(\nu t)g-i\sin(\nu t)v^\dagger e|^2,\qquad 0\le t\le h ,
$$
to that sector's cost. The integrals of cosine squared, sine squared and twice their product are $h/2\pm s_0 c_0/(2\nu)$ and $s_0^2/\nu$ respectively. This accounts for a possible dark component in the double-input sector.

**Uniform derivative bounds.** Each selected phase acts for just one frame. The Hamiltonian and its phase derivatives enter via unitary evolution. In a single sector the first and second phase derivatives of its Hamiltonian have norm at most $1/2$ (mixed derivatives vanish). For $\chi$, work on the tensor product of the double-input system with the conjugates of the two single-input systems. The same phase affects only two factors, so these derivative bounds become 1. Every residual and $\operatorname{Re}\chi$ is a real or imaginary part of a unit-vector matrix element. Differentiating the propagator integral once and twice gives
$$
 |\partial_j F_i|\le h,\qquad |\partial_j\partial_k F_i|\le h+h^2 .
$$
The single insertion of a second derivative costs at most $h$. Both time orders of two first-derivative insertions together have volume at most $h^2$, including coincident frames. The same bounds hold for the real part of $\chi$. Each sector state has first derivative in norm at most $h/2$ at every time, so each population derivative has magnitude at most $h$. Hence $|\partial_j C|\le3Th/4$.

**Acceptance inequalities.** Enclose $R=DF(p_0)^{-1}$ and check
$$
 \kappa=81\rho (h+h^2)\|R\|_\infty<1,\qquad
 \|R F(p_0)\|_\infty+\kappa\rho<\rho,                                  \tag{9}
$$
$$
 \operatorname{Re}\chi(p_0)+9h\rho<0,\qquad
 C(p_0)+\tfrac{27}4 Th\rho<b_* .                                      \tag{10}
$$
The derivative of $p\mapsto p-RF(p)$ has norm at most $\kappa$ on the box: nine variations per matrix entry and nine entries per row. Thus (9) gives a contraction into that box, whose fixed point is an exact root. The two other inequalities enforce the CZ sign and the strict cost target throughout it. A finite verified packet implies statement 1 of Theorem 2.

Conversely, take the regular word in statement 3. Choose a small terminating-decimal radius for which (9)–(10) hold strictly about the true root (zero center residual). Approximate *all* phases sufficiently closely by terminating decimals. Continuity, including of the inverse at a regular point, preserves every strict inequality. The finite computations with real and complex ball arithmetic can then verify them at sufficiently high precision. This proves 3 implies 4 and completes the theorem. The conclusion is about an exhaustive enumeration with increasing precision, not the time required to find a packet. A failed packet is never evidence against the general existence claim.

## 7. Checks and scope

The sample has 256 frames and $T=7.72506187$. Starting with the six-parameter global profile of Locher et al. [3, Eq. (6), Fig. 2 and Table I], we sampled its detuning-adjusted phase, perturbed the two site phases oppositely and corrected nine cosine coefficients numerically. A pivoted QR selection then chose nine individual phases, not coefficients, for **verify.py**. The decimal inputs, not the optimizer, define the example.

With $\rho=10^{-10}$ the bound for the center correction in (9) is below $6.69\times10^{-14}$, and $\kappa<8.59\times10^{-8}$. The first minus last relative phase is between 0.026 and 0.027 radians even allowing four phase errors. Thus these are not two copies of a global drive related by constant phase offsets. The exact gate satisfies
$$
 2.9359913865 < C < 2.9359913869 .
$$
Here we used the center exposure and the two-sided error $27Th\rho/4$; the explicit check is against 2.936. The lower target (1) fails. Eight rejection tests include a phase shift, an incorrect terminal branch and a box too small to correct the residual.

\newpage

An independent calculation with block matrix exponentials integrates the excited-state projector and uses Fréchet derivatives of the propagators. At the example center and three other pulse arrays, all residual and derivative discrepancies with the sector calculation were below $3\times10^{-15}$ and the exposure discrepancies below $2\times10^{-14}$ in the recorded run. These floating comparisons test implementation; only the interval checks certify the example.

The stronger *global* upper bound in [1, Eq. (31)] also applies here by using identical fields. We checked the pinned upper witness and verifier against their manifest and reran that 500-bit interval verification, obtaining all five strict inclusions and exposure below $2.935875225844105$. The sign convention of the archived phases is the opposite of $u_j=e^{i\phi_j}$ in our code, so one simply negates their phases. We use the global lower bound as published in the preprint; we have not audited its full sum-of-squares package.

Neither the time comparison in [2] nor the finite-interaction decay bound in [4] supplies the missing site-resolved lower bound. Here even a proof that site addressing improves on some known pulses would not suffice: the threshold is the particular certified **lower** limit (1). Our example illustrates verifiability at a looser target. We have neither an example below (1) nor a proof excluding one.

## References

1. Y. Zhao, H. Wang, M. Jing, Z. Ni, H. Yao, X. Wang, J. Wang and J.-G. Liu, [Certifying the Rydberg-exposure limit of a globally driven controlled-Z gate](https://arxiv.org/pdf/2611.07388v2), 12 November 2026. Sections II and V (p. 11), Theorems 2, 4 and 5, Eq. (31), Appendices B and F. Source of the open question and comparison method. [Version 1.1 archive](https://doi.org/10.5281/zenodo.24150284) and [pinned upper certificate](https://github.com/wanda0929/Lowerbound_pub/tree/d1b6d68d8c0ca195e74c771af8d39c9ba3f925a1/certificates/cz-upper-bound-2.935875225844105-v1).
2. S. Jandura and G. Pupillo, [Time-Optimal Two- and Three-Qubit Gates for Rydberg Atoms](https://doi.org/10.22331/q-2022-05-13-712), Quantum 6, 712 (2022). [Preprint](https://arxiv.org/pdf/2202.00903v2), Fig. 1, Sec. 3.2 and Eq. (27).
3. D. F. Locher et al., [Multiqubit Rydberg Gates for Quantum Error Correction](https://doi.org/10.1103/j8fm-24cf), PRX Quantum 7, 020354 (2026). [Preprint](https://arxiv.org/pdf/2512.00843v2), Eq. (6), Fig. 2 and Table I.
4. G. Doultsinos, A. Delakouras and D. Petrosyan, [Fundamental error bound for entanglement generation between interacting Rydberg atoms](https://arxiv.org/pdf/2512.13379v3), 19 August 2026, Eq. (9) and Fig. 2.
