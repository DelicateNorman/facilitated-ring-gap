# How much does a second active neighbour help?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

A simple kinetic model of a glass lets a site refresh only if a defect is next to it. When both neighbours are defects, should the site get a second clock? The two conventions give the same leading relaxation rate in a dilute ring. We calculate their first difference. We also determine a logarithmic correction produced by three defects meeting. We ask for the next, nonlogarithmic term.

## Dynamics and question

Take $N\ge5$ cyclically ordered sites and $q=1/N$, $p=1-q$. A spin is zero or one, with one denoting a defect. In continuous time each site refreshes to an independent Bernoulli$(q)$ spin at a rate determined by the **number** of its two neighbours in state one. The rates for zero, one and two such neighbours are respectively
$$
 0,\qquad 1,\qquad c,\qquad c\in\{1,2\}.
$$
Let $\lambda_c$ be the smallest positive eigenvalue of minus the generator. Equivalently this is the spectral gap on nonempty configurations with equilibrium given by the product law conditioned to be nonempty. Indeed one can reach the full configuration from any nonempty one by successively adding neighbouring defects, and every step can be reversed.

Put
$$
 A=\pi^2+\tfrac14,\qquad
 J=2\pi^2+\frac{A}{4}\tanh(1/4).
$$

**Question.** Determine the limit, or prove nonconvergence, of
$$
 \boxed{\displaystyle
 \frac{\lambda_2-\lambda_1-Jq^4}{q^5}-\frac{9\sqrt3\, A}{16\pi}\log N}
 \qquad\text{as } N\to\infty.
$$
Here $\log$ is natural. A rigorous characterization giving arbitrarily tight bounds would suffice.

\newpage

# 1. Results for review

Define
$$
 \lambda_* = 2q\left(1-\frac{2\sqrt p}{1+p}\cos\frac{\pi}{N}\right),
 \qquad C=4\pi^2+\frac{A}{1+e^{-1/2}} .
$$

**Theorem.** In this joint limit of size and density,
$$
 \begin{aligned}
 \lambda_c &=\lambda_*+\left(C-\frac{2-c}{c}J\right)q^4\\
 &\quad+\left(\frac{3c-2}{4c}\right)^2\frac{3\sqrt3\, A}{\pi}\,q^5\log N+o(q^5\log N).
 \end{aligned}
 \tag{1}
$$
The log coefficient is four times larger with two clocks than with one. The theorem implies an error of smaller order than the logarithm after normalization in the question. It leaves open whether that expression even stays bounded.

The common part $\lambda_*=Aq^3+q^4/4+O(q^5)$ is the scaled gap of a reference process. We retain that exact reference value throughout the proof. Numerically $C\approx45.777460$ and $J\approx20.358829$.

## Background

Both rate conventions are discussed in Jack, Mayer and Sollich [1]. Cancrini et al. [2] proved the order of the gap on the infinite line. Eriksson's recent preprint [3] gives the leading ring spectrum and an inverse comparison strong enough to localize the first eigenvector. We use that comparison. The new calculation below concerns the next order and the effect of three defects coming together. The regime keeps one defect **on average under the unconditioned equilibrium law**. Results at fixed density on the infinite line need not give uniform estimates on this scale.

## Strategy

A first eigenfunction of the reference process is a weighted sum of empty intervals. We compare energies about this function. At an isolated pair of nearby defects the preferred correction is set by the local bond rates. When a third defect is nearby, the correction prescribed by one collision can disagree with that prescribed by the other. This disagreement produces a logarithm for either convention. The cost is determined by an angle in the plane of two successive spacings.

\newpage

# 2. Reference process and mode

We identify a configuration with its occupied set. All inner products and expectations use the **unconditioned** product law $\mu$. Centring means subtracting the conditional mean on the nonempty class and setting the value on the empty state to zero. The same kernels arise for all generators used below.

Write $H_c$ for the negative generator and $D$ for the negative generator that refreshes each nonempty bond at rate one from its conditional nonempty product law. An empty bond does nothing. Put $H_*=qD$. We use the following inputs from [3, Theorem 2, Section 2.1 and Corollary 3] at $Nq=1$. The assumptions of [3, page 1] explicitly allow every double-neighbour rate between one and two, inclusive. Its infection convention agrees with our defect convention.

* For a positive semidefinite operator $B$, let $B^\dagger$ be its inverse off the kernel, zero on the kernel. Then
  $$
  \|q^3 H_c^\dagger-q^3 H_*^\dagger\|=O(q).
  \tag{2}
  $$
* The first positive eigenvalue of $H_*$ is $\lambda_*$ and is simple for large $N$. On dividing by $q^3$ it tends to $A$, and the next distinct value tends to $1/4+2\pi^2$.

Indeed in the reference list the lowest mode pair has opposite momenta $\pm\pi/N$. The competing periodic pairs have momenta $0,\pm2\pi/N$ with one sign chosen. Multiplication of the form bound in [3, equation (3)] by $q^2$ gives (2) because $\|D^\dagger\|=O(q^{-2})$.

For a centred first mode $f$ of $H_*$ with bounded norm there is therefore a real first mode $g$ of $H_c$ such that
$$
 \|g\|=\|f\|,\qquad \|g-f\|=O(q).
 \tag{3}
$$
To see this, the largest inverse eigenvalues after scaling differ by $O(q)$ by the variational principle. On projecting the perturbed eigenvector equation perpendicular to $f$, the inverse of the difference between that perturbed eigenvalue and the restricted reference operator is uniformly bounded by spectral separation. Choose the sign giving nonnegative overlap. This argument concerns norms of vectors, with no assertion of small error in their energies.

## A function of the spacings

For $1\le l<N$ let $V_l$ count the empty cyclic intervals of $l$ consecutive sites. With $V_0=N$ and $V_N=N\,1_{\{\varnothing\}}$, direct updating of the boundary bonds gives
$$
 -D V_l=\frac2{1+p}(V_{l+1}-(1+p)V_l+p V_{l-1}).
$$
Each boundary destroys a void when its exterior is occupied, with probability $1/(1+p)$ at refresh. It creates one from a lone occupied endpoint, with probability $p/(1+p)$, regardless of the exterior. These counts also apply at $l=1,N-1$. Thus
$$
 f=q^2\sum_{l=1}^{N-1}p^{-l/2}\sin(\pi l/N)V_l
 \tag{4}
$$
after centring is a first mode. Substitution gives $H_* f=\lambda_* f$, and the void sum distinguishes the full set from a singleton. It is uniformly bounded. In local differences we freely omit the centring.

For any nonempty state with clockwise spacings $d_i$ between consecutive defects, including the distance $N$ for a singleton, (4) before centring equals $\sum_i F(d_i)$ with
$$
 F(d)=q^2\sum_{1\le l<d}(d-l)p^{-l/2}\sin(\pi l/N).
$$
Extend $F$ by linear interpolation on $[0,N]$. Define
$$
 U(t)=\int_0^t e^{s/2}\sin(\pi s)\,ds,\qquad u(d)=qU(qd).
$$
Uniformly on this interval the slope of $F$ where defined is $u(d)+O(q^2)$, by a Riemann sum with $p^{-l/2}=e^{ql/2}(1+O(q))$. Also $|u'|\le C_0 q^2$ and $u(0)=0$.
In the rest of the proof positive comparison constants denoted by $C_0,c_0$ can change from line to line. In particular moving one defect a bounded distance without crossing another changes $f$ by $O(q)$. Inserting or deleting a neighbour of an existing defect also costs $O(q)$ by the same formula.

\newpage

# 3. Bond energies and a local comparison

Write $\mathcal E_c(v)=\langle v,H_cv\rangle$ and use $\mathcal E_*$ for the reference form, with two arguments for its bilinear version. For arbitrary $g$ let $h=g-f$. Define
$$
 \mathcal B(g)=\mathcal E_c(g)-2\mathcal E_*(f,g)+\mathcal E_*(f).
$$
For centred functions,
$$
 \mathcal E_c(g)-\lambda_*\|g\|^2
 =\mathcal B(g)-\lambda_*\|h\|^2.
 \tag{5}
$$

## Local notation

At an ordered clockwise bond fix the configuration $X$ outside its two sites. Write $v_{10},v_{01},v_{11}$ for function values with the indicated local pattern. Use
$$
 w=q^2p\,\mu_{\rm out}(X),\qquad
 \Delta v=v_{10}-v_{01},\qquad
 \delta v=v_{11}-(v_{10}+v_{01})/2,\qquad e=2q/(1+p).
$$
Here $\mu_{\rm out}$ is the product law on just the exterior. Each sum over bond data includes all exterior configurations. For $\mathcal E_*$ the contribution is
$$
 w\left((\Delta v)^2/2+e(\delta v)^2\right).
 \tag{6}
$$
This follows from the variance on the three patterns with conditional probabilities $(p,p,q)/(1+p)$.

For $\mathcal E_c$ the contribution is
$$
 w\left(\alpha_R(v_{11}-v_{10})^2+
          \alpha_L(v_{11}-v_{01})^2\right),
 \tag{7}
$$
where $\alpha_R$ equals one if the site just beyond the right end is empty and $c/2$ otherwise. Define $\alpha_L$ similarly. A refresh with two facilitating neighbours is shared by the two incident bonds. This proves (7), including the rate convention in the question.

Call a bond datum **isolated** if both immediate exterior sites are empty. The remaining data are grouped as follows.

## Three consecutive sites

Take a triple of consecutive sites with both immediate exterior sites empty. For each exterior configuration $X$ on the complement of the triple satisfying these two restrictions, group the first bond with third site occupied and the second bond with first site occupied. Both weights are
$$
 w'=q^3p\,\mu_{\rm out}(X),
$$
now with the exterior of the triple. No bond datum belongs to two groups. Any nonisolated bond data left over have at least two occupied exterior sites within distance two of the bond. Their total weight is $O(Nq^2q^2)=O(q^3)$. We call them the remainder.

For a triple use labels
$$
 P=011,\quad Q=110,\quad B=101,\quad Z=111,\quad
 S=010,\quad S_-=100,\quad S_+=001.
$$
Put
$$
 a=f_P-f_B,\quad b=f_Q-f_B,\quad s=a+b,\quad d=a-b.
$$
Here $a,b=O(q)$. If $l,r$ are the clockwise distances from the previous defect to the centre and from there to the next defect, respectively, in the configuration $S$, put $L=u(l)$ and $R=u(r)$. When the exterior has no defects use $l=r=N$. Then
$$
 \begin{aligned}
 f_P&=f_S-R+O(q^2), & f_Q&=f_S-L+O(q^2),\\
 f_B&=f_S-L-R+O(q^2), &
 f_{S_\pm}&=f_S\pm(L-R)+O(q^2).
 \end{aligned}
 \tag{8}
$$
These follow by shortening the successive spacings and using $F(1)=0$, $F(2)=O(q^2)$. For an empty exterior the two subtractions in $f_B$ shorten one and the same spacing by two. In particular $a=L+O(q^2)$ and $b=R+O(q^2)$.

## The comparison to prove

Set
$$
 k=\frac{2c}{2+c},\qquad
 t=1-\frac1{2k}=\frac{3c-2}{4c}.
$$
Define the number
$$
 K=\sum_{\rm isolated} w e(\delta f)^2
     +\sum_{\rm triples} w'
     \left(\frac{a^2+b^2}{2}-\frac{s^2}{4k}\right).
 \tag{9}
$$
Use the three nonnegative penalties
$$
 \begin{aligned}
 G&=\sum_{\rm isolated} w \left((\Delta h)^2+(\delta g)^2\right),\\
 T&=\sum_{\rm triples} w'
 \left((h_B-h_S-ts)^2+(g_Z-g_S+s/4)^2\right),\\
 R_0&=\sum_{\rm remainder}\text{contribution of (7) for }g .
 \end{aligned}
$$

**Local estimate.** For all $g$ and all sufficiently large $N$,
$$
 c_0(G+T+R_0)-C_0q^5
 \ \le\ \mathcal B(g)-K
 \le C_0(G+T+R_0)+C_0q^5 .
 \tag{10}
$$
In particular one need not assume regularity of the true eigenfunction near any collision.

\newpage

# 4. Proof of the local estimate

On an isolated bond the expression in $\mathcal B$ divided by $w$ is
$$
 \tfrac12(\Delta h)^2+2(\delta g)^2
   -2e\,\delta f\,\delta g+e(\delta f)^2 .
$$
After subtracting its part of (9), this is between fixed positive multiples of the summand in $G$ up to $O(e^2(\delta f)^2)$. The total error is $O(q^5)$ because $|\delta f|\le C_0 q$ and the weights sum to at most $Nq^2=q$. On the remainder the two terms of (7) control both differences in (6). Cauchy's inequality absorbs the mixed term into half of (7) plus $O(wq^2)$, giving both bounds at a total cost $O(q^5)$ there.

For a triple use
$$
 m=(g_P+g_Q)/2,\qquad x=g_B-m,\qquad y=g_Z-m,\qquad D_0=g_P-g_Q .
$$
Formula (7) on the two bonds together, divided by $w'$, gives
$$
 D_0^2/2+2y^2+c(x-y)^2.
$$
Temporarily omit the terms multiplied by $e$ from (6). Then the mixed term of $\mathcal B$ contributes $sx-dD_0/2$ and the constant contributes $(a^2+b^2)/2$. Completing the squares gives
$$
 \begin{aligned}
 &\frac{a^2+b^2}{2}-\frac{s^2}{4k}
 + k\left(x+\frac{s}{2k}\right)^2
 +(2+c)\left(y-\frac{c}{2+c}x\right)^2\\
 &\qquad +\frac12(D_0-d)^2+\frac d2(D_0-d).
 \end{aligned}
 \tag{11}
$$
The two central squares together are comparable to
$$
 (x+s/(2k))^2+(y+s/4)^2 .
$$
This uses $c/(2k(2+c))=1/4$. The omitted terms have absolute value at most
$$
 C_0 q\left((x+s/(2k))^2+(y+s/4)^2+(D_0-d)^2+q^2\right)
$$
by (6), $|d|+|s|=O(q)$ and the same bounds on the local differences of $f$. After weighting, the last error costs $O(q^5)$ since $\sum w'\le Nq^3=q^2$.

## Controlling the linear term

The states $P$ and $Q$ also occur as the pattern 11 on two **isolated** bonds, with the unused site of the triple now empty. Write $Z_0$ for the sum of the absolute values of $\Delta h,\delta g$ on these two isolated data. By (8),
$$
 \begin{aligned}
 g_P &=g_S+d/2+O(q^2+Z_0),\\
 g_Q &=g_S-d/2+O(q^2+Z_0).
 \end{aligned}
$$
Indeed $g_P$ is within $Z_0$ of $(g_S+g_{S_+})/2$, and the other case uses $S_-$. Their weights in $G$ are $w'p/q$ each. Any isolated datum can serve at most twice, by extending the bond at either end. Hence
$$
 \sum w' Z_0^2\le C_0 q G .
 \tag{12}
$$
In particular the weighted cost of $(D_0-d)^2$ is $O(qG+q^6)$. For any fixed $\varepsilon>0$ the cost in absolute value of the last linear term of (11) is at most
$$
 C_0q^5+C_0\big(\textstyle\sum w'd^2\big)^{1/2}
                  (qG)^{1/2}
 \le \varepsilon G+C_\varepsilon q^5.
$$
Here the $O(q^2)$ error in $D_0-d$ was treated directly and $\sum w'd^2=O(q^4)$.

Finally, $m=g_S+O(q^2+Z_0)$ and $f_B-f_S=-s+O(q^2)$, so
$$
 x+s/(2k)=h_B-h_S-ts+O(q^2+Z_0),\qquad
 y+s/4=g_Z-g_S+s/4+O(q^2+Z_0).
$$
Replacing the two squares by the ones in $T$ costs at most constant factors and another $O(qG+q^6)$ error, by (12). Taking $\varepsilon$ small and then $N$ large proves (10).

## Isolating the term of logarithmic size

Let $G_1=\sum_{\rm isolated}w(\Delta h)^2$ so $G-G_1=\sum_{\rm isolated}w(\delta g)^2$. The same estimates imply that whenever $G+T+R_0=O(q^5\log N)$,
$$
 \begin{aligned}
 \mathcal B(g)-K&\ge \tfrac12G_1-o(q^5\log N),\\
 \mathcal B(g)-K&=\tfrac12G_1+o(q^5\log N)
 \quad\text{if }G-G_1+T+R_0=O(q^5).
 \end{aligned}
$$
Indeed the isolated mixed terms cost $O((q^5G)^{1/2})$ by Cauchy's inequality. The linear triple term costs $O(q^5+(q^5 G)^{1/2})$ by the calculation after (12). The remaining squares in (11) are nonnegative with total at most $C_0(T+qG+q^6)$, and the terms with $e$ omitted there cost at most $C_0(qT+q^2G+q^5)$. Finally on the remainder the two-sided bounds already proved suffice. This retains the exact factor $1/2$ on the isolated gradient.

\newpage

# 5. Evaluation of the two coefficients

On the unit circle let defects form a Poisson process of intensity one. From a fixed point measure distances $X,Y$ to the previous and next defects, using $X=Y=1$ if there are none. Write
$$
 M=\mathbb E[U(X)^2],\qquad P_0=\mathbb E[U(X)U(Y)] .
$$
For the Bernoulli grid the corresponding expectations of bounded Lipschitz functions of the rescaled distances agree up to $O(q)$, even if a fixed number of sites near the origin is omitted. To see this, partition the circle into $N$ arcs of size $q$ and couple occupancy of each arc to a Bernoulli$(q)$ variable. The probability of any discrepancy or any multiple occupancy is $O(Nq^2)$ by a union bound. Omission costs another $O(q)$, and on a successful coupling both distances change by $O(q)$, choosing the origin at an arc boundary or omitting the arc that contains it. Factors for a fixed number of mandatory empty sites are $1+O(q)$.

On an isolated bond insert a single occupied site at one end and measure its distances to the neighbouring defects. Denote the corresponding $u$ values again by $L,R$. As in (8),
$$
 (\Delta f)^2=(L-R)^2+O(q^3),\qquad
 (\delta f)^2=(L+R)^2/4+O(q^3).
$$
Then (6), including nonisolated data of total weight $O(q^2)$ and local differences $O(q)$, gives
$$
 \lambda_*\|f\|^2=q^3(M-P_0)+O(q^4).
$$
Similarly, using (8) and (9), with $e=q+O(q^2)$,
$$
 K=q^4\left(M+\frac{c-2}{8c}\mathbb E[(U(X)+U(Y))^2]\right)+O(q^5).
 \tag{13}
$$
Indeed the isolated coefficient on the squared sum is $1/4$, and the triples contribute $-1/(4k)$. Their sum $(c-2)/(8c)$ comes from the constant in the completed squares. The coefficient $t$ instead specifies the location of their minimum in the correction variable.

## Closed form

For $x,y\in[0,1)$ we have
$\Pr(X>x,Y>y)=e^{-\min(x+y,1)}$. Integration with $U'(x)=e^{x/2}\sin(\pi x)$ yields, writing $v=e^{-1/2}$,
$$
 \begin{aligned}
 M &= 2\int_0^1e^{-x}U(x)U'(x)\,dx
 =\frac1{2A}+\frac{2\pi^2(1+v)}{A^2},\\
 P_0 &= 2\int_{x,y\ge0,\ x+y\le1} e^{-(x+y)/2}
                      \sin(\pi x)\sin(\pi y)\,dx\,dy\\
 &= \int_0^1 e^{-s/2}\left(\frac{\sin(\pi s)}{\pi}
                    -s\cos(\pi s)\right)ds
 =-\frac v{2A}+\frac{2\pi^2(1+v)}{A^2}.
 \end{aligned}
$$
For the second line reflect the other triangle by $(x,y)\mapsto(1-x,1-y)$. The one-dimensional integrals follow by integrating the exponentials, using
$$
 U(x)=\frac{e^{x/2}(\tfrac12\sin(\pi x)-\pi\cos(\pi x))+\pi}{A}.
$$
Consequently
$$
 \|f\|^2=V+O(q),\quad V=\frac{1+v}{2A^2}>0,\qquad
 K=q^4 V\left(C-\frac{2-c}{c}J\right)+O(q^5).
 \tag{14}
$$
Here $C=M/V$ and $J=(M+P_0)/(4V)$. It remains to bound the penalties in (10).

\newpage

# 6. An upper bound by collapsing runs

We construct functions $g$ with $\|g-f\|=O(q)$ after centring, satisfying
$$
 G_1=O(q^5\log N),\qquad G-G_1+T+R_0=O(q^5).
 \tag{15}
$$
Each run of consecutive defects is represented by its midpoint, which can be a half-integer. Use cyclic coordinates in lattice units. Write $m$ for the number of runs and $d_1,\ldots,d_m$ for the consecutive clockwise distances of these midpoints. As before use $N$ for a single spacing. Handle the empty and full configurations separately by setting $g=f$ there before centring.

Use the matrix
$$
 M_0=\begin{pmatrix}2&-1\\-1&2\end{pmatrix}.
$$
For $a,b\ge0$ with $a+b>0$, let $\Theta(a,b)$ be the angle from $M_0^{-1/2}(1,0)^{\mathsf T}$ to $M_0^{-1/2}(a,b)^{\mathsf T}$ divided by $\pi/3$. The angle between the two transformed axes is $\pi/3$ since the off-diagonal entry of $M_0^{-1}$ equals half its diagonal. Thus $\Theta(a,0)=0$, $\Theta(0,b)=1$ when defined, and $\Theta(a,b)+\Theta(b,a)=1$. Derivatives of order $j=1,2$ are bounded by $C_0(a+b)^{-j}$ by smoothness on the closed angular sector away from zero and homogeneity.

For a list $z=(z_1,\ldots,z_a)$ of positive spacings define
$$
 \Phi(z)=
 \sum_{k=2}^{a}\Theta(z_1+\cdots+z_{k-1},z_k)
 +\Theta(z_1+\cdots+z_a,N)\quad(a\ge1),
 \qquad\Phi(\varnothing)=0.
$$
For every $d_i$ take the two lists of all the other spacings, one beginning with $d_{i+1}$ and going forward, the other beginning with $d_{i-1}$ and going backward. Denote their $\Phi$ values by $\Phi_i^+,\Phi_i^-$. Define
$$
 B(d)=\sum_{i=1}^m u(d_i)(\Phi_i^++\Phi_i^-).
$$
The trial function is
$$
 g=\sum_i F(d_i)+t B(d)
     -\tfrac14\sum_{\text{runs of length at least three}}
           (u(d_{\rm left})+u(d_{\rm right})).
 \tag{16}
$$
For one run count the single spacing twice in the last sum if it occurs.

## How the correction works

Inserting a single zero in a positive list leaves $\Phi$ unchanged unless it is inserted at the beginning. In that case $\Phi$ increases by one, including the insertion into an empty list. Use the continuous extension at this one zero. Since $u(0)=0$, splitting a midpoint in two at zero separation increases $B$ by the sum of $u$ on its two adjacent spacings. This is exactly the trace needed in the first square in $T$.

In the estimates below polynomial factors in the number of defects are harmless. More precisely, write $P(K_0)$ for a fixed polynomial with positive coefficients, allowed to change at different occurrences, where $K_0$ is the number of occupied sites in the exterior plus a bounded constant. All its moments are bounded uniformly, even if a bounded number of sites are forced occupied or empty, by the bounded binomial factorial moments. On an event requiring $r$ specified exterior occupations its expected value with the event indicator is $O(q^r)$ by independence.

Collapsing a run changes the sum of $F$ by at most $C_0 q$ times the number of sites in the run, by the slope bound, dropping the internal gaps of length one. Both other terms in (16) are bounded by $qP(K_0)$. Thus $|g-f|\le qP(K_0)$ pointwise using uncentred values, and the norm bound follows. In particular all bond differences in (7) are $O(qP(K_0))$. The remainder bound $R_0=O(q^5)$ follows by forcing the two exterior occupations.

## Isolated bonds

For either singleton pattern or the doubleton in an isolated bond, the internal run is represented by a point at one endpoint or the midpoint. All other run representatives remain fixed. The last term in (16) changes by at most $q^2 P(K_0)$ between any two choices, since the new run is short and $|u'|\le C_0q^2$. The sum of $F$ has midpoint error $O(q^2)$ by the slope estimate. Its endpoint difference agrees with that of the original $f$ up to $q^2 P(K_0)$, since the neighbouring defects have been displaced by at most $K_0$ sites when forming the other representatives. If no others exist both endpoint differences are zero.

For the $B$ term let $b_0$ be the minimum sum of two consecutive spacings of the representatives for the left endpoint choice, taking $b_0=N$ when fewer than three representatives exist. In moving the representative by up to one unit, any such sum changes by at most one and stays comparable to its initial value. Differentiating the angles in $\Phi$ shows that the change in $B$ is bounded by
$$
 P(K_0)(q^2+q/b_0).
$$
The sum of the two arguments of each angle is at least $b_0$ up to constants, and at least $N$ for a terminal term. For the midpoint error use a second derivative along the moving coordinate. Since $|u''|\le C_0 q^3$, its bound for $B$ is $P(K_0)(q^3+q/b_0^2)$.

We claim
$$
 \mathbb E\left[P(K_0)/b_0^2\right]\le C_0 q^2\log N .
 \tag{17}
$$
For $r\ge1$ and $r<N$, the event $b_0\le r$ implies three distinct occupied sites in a cyclic interval of length at most $r+2$, by taking occupied sites nearest to the three midpoints. Either one is the inserted singleton or all are exterior. The former case costs at most $C_0(r+2)^2q^2$, the latter $C_0N(r+2)^2q^3$, by counting triples, also with the polynomial weight. Summing on dyadic shells and including $b_0=N$ proves (17). The same count gives $\mathbb E[P(K_0)/b_0^4]=O(q^2)$. Applying the first bound for endpoint differences and the second for midpoint errors gives $G_1=O(q^5\log N)$ and $G-G_1=O(q^5)$, using total isolated weight at most $q$.

## Triples

In a triple of Section 3 the states $Z$ and $S$ have the same midpoint list. For $B$ as a state rather than the function $B(d)$, the centre splits into two sites a distance two apart. If another pair of adjacent defects occurs anywhere in the exterior, use the crude $qP(K_0)$ bound for both differences in $T$. The weighted probability of such an event is $O(Nq^2)=O(q)$. With total triple weight $O(q^2)$ this contributes $O(q^5)$.

Otherwise the exterior sites occupied are all singletons. The last term in (16) for $Z$ differs from its value for $S$ by $-(L+R)/4$, equal to $-s/4+O(q^2)$. For $B$ and $S$ this term vanishes and the first term simply gives the original $f$ in each case. The change in the middle term is $t(L+R)$ at a zero split. Moving the two new sites outwards by one changes this trace by at most
$$
 P(K_0)(q^2+q/b_1),
$$
where $b_1$ is the smallest spacing in the unsplit configuration $S$. Indeed any two consecutive spacings after the split include an old spacing, shortened by at most one at either end. With no exterior defects the two new representatives have only terminal angles. In all cases the derivative bound applies along the entire split, including its one-sided limit at zero.

Now $\mathbb E[P(K_0)/b_1^2]\le C_0q$ by the same count as (17) for two sites. The probability bound is $C_0(r+1)(q+Nq^2)$ up to polynomial weighting, and summation on dyadic shells costs $O(q)$. Squaring and using the total triple weight gives $T=O(q^5)$. This completes (15).

## The leading gradient cost

For (16) we now prove
$$
 \limsup_{N\to\infty}\frac{G_1}{2q^5\log N}
 \le t^2\,\frac{3\sqrt3}{\pi}\,A V .
$$
Errors of squared norm $O(q^5)$ in the weighted vector of isolated differences may be dropped since the full squared norm is $O(q^5\log N)$.

First we may restrict to configurations of singletons. If the exterior contains an adjacent pair, the bound (17) with this additional event gains a factor $O(q)$. Indeed for each counted triple of occupied sites nearest to three distinct representatives, an adjacent pair requires either a new occupied site next to a selected one or two new adjacent occupied sites elsewhere. The selected sites are in distinct runs. The additional cost is at most $C_0(q+Nq^2)$, also with polynomial weights. The case $b_0=N$ follows from the same bound for an adjacent pair. Thus the omitted squared norm is $O(q^5)$ by the first difference estimate.

Only terms with $k=2$ in $\Phi$ need to be kept in the gradient. For $k\ge3$ use the minimum sum $b_2$ of three consecutive spacings, taking $N$ if there are fewer than four representatives. The analogous count for four sites gives
$$
 \mathbb E[P(K_0)1_{\{b_2\le r\}}]\le C_0 q^3(r+2)^3,\qquad 1\le r<N,
$$
so $\mathbb E[P(K_0)/b_2^2]=O(q^2)$. The endpoint difference bound with $b_2$ then suffices. Derivatives of the terminal angles are $O(1/N)$ and differentiating $u$ itself costs $O(q^2)$. The remaining finite difference of each angle can be replaced by its derivative in the direction of the move, evaluated at the initial configuration. Taylor error after multiplication by $u$ is bounded by $C_0q/b_0^2$, whose square is admissible by the fourth moment bound following (17).

For three consecutive occupied sites in cyclic order, write $a,b$ for their two spacings. Let $l,r$ be the spacings just before and just after that triple. The two $k=2$ terms combine to give the contribution
$$
 t\,(u(l)-u(r))\,v_j\cdot\nabla\Theta(a,b),
 \qquad
 v_1=(-1,0),\quad v_2=(1,-1),\quad v_3=(0,1)
$$
to the derivative of $h$ when the $j$th site of the triple is moved one unit clockwise. This uses $\Theta(a,b)+\Theta(b,a)=1$. With three defects in the entire ring $l=r$, and this contribution vanishes. For each moving site only triples containing it contribute.

Cross terms between distinct triples cost $O(q^5)$ in total. Conditional on the moving occupied site, for two distinct contributing triples with spans $a+b$ in respective dyadic shells of upper ends $R\le S$, two further sites lie within $R$ and at least one more lies within $S$ of the moving site. For at least four sites in the ring the two triples use distinct sets. The probability bound $C_0 q^3 R^2 S$ times the derivative product bound $C_0q^2/(RS)$ sums to $O(q^4)$ over dyadic $R\le S\le 2N$. Indeed $\sum_S\sum_{R\le S}R=O(N)$ on these scales. Multiplication by total single-bond weights at most $q$ gives the assertion.

## The angular sum

For the diagonal terms observe that $w=q\mu(\eta)$ for the full configuration $\eta$ with the moving site occupied and the destination empty. We may bound above by including all three moves for each triple regardless of availability. Sum over its leftmost site in cyclic order and $a,b\ge1$ with $a+b<N$. For a specified triple its three occupations cost $q^3$. In the remaining interval let $l,r$ be distances to the nearest exterior sites from its ends, with $l=r=N-a-b$ if there is no such site. We can drop the requirement of empty interior and all other isolation restrictions once this exterior quantity is used, by nonnegativity. We obtain
$$
 G_1\le t^2 q^5
 \sum_{a,b\ge1,\ a+b<N}
 W_N(a,b)\,\nabla\Theta(a,b)^{\mathsf T}M_0\nabla\Theta(a,b)
 +o(q^5\log N),
$$
where
$$
 W_N(a,b)=\mathbb E[(U(ql)-U(qr))^2].
$$
The prefactor uses $qNq^3 q^2=q^5$, and $\sum_j v_j v_j^{\mathsf T}=M_0$ with column vectors. The expectation is bounded and equals $2(M-P_0)+O(q(1+a+b))$ by the coupling of Section 5, since removing an arc of length $q(a+b)$ risks a lost point with probability at most that length and otherwise changes distances by at most that amount. Thus its replacement by $2 A V$ costs $O(1)$ inside the sum.

Finally the unweighted sum is
$$
 \sum_{a,b\ge1,\ a+b<N}
 \nabla\Theta(a,b)^{\mathsf T}M_0\nabla\Theta(a,b)
 =\frac{3\sqrt3}{\pi}\log N+O(1).
$$
Indeed the integrand is homogeneous of degree $-2$ with derivatives bounded by $C_0(a+b)^{-3}$, so unit cells give bounded total error on passing to an integral outside a fixed neighbourhood of the origin. The omitted strips along the axes and the outer boundary have bounded cost. With $y=M_0^{-1/2}(a,b)^{\mathsf T}$ the area element is $\sqrt3\,dy$, the integrand is $(3/\pi)^2/|y|^2$ and the sector has angle $\pi/3$. The radial upper limit in each direction is comparable to $N$. This proves the claimed upper bound.
\newpage

# 7. Three defects and the sharp lower bound

Suppose $G+T=O(q^5\log N)$. We prove
$$
 \liminf_{N\to\infty}\frac{G_1}{q^5\log N}
 \ \ge\ \frac{3\sqrt3}{\pi}\,2t^2(M-P_0). \tag{18}
$$
Use lattice units and radii
$$
 r_0=(\log N)^2,\qquad r_1=N/(\log N)^2 .
$$
Sum over exterior sets $Y$ of defects with the full product weights $\mu(Y)=q^{|Y|}p^{N-|Y|}$. Require mutual cyclic separations in $Y$ greater than $20r_1$. For each $Y$ integrate over real centres $x\in[10r_1,N-10r_1]$ at cyclic distance greater than $10r_1$ from $Y$. Write $d\nu=q\,\mu(Y)\,dx$ with summation understood and both restrictions imposed. This measure has mass $1-o(1)$. Indeed the expected number of close pairs is $O(Nr_1 q^2)$ and the excluded fraction of centres is $O((1+|Y|)r_1/N)$.

Let $U_-,U_+$ be $U$ of the rescaled distances from $x$ to the preceding and following defects of $Y$, using distance $N$ on both sides when $Y$ is empty. The coupling of Section 5 and boundedness give
$$
 \int (U_--U_+)^2\,d\nu=2(M-P_0)+o(1). \tag{19}
$$
The extra continuous offset of the centre costs at most $O(q)$ in this comparison, by omitting its cell as in Section 5.

### Interpolating the energy

For ordered integer triples $y_1\le y_2\le y_3$ near the centre, interpolate the values
$$
 H_Y(y)=h(Y\cup\{y_1-2,y_2,y_3+2\}).
$$
The shifts keep the three sites separated by at least two. Use the usual subdivision of each unit cube by ordering the three fractional parts. Its six tetrahedra have vertex chains increasing by one coordinate at a time, in decreasing order of the corresponding fractional parts. The ordered region is a union of whole tetrahedra since at equal integer parts the order is fixed by the subdivision.

\newpage

Use orthogonal coordinates with axial unit vector $(1,1,1)/\sqrt3$, so $x=(y_1+y_2+y_3)/3$, and polar coordinates $r,\theta$ in the perpendicular plane. The ordered region cuts out an angle $\pi/3$ there, by the six permutations. Use $\theta=0$ for $y_1=y_2$ and $\theta=\pi/3$ for $y_2=y_3$. Integrate on the restricted centres and $r_0\le r\le r_1$. Denote the two traces by $H_L,H_R$.

On each tetrahedron the integral of the squared gradient of the affine interpolant is one sixth of the sum of the three squared edge differences along the chain. An axis edge occurs in at most six chains. Indeed if $j$ of the two other coordinates have already increased, there are $\binom2j j!(2-j)!$ possibilities, summed over $j=0,1,2$. Each edge is an isolated bond move because the other sites are at distance at least two from both choices. Its weight in $G_1$ is
$q^{|Y|+4}p^{N-|Y|-3}=q^4p^{-3}\mu(Y)$.
There is no double use between different exterior sets. In either endpoint configuration the three added sites form a unique cluster, with diameter below $3r_1$ even allowing for interpolation, while the remaining sites are farther than $5r_1$ from the cluster and from one another. The cut at zero avoids any choice of lifts for the cluster.

Integrate first over this part of the wedge, allowing the full energy of every intersecting tetrahedron as an upper bound. The volume element is $\sqrt3\,dx\,r\,dr\,d\theta$. Retaining just the angular derivative and applying Cauchy's inequality in $\theta$ yields
$$
 G_1\ge \frac{3\sqrt3}{\pi}\,q^5 p^{-3}
 \int\!\int_{r_0}^{r_1}
 \left|\frac{H_L-H_R}{q}\right|^2\frac{dr}{r}\,d\nu .
 \tag{20}
$$
This comparison uses only continuity and piecewise linearity on each circular arc.

\newpage

### The values forced on the two faces

On the left face the interpolant uses convex combinations of vertex values with $y_1=y_2$ because this is a face of the subdivision. Those sites give a triple pattern $B$ in Section 3 with one additional defect at $y_3+2$. The two defects around the missing centre are separated by two. The right face works with $y_2=y_3$ and the additional defect at $y_1-2$. In either case that additional site is at distance $\sqrt{3/2}\,r+O(1)$ from the missing centre. Indeed the left face before rounding has coordinates
$$
 (x-r/\sqrt6,\ x-r/\sqrt6,\ x+2r/\sqrt6)
$$
and the right face is its reversed reflection. All the required exterior vacancies hold for large $N$.

At each face vertex replace $h_B$ by $h_S+ts$ as in $T$, writing $e$ for the error. Each such triple weight is $q^4p^{-3}\mu(Y)$. Every vertex is used over area $O(1)$ in $dx\,dr$ since the face coordinates are linear of rank two. Each datum determines the vertex and exterior up to bounded multiplicity, because the additional defect is the unique exterior one within $3r_1$ of the centre of that triple. Consequently the interpolated errors on either face obey
$$
 \int\!\int_{r_0}^{r_1}
      |e_{\rm interp}/q|^2\frac{dr}{r}\,d\nu
 \le \frac{C_0}{r_0 q^5} T=o(\log N). \tag{21}
$$
Here we used convexity of the square at each point. By (8) and the Lipschitz property of $U$, the replacement $s/q$ equals $U_-+O(q(r+1))$ on the left and $U_++O(q(r+1))$ on the right. In either case one spacing is short and the other reaches the exterior, or goes almost all the way around the circle when $Y$ is empty. The uniform error tends to zero.

\newpage

### Comparing the collapsed configurations

It remains to compare the two interpolations of $h_S$. With $j=\lfloor x\rfloor$ each collapsed configuration consists of $Y$ and two sites straddling $j$, both at distance of order $r$. Move the left one to $j-1$ and then the right one to $j+1$, one lattice step at a time. The common endpoint is the same for every vertex at $(x,r)$. These are isolated bond moves. Each has weight $q^3p^{-2}\mu(Y)$ in $G_1$.

For each fixed $r$ there is bounded multiplicity in summing these paths over $j$, both faces and the possible vertices. Indeed the two initial sites relative to $j$ have a bounded number of choices from rounding the two face formulas. The moving edge identifies the cluster and the unique other site within $4r_1$ of the edge. This other site either fixes $j$ directly when it is $j-1$, or is the original right site, fixing $j$ up to the bounded list of offsets. Each path is monotone on each leg. These bounds are uniform in $r$.

Write $D_S$ for the difference of the interpolated collapsed values. Cauchy's inequality along the paths of length $O(r)$ and convexity on each face now give
$$
 \int |D_S/q|^2\,d\nu\le C_0 r q^{-4}G_1.
$$
Integration with $dr/r$ costs at most $C_0 r_1 q^{-4}G_1=O(qr_1\log N)=o(\log N)$. Together with (21) this yields
$$
 \int\!\int_{r_0}^{r_1}
 \left|\frac{H_L-H_R}{q}-t(U_--U_+)\right|^2
 \frac{dr}{r}\,d\nu=o(\log N).
$$
Use the triangle inequality in this square norm, (19), (20) and $\log(r_1/r_0)\sim\log N$ to obtain (18). The factor $\sqrt3$ in that bound comes from axial length per unit change of the arithmetic centre. The other factor $3/\pi$ is reciprocal angular width.

\newpage

# 8. The spectral comparison at logarithmic precision

Use (16) as a trial function after centring. It has squared norm $V+O(q)$ by (14) and Section 6. The last estimate of Section 4, (15), and the upper bound on $G_1$ give through (5)
$$
 \lambda_c\le\lambda_*+
 q^4\left(C-\frac{2-c}{c}J\right)
 +\left(t^2\,\frac{3\sqrt3}{\pi}\,A+o(1)\right)q^5\log N.
$$
Here the $O(q)$ error in the squared norm affects the term of order $q^4$ by only $O(q^5)$.

For the lower bound use the true first eigenvector $g$ as in (3). By (5),
$$
 \mathcal B(g)=(\lambda_c-\lambda_*)\|f\|^2+\lambda_*\|g-f\|^2.
$$
The last term is $O(q^5)$, so (14) and the upper bound just proved imply $\mathcal B(g)-K\le O(q^5\log N)$. By (10) this gives exactly the required penalty bound $G+T+R_0=O(q^5\log N)$. Use the lower bound of Section 4 retaining $\tfrac12 G_1$, followed by (18). Since $M-P_0=AV$, division by $\|f\|^2$ gives the matching lower bound. This proves (1).

The two contact coefficients are $1/4$ and $1/2$. Squaring and subtracting gives $3/16$, explaining the factor $9\sqrt3/(16\pi)$ in the question.

## Where precision is lost

Even the mixed terms controlled in Section 4 can cost $O(q^5\sqrt{\log N})$ in these bounds. The inner and outer cutoffs in (20) also discard a range of logarithmic length of order $\log\log N$. A coefficient at order $q^5$ would require information beyond the leading angular energy. We leave open the existence and value of a finite limit, including the possibility of a further unbounded term on the normalized scale.

\newpage

# 9. Small rings and cross-checks

The following are finite checks of the definitions. They play no role in the asymptotic proof. Each entry is rounded down with error strictly between zero and $10^{-11}$.

| $N$ | $\lambda_1$ | $\lambda_2$ |
|---:|---:|---:|
| 5 | 0.14003318373 | 0.14956659731 |
| 6 | 0.07234264045 | 0.09024426798 |
| 7 | 0.04237660402 | 0.05418697753 |
| 8 | 0.02700452094 | 0.03384405719 |
| 9 | 0.01827909674 | 0.02248300577 |

The checker uses the integer matrix of $NH_c$ on the full nonempty class. It calculates the characteristic polynomial and divides out its simple zero. All remaining roots are positive by reversibility. Rescale the variable to make the endpoints integers and call the resulting polynomial $P$ with positive leading coefficient. Its degree is even. All coefficients of $P(a-y)$ are positive at the proposed lower endpoint $a$, ruling out any root at or below $a$. At the upper endpoint $b$ a negative coefficient of $P(b-y)$ implies some root lies below $b$. Indeed if all roots were at least $b$, the polynomial would be a positive multiple of a product of factors $y+r$ with $r\ge0$. This test does not require the gap to be simple.

A separate program forms the full symmetric matrix from tensor products and tests the void mode by direct bond updates. It checks the quadratic completion and the shift to $h_B-h_S$ with exact rational arithmetic. Further checks count tetrahedron incidences, compare angular sums on successive scales and evaluate the constants by integrating over the Poisson distances, with cases of zero, one and at least two exterior points distinguished. Neither a small ring nor a sampled angular sum determines the limit in the question.

\newpage

# References and scope

1. R. Jack, P. Mayer and P. Sollich, [Mappings between reaction-diffusion and kinetically constrained systems](https://arxiv.org/abs/cond-mat/0601529), Sections 1 and 2, especially the discussion following (3) and the discussion of (45). Our time convention uses refresh rates. In their notation the ratio of the two elementary transition rates is $q/(1-q)$.
2. N. Cancrini, F. Martinelli, C. Roberto and C. Toninelli, [Kinetically constrained spin models](https://arxiv.org/abs/math/0610106), Theorem 6.4 on the line.
3. L. Eriksson, [The sharp low-density spectral gap of the one-dimensional Fredrickson–Andersen model](https://airr.science/papers/ARR-2026-5KJF7KDFN58S5AHG/ARR-2026-5KJF7KDFN58S5AHG-v1.pdf), AIRR preprint v1, 25 December 2026. We use the finite inverse bound in Theorem 2 and the reference diagonalization in Section 2.1. Section 6 treats void observables.

The related [Physics Commons submission 13196](https://github.com/OpenRSI-Foundation/physics-commons/issues/13196) concerns approach to equilibrium at fixed density on the infinite line from arbitrary nonempty initial states. It points to [3]. The question here fixes $q=1/N$ and compares two finite-volume equilibrium spectral gaps. We do not address the fixed-density initial-state question.
