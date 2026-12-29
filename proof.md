# A half transmitter built only by weakening bonds

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

A spinless fermion incident from a filled lead on a contact with an empty lead has two possible outgoing channels. Can a long sequence of individually weak bond changes split the outgoing probability equally across essentially the entire band?

## Model

Use the nearest-neighbor hopping equation on $\mathbb Z$
$$
 a_j u_{j+1}+a_{j-1}u_{j-1}=2\cos k\,u_j .
$$
All hoppings equal one except $a_1,\ldots,a_n$. They are positive and real. There is no on-site potential. With $0<k<\pi$, take $u_j=e^{-ikj}+r e^{ikj}$ far to the left and $u_j=t e^{-ikj}$ far to the right, and put $T(k)=|t|^2$. The sign of the incident wave corresponds to positive group velocity.

For a single occupied incoming channel at every energy and an empty other input, the binary entropy of the outgoing occupation at that energy is $H(T)$, where
$$
 H(x)=-x\log x-(1-x)\log(1-x),\qquad H(0)=H(1)=0 .
$$
Use the entropy per incoming particle in the energy-uniform scattering ensemble,
$$
 S(a)=\tfrac12\int_0^\pi H(T(k))\sin k\,dk .
$$
The band has width four, hence the stated normalization. The entropy is largest at half transmission. This definition does not require a time-dependent quench or a claim about subleading entanglement at finite times.

For $B>0$ the permitted designs obey
$$
 0\le-\log a_j\le B/\sqrt n,\qquad 1\le j\le n.
$$
The contact may only weaken bonds and the design is common to all energies. Throughout, logarithms are natural.

\newpage

# 1. Question and bounds

**Question.** Determine the threshold
$$
 B_*=\inf\left\{B>0:\ \lim_{n\to\infty}
 \max_{e^{-B/\sqrt n}\le a_j\le1} S(a)=\log2\right\}.
$$
An alternative characterization giving arbitrarily tight certified bounds would suffice.

**Theorem.** The bounds
$$
 \boxed{\sqrt{2\log2}\le B_*\le 2\sqrt{\log2}}
 \tag{1}
$$
hold. In particular a uniformly vanishing change per bond is enough. If the upper bound on $-\log a_j$ is $o(1/\sqrt n)$, then the maximal entropy tends to zero.

The lower bound applies even to a subsequence attaining the ideal limit. For the upper bound we construct a modulation with increasing local wave number. Its scattering has a single resonant crossing at almost every incoming momentum.

## Why the restrictions matter

With stronger bonds allowed there is a two-bond solution at finite strength. At two adjacent bonds of strengths $a,b$, if $a^2+b^2=2$ then $T=a^2b^2$ for every $k$. Indeed put the shared site at zero and write $z=e^{-ik}$. Evaluating the equations at $-1$ and $1$ gives $a u_0=1+r$, $b u_0=t$. The equation at zero then gives
$$
 (z^{-1}+z-(a^2+b^2)z)u_0=a(z^{-1}-z).
$$
Thus $a^2,b^2=1\pm1/\sqrt2$ give exact half transmission. An energy-independent transmission also occurs for conformal defects with local fields [1]. Neither construction obeys our weak, one-sided constraint.

Finally, for sequences of contacts $S\to\log2$ is equivalent to $T\to1/2$ in measure on every compact interior momentum interval. This follows from strict maximality and continuity of $H$, boundedness, and exhaustion by interior intervals.

\newpage

# 2. Flux transfer and the trace estimate

Use the states $(u_j,a_{j-1}u_{j-1})^t$. With $E=z+z^{-1}$ write
$$
 M_j=\begin{pmatrix} E/a_j&-1/a_j\\a_j&0\end{pmatrix}
     =\operatorname{diag}(a_j^{-1},a_j)M_0,\qquad
 M_0=\begin{pmatrix}E&-1\\1&0\end{pmatrix}.
$$
For $z=e^{ik}$ set $P_k=\left(\begin{smallmatrix}e^{ik}&e^{-ik}\\1&1\end{smallmatrix}\right)$. In this basis $M_0$ is $R=\operatorname{diag}(e^{ik},e^{-ik})$. Real determinant-one matrices in the original basis become matrices
$$
 U=\begin{pmatrix}\alpha&\beta\\\bar\beta&\bar\alpha\end{pmatrix},
 \qquad |\alpha|^2-|\beta|^2=1 .
$$
Solving the two-channel matching gives $T=1/|\alpha|^2$ for the product from 1 to $n$ in this basis. In particular $T$ is continuous in the hoppings at each interior $k$, and dominated convergence implies the maxima defining the question exist by compactness.

## A finite form of the whole-line sum rule

For arbitrary positive $a_j$, possibly above one, we use
$$
 \frac1\pi\int_0^\pi \sin^2 k\,[-\log T(k)]\,dk
 \le\sum_{j=1}^n\left[-\log a_j+\tfrac12(a_j^2-1)\right].
 \tag{2}
$$
This is a specialization of the sum rules in [2, Section 10]. We include the proof since changing the background hopping below may create bound states.

Form the rational function
$$
 F(z)=\frac{(1,-z)\,(z M_n)\cdots(z M_1)\,(1,z)^t}{1-z^2}.
$$
On the unit circle its modulus is $1/\sqrt T$, by reading the second diagonal entry in the wave basis. Its only possible poles are at $z=\pm1$.

\newpage

## Checking the bound-state sign

At zero, direct multiplication gives
$$
 \log F(z)=-\sum_j\log a_j+z^2\sum_j(1-a_j^2)+O(z^4).
$$
Indeed in the product applied to $(1,z)^t$ the ratio of second to first component after step $j$ is $a_j^2 z+O(z^3)$. The first component at that step is multiplied by $(1+(1-a_{j-1}^2)z^2+O(z^4))/a_j$ with $a_0=1$. The final row and denominator supply $1-a_n^2$ in the second-order coefficient.

Each zero $x$ of $F$ in the unit disk is real and nonzero. The initial column selects a solution decaying at the left infinity and the final row enforces decay at the right. Thus $x+x^{-1}$ is an eigenvalue of a self-adjoint operator and is real, forcing $x$ real when $|x|<1$.

For each such zero with multiplicity divide out $(x-z)/(1-xz)$. This leaves a zero-free function in the disk with the same boundary modulus. For its log modulus the constant and second cosine coefficients are the real constant and second Taylor coefficients of its analytic logarithm. This holds at the boundary in $L^1$, since the only possible boundary singularities are logarithms of the distance to $\pm1$. Equivalently use the power series of $\log(1\pm z)$ in $L^2$ and analytic factors nonzero on the closed disk.

The left side of (2) is the constant coefficient minus half the second coefficient, by $\sin^2 k=(1-\cos2k)/2$ and the symmetry of $F$. Removing the zero $x$ changes that combination by
$$
 -\log |x|-\tfrac14(x^{-2}-x^2)
 =s-\tfrac12\sinh(2s)\le0,\qquad s=-\log|x|.
$$
This proves (2). When the strength bound is $o(n^{-1/2})$, its right side is $o(1)$ by Taylor expansion. Then $T\to1$ in measure in the interior and $S\to0$ as claimed.

\newpage

# 3. Subtracting the common weakening

Write $h=n^{-1/2}$ and let $\lambda=e^{-Bh/2}$. On the device use the rescaled hoppings $a'_j=a_j/\lambda$, keeping unit leads for this new problem. Let $T'(p)$ denote its transmission at energy $2\cos p$. The corresponding original momentum is
$$
 k(p)=\arccos(\lambda\cos p).
$$
For $p$ in any fixed compact subinterval of $(0,\pi)$, uniformly over all contacts,
$$
 T(k(p))=T'(p)(1+O(h)).
 \tag{3}
$$
In fact $M_j(2\lambda\cos p,a_j)=D M_j(2\cos p,a'_j)D^{-1}$ with $D=\operatorname{diag}(1,\lambda)$. Thus in channel coordinates the two products are conjugate by $P_{k(p)}^{-1}D P_p=I+O(h)$ with the same estimate for its inverse. This changes the upper left entry by $O(h)$ times the original norm, at most twice its modulus times $O(h)$ by the displayed matrix structure. This proves (3) regardless of product growth.

If a sequence approaches the ideal entropy, $T'(p)\to1/2$ in measure on compact interior intervals. Indeed $k(p)$ tends to $p$ with derivative tending to one there. In applying (2) to $a'_j$, extract an almost everywhere converging subsequence and use Fatou. With $d_j=-\log a'_j$ we obtain
$$
 \tfrac12\log 2
 \le\liminf\sum_j\left(d_j+\tfrac12(e^{-2d_j}-1)\right)
 \le\limsup\sum_j d_j^2
 \le B^2/4,
$$
since $|d_j|\le Bh/2$ and $nh^3\to0$. One may first select a subsequence realizing the lower limit. This proves the lower bound of (1).

The common weakening has been removed by a change of the energy variable. Using (2) without this step would give a weaker constraint on one-sided designs.

\newpage

# 4. A family of graded contacts

Take $B=2\sqrt{\log2}$ and define
$$
 F_0(\omega)=\frac{\omega-\sin\omega}{\pi},
 \quad 0\le\omega\le\pi,\qquad
 \Omega(x)=F_0^{-1}(x),\qquad
 \Phi(x)=\int_0^x\Omega(u)\,du .
$$
Fix $0<\delta<\pi$. On sites $j$ with $j/n\ge F_0(\delta)$ set
$$
 -\log a_j=\tfrac12 B h(1+\cos\phi_j),\qquad
 \phi_j=n\Phi(j/n).
 \tag{4}
$$
Use $-\log a_j=Bh/2$ elsewhere. The scaled contact of Section 3 is free before the modulation, with $d_j=h b\cos\phi_j$ on the modulation, $b=B/2$. We show for the rescaled problem
$$
 T'(p)\longrightarrow\tfrac12,\qquad
 \delta/2<p<\pi/2.
 \tag{5}
$$
The same holds on the reflected interval by the staggered transformation $u_j\mapsto(-1)^j\bar u_j$, which sends $p$ to $\pi-p$. By (3) and the change of variable to $k(p)$ on compact intervals, these contacts give an entropy lower limit at least $\log 2$ times the fraction of the energy band represented by those intervals. Sending $\delta$ down to zero proves the claimed upper bound for the maxima at this $B$. Each fixed $\delta$ supplies designs for all sufficiently large $n$.

## Interaction coordinates

Fix $p$ as in (5), and write $R=\operatorname{diag}(e^{ip},e^{-ip})$. In the wave basis remove the free rotation after each step by conjugating the product through step $j$ on the left by $R^{-j}$. The resulting step is exactly
$$
 U_j=\exp(hG_j),\quad
 G_j=b\cos\phi_j
 \begin{pmatrix}
 -i\cot p& e^{-i(2j+1)p}/(i\sin p)\\
 \overline{e^{-i(2j+1)p}/(i\sin p)}&i\cot p
 \end{pmatrix}.
$$
These matrices in the exponent are traceless with imaginary diagonal and conjugate off-diagonal entries. Their exponentials preserve the transfer form on page 3.

\newpage

# 5. Removing nonresonant terms

Fix $p,\delta$ as in (5). Constants in Sections 5–7 may depend on them. Extend $\Omega,\Phi$ smoothly slightly beyond the modulated range, which stays away from zero. The first-order phases in the upper row of $G_j$ are $\pm\phi_j$ on the diagonal and $\phi_j-2pj,-\phi_j-2pj$ off the diagonal. Only $\psi_j=\phi_j-2pj$ has a stationary point modulo $2\pi$ on this range, at $x_*=F_0(2p)$ in scaled position. The corresponding phase increments are the listed scaled phase derivatives up to $O(h^2)$, since $1/n=h^2$. The other increments are uniformly separated from $2\pi\mathbb Z$ for the fixed $p,\delta$.

We detail a discrete change of coordinates to avoid uncontrolled error over $n$ sites. Put
$$
 A_j=\begin{pmatrix}0&g e^{i\psi_j}\\
                \bar g e^{-i\psi_j}&0\end{pmatrix},\qquad
 g=\frac{b e^{-ip}}{2i\sin p}.
$$
For each remaining summand of $G_j-A_j$ written as $c e^{in\varphi(x)}$, $x=j/n$, take its contribution to $X_j$ to be
$$
 \frac{c e^{in\varphi(x)}}{e^{i\varphi'(x)}-1}.
$$
Use conjugate entries for the lower row. These are bounded smooth amplitudes times the same fast exponentials and preserve the algebra's symmetry. Taylor expansion on adjacent sites gives $X_{j+1}-X_j=G_j-A_j+O(h^2)$.

Replacing each step by $e^{-hX_{j+1}}U_j e^{hX_j}$ gives
$$
 \exp(hA_j+h^2 B_j+O(h^3)).
 \tag{6}
$$
All these transformations telescope except at the two ends. In (6) the second-order term is a sum of commutators of first-order exponents with bounded smooth amplitudes. To see this multiply the three Taylor series and take the logarithm near identity. In the quadratic terms replace $X_{j+1}$ by $X_j+G_j-A_j$ at error $O(h^2)$ in that coefficient.

\newpage

## Second-order resonances

The diagonal of $B_j$ is imaginary. In its upper off-diagonal entry only commutators of a diagonal and an off-diagonal term can enter. The possible phases are
$$
 -2pj,\qquad \pm2\phi_j-2pj .
$$
Their scaled derivatives modulo $2\pi$ vanish at most at $\Omega=p$ and $\Omega=\pi-p$, including possible endpoints and coincidences with the first-order crossing.

Pick $\eta>0$ small. Multiply the off-diagonal part of $B_j$ by a smooth cutoff equal to zero within distance $\eta$ in $x$ from these points and one outside distance $2\eta$. Apply the same difference construction to this cut-off term using a change $e^{h^2 Y_j}$ of order two. All denominators on the support are separated from zero for fixed $\eta$. At the ends of the modulated interval the basis changes tend to identity at fixed $\eta$. The steps are now
$$
 \exp(h A_j+h^2 D_j+E_j),
 \qquad D_j=\operatorname{diag} B_j,\quad
 \limsup_{n\to\infty}\sum_j\|E_j\|\le C\eta .
 \tag{7}
$$
Indeed the residual terms outside the omitted neighborhoods are $O_\eta(h^3)$ per site including cross terms with $hA_j$. At most $C(n\eta+1)$ sites have an extra off-diagonal term bounded by $C h^2$ with $C$ independent of $\eta$. In (7), $D_j$ denotes the diagonal matrix obtained by discarding the off-diagonal entries, so the exponential would be unitary if $A_j=E_j=0$.

## Controlling errors in products

If the products over **all subintervals** of an unperturbed list of matrices have norm bounded by $K\ge1$, changing the factors by additive errors of total norm $s$ changes any such product by at most $K(e^{Ks}-1)$. This follows by expanding and bounding the intervening subproducts. For bounded exponents, perturbing an exponent by an error of norm at most one gives an additive matrix error at most a fixed constant times that norm by the exponential series.

\newpage

# 6. The first-order crossing

For now omit $E_j$ in (7). Define
$$
 t_j=(j-n x_*)h,\quad \beta=\Omega'(x_*)>0 .
$$
On $|t_j|\le R$ for fixed $R$, Taylor expansion gives
$$
 \psi_j=n(\Phi(x_*)-2px_*)+\tfrac12\beta t_j^2+O_R(h).
$$
Conjugating by a fixed diagonal unitary for this $n$ removes the constant phase including the phase of $g$. With time increment $h$, the products through the central region therefore converge to the transfer of
$$
 \dot x=G e^{i\beta t^2/2}y,\qquad
 \dot y=G e^{-i\beta t^2/2}x,\qquad G=|g| .
 \tag{8}
$$
The coordinates $x,y$ here are components of a solution. This convergence holds on every subinterval of $[-R,R]$, up to the same endpoint phases. Indeed each step differs from the differential equation's step by $O_R(h^2)$ including the bounded $h^2D_j$, and bounded-interval propagation gives total error $O_R(h)$. Grid rounding at the ends costs $O_R(h)$.

## The tails outside the crossing

We show that on each remaining side the products on arbitrary subintervals differ from diagonal unitary matrices by $O(1/R)$ for $R$ sufficiently large and $n$ large at fixed $R$. Write
$$
 \Delta_j=\psi_{j+1}-\psi_j,\qquad d_j^*=|j/n-x_*| .
$$
Monotonicity of $\Omega$ with positive bounded derivative on the relevant compact range gives $|e^{i\Delta_j}-1|\ge c d_j^*$ for $|t_j|>R$ and large $n$, since the increment differs from $\Omega(j/n)-2p$ by $O(h^2)$ and stays away from the other multiples of $2\pi$. Also $|\Delta_{j+1}-\Delta_j|\le C h^2$.

\newpage

Use an off-diagonal matrix $Z_j$ with upper entry $h g e^{i\psi_j}/(e^{i\Delta_j}-1)$ and conjugate lower entry. Then
$$
 \|Z_j\|\le C h/d_j^*,\qquad
 Z_{j+1}=Z_j+hA_j+O(h^3/(d_j^*)^2).
$$
The same estimates apply one site beyond a cut, with possibly a smaller constant in the denominator bound. In particular these endpoint transforms have size $O(1/R)$ in the exponent.

Conjugate the step to
$$
 e^{-Z_{j+1}}e^{h A_j+h^2 D_j}e^{Z_j}.
$$
Its logarithm close to the identity equals
$$
 h^2D_j+\tfrac12[hA_j,Z_j]+O(h^3/(d_j^*)^2).
 \tag{9}
$$
For clarity, after replacing $Z_{j+1}$ by $Z_j+hA_j$ the logarithm is analytic in the three small arguments $Z_j,hA_j,h^2D_j$. It vanishes identically when the last two are zero. Consequently every cubic and higher term contains one of the last two arguments. Their total is bounded by $C h(h/d_j^*)^2$. In the quadratic terms containing $h^2D_j$, the error is $O(h^3/d_j^*)$. The remaining quadratic term follows by multiplying the series. A remainder merely cubic in $\|Z_j\|$ would not suffice here.

The first two terms of (9) are diagonal and anti-Hermitian, since the commutator of these two conjugate off-diagonal matrices is imaginary diagonal. Furthermore
$$
 \sum_{|t_j|>R}\frac{h^3}{(d_j^*)^2}\le C/R
$$
on the modulated range by summing the inverse squares at distances at least $Rh$ in the scaled position, spaced by $h^2$. The product comparison on page 8 against diagonal unitary steps and the endpoint transformations prove the tail assertion. In particular the possibly accumulating diagonal phases do not change the desired magnitude.

\newpage

# 7. Passage to the full transfer

For some fixed large $R_0$, the tail bound with this cut and bounded-interval propagation in the middle show that every subproduct omitting $E_j$ in (7) has norm bounded by a common constant independent of $n$ and $\eta$. The product comparison thus controls the effect of all $E_j$ by $O(\eta)$ in the limit superior. The changes of basis at the external endpoints in Section 5 cost $o(1)$ for each fixed $\eta$. Sending $\eta$ to zero proves that we may compute the asymptotic transfer magnitude using only $h A_j+h^2 D_j$.

Now use any $R\ge R_0$. The central product is bounded by the same constant independently of $R$ by the preceding subproduct bound. Removing the two tails therefore costs $O(1/R)$ in the modulus of the diagonal entry, because multiplying on either side by a diagonal unitary preserves that modulus. Thus its limiting value, if the following limit exists, equals the limit as $R\to\infty$ of the modulus of the first diagonal entry of the transfer in (8) from $-R$ to $R$.

## Evaluating the crossing

Let $U(t)$ be the fundamental matrix of (8) from zero. By time reflection $U(-t)=J U(t)J$, $J=\operatorname{diag}(1,-1)$. With the transfer structure on page 3 the first diagonal entry of $U(R)J U(R)^{-1}J$ is $2|x(R)|^2-1$, where $x$ solves (8) with initial data $(1,0)$.

Elimination gives $x''-i\beta t x'-G^2x=0$. With $\rho=G^2/(2\beta)$ the even solution is
$$
 x(t)={}_1F_1(-i\rho;1/2;i\beta t^2/2)
$$
by Kummer's equation. The large argument expansion [3, Eq. 13.7.2] at $z=i\beta t^2/2$ gives
$$
 x(t)=\frac{\Gamma(1/2)}{\Gamma(1/2+i\rho)}
          e^{\pi\rho} z^{i\rho}+O(t^{-1}).
$$
The other exponential has modulus one with an algebraic prefactor of order $|z|^{-1/2}$. The branch used has $\arg z=\pi/2$.

\newpage

Since $|z^{i\rho}|^2=e^{-\pi\rho}$ and $|\Gamma(1/2+i\rho)|^2=\pi/\cosh(\pi\rho)$ by reflection, the diagonal entry tends to $2e^{\pi\rho}\cosh(\pi\rho)-1=e^{2\pi\rho}$. Consequently
$$
 T'(p)\longrightarrow e^{-2\pi G^2/\beta}.
$$
Here $G=B/(4\sin p)$ and $\beta=1/F_0'(2p)=\pi/(2\sin^2 p)$. The exponent is therefore $-B^2/4=-\log2$. This proves (5) and completes the theorem.

## What remains

The centered trace estimate permits the smallest proposed strength only when the log hoppings are concentrated near their two allowable extremes. More precisely, along any sequence attaining ideal entropy at $B=\sqrt{2\log2}$, the fraction of sites with $-\log a_j/h$ in any fixed closed subinterval of $(0,B)$ must tend to zero. The sum of $B^2h^2/4-d_j^2$ tends to zero by Section 3, proving this assertion. Moreover each extreme must receive half the limiting mass. Set $q_j=-\log a_j/h$ and take $\lambda=e^{-h\bar q}$ in Section 3, where $\bar q$ is their mean. Then
$$
 \tfrac12\log2\le\liminf\frac1n\sum_j(q_j-\bar q)^2
 \le\liminf \bar q(B-\bar q)\le B^2/4,
$$
where $q_j^2\le Bq_j$. Equality forces $\bar q\to B/2$ since the middle expression is bounded above by $B^2/4$ for each $n$. The graded cosine uses a continuous range of strengths. Whether another modulation can attain the lower bound remains open.

## Related work

1. L. Capizzi, S. Scopa, F. Rottoli and P. Calabrese, [Domain wall melting across a defect](https://arxiv.org/abs/2210.02162v2), Eqs. (3), (6) and (14)–(16). Their conformal defect uses local fields and gives momentum-independent transmission.
2. R. Killip and B. Simon, [Sum rules for Jacobi matrices and their applications to spectral theory](https://arxiv.org/abs/math-ph/0112008v2), Section 10. See in particular (10.15)–(10.19).
3. NIST Digital Library of Mathematical Functions, [Kummer's large-argument expansion](https://dlmf.nist.gov/13.7.E2). The normalized function there is $\,{}_1F_1(a;b;z)/\Gamma(b)$.
4. O. V. Belai, E. V. Podivilov and D. A. Shapiro, [Group delay in Bragg grating with linear chirp](https://arxiv.org/abs/physics/0604091v1), Sections 3–4. The coupled continuum equations motivate the crossing calculation. Our approximation must control the discrete product on the entire contact.

\newpage

# 8. The exceptional central momentum

The omission of $p=\pi/2$ in (5) matters even though it does not change the entropy limit. For the scaled designs and this momentum the transfer of an unperturbed step is a quarter turn. It conjugates any diagonal stretch to its inverse. Thus
$$
 T'(\pi/2)=\frac1{\cosh^2\!\left(\sum_j (-1)^j d_j\right)}.
$$
For each fixed $0<\delta<\pi$ the signed sum has the asymptotic
$$
 \sum_j (-1)^j d_j
 = b\cos\left(n(2/\pi-\pi/2)+\pi/4\right)+o(1).
 \tag{10}
$$

Indeed, write this sum as $b$ times the real part of $h\sum e^{i(\phi_j-\pi j)}$ over the modulated range. Here the only stationary point is at the right endpoint. We have $\Phi(1)=\pi/2+2/\pi$ and $\Omega'(1)=\pi/2$. Restrict to $0\le(n-j)h\le R$ with fixed $R$. After removing the phase at $j=n$, the scaled sum on this part tends by Taylor expansion and Riemann summation to
$$
 \int_{-R}^0 e^{i\pi t^2/4}\,dt .
$$
The complementary scaled sum is $O(1/R)$. Its phase increments increase from at least $-\pi$ to at most $-cRh$ for large $n$. Write each exponential as its forward difference divided by the exponential of the increment minus one. The reciprocal has size and total variation $O(1/(Rh))$ by the cotangent identity, so summation by parts gives the bound. Sending $R$ to infinity gives the Fresnel integral $e^{i\pi/4}$.

Since $(2/\pi-\pi/2)/\pi$ is irrational, the limit points of $T'(\pi/2)$ fill $[1/\cosh^2 b,1]$. The same holds for the original contact by (3), since $k(\pi/2)=\pi/2$. For each fixed cutoff the response at this energy therefore fails to converge even as half transmission emerges elsewhere in the intervals of (5) and its reflection.

\newpage

# 9. Checks at finite length

Set $F_0(\delta)=1/64$ and use (4) with $B=2\sqrt{\log2}$. For the **scaled** contact the following rounded values of $T'(p)$ are obtained. The first three momenta lie in (5). The third is also a coincidence with a second-order resonance since $\pi-p=2p$ there.

$$
 \begin{array}{r|rrrr}
 n&\pi/6&\pi/4&\pi/3&\pi/2\\\hline
 256 &0.505441&0.517246&0.495917&0.567057\\
 1024&0.522028&0.495519&0.500116&0.710236\\
 4096&0.463588&0.481040&0.488230&0.743931\\
 16384&0.508300&0.498460&0.503389&0.858322
 \end{array}
$$
These values need not approach their limits monotonically. In particular the last column tests (10), outside the range of (5). The numerical comparisons are at isolated momenta. They do not give a certified entropy integral.

For each $j$ in the modulation, solve $w-\sin w=\pi j/n$ for $w=\Omega(j/n)$. The upper endpoint is explicit. Elsewhere the checker brackets the unique root using monotonicity and refines the interval by the mean-value formula, subtracting the midpoint residual divided by the derivative interval from the midpoint. The phase follows from
$$
 \Phi(F_0(w))=(w^2/2-w\sin w-\cos w+1)/\pi .
$$
The initial free segment contributes only a phase in the scaled problem. Form the remaining real product in a balanced multiplication tree. For entries $a,b,c,d$ in row order the identity on page 3 gives
$$
 T'(p)=\frac4{(a+d)^2+[(a-d)\cos p+b-c]^2/\sin^2 p}.
$$
All sixteen intervals have width $10^{-10}$ and are checked by ball arithmetic. A separate numerical test solves the original scalar recurrence from a pure outgoing wave at the right, checks reversal and staggering, and compares direct integration of (8) against the Kummer formula at finite crossing lengths.
