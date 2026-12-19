# Minimum added mass for an exactly harmonic stiff string

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal proposers. Research note for review, 19 December 2026 UTC.

## 1. A passive tuning problem

Bending makes the high partials of a piano string sharp. Local additions of mass have been tested to compensate this effect [1–4]. What is the smallest **total** added mass that can produce an exact harmonic series through the first $N$ modes? We study a pinned string of length one, original mass one, fixed tension and fixed flexural rigidity for each design problem. Added mass contributes inertia only. We allow any finite nonnegative Borel measure $\sigma$ on $[0,1]$, including point masses and densities. There is no symmetry condition or bound on the number of attachments.

For $B>0$ let $\omega_n^2$ be the ordered eigenvalues with multiplicity of the form problem on $H^2(0,1)\cap H_0^1(0,1)$:
$$
  \frac1{\pi^2}\int u'v'\,dx+
  \frac B{\pi^4}\int u''v''\,dx
   =\omega^2\left(\int uv\,dx+\int uv\,d\sigma\right).
$$
The natural extra boundary condition in the unloaded case is zero bending moment. Compact embedding into continuous functions gives a discrete positive spectrum, also for singular loads. Mass at an endpoint does nothing. In the basis $e_j(x)=\sqrt2\sin(\pi jx)$ the stiffness form is diagonal with
$$
           d_j=j^2(1+Bj^2).
$$
This fixes the convention for the inharmonicity coefficient $B$; compare Gràcia and Sanz-Perela [1, (14)–(15)]. Frequencies are in units of the fundamental of the unloaded flexible string.

Write
$$
 M_N(B)=\inf\{\sigma([0,1]):\omega_n=n\omega_1,\ 1\le n\le N\}
$$
with empty infimum $+\infty$. The fundamental is allowed to shift. All claims concern a lossless linear model with fixed ends, not manufacturing tolerances or the perceptual optimum for a piano.

\newpage

## 2. The proposed sharp constant

Set
$$
 s=N^{-5/4},\qquad B=s^3=N^{-15/4},
 \qquad h(m)=\frac1{6m}-\frac{\pi}{\sqrt2}\sqrt m,
 \qquad C_*=\min_{m>0}\left(m+\frac{[h(m)]_+}{30}\right),
$$
where $[x]_+=\max(0,x)$. Numerically $C_*=0.12850046919\ldots$ with minimizing $m=0.0799536464\ldots$.

**New question.** Is
$$
                 \lim_{N\to\infty} M_N(N^{-15/4})/s=C_*?
$$
Prove the assertion or disprove it. In view of the construction below, the missing direction is a lower bound for unrestricted nonnegative loads. A rigorous sequence beating the normalized constant by a fixed amount suffices for a negative answer.

**Results for review.**

- The first-order frequency constraints alone can be solved at each $N\ge2$. Their minimum cost is asymptotic to $BN^{5/2}/\sqrt{45}$, which would give $0.14907119849\ldots$ instead of $C_*$ on this scale.
- We give an upper bound $\limsup M_N/s\le C_*$ for the actual spectrum. An end mass and a nearly uniform positive density suffice, with a correction chosen by a finite-dimensional fixed point. We check the indices of the modes in the infinite-dimensional problem.
- The matching lower bound holds for arbitrary loads in two end layers of width $O(s)$ together with a nonnegative bulk load differing from a uniform one by $o(s N^{-3/8})$ in total variation. Either end may carry multiple masses or continuous loading.
- A weaker obstruction for arbitrary measures is given below.

The scale is chosen for a balance, not as an empirical relation between string length and winding. In a layer of width $s$ an atom of mass $ms$ has an effect of order $s^3 n^2$; both its next sine-shape term and the first feedback through other modes have order $s^5n^4$. At $n=N$ this is $s/N$, exactly where positivity of a whole band of Fourier moments can cost order $s$ in total mass.

\newpage

## 3. First-order benchmark

For mass $M=\sigma([0,1])$ write $c_n=\int\cos(2\pi n x)\,d\sigma$. The diagonal mass increment is $M-c_n$. Keeping only first-order terms, the relative change of the squared frequency from $n^2$ is $Bn^2-M+c_n$. Harmonic ratios require this expression to be constant, that is,
$$
             c_n=A-Bn^2,\qquad 1\le n\le N .
$$
These are linearized constraints. Section 6 justifies the expansion at fixed $n$; we will not assume first-order accuracy suffices at increasing $N$.

For real moments the matrix $T_{jk}=c_{|j-k|}$, $0\le j,k\le N$, is positive semidefinite: replace the measure by the average with its reflection and integrate squares of trigonometric sums. Conversely positivity suffices. Realize $T$ as a Gram matrix of vectors $v_0,\ldots,v_N$ in complex Euclidean space. The shift $v_j\mapsto v_{j+1}$ on the first $N$ vectors is a well-defined isometry by the Gram identities and extends to a unitary of the whole space. Its spectral measure at $v_0$ on the unit circle gives the desired moments via $z=e^{2\pi i x}$.

Put $d=N+1$, $z_j=j-N/2$, and let
$$
  V=d^{-1}\sum z_j^2=(d^2-1)/12,\qquad
  W=d^{-1}\sum(z_j^2-V)^2=(d^2-1)(d^2-4)/180.
$$
For $D=M-A$ the matrix is
$$
     D I+A{\bf1}{\bf1}^t
        -B(z^2{\bf1}^t+{\bf1}(z^2)^t)+2Bzz^t ,
$$
where the square is componentwise. Its quadratic form on $z^2-V{\bf1}$ forces $D\ge0$ and the nonzero coupling to the constant vector forces strict inequality. The odd block is then positive.

\newpage

## 4. Exact minimum in the linear system

In the normalized constant and centered-square directions the matrix becomes
$$
             \begin{pmatrix}
                D+d(A-2BV)&-Bd\sqrt W\\
                -Bd\sqrt W&D
             \end{pmatrix}.
$$
The remaining even directions have eigenvalue $D$. Taking the Schur complement, the minimum possible mass at fixed $D>0$ is
$$
                   (1-1/d)D+2BV+B^2 d W/D.
$$
Thus
$$
   M_N^{\rm lin}(B)=2B(V+\sqrt{(d-1)W}),\qquad
           D_{\rm opt}=Bd\sqrt{W/(d-1)} .
$$
In particular the leading factor multiplying $BN^{5/2}$ is $1/\sqrt{45}$.

Two consequences of the calculation will be useful.

1. For any nonnegative measure whose nonzero moments through $N$ differ from $A-Bn^2$ by at most $E$, adding uniform mass $(N+1)E$ to the **target diagonal** makes the target matrix positive semidefinite by the row-sum norm bound. Hence
$$
                         M\ge M_N^{\rm lin}(B)-(N+1)E .
$$
2. In scaled indices $u_j=(j-N/2)/N$, let $v_j=u_j^2-\overline{u^2}$, where the bar means discrete average. Then $v$ is orthogonal to constants and $u$, and
$$
 \begin{aligned}
   v^t[(u_j-u_k)^2]v&=0,\\
   v^t[(u_j-u_k)^4]v&=6\|v\|^4,\qquad
       \|v\|^2/N\longrightarrow1/180 .
 \end{aligned}
$$
These follow by binomial expansion. A fourth-order term in the target moments therefore has a protected direction in which shifts of the constant and quadratic terms cannot undo it. This is the source of the divisor $30$ in Section 2.

\newpage

## 5. The exact harmonic equations and the mode count

For a proposed fundamental with $\omega_1^2=1/(1+\delta)$ define the signed measure
$$
                   \tau=\frac{\sigma-\delta\,dx}{1+\delta} .
$$
The target at $n$ is a zero of the form with diagonal entries $d_j-n^2$ and perturbation $-n^2\int uv\,d\tau$. Suppose $M=O(s)$ and $\delta=O(s)$. This covers any harmonic family at such cost: $\omega_1^2\le1+B$ by trial with $e_1$, and $\omega_1^2\ge1/(1+\pi^2 M)$ by Poincaré and $|u(x)|^2\le\int|u'|^2$.

For $1\le n\le N$ introduce
$$
 K_n(x,y)=\sum_{j\ne n}\frac{n^2 e_j(x)e_j(y)}{d_j-n^2},\qquad
 (K_n\tau)u(x)=\int K_n(x,y)u(y)\,d\tau(y).
$$
For large $N$ the denominators have the sign of $j-n$ and absolute value at least $|j^2-n^2|/2$, since $BN^3=o(1)$ below the target. On the complement of $e_n$,
$$
 n^2\int|u|^2d|\tau|
 \le 2\|\tau\|_{\rm TV}\sum_{j\ne n}\frac{n^2}{|d_j-n^2|}
                      \sum_{j\ne n}|d_j-n^2||u_j|^2.
$$
The factor before the last sum is $O(s N\log(2N))=o(1)$ by splitting at $2n$. Thus in absolute-diagonal form coordinates the complement is a sign operator plus a perturbation of norm below one. It is invertible and has exactly $n-1$ negative directions by restriction to the negative and positive subspaces. The same estimate gives a convergent Neumann inverse on continuous functions for $I-K_n\tau$.

In particular removing the other modes will not silently omit a lower loaded mode.

\newpage

## 6. Scalar reduction and an unrestricted obstruction

Scale the coefficient at $e_n$ to one. Solving on the complement gives $u=e_n+K_n\tau u$; the series correction lies in the form domain by the summability estimate of Section 5. The remaining scalar equation is
$$
                B n^2=\mathcal R_n(\tau):=
                \int e_n(I-K_n\tau)^{-1}e_n\,d\tau .
$$
This is the vanishing of the scalar Schur complement. Completing the square with the invertible complementary block gives precisely one null direction and $n-1$ negative ones. Thus the equations simultaneously are necessary and sufficient for the specified **ordered** first $N$ modes at these small loads. No truncation in the number of string modes has been made.

Section 7 proves $\sup|K_n|\le C N$ uniformly in $n\le N$. It follows that
$$
 B n^2=\frac{M-c_n-\delta}{1+\delta}+O(N(M+B)^2)
$$
for harmonic strings with $M=O(s)$. Here $|\delta|\le\pi^2 M+B$ by Section 5. The same reduction for a single target at fixed index with its own $\delta_n=n^2/\omega_n^2-1$ gives the first variation in Section 3: $\delta_n=O_n(M+B)$ by the min-max principle (use the unloaded first $n$ modes for the upper frequency bound and the complement of the first $n-1$ for the lower one).

By Section 4 with $B'=(1+\delta)B$,
$$
           M+C_1 N^2(M+B)^2\ge (1+\delta)M_N^{\rm lin}(B).
$$
Since the right side is asymptotic to $s/\sqrt{45}$, this implies a universal bound $M_N(B)\ge c N^{-13/8}$ for some $c>0$ and all large $N$, with $B=N^{-15/4}$. Indeed it suffices to consider $M\le s$, and at $M\le c N^{-13/8}$ the quadratic term is at most $(C_1c^2+o(1))s$. This loses a factor $N^{3/8}$ relative to the proposed order. Controlling every moment by the same worst-case error is costly.

\newpage

## 7. Removing a resonant term from the Green function

For $B=0$ write $K_n^0$. With $x\le y$ and $S_x=\sin(n\pi x), C_x=\cos(n\pi x)$,
$$
     K_n^0(x,y)=\pi n\left[(1-y)S_x C_y-x C_x S_y\right]
                                      +\tfrac12 S_x S_y .
$$
Indeed the Dirichlet Green kernel of $-\pi^{-2}\partial_x^2-\nu^2$ is
$$
        \frac{\pi\sin(\pi\nu x)\sin(\pi\nu(1-y))}{\nu\sin(\pi\nu)} .
$$
Match the homogeneous solutions at $y$ with derivative jump $-\pi^2$. Subtract $2S_x S_y/(n^2-\nu^2)$, pass to $\nu=n$ by expansion, and multiply by $n^2$. For $x>y$ use symmetry.

Replacing the flexible denominators by the stiff ones gives
$$
                 \|K_n-K_n^0\|_\infty
                   \le C(B n^4+n^2\sqrt B)=O(N^{1/4}).
$$
For $j\le 2n$, $j\ne n$, the coefficient difference is at most $C B n^4/(j-n)^2$. Above $2n$ use $C n^2 B/(1+B j^2)$ and compare with its integral. This proves the bound used in Section 6.

Call $x=su$ or $1-su$, $0\le u\le L$ for fixed $L$, an end point in scaled coordinates (including points near the pins). Uniformly in $n\le N$:
$$
 \begin{aligned}
  |e_n(x)|&=O(N^{-1/4}),\\
  \sup_y |K_n(x,y)|&=O(N^{3/4}),\\
  K_n(x,y)&=\pi^2n^2s\,\min(u,v)\,
             {\bf1}_{\rm same\ end}+o(N^{3/4})
 \end{aligned}
$$
in the last line when $y$ has end coordinate $v$. To see this, expand the displayed sine and cosine factors at the nearer pin. At opposite ends the two terms in brackets each contain a small distance as well as a small sine. At the right end use invariance of the kernel under simultaneous reflection.

\newpage

## 8. Uniform expansion for a structured load

Suppose $\tau=\tau_e+\eta$, where the end part is $s$ times two nonnegative measures $\nu_\pm$ in the coordinate $u$ of Section 7. Their supports lie in $[0,L]$ and their total masses are bounded, but the measures may vary with $N$. Assume $\|\eta\|_{\rm TV}=o(sN^{-3/8})$. Define
$$
    R_j=\sum_\pm\int u^j\,d\nu_\pm,\qquad
    P=\sum_\pm\iint uv\min(u,v)\,d\nu_\pm(u)d\nu_\pm(v).
$$
We claim uniformly in $1\le n\le N$ that
$$
 \begin{aligned}
  \mathcal R_n(\tau)
     &=\int e_n^2\,d\eta
       +2\pi^2 n^2 s^3 R_2-H n^4s^5+o(s/N),\\
  H&=\tfrac23\pi^4 R_4-2\pi^4 P .
 \end{aligned}
$$

The first Neumann term uses $2\sin^2 z=2z^2-2z^4/3+O(z^6)$, with error $O(s(Ns)^6)=o(s/N)$. The second is the double integral of $e_n(x)K_n(x,y)e_n(y)$. For two end factors, Section 7 gives $2\pi^4 n^4s^5 P+o(s/N)$; on the right the two sine signs cancel. The mixed terms are $O(s N^{1/2}\|\eta\|_{\rm TV})$ and the bulk pair costs $O(N\|\eta\|_{\rm TV}^2)$, both $o(s/N)$.

To control all higher terms put $v=K_n\tau e_n$. Then
$$
        \|v\|_\infty=O(s N^{1/2}+N\|\eta\|_{\rm TV})
                     =o(N^{-5/8}).
$$
By symmetry of the kernel the remaining sum is $\int v (I-K_n\tau)^{-1}v\,d\tau$. The inverse has sup norm at most two for large $N$, giving $o(s/N)$. These estimates hold uniformly over families with uniform support, mass and remainder bounds.

\newpage

## 9. Lower bound for end layers plus a nearly uniform bulk

Assume the **physical** load splits into nonnegative parts $\sigma_e,\sigma_b$, with $\sigma_e$ supported within distance $Ls$ of the pins and $\|\sigma_b-\beta\,dx\|_{\rm TV}=o(sN^{-3/8})$ for some $\beta\ge0$ possibly varying with $N$. Assume exact harmonicity and $M=O(s)$; larger costs need not be considered along a subsequence testing the lower bound.

For $n=1$ the kernel is bounded independently of $N$. Section 6 gives
$$
            \delta=\int e_1^2\,d\sigma+O(s^2+B)
                   =\beta+o(sN^{-3/8})
$$
since the end term is $O(s^3)$. Thus Section 8 applies to $\tau_e=\sigma_e/(1+\delta)$ and $\eta=(\sigma_b-\delta\,dx)/(1+\delta)$.

Write $M_b=\sigma_b([0,1])$, $\alpha=2\pi^2 R_2-1$, and let $A_j$ denote the matrix with entries $(u_k-u_l)^j$ for scaled indices $u_k$ in Section 4. The positive cosine moment matrix of **the bulk alone** satisfies
$$
 T_b=\delta I+(M_b-\delta){\bf1}{\bf1}^t+
       (1+\delta)s\left(\frac{\alpha}{\sqrt N}A_2-\frac HN A_4\right)+E,
       \qquad\|E\|_{\rm op}=o(s).
$$
Indeed $\int e_n^2\,d\eta=(M_b-c_n^b-\delta)/(1+\delta)$; the off-diagonal errors are uniformly $o(s/N)$ and the diagonal is exact. Testing the centered-square vector of Section 4 gives
$$
                            \delta/s\ge H/30+o(1).
$$
We still have to show $\alpha\to0$. Simply looking at the highest frequency would not suffice: the allowed bulk variation can exceed the leading end contribution to an individual mode.

\newpage

## 10. Recovering the end moment and minimizing its price

Let $p$ and $r$ be the normalized constant and centered-square vectors respectively. Then $r^tT_b r=O(s)$ by Section 9, while
$$
           p^tT_b p=O\left(s+N|M_b-\delta|+s\sqrt N\right)=o(sN).
$$
By positivity, $p^tT_b r=o(s\sqrt N)$. But $p^t A_2 r=\sqrt{N+1}\|v\|\sim N/\sqrt{180}$ with $v$ as in Section 4. The mixed entry from $A_4$ is $O(s)$ after including its coefficient. We conclude $\alpha=o(1)$ and therefore
$$
                            R_2\to1/(2\pi^2) .
$$

Take a subsequence with $R_0\to m$. Bounded end support implies $m>0$. Cauchy-Schwarz, $\min(u,v)\le\sqrt{uv}$ and Hölder give
$$
 R_4\ge R_2^2/R_0,\qquad P\le
       \left(\sum_\pm\int u^{3/2}d\nu_\pm\right)^2
                       \le \sqrt{R_0} R_2^{3/2}.
$$
Both inequalities are equalities for a single mass at one end coordinate. Thus $H\ge h(m)+o(1)$. As $M_b=\delta+o(s)$ is nonnegative and the physical end mass is $(1+\delta)sR_0$, we have
$$
                 \liminf M/s\ge m+[h(m)]_+/30\ge C_*
$$
on that subsequence. Applying this to subsequences approaching the lower limit proves the restricted bound.

On the branch $h>0$ the objective has derivative
$$
               1-\frac1{180m^2}-\frac{\pi}{60\sqrt{2m}} .
$$
It increases strictly from a negative value to a positive one across $0.0799<m<0.0800$ (the derivative is negative and positive at the respective endpoints). Beyond the zero of $h$ the objective equals $m$. This locates its unique minimum. We next construct exact loads approaching that price.

\newpage

## 11. Positive moments with room for small corrections

Fix the minimizing $m$, write $h=h(m)>0$, and choose any $\rho>h/30$. We need constants $\gamma,k$ and $\epsilon>0$ such that for all sufficiently large $N$
$$
          T=\rho I+\frac1N\left(k{\bf1}{\bf1}^t+\gamma A_2-h A_4\right)
                                  \ \ge\ 2\epsilon I .
$$
The matrix commutes with reversal of indices. We give an argument with margins independent of $N$.

On the odd subspace the quadratic part $\gamma A_2/N$ is $-2\gamma uu^t/N$. The fourth-power matrix compressed to the odd subspace is $-4(u^3 u^t+u(u^3)^t)$, and thus has zero quadratic form on odd vectors orthogonal to $u$. On that complement the total form is $\rho I$. Off-block couplings from $h A_4/N$ are bounded since all entries of $A_4$ have modulus at most one. Since $\|u\|^2/N\to1/12$, choosing $\gamma$ sufficiently negative makes the block along $u$ large enough to absorb them, for example by completing the square.

On even vectors perpendicular to constants the compression of $A_2$ vanishes, and that of $A_4$ is $6vv^t$. The lower bound there tends to $\rho-h/30>0$. Couplings to the normalized constant vector have norm bounded independently of $N$ for the already fixed $\gamma$. Thus choosing $k>0$ sufficiently large gives a uniform positive lower bound on the entire even block. This proves the claim.

Prescribe zeroth moment $c_0=\rho+k/N$ and for $1\le n\le N$
$$
                c_n=\frac1N\left[k+\gamma(n/N)^2-h(n/N)^4\right]+r_n .
$$
Whenever $|r_n|\le\epsilon/N$ the matrix is still at least $\epsilon I$ by row sums. The off-diagonal entries are $O(1/N)$ uniformly. For the spectral perturbation estimate it is essential to realize these moments by a density close in total variation to the uniform density.

\newpage

## 12. A continuous choice of positive density

Here is a proof of the moment realization we use (a finite autoregressive extension). Denote the perturbed matrix by $T_r$, and set
$$
          a=T_r^{-1}(1,0,\ldots,0)^t,\qquad
          A(z)=\sum_{j=0}^N a_j z^j,\qquad z=e^{2\pi i x}.
$$
Coefficients are real. In the positive inner product of coefficient vectors given by $T_r$, the polynomial $A$ is orthogonal to all polynomials of degree at most $N$ vanishing at zero. It has no roots in the closed disk. Indeed if $A=(1-\zeta z)P$, then orthogonality to $zP$ and strict Cauchy-Schwarz for $P,zP$ imply $|\zeta|<1$, since the Toeplitz inner product gives them equal norm. The constant term $a_0$ is positive.

The desired density with respect to $dx$ is
$$
                           f_r(x)=a_0/|A(z)|^2 .
$$
Its moment matrix sends $a$ to $(1,0,\ldots,0)^t$ by integrating $z^{-j} A f_r=a_0 z^{-j}/\bar A$ on the circle. This determines all moments uniquely: a difference functional on Laurent polynomials of degrees $-N$ to $N$ would annihilate $z^{-j}A$ and their conjugates for $0\le j\le N$. Multiplying these two spans by $z^N$ gives $A$ and its reversed conjugate $A^*(z)=z^N\overline{A(1/\bar z)}$ times polynomials of degree at most $N$. The factors have disjoint root sets and $A^*$ has degree $N$. Hence their common multiples in the two spans are exactly constant multiples of $AA^*$, even if $\deg A<N$. Their sum therefore has dimension $2N+1$.

This proves all required cosine moments, since the density is real and even under reflection. For fixed $N$ it depends continuously in the uniform norm on $r$ in the closed correction box of Section 11 by matrix inversion and the absence of unit-circle roots.

\newpage

## 13. Total variation of the correction

The first row off the diagonal has squared norm $O(1/N)$ and the complementary principal block has inverse norm bounded by $1/\epsilon$. Taking the Schur complement,
$$
                   a_0=(c_0-O(1/N))^{-1},
                   \qquad 1\le a_0 c_0\le1+O(1/N).
$$
The mean of $\log |A|$ equals $\log a_0$ by harmonicity. With $g=f_r/c_0$ we obtain
$$
                \int g=1,\qquad -\int\log g=\log(a_0 c_0)=O(1/N).
$$
For $t>0$, $t-1-\log t\ge(t-1)^2/(2\max(1,t))$ by integrating the derivative. Cauchy-Schwarz and $\int\max(1,g)\le2$ now imply
$$
                        \|f_r-\rho\|_1=O(N^{-1/2}).
$$
All constants here may depend on $\rho,\gamma,k,\epsilon$ but not on the choice of corrections in the box.

**Why the choice of realization matters.** Merely solving the finite moment equations by an atomic measure as in Section 3 need not yield a small perturbation of the uniform bulk in total variation. Bounds on individual Fourier coefficients through $N$ do not imply such a result for every realization. The argument above constructs one and controls its dependence on the data. This distinction also explains why the upper-bound construction does not reduce the lower bound to a problem with small variation in the bulk.

For clarity, the norm used throughout is total variation mass of a signed measure, so it equals the integrated absolute density for absolutely continuous differences. The order just obtained is strictly smaller than the $N^{-3/8}$ requirement after dividing the physical correction by $s$.

\newpage

## 14. Tuning all modes simultaneously

Choose $\rho,\gamma,k,\epsilon$ as in Section 11. Let $\Delta_y$ denote a unit Dirac mass at $y$ and define
$$
 \begin{aligned}
  a_N&=\sqrt{\frac{1+\gamma/\sqrt N}{2\pi^2m}},&
  \delta&=\frac{\rho s}{1-\rho s},\\
  \sigma_r&=\frac{s}{1-\rho s}
              \big(m\Delta_{a_Ns}+ f_r(x)\,dx\big),&
  \tau_r&=s\big(m\Delta_{a_Ns}+(f_r-\rho)\,dx\big).
 \end{aligned}
$$
For sufficiently large $N$ all expressions are well defined, the atom is interior, and $\sigma_r$ is nonnegative. The two measures satisfy Section 5 exactly.

The bulk contribution to the first term of Section 8 is
$$
                s\,(k/N-c_n)=s\left[-\frac{\gamma t^2-h t^4}{N}-r_n\right],
                      \qquad t=n/N .
$$
The end contribution has $2\pi^2 R_2=1+\gamma/\sqrt N$, and $H\to h(m)$ because the end measure is one atom and $a_N\to(2\pi^2 m)^{-1/2}$. Using $B=s^3$, $n^2s^3/\sqrt N=(s/N)t^2$ and $n^4 s^5=(s/N)t^4$, we get
$$
       \mathcal R_n(\tau_r)-B n^2=-s r_n+o(s/N)
$$
uniformly over all $n\le N$ and throughout the correction box.

The map $r_n\mapsto r_n+(\mathcal R_n(\tau_r)-B n^2)/s$ taken in all coordinates together is continuous by Sections 5 and 12 and maps the closed box into itself for large $N$. Brouwer's fixed point theorem gives exact simultaneous tuning; Sections 5–6 guarantee the mode count. The mass divided by $s$ is
$$
                   \frac{m+\rho+k/N}{1-\rho s}\longrightarrow m+\rho .
$$
First let $N\to\infty$ and then $\rho\downarrow h/30$ to prove the claimed upper bound. A diagonal sequence can keep the end coordinates bounded and the relative bulk deviations below $N^{-7/16}$ by taking each new index threshold sufficiently large.

\newpage

## 15. An explicit continuum example with 16 partials

The limiting argument does not give a useful starting index. As a separate result, for $N=16$, $B=1/32768$, we certify the existence of a tuning with
$$
       \delta=277/100000,\quad
       \omega_n=n/\sqrt{1+\delta}\quad(1\le n\le16),\quad
       M<0.0068 .
$$
Take 16 point masses at positions $10^{-4}$ times
$$
 \begin{gathered}
 189,\ 263,\ 1033,\ 1108,\ 1656,\ 1730,\ 2260,\ 2335,\\
 2859,\ 2934,\ 3455,\ 3530,\ 4050,\ 4124,\ 4644,\ 4718 .
 \end{gathered}
$$
The masses belong to a box of radius $10^{-10}$ in each coordinate, centered at $10^{-12}$ times the following numbers in that order:
$$
 \begin{array}{rrrr}
 2897599851 &1530655304 &264152069 &94349305\\
 240119455 &99890170 &223783894 &111181750\\
 212875768 &119907405 &201097893 &130865304\\
 186320960 &145898318 &152841334 &186458887 .
 \end{array}
$$
The center itself is rounded. No claim of minimality is made for this example.

For this computation keep the pitch shift in the diagonal rather than in a signed load. With $\lambda=n^2/(1+\delta)$ and $e$ the column of values $e_n(x_i)$, define
$$
  D_n=(1+\delta)(1+Bn^2)-1,\qquad
  K_{ij}=\sum_{j'\ne n}\frac{\lambda e_{j'}(x_i)e_{j'}(x_j)}{d_{j'}-\lambda}.
$$
Let $W$ be the diagonal matrix of masses. For each $n$ compute
$$
            g=(I-KW)^{-1}e,\qquad f_n=e^t Wg-D_n .
$$
This is the same complementary elimination as in Section 6 for the physical point masses. Differentiating and using symmetry of $K$ gives $\partial f_n/\partial W_{ii}=g_i^2$.

\newpage

## 16. Verifying the mass box

Put $C=\sqrt{1+4B\lambda}$, $z=\pi\sqrt{2\lambda/(1+C)}$, $p=\pi\sqrt{(1+C)/(2B)}$. With $x=\min(x_i,x_j)$, $y=\max(x_i,x_j)$,
$$
 K_{ij}=\frac{\lambda\pi^2}{C}
 \left(\frac{\sin(zx)\sin(z(1-y))}{z\sin z}
       -\frac{\sinh(px)\sinh(p(1-y))}{p\sinh p}\right)
                                  -\frac{e_i e_j}{D_n}.
$$
Factor the quadratic in $j'^2$ in the definition of $K$ and use the Dirichlet Green function from Section 7 at real and imaginary arguments. The last term removes the target mode. Thus this evaluates the entire sum.

**verify.py** uses 192-bit real balls. It checks the signs of $d_j-\lambda$ off the target and
$$
               2M\sum_{j\ne n}\frac{\lambda}{|d_j-\lambda|}<0.85
$$
for each target throughout the mass box. The tail above 512 in the sum before multiplication is bounded by $2n^2/512$ since $j^2-n^2>j^2/2$ there. This verifies the complementary inertia and invertibility conditions of Section 5 without relying on a large-$N$ estimate.

With $m_0$ the mass center and $r=10^{-10}$, take a numerical inverse $R$ of $f'(m_0)$ rounded to a point matrix. Check that its determinant excludes zero and, using interval solves throughout the box, that
$$
      \max_i\left(\frac{|(Rf(m_0))_i|}{r}
            +\sum_j\sup_{\rm box}|(I-R f'(m))_{ij}|\right)<0.005.
$$
The fundamental theorem of calculus gives strict self-inclusion of $m\mapsto m-Rf(m)$ and contraction. Hence the box contains a simultaneous exact root. Positivity and the total mass bound hold throughout the box. The script also rejects a zero mass and two altered boxes. Failure of this test for another box need not mean it contains no root.

\newpage

## 17. Independent checks and the obstruction that remains

**audit.py** uses shooting on the 16-mass example at the rounded center. Between masses the equation is
$$
                    Bu''''/\pi^4-u''/\pi^2=\lambda u .
$$
Propagate two solutions satisfying the left pin in the basis $\cos(zx),\sin(zx),\cosh(px),\sinh(px)$, recentering at each mass. For a mass $m_i$, continuity holds through the second derivative and
$$
                    [u''']=\pi^4\lambda m_i u/B .
$$
Only the sine and hyperbolic sine coefficients need change at the new origin, by $-b/z,b/p$ respectively with $b=[u''']/(p^2+z^2)$. At the right pin both the cosine and hyperbolic cosine coefficients must vanish. The resulting two-by-two determinant changes sign within relative frequency $10^{-8}$ of each target in a 360-digit computation. The extra precision is needed because of large growing exponentials. This check is numerical; the exact-root claim uses Section 16.

Two further checks are included. First, the null polynomial of the optimal linear moment matrix recovers positive atomic representatives for five sizes by extracting its roots and solving for the weights. Second, for the single end mass in signed coordinates without a bulk correction, compute the scalar response at $n=N$:
$$
 \frac{ms\,e_N^2(x)}{1-ms K_N(x,x)},\qquad x=s/( \pi\sqrt{2m}) .
$$
Subtract this from $BN^2$ and multiply by $N/s$. Section 8 predicts convergence to $h(m)$, whereas dropping the denominator gives $1/(6m)$. The finite examples use the closed Green function with $\delta=0$, evaluated at higher precision. This is a one-mode diagnostic and not a tuned design.

**Gap.** Section 9 controls the nonlinear corrections because the bulk is close to uniform in total variation. A load with many unresolved spikes could have small low Fourier coefficients but large variation. A proof for arbitrary measures must control such effects or use a different obstruction. Nor is there any assumption in Section 2 that end loading must concentrate on one length scale.

\newpage

## 18. Mass placement and the role of feedback

![](partials.png){width=96%}

The first panel shows centers of the certified mass intervals, on a logarithmic vertical scale; the other half of this example has no attachments. The middle panel compares $m+1/(180m)$ to the objective of Section 2. The former minimum is the first-order coefficient from Section 4. The bottom panel tests the one-atom calculation of Section 17. Even as the mass vanishes, the other modes affect the deficit at the scale relevant to simultaneous tuning.

\newpage

## 19. Sources and interpretation

1. X. Gràcia and T. Sanz-Perela, [The wave equation for stiff strings and piano tuning](https://arxiv.org/abs/1603.05516v2), Section 2, especially (14)–(15). The unloaded spectrum and the pinned boundary convention are the starting point.
2. J.-P. Dalmont and S. Maugeais, [Piano strings with reduced inharmonicity](https://doi.org/10.3813/AAA.919350), [author manuscript](https://hal.science/hal-02166229v2). Nonuniform winding optimized over a finite range of partials. Section 4.1 of the manuscript tests 10, 15 and 18 harmonics with a numerical tolerance.
3. J.-P. Dalmont, [Piano bass strings with reduced inharmonicity: theory and experiments](https://doi.org/10.1051/aacus/2021002), *Acta Acustica* **5**, 9 (2021). A single extra mass near an end. For this work we used the abstract and the discussion in [4, Section 5.2].
4. P. Szalai and M. Antali, [Compensation of inharmonicity of piano strings with added masses](https://doi.org/10.1088/1742-6596/3190/1/012002), *J. Phys.: Conf. Ser.* **3190**, 012002 (2026). Sections 5–6 discuss finite-element sensitivity, a three-mass design and experimental validation, and suggest further optimization of mass magnitudes and positions.
5. J. A. Kemp, [On inharmonicity in bass guitar strings with application to tapered and lumped constructions](https://doi.org/10.1007/s42452-020-2391-2), *SN Applied Sciences* **2**, 636 (2020). Related use of perturbation and simulations for practical compensation.

The question in Section 2 is newly posed. The experimental motivation does not imply that a real mass attachment leaves tension, losses or flexural rigidity unchanged. The assumption that only the mass form changes is part of the design problem. We ask for exact ratios in that model, without choosing an error metric or a perceptual weighting.

**Credit.** Xinglang Zhang and Zhiqing Cui, equal proposal, supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivation, code and writing. Original text and data CC BY 4.0; original code Apache-2.0.
