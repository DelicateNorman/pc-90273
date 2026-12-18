# Entanglement fluctuations cannot vanish

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90273 / Partial solution / 18 December 2026

## 1. Result

Use $n=8d+4$ modes, $k=n/2$ and $L=2d$ layers. In each period
apply the matching starting at $(1,2)$, then the one starting at $(2,3)$,
with phases on unpaired ends. All gates are independent Haar unitaries on
their blocks. Let $U$ be the product in time order (first layer on the
right), $B$ the top right $k$-square block of $UU^T$, and
$$
 S_d(s)=\tfrac12\log\det(I+\sinh^2(2s)\,BB^\dagger).
$$

**Theorem.** For each fixed $0<s<\infty$,
$$
                   \liminf_{d\to\infty}\operatorname{Var} S_d(s)>0. \tag{1}
$$
This proves the lower half of [1], which asks about the fluctuations
in [2, Section 1.5, Figure 4]. The finite upper bound on the limsup
remains open. The previous response calculation [1] at $a=\sinh^2(2s)=0$
did not transfer to fixed $a>0$. We use the full log determinant,
not an approximation by a multiple of the response.

**Independent input phases.** Right multiplication of $U$ by a diagonal
unitary can be absorbed into the first Haar layer. Thus we may add
independent input phases, writing $z_i=e^{i\theta_i}$ for their squares,
still independent uniform phases independent of $U$, and
$Z=\operatorname{diag}(z_i)$. This replaces $UU^T$ by $UZU^T$.
Write $W$ for the first $k$ rows of $U$, $C=WZW^T$ and $t=\tanh(2s)$.
The new cross block satisfies $BB^\dagger=I-CC^\dagger$.
The conditional entropy variable therefore equals
$$
 k\log\cosh(2s)+\tfrac12\log\det(I-t^2 CC^\dagger).
$$
These conventions agree with [2, (2.1)–(2.2)].

Let $V$ be the real matrix representing $W$ in interleaved real and
imaginary coordinates, with column pairs $V_i$. It has $VV^T=I$.
Put
$$
 T(u)=\begin{pmatrix}u_1&u_2\\u_2&-u_1\end{pmatrix},\qquad
 u_i=(\cos\theta_i,\sin\theta_i),\qquad J=\bigoplus_i J_i,\quad
 J_i=tT(u_i).
$$
Then $VJV^T$ represents $x\mapsto tC\bar x$. It anticommutes with
multiplication by $i$ and squares to the real representation of
$t^2 CC^\dagger$. Its eigenvalues are paired with opposite signs, so
$$
 f=\log\det K=\log\det(I-t^2 CC^\dagger),\qquad K=I+VJV^T. \tag{2}
$$
It suffices to lower bound $E_U\operatorname{Var}_\theta f$ by a
positive constant, by total variance and the factor $1/2$ above.

\newpage

## 2. A phase variance inequality

For any fixed real $V$ with $VV^T=I$ and paired columns, define
$$
 R=V^T K^{-1}V,\quad
 F=E_\theta\sum_{i\ne j}\|R_{ij}\|_F^4,\quad
 D_m=E_\theta\sum_{i_1,\ldots,i_m}|\partial_{i_1}\cdots
 \partial_{i_m} f|^2,
$$
where $R_{ij}$ are two-by-two blocks, $\|\cdot\|_F$ is Frobenius
norm and derivatives are in the angles. In Sections 2–4 all comparisons
use constants depending only on $0<t<1$. We prove
$$
             \operatorname{Var}_\theta f\ \gtrsim_t\ F.          \tag{3}
$$
A large derivative alone would not guarantee this: it might come from
very high frequencies. We will show $F\lesssim_t D_1+D_2$ and
$D_3\lesssim_t D_1+F$. Three orders of differentiation suffice.

**Removing one phase.** A superscript in parentheses denotes deletion of
the corresponding summands $V_i J_i V_i^T$ from $K$, also inside $R$.
Always $(1-t)I\le K\le(1+t)I$, also after any deletions. If $i$ is
deleted then $0\le R_{ii}^{(i)}\le I$: indeed
$K^{(i)}\ge I-t(I-V_iV_i^T)\ge V_i V_i^T$; the same argument works
with further deletions.

Write $A=R^{(i)}_{ii}=\alpha I+T(a)$ with $a\in\mathbb R^2$.
The determinant lemma gives
$$
 \frac{\det K}{\det K^{(i)}}=\det(I+J_i A)
 =1-t^2\det A +2t\,a\cdot u_i
 =c(1+b\cdot u_i),\quad c=1-t^2\det A,\quad b=2ta/c.
$$
Here $1-t^2\le c\le1$ and $|b|\le1-(1-t)^2$, since
$\det(I+A^{1/2}J_i A^{1/2})\ge(1-t)^2$ for all angles.
Consequently, writing $E_i$ for just the $i$ average,
$$
 E_i|\partial_i f|^2\asymp_t |b|^2,\qquad
 E_i|\partial_i^m f|^2\lesssim_t |b|^2\quad(m=2,3).           \tag{4}
$$
Indeed the first numerator is $b\cdot u'_i$ of mean square $|b|^2/2$;
every pure derivative retains at least one factor of $b$.

For $j\ne i$, $\partial_j f$ differs by a constant in $\theta_i$ from
$g=(\partial_j b\cdot u_i)/(1+b\cdot u_i)$. By the circle
Poincaré inequality,
$$
 E_i|\partial_i\partial_j f|^2\ge E_i|g-E_i g|^2
 \gtrsim |\partial_j b|^2 .
$$
In fact, multiplying $g-h$ by the denominator (at most 2) gives a
function of mean square $h^2+|\partial_j b-hb|^2/2$ for any real
constant $h$. Also
$|\partial_j c|\lesssim_t\|R^{(i)}_{ij}\|_F^2$, by
$\partial_j A=-R^{(i)}_{ij}J'_j R^{(i)}_{ji}$ and $0\le A\le I$.
The sum in $j$ of these squared block norms is bounded by
$2/(1-t)^2$ using operator norm. Differentiating $a=cb/(2t)$,
using (4) and summing (with $a=a_i$) yields
$$
           \sum_{i\ne j} E_\theta|\partial_j a_i|^2
                  \lesssim_t D_1+D_2.                          \tag{5}
$$

\newpage

## 3. Why the second phase is visible

Fix all phases except $i,j$ and put
$$
 B_0=R^{(ij)}_{ij},\qquad D=R^{(ij)}_{jj},\qquad
 S=(J_j^{-1}+D)^{-1}.
$$
By the inverse update formula
$$
             R^{(i)}_{ii}=R^{(ij)}_{ii}-B_0 S B_0^T.
$$
We claim
$$
                  E_j|\partial_j a_i|^2\gtrsim_t \|B_0\|_F^4. \tag{6}
$$
Work in the left and right orthogonal bases from a singular value
decomposition of $B_0$, so that its diagonal entries are the singular
values $p,r\ge0$. Use the left basis for $R_{ii}^{(i)}$ and the right
basis for $D,J_j$. The traceless coefficient vector changes by an
orthogonal transformation since $\|T(a)\|_F^2=2|a|^2$.
In the right basis $J_j^{-1}$ still runs over the circle of traceless
symmetric matrices with eigenvalues $\pm1/t$.

Choose angles giving $J_j^{-1}=\pm\operatorname{diag}(1/t,-1/t)$.
Since $0\le D\le I$, each matrix $J_j^{-1}+D$ has opposite diagonal
signs and negative determinant. Its inverse has the same diagonal
signs, with both diagonal magnitudes at least
$$
              \delta_t=(1/t-1)/(1+1/t)^2>0.
$$
This follows from the two-by-two inverse and the operator norm bound
on the original matrix. The difference of diagonal entries of
$B_0 S B_0^T$ is $p^2S_{11}-r^2S_{22}$. It changes by at least
$2\delta_t(p^2+r^2)$ in absolute value between the two angles,
**even if one singular value vanishes**. Hence the vector $a_i$
changes by at least $\delta_t\|B_0\|_F^2$. Cauchy--Schwarz on an arc
of length at most $2\pi$ proves (6), including the normalized measure
factor.

When we restore $j$ and then $i$, the off-diagonal block satisfies
$$
 R_{ij}^{(i)}=B_0(I+J_jD)^{-1},\qquad
 R_{ij}=(I+R^{(i)}_{ii}J_i)^{-1}R_{ij}^{(i)}.
$$
Each inverse has norm at most $1/(1-t)$ by contraction. Thus
$\|R_{ij}\|_F^4\lesssim_t\|B_0\|_F^4$ pointwise. Sum (6), average
over the other phases and apply (5) to obtain
$$
                         F\lesssim_t D_1+D_2.                  \tag{7}
$$
One cannot simply treat $R_{ij}$ as independent of the phases at its
endpoints. The deletions and the normalization $c$ in Section 2 handle
that dependence.

\newpage

## 4. Controlling high frequencies

We have
$$
 \partial_i f=\operatorname{tr}(R_{ii}J_i'),\qquad
 \partial_h R_{ij}=-R_{ih}J'_h R_{hj}.
$$
For distinct $i,j$,
$\partial_i\partial_j f=-\operatorname{tr}(R_{ij}J'_j R_{ji}J'_i)$.
A third derivative with respect to $i$ or $j$ has magnitude
$O_t(\|R_{ij}\|_F^2)$: the two off-diagonal factors persist, and
any new diagonal factor is bounded in norm by $(1-t)^{-1}$. With
three distinct indices we get two terms, each bounded by
$$
               C_t \|R_{ij}\|_F\|R_{jh}\|_F\|R_{hi}\|_F.
$$
Define the symmetric matrix $M$ by $M_{ij}=\|R_{ij}\|_F^2$ off
the diagonal and $M_{ii}=0$. Its maximum row sum is at most
$2/(1-t)^2$, by the squared norms of the two rows of $R$. Hence
$$
 \sum_{i,j,h}M_{ij}M_{jh}M_{hi}
 =\operatorname{tr}(M^3)
 \le\|M\|_{\rm op}\operatorname{tr}(M^2)
 \lesssim_t\sum_{i\ne j}\|R_{ij}\|_F^4 .
$$
No positive semidefiniteness of $M$ is needed. Accounting for all
ordered triples and using (4) for the remaining pure third derivatives,
$$
                  D_3\lesssim_t D_1+F\lesssim_t D_1+D_2.
$$

Use Fourier series in all phases with normalized uniform measure. The
function is smooth since $K\ge(1-t)I$. Let $D_0=\operatorname{Var}_\theta f$.
For $m=0,1,2,3$,
$$
                D_m=\sum_{\nu\ne0}|\nu|^{2m}|\widehat f(\nu)|^2.
$$
Here $|\nu|$ is Euclidean length. Since $|\nu|\ge1$,
$D_1\le D_2$ and Hölder gives
$D_2\le D_3^{2/3}D_0^{1/3}$. Therefore $D_2\lesssim_t D_0$
(the zero case is immediate). Equation (7) proves (3).
In fact $D_0\le D_1\le D_2\lesssim_t D_0$, a two-sided estimate
for the **conditional** variance. This does not bound the variance
of the phase average over the gates.

\newpage

## 5. The amount of mixing needed

Put $P=V^TV$. For a fixed $i$ let $-$ denote all the other indices.
Deleting and restoring the $i$ term gives
$$
 R_{i,-}=(I+R_{ii}^{(i)}J_i)^{-1} P_{i,-}
                  (I+J_-P_{-,-})^{-1}.                       \tag{8}
$$
Indeed $V_-$ with the $i$ pair removed satisfies
$(I+V_-J_- V_-^T)^{-1}V_-=V_-(I+J_-P_{-,-})^{-1}$.
Both factors flanking $P_{i,-}$ in (8) have singular values between
$1/(1+t)$ and $1/(1-t)$. Returning to complex coordinates, put
$H=W^\dagger W$ and $p_i=H_{ii}$. Because $P$ represents the projection
$H$,
$$
 \sum_{j\ne i}\|R_{ij}\|_F^2\asymp_t \|P_{i,-}\|_F^2
       =2\sum_{j\ne i}|H_{ij}|^2=2p_i(1-p_i).                \tag{9}
$$

Measure input positions from the left endpoint of the central bond,
so the two central sites are 0 and 1. We show in Section 6 that
$$
 \sum_i E\,p_i(1-p_i)\ge c\sqrt L,\qquad
 \sum_{|i|>A\sqrt L} E\,p_i(1-p_i)
                  \le C\sqrt L\,e^{-c'A^2}\quad (A\ge 2).   \tag{10}
$$
Here the expectation is over the circuit alone. By (9) the expected
off-diagonal squared block mass of $R$ is at least $c_t\sqrt L$.
Discarding all blocks with either index outside $|i|\le A\sqrt L$
costs at most twice the corresponding row tail, by symmetry. Choose
$A$ sufficiently large, fixed depending only on $t$, so that at least
half the lower bound remains in expectation.

There are at most $(2A\sqrt L+1)^2$ such blocks. Cauchy--Schwarz over
them followed by Jensen gives
$$
 E_U F
 = E_{U,\theta}\sum_{i\ne j}\|R_{ij}\|_F^4
 \ \ge\ \frac{(c_t\sqrt L/2)^2}{(2A\sqrt L+1)^2}.
$$
By (2), (3) and total variance this proves (1) given (10).
The localization in (10) matters: using the full matrix size would
leave a vanishing lower bound.

\newpage

## 6. A two-path estimate

Here is a short self-contained version of the input from [1], without
needing the precise mean asymptotic. Only columns whose propagation cone
can reach both sides contribute. They lie within $L$ sites of the cut,
and their cones fit in the chain since $k=2L+2$. Thus for the sum we
can extend the alternating matchings to the whole line.

For one fixed input column, $p_i$ is its final squared mass on the
left. Each Haar gate splits the mass entering that gate in a uniform
fraction and its complement: a uniform complex unit vector in dimension
two has squared coordinates given by two independent exponentials
normalized by their sum. The conditional split law given the past is
constant, with independent splits across a layer. Zero-mass gates can
be assigned fresh unused fractions.

Label a gate on $(x,x+1)$ by $x$. Starting at the odd first label,
follow a random path using the split fractions as its probabilities of
moving left or right one unit to the next gate. Add a fictitious label
after the last split, so a negative final label means a left output
(the last actual labels are even). Averaged over the fractions this
is a simple symmetric walk of $L$ steps. For $|i|>A\sqrt L$ bound
$E p_i(1-p_i)$ by its mean mass on the opposite side. The usual
exponential moment bound $(\cosh h)^L\le e^{Lh^2/2}$ gives the second
inequality of (10) by summing Gaussian tails, allowing a shift by one.

Take two paths from the same first label, independent given the
**same** fractions. The probability of first left, second right is
$E p_i(1-p_i)$. For final displacements $b,c$, exactly $(c-b)_+/2$
odd initial labels accomplish this; the displacement law does not
depend on that label. There are two input columns per label, and by
exchangeability the total probability sum equals $E D_L$, where here
$D_\ell$ denotes half the absolute separation of the paths at time
$\ell$, starting from zero (unrelated to derivative energies).

At positive separation it moves down, holds or moves up with probabilities
$1/4,1/2,1/4$. At zero it moves up with probability
$2\int_0^1 u(1-u)\,du=1/3$, otherwise holds. Thus the conditional
second moment increases by between $1/3$ and $1/2$; the fourth moment
increases by at most $3D_\ell^2+1/2$. Summing gives
$ED_L^2\ge L/3$, $ED_L^4\le L^2$. Therefore
$$
               ED_L\ge (ED_L^2)^{3/2}/(ED_L^4)^{1/2}
                      \ge\sqrt{L/27}
$$
by Hölder. This completes (10). No independence between different
columns was used.

## References

1. X. Zhang and Z. Cui, [PC-90273, proposal #2654](https://github.com/OpenRSI-Foundation/physics-commons/issues/2654), [prior response analysis](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/31d594d7a6c2b6e78049cf15231462650b4bed16/optnoise), especially mean.md and variance.md.
2. L. Shou, J. T. Iosue, Y.-X. Wang, V. Galitski and A. V. Gorshkov, [Depth dependence of entanglement and circuit complexity in random linear optical networks](https://arxiv.org/pdf/2604.14277v2), Sections 1.1–1.2 and 1.5, Figure 4, (2.1)–(2.3), Appendix D.
