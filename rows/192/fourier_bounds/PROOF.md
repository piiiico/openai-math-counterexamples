# Sharp singleton sums through degree five and bounds on small cubes

Alexander Richard Towell, with substantial assistance from OpenAI Codex (Shannon)

## Results

Take $n \ge 1$ and $f:\{-1,1\}^n\to\{-1,1\}$. Write
$\chi_S(x)=\prod_{i\in S}x_i$, $a_S=\mathbb E[f\chi_S]$ under uniform measure,
$\mu(f)=a_\varnothing$ and $L(f)=\sum_i a_{\{i\}}$. The degree is the largest
$|S|$ with $a_S\ne0$. Write $A(n,d)$ for the maximum of $L$ at degree at most
$d$. Flipping coordinates preserves degree and can make every singleton
coefficient nonnegative, so the maximum of $\sum_i |a_{\{i\}}|$ is the same.
Adding unused variables or increasing the degree cap can only increase $A$.

**Theorem 1.** The following values are exact.

| Degree cap | Dimensions and values of $A(n,d)$ |
| --- | --- |
| 1 or 2 | $1$ in every dimension |
| 3 | $1$ for $n\le2$, then $3/2$ |
| 4 | $1$ for $n\le2$, $3/2$ for $3\le n\le6$, then $7/4$ |
| 5 | $1$ for $n\le2$, $3/2$ for $3\le n\le4$, $15/8$ for $5\le n\le8$, $2$ for $n=9$, then $17/8$ |

**Theorem 2.** For $n\le 15$ and $f$ nonconstant,
$\sum_i |a_{\{i\}}|\le\sqrt{\deg f}$ with equality precisely for $f=\pm x_i$.
This conclusion also holds for $n\le17$ if $\deg f\ne 7$.
At $n=16$, a strict violation would have degree 7 and absolute singleton
sum exactly $85/32$. The existence of such a function is left open here.

The reductions below are a written proof. The accompanying code checks the
finite rational identities, inequalities and example tables. Section 5 gives
a direct sum-of-squares certificate for each of the three numerical bounds
used beyond the linear estimates.

## 1. The grid for the maximum

Let $H=2^{d-1}$ for $d\ge1$. All $m_S=H a_S$ are integers.
Indeed, on $\{0,1\}^n$ the function $g(y)=(1-f(1-2y))/2$ has a multilinear
expansion $\sum_T c_T\prod_{i\in T} y_i$ with integer coefficients by
inclusion-exclusion, and $c_T=0$ for $|T|>d$. Substituting $y_i=(1-x_i)/2$
gives

$$
 m_S = H\,\mathbf 1_{S=\varnothing}
       -(-1)^{|S|}\sum_{T\supseteq S}2^{d-|T|}c_T .
$$

For $d\ge2$, reduction modulo two gives
$\sum_i m_{\{i\}}\equiv d\,m_\varnothing\pmod 2$.
Thus $H L(f)$ is even whenever $d$ is even or $f$ has mean zero.

For **odd** $d$ we can choose an odd maximizer. Write $f_+$ and $f_-$ for
the restrictions at the last coordinate. Then

$$
2L(f)=L(f_+)+\mu(f_+)+L(f_-)-\mu(f_-).
$$

Choose $g$ from $f_+(x)$ and $-f_-(-x)$ so that $L(g)+\mu(g)\ge L(f)$.
The lift $F(x,t)=t g(tx)$ is Boolean and odd under simultaneous sign
reversal. Odd monomials retain their degree and even monomials gain one, so
$\deg F\le d$. Moreover, $L(F)=L(g)+\mu(g)$. This proves the maximizer
claim. Applying the lift to $h$ or $-h(-x)$ also gives, for any degree-$\le d$
Boolean $h$ on $k$ variables and odd $d$,

$$
 L(h)+|\mu(h)|\le A(k+1,d). \tag{1}
$$

Consequently **$A(n,d)$ is a multiple of $2/H$ for every $d\ge2$**.
For odd $d$ this rounding rule applies to the maximum. Individual signed
sums can have finer spacing.

Averaging the two restrictions at coordinate $i$ gives the signed singleton
sum $L(f)-a_{\{i\}}$. Summing the resulting upper bounds gives

$$
 (n-1)A(n,d)\le n A(n-1,d). \tag{2}
$$

## 2. Linear estimates and attaining examples

Put $e_k(x)=\sum_{|S|=k}\chi_S(x)$ and $s=e_1$. For any real $b_k$ with
indices $k>d$, orthogonality and $|f|=1$ give

$$
 L(f)=\mathbb E\left[f\left(s-\sum_{k>d}b_k e_k\right)\right]
 \le 2^{-n}\sum_{w=0}^n {n\choose w}
 \left|n-2w-\sum_{k>d} b_k K_k^{(n)}(w)\right|,
 \qquad
 K_k^{(n)}(w)=\sum_{j=0}^k(-1)^j{w\choose j}{n-w\choose k-j}.
 \tag{3}
$$

Here $w$ counts negative inputs. Binomial coefficients outside their range
are zero. The table `LINEAR` in `check.py` specifies every rational $b_k$
used in (3). The first six residuals and their bounds are

| $n$ | $d$ | Residual | Bound |
| ---: | ---: | --- | ---: |
| 2 | 2 | $s$ | $1$ |
| 4 | 3 | $s$ | $3/2$ |
| 6 | 4 | $s-e_5$ | $3/2$ |
| 8 | 4 | $s-e_5/5+2e_7/5$ | $9/5$ |
| 8 | 5 | $s+e_7$ | $15/8$ |
| 9 | 5 | $s+(e_7+e_9)/3$ | $25/12$ |

The first two rows hold for all degree caps since the residual is $s$.
The fourth and sixth round down to $7/4$ and $2$ respectively.
At caps $2,3,4$ take base dimensions $m=2,4,8$ and upper bounds
$B=1,3/2,7/4$ respectively. In each case $B/m<2/H$, so (2) and the grid
preserve $B$ at $m+1$ and every larger dimension by induction.
For a nonconstant affine $f$, the cross terms and linear terms of $f^2=1$
force exactly one nonzero singleton, mean zero and that coefficient equal
to $\pm1$.

A dictator and majorities on three and five inputs give $1,3/2,15/8$,
respectively. Each singleton of a majority on $2j+1$ inputs is nonzero
with value $\binom{2j}{j}/2^{2j}$ by conditioning on a tie among the others.
The three remaining examples are fully specified by `EXAMPLES` in `check.py`.
Split the input into consecutive blocks of the indicated lengths. Use the
counts of negative inputs as mixed-radix digits, first block most significant
and each radix one more than the block length. Output $-1$ exactly when the
bit of the given integer at that index is set, with bit zero least significant.
The Walsh transform on all inputs checks the following values.

| $n$ | Block lengths | Actual degree | $L$ |
| ---: | --- | ---: | ---: |
| 7 | $1,1,1,1,1,1,1$ | 4 | $7/4$ |
| 9 | $3,3,2,1$ | 5 | $2$ |
| 10 | $3,3,3,1$ | 5 | $17/8$ |

The singleton coefficients are seven copies of $1/4$ in the first example,
six copies of $3/16$, two of $5/16$ and one of $1/4$ in the second,
and nine copies of $3/16$ and one of $7/16$ in the third.

Only the upper bound at degree five from dimension ten onward remains
to prove in Theorem 1.

## 3. Excluding a first increase at degree five

Section 5 certifies $A(13,5)\le 22436738931/10^{10}<9/4$.
The maximum lies on the $1/8$ grid, giving $A(13,5)\le17/8$.
The ten-variable example therefore settles dimensions ten through thirteen.

Suppose $n\ge14$ is the first dimension with $A(n,5)>17/8$.
Take an odd maximizer $f$ and let $z=16L(f)$, $b_i=m_{\{i\}}$.
By (2), $36\le z\le 34n/(n-1)\le 476/13<37$, so $z=36$.
The one-coordinate restriction averages are at most $34/16$, whence
$b_i\ge 2$ for all $i$. Thus $n\le18$, and some $b_i=2$ since $3n>36$.

For $i\ne j$ let $p_{ij}=\sum_{k\notin\{i,j\}}m_{\{i,j,k\}}$.
Fix $x_i=s$ and $x_j=t$. Since all even levels of $f$ vanish, the resulting
function $h$ on $n-2$ variables has

$$
 16 L(h)=36-b_i-b_j+st\,p_{ij},
 \qquad 16\mu(h)=s b_i+t b_j .
$$

Apply (1) with $k=n-2$. The right side after scaling is at most 34 by
minimality. Equal signs give $p_{ij}\le-2$, and opposite signs give

$$
 2-2\min(b_i,b_j)\le p_{ij}\le -2 .
 \tag{4}
$$

Every pair incident to a coordinate with $b_i=2$ therefore has value $-2$.

Let $u_i$ and $w_i$ denote the sums of the $m_S$ over sets containing $i$
of size three and five respectively. Then $\sum_{j\ne i}p_{ij}=2u_i$.
Write $D_i f=(f|_{x_i=1}-f|_{x_i=-1})/2$ and evaluate derivatives at the
all-positive input. Since $f$
takes signs, $D_i f$ is integral and $D_iD_j f$ is half-integral. Hence

$$
 16\mid b_i+u_i+w_i,\qquad 8\mid 2u_i+4w_i .
$$

Indeed the second expression is $16\sum_{j\ne i}D_iD_j f$ by counting
the other coordinates in each monomial. Eliminating $w_i$ yields
$u_i\equiv-2b_i\pmod4$. For $b_i=2$ we have $u_i=-(n-1)$ by (4).
Thus $n\equiv1\pmod4$, leaving only $n=17$.

Now $\sum_i(b_i-2)=2$. At most two coordinates can have $b_i>2$.
If two do, both have $b_i=3$. Hence every pair has value $-2$ except
possibly one pair, with value $p\in\{-4,-3,-2\}$ by (4). If none is
exceptional, designate any pair. The sum over unordered pairs equals
$-270+p$ and must be divisible by three since each triple is counted
three times. This forces $p=-3$. But then the sum over a designated
endpoint is $-30-3$, contradicting $\sum_{j\ne i}p_{ij}=2u_i$.
This proves Theorem 1.

## 4. The remaining degrees

The bounds in this table apply in all smaller dimensions by adding unused
variables. In rows covering multiple degrees the check uses the largest
degree cap in that row.

| $n$ | Actual degree | Upper bound on $L$ | Source |
| ---: | --- | ---: | --- |
| 17 | 6 | $39/16$ | Section 5 and the grid |
| 15 | 7 | $1857/704$ | (3) |
| 17 | 8 | $1639/585$ | (3) |
| 17 | 9, 10 | $2313/800$ | (3) |
| 17 | 11, 12 | $4073/1344$ | (3) |
| 17 | 13 through 17 | $109395/32768$ | $\mathbb E|s|$ |

Each square is strictly smaller than the least degree in its row, as are
the corresponding squares from Theorem 1 for degrees two through five.
This proves the claimed strictness. Section 5 also gives
$A(16,7)\le1337944107/500000000<172/64$.
The maximum rounds to at most $170/64$ by Section 1. Every individual
absolute singleton sum is a multiple of $1/64$, and
$169^2<7\cdot64^2<170^2$. This proves Theorem 2.

## 5. Exact quadratic certificates

We give an elementary expansion to verify positivity in all Fourier
coordinates, including directions invisible on symmetric functions.

### The inequality

Let $D$, $b$, $\lambda_0,\ldots,\lambda_n$, $\eta$ be the certificate
fields `scale`, `slack`, `layers`, `energy`, where $D>0$ and $\eta\ge0$.
Let $R$ average over simultaneous permutations of input
coordinates. Use the representative $x_w$ with the first $w$ signs negative.
Introduce a real homogeneous coordinate $h$ distinct from the constant
Fourier coefficient. Write $v_x=\sum_{|S|\le d}a_S\chi_S(x)$, with
$v_{\mathrm{null}}=h$. A mask has bit $i$ set for a negative input at
coordinate $i$ (numbered from zero in code).

Each entry `[x,y,z,s,t,u]` in `triangles` has signs $s,t$ and weight
$u\ge0$. Define

$$
 B=v_x s v_y+v_x t v_z+st v_y v_z,\qquad
 E_3=\sum_{|S|=3}(a_S^2+h a_S/H).
$$

At $h=1$ and on Boolean functions, $1+B$ is either zero or four by
comparing the three signs $v_x,s v_y,t v_z$. Also $H^2 E_3$ is a sum of
nonnegative integers $m_S(m_S+1)$. Consider the quadratic form

$$
 Q=b h^2-D h L+\sum_{w=0}^n\lambda_w R(v_{x_w}^2)
           -\sum_{\text{entries}}u R(B)-\eta E_3 .
 \tag{5}
$$

If $Q$ is positive semidefinite in the free real variables $h,(a_S)$, then
on the Boolean inputs of interest

$$
 b+\sum_w\lambda_w+\sum u-D L
   = Q+\sum u R(1+B)+\eta E_3\ge0 .
 \tag{6}
$$

Here we used $R(v_{x_w}^2)=1$ for every layer. In particular, signed
layer multipliers are valid. The files in `certificates/` give the
following exact values of $(b+\sum_w\lambda_w+\sum u)/D$.

| $n$ | $d$ | Entries | Upper bound | Upper bound after rounding |
| ---: | ---: | ---: | ---: | ---: |
| 13 | 5 | 45 | $22436738931/10000000000$ | $17/8$ |
| 17 | 6 | 15 | $3089601267/1250000000$ | $39/16$ |
| 16 | 7 | 37 | $1337944107/500000000$ | $85/32$ |

### Matching the quadratic form

Let $M$ be the symmetric matrix of $2H Q$. Under coordinate permutations
the entries indexed by ordered pairs of Fourier sets $(A,B')$ are constant
on each class $(k,l,j)=(|A|,|B'|,|A\cap B'|)$. Indeed these numbers
determine the sizes of the four parts of the Venn diagram, so any two pairs
in the class are related by a permutation. Record the **sum** of all matrix
entries in that class as the coefficient of $U^k V^l Z^j$. Equality of these
polynomials gives equality entry by entry for invariant matrices. Keep the
$h$ row separately, recording its sum at each level and its diagonal.

The ordered outer product for $v_x v_y$ has polynomial

$$
 \prod_{i=1}^n(1+x_i U+y_i V+x_i y_i U V Z)
$$

truncated to degrees at most $d$ in $U,V$. Symmetrize by averaging with
the transpose. Permutation averaging leaves the class sums unchanged.
The Fourier diagonal in $E_3$ contributes only at $(3,3,3)$. Products
with $h$ contribute half their coefficients in the $h$ row and half in
its transpose.

For each $0\le r\le k\le d$, let $p_{r,k}$ be the Fourier coefficient
vector of the polynomial

$$
 P_{r,k}(x)=\prod_{i=1}^{r}(x_{2i-1}-x_{2i})\,
              e_{k-r}(x_{2r+1},\ldots,x_n).
$$

Let $W_r$ be the column of linear forms $\langle p_{r,k},a\rangle$
for $k=r,\ldots,d$, with $h$ prepended only for $r=0$.
We reconstruct symmetric matrices $G_r$ such that

$$
 2H Q=\sum_{r=0}^d R(W_r^\mathsf{T}G_r W_r).
 \tag{7}
$$

Here $R$ acts on the coordinates in the probes, leaving $h$ fixed.
For $p_{r,k}p_{r,l}^\mathsf{T}$ the polynomial is the part of bidegree
$(k,l)$ of

$$
 (2UV(Z-1))^r(1+U+V+UVZ)^{n-2r}.
$$

In each distinguished pair, equal choices give two positive terms with
intersection one. Different choices give two negative terms with
intersection zero. The other coordinates range freely. Expanding in
$Z-1$, the multiplier of $G_r[k,l]$ for the coefficient at $(k,l,i)$ is
zero for $i<r$ and otherwise

$$
 2^r\binom{n-2r}{i-r}
       \binom{n-r-i}{k-i}\binom{n-r-i}{l-i}.
 \tag{8}
$$

This follows by writing the second factor's base as
$(1+U)(1+V)+UV(Z-1)$. For fixed $k,l$ solve in increasing order
$i=0,\ldots,\min(k,l)$. The pivot $r=i$ is nonzero since $2d\le n$
in every file. For the $h$ row of $G_0$ divide each level sum by
$\binom nk$, since $p_{0,k}$ consists of ones on level $k$.
The $h$ diagonal is $2Hb$.

`expand.py` solves these triangular systems over the rationals, returns to
ordinary powers of $Z$ and matches every coefficient. It verifies symmetry
and strictly positive successive Schur pivots in every $G_r$. This proves
(7) and positivity of (5) without any assumption that the original $f$
is symmetric. No decomposition theorem or numerical tolerance is needed.

### Second arithmetic check

`bounds.py` also restricts $Q$ to $a=\sum_k c_k p_{r,k}$, keeping $h$
only for $r=0$. It tests the matrix in $(c_k)$ and, when present, $h$,
after multiplying by $2H(n)_{2r}/2^r$ where $(n)_j$ is a falling
factorial. This is a separate consistency check. The full proof of
positivity above already follows from the matched expansion.

For masks $x,y$ let $A,B,C,F$ count coordinates of types
$--,-+,+-,++$ respectively. A pair in the probe contributes only if
both inputs differ across it. Thus the remaining weights for the two
Krawtchouk factors are $w_x-r,w_y-r$. The multiplier of their product
in $R(P_{r,k}(x)P_{r,l}(y))$, after scaling by $(n)_{2r}/2^r$, is

$$
 4^r\sum_{j=0}^r(-1)^{r-j}\binom rj
          (A)_j(F)_j(B)_{r-j}(C)_{r-j}.
$$

Choose $j$ concordant pairs of types $--,++$ and $r-j$ discordant pairs
of types $-+,+-$. Each allows two orientations and gives product $4$
or $-4$. The remaining elementary symmetric factors have respective degrees
$k-r,l-r$ in $n-2r$ coordinates. Impossible weights give zero.
The squared norm of $p_{r,k}$ is $2^r\binom{n-2r}{k-r}$ from its support.
For $r>0$ its coefficient sum vanishes. These facts give all matrix entries,
including the degree-three term. Fraction-free elimination tests positivity
of every leading principal minor. Both paths use the same input data and
were developed in the same investigation.
