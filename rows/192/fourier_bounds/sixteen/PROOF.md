# Degree-seven bounds on sixteen to eighteen signs

Alexander Richard Towell, with substantial assistance from OpenAI Codex (Shannon)

## Statement

For a sign-valued function on $n$ uniform independent signs, write
$a_S=\mathbb E[f(x)\prod_{i\in S}x_i]$,
$L(f)=\sum_i a_{\{i\}}$ and $\mu(f)=a_\varnothing$.
The degree is the largest size of a set with nonzero coefficient.

**Theorem.** On sixteen signs every Boolean function of real multilinear
degree at most seven satisfies

$$
 \sum_i |a_{\{i\}}|\le 21/8.
$$

**Consequence.** The [previous packet](https://doi.org/10.5281/zenodo.25433070)
proves that on at most seventeen signs all actual degrees other than seven
satisfy the square-root bound, strictly for degree at least two.
Since $(21/8)^2=441/64<7$, for every nonconstant Boolean function on
**at most sixteen** signs we have
$\sum_i|a_{\{i\}}|\le\sqrt{\deg f}$ with equality precisely for $f=\pm x_i$.
This consequence uses the previous bounds for the other degrees. The proof
of the theorem here is self-contained.

**Larger cubes.** The same method gives
$A(17,7)\le 43/16$ and $A(18,7)\le11/4$. The new estimates
are proved in Section 6. These two dimensions still allow a strict
violation in degree seven.

## 1. Why a strict upper bound of 85/32 suffices

Coordinate reflections preserve degree and can make all singleton coefficients
nonnegative. Thus it suffices to bound the maximum signed sum.

An odd maximizer exists. For restrictions at the last coordinate,
$2L(f)=L(f_+)+\mu(f_+)+L(f_-)-\mu(f_-)$.
Choose $g$ from $f_+(x)$ and $-f_-(-x)$ to maximize $L(g)+\mu(g)$.
Then $F(x,t)=t g(tx)$ is odd and $L(F)=L(g)+\mu(g)\ge L(f)$.
Even monomials of $g$ gain one degree and odd monomials keep their
degree, so $\deg F\le7$.

For any Boolean function of degree at most seven, $m_S=64a_S$ is an
integer. Indeed, $(1-f(1-2y))/2$ on $\{0,1\}^n$ has multilinear
coefficients $c_T\in\mathbb Z$ by inclusion-exclusion and degree at most
seven. Substitution gives

$$
 m_S=64\,\mathbf 1_{S=\varnothing}
       -(-1)^{|S|}\sum_{T\supseteq S}2^{7-|T|}c_T .
$$

Modulo two only the sets of size seven contribute. Consequently
$64L(f)\equiv7m_\varnothing\pmod2$. An odd maximizer has mean zero,
so its signed sum is on the $1/32$ grid. Proving $L(f)<85/32$ for every
odd $f$ of degree at most seven therefore gives the theorem.

## 2. Six exhaustive cases

For a subset $B$ of the coordinates, $x_B$ has negative coordinates
exactly in $B$. Write $p_w$ for the average of a function $p$ over
$|B|=w$. Let $N_w(p)$ count the negative outputs on that layer. Then
$p_w=1-2N_w(p)/\binom nw$.

Take an odd $f$ as above. If $f_0=1$ we use a linear identity

$$
 L(f)=-\frac{171}{4400}f_0+\frac{43}{300}f_1+
             \frac{2457}{1100}f_5+\frac{91}{300}f_6 .
 \tag{1}
$$

On a character of degree $k$, the layer-$w$ average equals the coefficient
of $z^k$ in $(1-z)^w(1+z)^{16-w}$ divided by $\binom{16}k$. The linear
combination in (1) gives 1 at $k=1$ and 0 at $k=3,5,7$. These are all the
possible levels of an odd function of degree at most seven. Bounding
$f_1,f_5,f_6$ by 1 gives $L(f)\le34867/13200<85/32$.

Assume henceforth $f_0=-1$. If $N_1(f)=0$, distinguish whether $N_2(f)$
is zero. If $N_1(f)\ge2$, then $f_1\le 3/4$. The remaining case has
$N_1(f)=1$. Move the unique negative singleton input to the last
coordinate and set $g(x)=f(x,1)$ on fifteen signs. Now

$$
 g_0=-1,\qquad g_{15}=1,\qquad g_1=1,\qquad
 L(f)=L(g)+\mu(g).
$$

The second equality follows by oddness from the unique negative singleton
input, the third from positivity on all other singleton inputs. The last
uses $f(x,t)=t g(tx)$, which is exact for an odd $f$. This $g$ still has
degree at most seven but may have both even and odd levels. Split according
to $N_2(g)$.

In the following table $J(p)=L(p)$ in dimension sixteen and
$J(p)=L(p)+\mu(p)$ in dimension fifteen. Every row assumes $p_0=-1$.
Each file under `certificates/` is named for its row.

| Case | $p$ | Additional hypotheses | Upper bound for $J(p)$ |
| --- | --- | --- | ---: |
| `positive_pairs` | odd $f$ | $f_1=f_2=1$ | $5311751/2000000$ |
| `negative_pair` | odd $f$ | $f_1=1$, $f_2\le 1-2/120$ | $1592588341/600000000$ |
| `two_singles` | odd $f$ | $f_1\le3/4$ | $106120609/40000000$ |
| `slice_positive_pairs` | $g$ | $g_{15}=g_1=g_2=1$ | $415011/156250$ |
| `slice_negative_pair` | $g$ | $g_{15}=g_1=1$, $g_2\le 1-2/105$ | $174299579/65625000$ |

All five bounds are strictly below $85/32$. The largest one is
$415011/156250$, below the threshold by $449/2500000$.
The remaining sections prove the five bounds.

## 3. Nonnegative expressions and the certificate

For the function $p$ in a given row use real Fourier coordinates $a_S$,
with levels $1,3,5,7$ in dimension sixteen and $0,\ldots,7$ in dimension
fifteen. Introduce a separate homogeneous variable $u$. For mask $x$,
$v_x$ denotes evaluation of this Fourier polynomial on the sign input
specified by that mask. Set $v_{\mathrm{null}}=u$. Below $R$ averages
over simultaneous permutations of the coordinates in an expression.

We use three kinds of terms. Their inequalities hold at $u=1$ on Boolean
functions.

**Triples of signs.** For `[x,y,z,s,t,w]` in `triangles` put

$$
 B=s v_xv_y+t v_xv_z+st v_yv_z .
$$

The value $1+B$ is 4 if $v_x,s v_y,t v_z$ are all equal, and 0 otherwise.

**Individual Fourier coefficients.** Let $H$ be the first $h$ coordinates.
For `[h,w]` in `fourier` take $m=64a_H$. Use the term

$$
 C_h=\begin{cases}
 m^2+m\,p(x_H) & h=3,7,\\
 m^2-m\,p(-x_H) & h=2,6.
 \end{cases}
$$

In either case we multiply two consecutive integers since $m$ is integral
and the evaluation is a sign. Thus $C_h\ge0$. The choice of a particular
input retains information about the interaction of a Fourier coefficient
with the truth table.

**Finite differences.** For `[h,w]` in `differences`, put $\sigma=1$ for
$h=4$ and $\sigma=-1$ for $h=5$. Define

$$
 I_h=2^{h-1}\sum_{S\supseteq H}\sigma^{|S|-h} a_S,
 \qquad D_h=I_h^2+u I_h.
$$

Here $I_h$ is half the alternating sum of the $2^h$ values of $p$ obtained
by varying the coordinates of $H$ with all others set to $\sigma$.
Indeed, multiplying by the product of the varying signs and summing kills
exactly the monomials missing some coordinate of $H$. The sum of an even
number of signs is even, so $I_h$ is integral. Consequently $D_h\ge0$.

Write $M>0$ for `scale`, $b$ for `slack`, and $\lambda_j$ for the entry
of `layers` at index $j$. For each `[j,r]` in `conditions` write
$\rho_j=r$ and let $\gamma_j$ be the right side of the corresponding
condition on $p_j$ in Section 2. The case determines all $\gamma_j$.
For an upper bound only, $\rho_j$ must be nonnegative. For an equality it
may have either sign. Write $v_{[j]}$ for the evaluation at the input with
its first $j$ coordinates negative. Each occurrence of $w$ below is the
nonnegative multiplier of its own entry.

Consider the form

$$
 \mathcal Q=b u^2-MuJ(p)
   +\sum_j \lambda_j R(v_{[j]}^2)
   +\sum_j \rho_j u R(v_{[j]})
   -\sum_{\rm triples} w R(B)
   -\sum_{\rm Fourier} w R(C_h)
   -\sum_{\rm differences} w R(D_h).
 \tag{2}
$$

We check that (2) is positive semidefinite in the **free real variables**
$u,(a_S)$. Then, at $u=1$ for a Boolean function in this case, the quantity

$$
 b+\sum_j\lambda_j+\sum_j\rho_j\gamma_j+
   \sum_{\rm triples}w-MJ(p)
$$

equals $\mathcal Q$ plus the three sums of weighted nonnegative terms
$R(1+B),R(C_h),R(D_h)$ and the sum of $\rho_j(\gamma_j-p_j)$.
This follows from $R(v_{[j]}^2)=1$, so the layer weights may be signed.
Dividing through by $M$ gives the five rational bounds in Section 2.

## 4. Exact coefficient matching

This describes `matching.py` and suffices to prove positivity. It extends
the permutation expansion of the [previous packet](https://doi.org/10.5281/zenodo.25433070)
to the two new integer inequalities and, on sixteen signs, the odd levels.

Use the symmetric matrix of $2\mathcal Q$. Its Fourier block is invariant
under simultaneous permutations of the coordinates. Two ordered pairs of
sets $(A,B)$ with the same $k=|A|$, $l=|B|$ and $j=|A\cap B|$ are in the
same orbit, since their four Venn region sizes agree. Record the sum of
all entries on that orbit as the coefficient of $X^k Y^l Z^j$. These sums
determine every individual entry. Keep the diagonal at $u$ and the sums in
the $u$ row by level separately.

Each linear form used in a product on the Fourier block is specified by
a scale $c$ and pairs $(d_{i0},d_{i1})$. Its coefficient at $S$ is
$c\prod_i d_{i,\mathbf 1_{i\in S}}$. The following pairs encode the forms.

| Form | Scale | On $H$ | Off $H$ |
| --- | ---: | --- | --- |
| Evaluation at signs $x$ | $1$ | $(1,x_i)$ | $(1,x_i)$ |
| $64a_H$ | $64$ | $(0,1)$ | $(1,0)$ |
| $I_h$ | $2^{h-1}$ | $(0,1)$ | $(1,\sigma)$ |

For two such forms $(c,d)$ and $(c',e)$, form the polynomial

$$
 cc'\prod_i
 (d_{i0}e_{i0}+d_{i1}e_{i0}X+d_{i0}e_{i1}Y+d_{i1}e_{i1}XYZ).
$$

The four choices correspond to membership in neither set, the first only,
the second only or both. Thus this generates their ordered outer product.
Permutation averaging preserves the sums. For a product in $\mathcal Q$,
add this polynomial and its transpose with the indicated weight, giving
the symmetric contribution to $2\mathcal Q$. The code retains all powers
through seven in each of $X,Y$, then selects the specified levels. A product
with $u$ contributes its level sums once in the $u$ row and once in the
transpose.

To reconstruct squares let $e_j$ be the sum of all square-free monomials
of degree $j$ and write

$$
 P_{r,k}(x)=
 \prod_{i=1}^r(x_{2i-1}-x_{2i})
 \,e_{k-r}(x_{2r+1},\ldots,x_n).
$$

Let $W_r$ be the vector of inner products of the Fourier coefficient vectors
of $P_{r,k}$ with $(a_S)$ over all allowed $k\ge r$. Prepend $u$ only at
$r=0$. We seek symmetric matrices $G_r$ such that

$$
 2\mathcal Q=\sum_{r=0}^7 R(W_r^\mathsf{T}G_rW_r).
 \tag{3}
$$

For the ordered product at levels $k,l$, the orbit polynomial is the
bidegree-$(k,l)$ part of

$$
 (2XY(Z-1))^r(1+X+Y+XYZ)^{n-2r}.
$$

In each distinguished pair there are two equal choices of variable,
giving intersection one with positive sign, and two different choices,
giving no intersection with negative sign. In powers of $Z-1$, the
coefficient at order $i$ for the entry $G_r[k,l]$ is zero for $i<r$
and otherwise

$$
 2^r\binom{n-2r}{i-r}\binom{n-r-i}{k-i}\binom{n-r-i}{l-i}.
$$

Indeed, $1+X+Y+XYZ=(1+X)(1+Y)+XY(Z-1)$. For each pair $k,l$, solve in
order $i=0,\ldots,\min(k,l)$. The diagonal factor at $r=i$ is positive
since $n\ge14$. Divide the $u$-row sum for level $k$ by $\binom nk$ because
$P_{0,k}=e_k$. The remaining diagonal is $2b$.

The checker converts back to ordinary powers of $Z$ and compares every
orbit sum. It checks symmetry and strictly positive pivots by successive
rational Schur complements. Thus (3) holds and is nonnegative for every
choice of coefficients, without assuming that $p$ is symmetric.

## 5. Paired-difference cross-check

`probes.py` restricts $\mathcal Q$ directly to the Fourier coefficient
vectors of the $P_{r,k}$, keeping $u$ only at rank zero. This is a second
arithmetic calculation. The full expansion in Section 4 is already
sufficient for the theorem.

Associate each form with a subset $B$ and a vector indexed by $k$. For
evaluation, $B$ is the set of negative coordinates and $w=|B|$. For an
integer form, $B=H$ and $h=|H|$. The common factor at the given rank is

$$
 \prod_{i=1}^r
 (\mathbf 1_{2i-1\in B}-\mathbf 1_{2i\in B}).
$$

After removing that factor, the values on $P_{r,k}$ are

- $(-2)^r[z^{k-r}](1-z)^{w-r}(1+z)^{n-w-r}$ for an evaluation,
- $64\mathbf 1_{k=h}$ for $64a_H$,
- $2^{h-1}\sigma^{k-h}\binom{n-h-r}{k-h}$ for $I_h$ when $k\ge h$.

Impossible choices give zero. To see the third formula, sum over
degree-$k$ monomials containing all of $H$. If a distinguished pair is
missed entirely by $H$, the two choices cancel. If both members are
required, there is no choice. Otherwise the pairs are fixed and we
choose the $k-h$ further variables among $n-h-r$ available coordinates.

For two associated subsets let $A,F$ be the sizes of their intersection
and the complement of their union, and $B,C$ the sizes of the two
differences. The expectation of the product of the two common factors,
multiplied by the falling factorial $(n)_{2r}$, is

$$
 2^r\sum_{j=0}^r(-1)^{r-j}\binom rj
       (A)_j(F)_j(B)_{r-j}(C)_{r-j}.
$$

Choose $j$ of the pairs to run between the intersection and outside the
union, with the rest running between the two differences. Each pair has
two orders. This gives the matrices of $2(n)_{2r}\mathcal Q$ on the
probe spaces. Fraction-free elimination verifies their positive leading
principal minors. The two implementations agree on every upper bound.

## 6. Two larger cubes

Write $A(n,d)$ for the largest absolute singleton sum at degree at most
$d$. Section 1 applies unchanged to both $n=17$ and $n=18$. For each
dimension consider **every** odd function of degree at most seven.
Use levels $1,3,5,7$ and $J(p)=L(p)$ in Sections 3–5. The list of
conditions is empty. No endpoint, singleton-layer or pair-layer value
is prescribed, and no split into cases is needed.

| File | $n$ | Upper bound before rounding | Strict threshold | Upper bound on $A(n,7)$ |
| --- | ---: | ---: | ---: | ---: |
| `odd_17.json` | 17 | $2700796561/10^9$ | $87/32$ | $43/16$ |
| `odd_18.json` | 18 | $3469243/1250000$ | $89/32$ | $11/4$ |

For each row the homogeneous sum of squares uses all eight ranks.
In the seventeen-sign row, the six triples, two Fourier terms and
two finite differences have nonnegative integer multipliers. The
eighteen-sign row uses five triples, one Fourier term and one finite
difference. The exact arithmetic checks the equality of all
coefficient classes and positivity as before. Thus each unrounded
bound holds on the whole odd subspace restricted to Boolean outputs.
The $1/32$ grid for an odd maximizer gives the last column.

In particular, $169^2<7\cdot64^2<170^2$ and $64\cdot43/16=172$.
On seventeen signs a violation of the square-root bound in degree
seven must have absolute singleton sum in
$\{170/64,171/64,172/64\}$. If any such example exists then an
odd one exists with sum $170/64$ or $172/64$. The middle value
is left in the general list since an arbitrary witness need not
have mean zero. These are necessary conditions only.
