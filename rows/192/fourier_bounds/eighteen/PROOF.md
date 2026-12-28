# Two degree bounds on eighteen signs

Alexander Richard Towell, with substantial assistance from OpenAI Codex (Shannon)

Let $f:\{-1,1\}^n\to\{-1,1\}$ have real Fourier coefficients
$a_S=\mathbb E[f(x)\prod_{i\in S}x_i]$ for independent uniform signs.
The degree of $f$ is the maximum size of a set with nonzero coefficient.
Write $L(f)=\sum_i a_{\{i\}}$ and $A(n,d)$ for its maximum at degree
at most $d$. Flipping input signs preserves degree and can make all
singleton coefficients nonnegative, so the maximum of the sum of their
absolute values is also $A(n,d)$.

**Theorem.** $A(18,6)\le39/16$ and $A(18,9)\le3$.

**Consequence.** A strict violation of the square-root bound on at most
eighteen inputs requires degree seven. The theorem leaves equality at
degree nine undecided. This consequence uses the earlier bounds through
degree five and the elementary estimates in Section 2. All bounds extend
to fewer variables by adding unused coordinates.

## 1. Two arithmetic facts

For a cap $d\ge2$ set $H=2^{d-1}$, $m_S=H a_S$. All $m_S$ are integers.
In fact $g(y)=(1-f(1-2y))/2$ on the zero-one cube has multilinear
coefficients $c_T$ integral by inclusion-exclusion, with $c_T=0$ when
$|T|>d$. Substituting $y_i=(1-x_i)/2$ gives

$$
 m_S=H\mathbf 1_{S=\varnothing}
 -(-1)^{|S|}\sum_{T\supseteq S}2^{d-|T|}c_T .
$$

Modulo two we have $m_S\equiv\sum_{T\supseteq S,\ |T|=d}c_T$. In
particular $HL(f)\equiv d m_\varnothing\pmod 2$. A second consequence
at cap six is that for every pair $B$,

$$
 P_B=\sum_{S\supset B,\ |S|=3}m_S
   \equiv4\sum_{T\supset B,\ |T|=6}c_T\equiv0\pmod2 .
 \tag{1}
$$

Indeed each six-set containing $B$ contributes four times.

At odd cap we may maximize over odd functions, meaning $f(-x)=-f(x)$.
For the restrictions at the last sign,
$2L(f)=L(f_+)+\mathbb E f_+ + L(f_-)-\mathbb E f_-$.
Choose $g$ from $f_+(x)$ and $-f_-(-x)$ to maximize $L(g)+\mathbb E g$.
Then $F(x,t)=t g(tx)$ is odd with $L(F)=L(g)+\mathbb E g\ge L(f)$.
Odd monomials keep their degree, and even monomials gain only one, so
the cap is preserved. Now $m_\varnothing=0$ for an odd function.
It follows for both parities that $A(n,d)$ belongs to $(2/H)\mathbb Z$.

We will prove the following rational bounds, before rounding on this grid.

| Cap | Functions considered | Rational bound | Next value excluded | Rounded bound |
| ---: | --- | ---: | ---: | ---: |
| 6 | All | $249973/100000$ | $5/2$ | $39/16$ |
| 9 | Odd | $30077889/10000000$ | $385/128$ | $3$ |

The first rounded bound has square $1521/256<6$. For the second,
the grid spacing $1/128$ applies to the odd maximizer.

## 2. The other degrees

For $w=0,\ldots,18$, let $p_w$ be the average of $f$ at inputs having
$w$ negative coordinates. On a character of degree $k$ this average equals

$$
 \frac{[z^k](1-z)^w(1+z)^{18-w}}{\binom{18}{k}}.
$$

This follows by averaging the character uniformly over its $k$ coordinates.
Write $q_w=(p_w-p_{18-w})/2$. Then $|q_w|\le1$, the even characters
vanish, and the odd ones have the same averages as for $p_w$.

Each row below gives a cap $d$ and an identity $L(f)=\sum_w b_w q_w/D$
on degrees at most $d$. For every odd $k\le d$, `check18.py` multiplies
the polynomials above and checks that the weighted sum of coefficients
is $18D$ for $k=1$ and zero otherwise. The bound is $\sum|b_w|/D$.

| Cap | $D$ | Nonzero $(w,b_w)$ | Bound |
| ---: | ---: | --- | ---: |
| 8 | 128128 | $(0,-1463),(2,17901),(5,19584),(6,320892)$ | $865/308$ |
| 10 | 25344 | $(0,224),(1,-810),(3,8041),(6,49504),(7,17901)$ | $1195/396$ |
| 12 | 1408 | $(0,-2),(1,18),(3,17),(4,765),(6,1547),(7,1989)$ | $2169/704$ |

Their squares are strictly below 8, 10 and 11 respectively. For actual
degree 13 or more use $L(f)\le\mathbb E|\sum_i x_i|=109395/32768$,
by binomial summation, whose square is below 13.
For actual degrees one through five the
[earlier theorem](https://doi.org/10.5281/zenodo.25433070)
gives respective upper bounds $1,1,3/2,7/4,17/8$ in all dimensions.

## 3. The two quadratic forms

Use a real variable $u$ and real Fourier variables $a_S$ on eighteen
signs. Keep levels $0$ through $6$ for the first form and
$1,3,5,7,9$ for the second. Write $v_x$ for evaluation of the polynomial
at the point with negative mask $x$ and $v_{\rm null}=u$. In the files
a mask is a nonnegative integer with bit $i-1$ set for coordinate $i$.
In particular $v_0$ means evaluation at all positive signs.
Let $[w]$ stand for the mask of the first $w$ coordinates.

Define $R$ on forms by averaging over all simultaneous permutations of
the coordinates and over the two choices $f(x)$ and $-f(-x)$, keeping
$u$ fixed. The latter operation multiplies $a_S$ by $(-1)^{|S|+1}$.
Both operations preserve $L$ and the hypotheses. We use the following
nonnegative quantities at $u=1$ on Boolean inputs.

For each `triangles` entry $[x,y,z,s,t,w]$ with $s,t=\pm1$, set

$$
 T=u^2+s v_xv_y+t v_xv_z+st v_yv_z.
$$

The value is four if $v_x,s v_y,t v_z$ agree and zero otherwise.

At cap six only, write $m_S=32a_S$, $P=P_{[2]}$ as in (1), and
$J=\sum_{i=1}^{18}m_{[4]\triangle\{i\}}$, with $\triangle$ denoting
symmetric difference. Thus $J$ sums four triple and fourteen quintuple
coefficients in integer units. Use four quantities $I$ with multipliers
in `integer_weights`.

| Field | $I$ |
| --- | --- |
| `triple` | $m_{[3]}(m_{[3]}+u)$ |
| `sextuple` | $m_{[6]}(m_{[6]}-v_{[6]})$ |
| `pair` | $(P+2u)(P+4u)$ |
| `neighbors` | $(J+u)(J+u-v_{[4]})$ |

The first, second and fourth products have consecutive integer factors.
The third is nonnegative because $P$ is even. Neither the signs nor the
magnitudes of the individual $m_S$ need to be assumed.

Let $b$ be `upper`, $M>0$ be `scale` and $\lambda_w$ the signed entry
of `layers` at index $w$. Let $\alpha_T,\beta_I$ be the nonnegative
multipliers in the two tables. The form to check is

$$
 Q=b u^2-MuL(f)+\sum_{w=0}^9\lambda_w R(v_{[w]}^2-u^2)
     -\sum_T\alpha_T R(T)-\sum_I\beta_I R(I).
 \tag{2}
$$

For Boolean $f$ and $u=1$ the layer differences vanish. If $Q$ is
positive semidefinite on the free real variables, then $b-ML(f)$ is a
sum of nonnegative quantities. This proves the bounds in Section 1.


## 4. Full coefficient check

The following is an elementary verification of positivity without a
symmetry assumption on $f$. It uses the permutation expansion of the
[earlier packet](https://doi.org/10.5281/zenodo.25433070).

The symmetric matrix of $2Q$ is permutation invariant. For Fourier
indices $(A,B)$ its entries are constant on the classes
$(k,l,j)=(|A|,|B|,|A\cap B|)$, since these three sizes determine all four
Venn region sizes. Store the sum of entries on each class as the
coefficient of $X^kY^lZ^j$. Invariance makes this sufficient to recover
every entry. Keep the $u$-row sums by level and the corner separately.
The reversal in $R$ deletes products of opposite parities, counting $u$
as odd for this purpose.

In `orbits.py` a linear form can have Fourier coefficient
$c\prod_i d_{i,\mathbf 1_{i\in A}}$ at $A$. Evaluation has $c=1$ and
pairs $(1,x_i)$ for input signs $x_i$. A coefficient $m_H$ uses $c=32$,
pairs $(0,1)$ on $H$ and $(1,0)$ elsewhere. For another form $(c',e)$
the ordered outer product has class sums generated by

$$
 cc'\prod_i\left(d_{i0}e_{i0}+d_{i1}e_{i0}X
           +d_{i0}e_{i1}Y+d_{i1}e_{i1}XYZ\right).
$$

This lists membership in neither set, the first only, the second only,
or both. For each product in (2) add the weighted outer product and its
transpose. Class sums are unchanged by permutation averaging.
The checker expands $P,J$ as explicit sums over masks. It counts a
product with $u$ once in the $u$-row and a square of $u$ twice at the
corner.

To reconstruct a sum of squares define the paired differences

$$
 p_{r,k}(x)=\prod_{i=1}^r(x_{2i-1}-x_{2i})\,
               e_{k-r}(x_{2r+1},\ldots,x_{18}),
$$

where $e_j$ sums all square-free monomials of degree $j$. At each
$r=0,\ldots,d$ take the vector $W_r$ of inner products of the Fourier
coefficients of $f$ with those of $p_{r,k}$ for the allowed levels
$k\ge r$. Prepend $u$ at $r=0$. Write $R_0$ for permutation averaging
alone. Seek symmetric $G_r$ satisfying

$$
 2Q=\sum_{r=0}^d R_0(W_r^{\mathsf T}G_r W_r).
 \tag{3}
$$

For the ordered product at levels $k,l$ on the right, the class sums are
the bidegree $(k,l)$ part of

$$
 (2XY(Z-1))^r(1+X+Y+XYZ)^{18-2r}.
$$

In a distinguished pair the two equal choices have positive sign and
contribute one to the intersection. The two unequal choices have negative
sign and contribute zero. Expanding the last factor using
$1+X+Y+XYZ=(1+X)(1+Y)+XY(Z-1)$, the contribution multiplying
$G_r[k,l]$ at order $i$ in $Z-1$ is zero for $i<r$, and otherwise is

$$
 2^r\binom{18-2r}{i-r}\binom{18-r-i}{k-i}\binom{18-r-i}{l-i}.
$$

For each $k,l$, solve in increasing order $i=0,\ldots,\min(k,l)$.
The diagonal factor $r=i$ is positive since $2d\le18$. The $u$-row
sum at level $k$ is divided by $\binom{18}k$ since $p_{0,k}=e_k$.
The checker re-expands (3) in ordinary powers of $Z$, matches every
class sum, and checks symmetry and positive pivots for each $G_r$ by
rational Schur complements. This proves positivity of (2) and suffices
for the theorem.

## 5. Second calculation

`paired.py` instead evaluates (2) directly on the coefficient vectors
of $p_{r,k}$, keeping $u$ only at rank zero. It verifies the matrix
$A_r$ of $2(18)_{2r}Q$ there by fraction-free elimination. Here $(a)_b$
is a falling factorial, with value zero for $b>a\ge0$.

For a support $H$ of size $h$ remove the common factor

$$
 \prod_{i=1}^{r}
  (\mathbf 1_{2i-1\in H}-\mathbf 1_{2i\in H}).
$$

The remaining values at $p_{r,k}$ are as follows. A mask with size $h$
cannot separate the pairs if $h<r$ or $18-h<r$, in which case the
common factor vanishes.

| Linear form | Remaining value |
| --- | --- |
| $v_H$ | $(-2)^r[z^{k-r}](1-z)^{h-r}(1+z)^{18-h-r}$ |
| $m_H$ | $32\mathbf 1_{k=h}$ |
| $P$ at $h=2$ | $32(16-r)\mathbf 1_{k=3}$ |
| $J$ at $h=4$ | $32((4-r)\mathbf 1_{k=3}+(14-r)\mathbf 1_{k=5})$ |

Indeed a support contributing to the paired difference contains exactly
one member of every pair. Adding or deleting one coordinate of a
separating support leaves $18-h-r$ or $h-r$ choices off the pairs.
For a support failing to separate a pair the two possible repairs,
when available, occur with opposite signs.

For two supports write $a,b,c,e$ for the sizes of the intersection, the
two differences and the outside. The product of the two common factors
averaged over permutations and multiplied by $(18)_{2r}$ is

$$
 2^r\sum_{j=0}^r(-1)^{r-j}\binom rj
   (a)_j(e)_j(b)_{r-j}(c)_{r-j}.
$$

Each pair either crosses from the intersection to the outside or runs
between the two differences. Each has two orders. This computes $A_r$
without building the class sums in Section 4.

As a consistency check, with $D_{r,k}=2^r\binom{18-2r}{k-r}$ and
$D_{0,u}=1$, the code compares every entry using

$$
 A_r[k,l]\left(\binom{18}r-\binom{18}{r-1}\right)
 = (18)_{2r}D_{r,k}D_{r,l}G_r[k,l].
$$

To see the normalization, let $p$ be the coefficient vector of
$p_{r,r}$ on $r$-sets. The coefficient of $p_{r,k}$ on a $k$-set is the
sum of $p$ over its $r$-subsets. Different ranks are orthogonal even
after permuting the pairs. Indeed a smaller subset misses some pair of
the larger rank, so the sum over supersets cancels by that swap.
At equal rank the inner product with a permuted vector on $k$-sets is
$\binom{18-2r}{k-r}\langle p,\pi p\rangle$, by summing over supersets
of each $r$-set. For $r$-sets at distance $j$ (intersection $r-j$),
the average product of their two entries of $\pi p$ is
$(-1)^j2^r/(\binom{18}r\binom{18-r}j)$, by counting the
$2^r\binom rj$ ordered pairs in the support. Thus the expected squared
inner product on $r$-sets is

$$
 \frac{4^r}{\binom{18}r}\sum_{j=0}^r\frac{\binom rj}{\binom{18-r}j}
 =\frac{4^r}{\binom{18}r-\binom{18}{r-1}}.
$$

The sum follows by writing its summand as
$\binom{18-r-j}{r-j}/\binom{18-r}r$ and using the hockey-stick
identity. This gives the claimed comparison, taking $\binom{18}{-1}=0$.
Both calculations use integers and exact fractions throughout.
