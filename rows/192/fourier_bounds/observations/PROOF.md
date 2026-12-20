# The first cube with a gain in retained variance

Let $S=X_1+\cdots+X_n$ on the uniform sign cube. For a partition $F$ let
$T=\mathbb E[S\mid F]$ and $V=\mathbb E[T^2]$. A degree cap $d$ requires
that **every cell indicator** have real multilinear degree at most $d$.
Write $V(n,d,r)$ for the largest $V$ with at most $r$ nonempty cells.
Omit $r$ when it is unrestricted. It suffices to consider integer
$0\le d\le n$ by taking the floor and capping at $n$.

**Theorem.** For $n\le9$, $V(n,d)=d$ except at $(9,5)$, where
$V(9,5)=36/7$. The identity $V(10,d)=d$ holds for $0\le d\le4$ and
$7\le d\le10$. At degree five the exact table is

| $n$ | $r=1$ | $r=2$ | $r=3$ | $r\ge4$ |
| ---: | ---: | ---: | ---: | ---: |
| 9 | 0 | $4$ | $81/16$ | $36/7$ |
| 10 | 0 | $289/64$ | $81/16$ | $11/2$ |

In the last column, at nine signs there are exactly three possible score
laws up to negation. They have four, six and eight atoms. At ten signs the
law is unique. These are claims about distributions, leaving room for
different partitions. The proof combines analytic arguments with a small
exhaustive computation detailed below. We make no assertion here about the
optimum for $(10,6)$.

## A three-label example by hand

Split nine signs into three triples in cyclic order. Write $E_i$ for the
flag that triple $i$ is unanimous. On $(x,y,z)$ this indicator equals
$(1+xy+yz+zx)/4$, so its degree is two.

* If the three flags differ somewhere, find the unique cyclic transition
  from 1 to 0. Report three times the common sign of the unanimous triple
  at that transition.
* Otherwise report zero.

The two nonzero cells each sum three disjoint events, each fixing one
triple and requiring the next to be mixed. Their degrees are at most
$3+2=5$. The zero cell has indicator

$$
 A=1-E_1-E_2-E_3+E_1E_2+E_2E_3+E_3E_1
$$

of degree at most four. Each flag is one with probability $1/4$, so
$\Pr(A)=1/64+27/64=7/16$. The unreported signs have conditional sum
of mean zero on each nonzero event. Global negation gives mean zero on
$A$. Thus the labels are the scores, and

$$V=\tfrac9{16}\,3^2=\tfrac{81}{16}>5.$$

This already gives a finite example of the variance gain in the source.
No coefficient table or search is needed to verify this lower bound.

### Four labels

On $A$, split the zero cell by reporting a designated sign $b$ in the
third triple. The split costs one more degree. Conditional on $A$ and
$b$, the probability that all triples are unanimous is $1/28$.
The third triple then has sum $3b$. If all are mixed, its expected sum
is $b/3$ by enumerating the other two signs. The other triples still
contribute zero in expectation. The score is therefore $3b/7$, giving

$$V=\frac{81}{16}+\frac7{16}\left(\frac37\right)^2=\frac{36}7.$$

On ten signs use the unused tenth sign instead. Its conditional mean is
itself, so $V=81/16+7/16=11/2$. The sign of this score is a balanced
two-label report with conditional means
$\pm(3\cdot9/16+7/16)=\pm17/8$. Its variance is $289/64$.

### Two more laws on nine signs

Write the third triple as $(a,b,c)$. Test unanimity of $(a,u,c)$ with
$u=b,-1,-b$ for the three versions, respectively. All three tests still
have degree at most two. Keep the same transition rule, with the
following refinements. The two first triples are called $X,Y$.

* For $X$ unanimous and $Y$ mixed, use the original report.
* For $Y$ unanimous and the third test false, reveal $Y$ and two signs
  of the last triple. If $u=-1$ is the constant choice, use $a,c$.
  In either signed choice, find the unique cyclic $+1$ to $-1$
  transition of $(a,u,c)$ and reveal the two original signs at those
  positions, together with the position of the transition.
* For the third test true and $X$ mixed, reveal the original third
  triple.
* On $A$ for these tests, reveal $b$.

Each of the first three reports has cost at most five. In the second
case, fixing the indicated pair already certifies the transition, so
the untouched signs remain free. The scores in these three cases are
the sums of the revealed signs, since a mixed triple contributes zero
in expectation. On $A$ given $b$, the test requires $a=c=u$ if all
flags are true. Otherwise the three pairs other than $(u,u)$ are
equiprobable. These alternatives occur in proportion $1:27$, so the
score is $b-4u/7$.

Merging cells with equal score preserves the degree cap. Here are all
three laws. An entry $s(m)$ denotes mass $m/32$ at score $s$.

| Choice of $u$ | Score law |
| --- | --- |
| $b$ | $\pm3(9),\ \pm(3/7)(7)$ |
| constant $-1$ | $-3(8),\ -1(4),\ (-3/7)(7),\ (11/7)(7),\ 3(5),\ 5(1)$ |
| $-b$ | $\pm5(1),\ \pm3(4),\ \pm(11/7)(7),\ \pm1(4)$ |

Both signs in a $\pm$ entry carry the stated mass separately. Every row
has second moment $36/7$. For the last row the sign of the score is
balanced and $\mathbb E|T|=2$, giving the missing binary lower bound
$V(9,5,2)\ge4$. The checker computes the means and degrees directly
from the observations on all vertices.

## From a degree bound to integer layer data

For one nonempty cell, let $b_w$ count its points with exactly $w$ minus
signs. Write $k=n-d$. Summing a Fourier character of order $j$ against
$t^w$ gives $(1-t)^j(1+t)^{n-j}$. By the degree condition,

$$
 B(t)=\sum_{w=0}^n b_wt^w=(1+t)^k Q(t),\qquad
 Q(t)=\sum_{i=0}^d q_i t^i,\qquad q_i\in\mathbb Z.
$$

Integrality follows by division by a monic integer polynomial. Entries
of $q$ may be negative. The necessary constraints used in the finite
calculation are

$$
 0\le b_w\le\binom nw,\qquad
 \sum_{\text{cells}}q_i=\binom di .
$$

The second identity follows by adding the cell enumerators to obtain
$(1+t)^n$. For each profile define

$$
 M=\sum_i q_i,\quad U=\sum_i(d-2i)q_i,\quad
 Z=\sum_i(d-2i)^2q_i,\quad G=\frac{U^2}{M}-Z .
$$

The cell probability is $M/2^d$, with $M>0$. Expanding the convolution
with the binomial coefficients of order $k$ yields conditional first
and second moments of $S$ equal to $U/M$ and $k+Z/M$. Indeed each
term $q_i$ contributes the moments of $d-2i$ plus a sum of $k$
independent signs, with weight $q_i/M$. This is a linear identity even
when some weights are negative. Therefore the conditional variance is
$k-G/M$, and total variance gives

$$
 \boxed{V=d+2^{-d}\sum_{\text{cells}} G.} \tag{1}
$$

This reduces upper bounds to a packing problem. Every genuine cell has
an admissible profile. We never assume that every admissible profile is
realizable.

## When at most three degrees are saved

For $0\le k\le3$ the conditional variance of $S$ on each cell is at
least $k$. Here is an argument valid in any dimension. The case $k=0$
is immediate. For $k>0$ the zero of $B$ at $-1$ shows that the even
and odd weights in the cell each carry half of its mass. The derivatives
through order $k-1$ also vanish, so their conditional moments through
that order agree.

Let $W$ be the weight in the cell. For $k=1$, take independent draws
$L,R$ from the even and odd parts. Then
$4\operatorname{Var}(W)\ge\mathbb E[(L-R)^2]\ge1$.
For $k=2,3$, shift by an even integer and reflect if needed to put
the common mean $m$ in $[0,1]$. The even part has second moment at
least $2m$ since $w(w-2)\ge0$ on even integers. The odd part has
second moment at least one. At $k=2$ this gives
$\operatorname{Var}(W)\ge1/2+m-m^2\ge1/2$. At $k=3$ the two second
moments agree, giving $\operatorname{Var}(W)\ge\max(1,2m)-m^2\ge3/4$.
Finally $\operatorname{Var}(S\mid\text{cell})=4\operatorname{Var}(W)$.

Thus $V\le d$ in these cases. Revealing $d$ fixed coordinates always
attains $d$. At $d=0$ the observation is constant.

## Exhaustive inequalities

The rest uses only small integer enumerations. Here is the full
procedure to reproduce the profile lists without trusting any stored
profiles. Set $l=\lfloor(d+1)/2\rfloor$ and $r=d+1-l$. Choose the
first $l$ and last $r$ layer counts independently between zero and
their binomial limits. Recover the left end of $q$ successively by

$$
 q_j=b_j-\sum_{i<j}q_i\binom{k}{j-i}\qquad(0\le j<l)
$$

and recover the right end by the same formula with both sequences
reversed. This determines every coefficient once. Convolve and check
the remaining $k$ layer bounds, then discard the empty profile. The
two triangular calculations are inverse to reading the outer counts,
so this visits each admissible profile exactly once.

The function `profiles` in [profiles.py](profiles.py) implements this
procedure. Its two ends store their separate contributions to the
middle layers. In all the tests of an inequality below, multiply by
$M$ to use integers. The triple check uses rational arithmetic.

| $n$ | $d$ | Profiles | $G>0$ |
| ---: | ---: | ---: | ---: |
| 10 | 1 | 3 | 0 |
| 10 | 2 | 13 | 0 |
| 10 | 3 | 127 | 2 |
| 10 | 4 | 2993 | 42 |
| 9 | 5 | 142213 | 95 |
| 10 | 5 | 179527 | 530 |

### Degree through four

At $d=3$ the two positive rows are $(0,7,-4,1)$ and its reversal.
The first has outer counts $b_0,b_1,b_2,b_3=0,7,45,120$. Choose four
of the seven singleton directions in the cell. The alternating sum
on their four-dimensional face must vanish for a cubic, but equals
$0-4+6-4+f(1111)$ for the restricted indicator $f$. This would require
the value two. Negation excludes the reversal.

At $d=4$ every row has $D=8q_2-9G\ge0$. Among rows with $D<48$,
all have $q_2\ge-M$, and those with $G>0$ have $q_2=21$ and $M=11$.
These checks are in `low_degrees`. If total gain were positive,
$\sum D<8\binom42=48$ so every cell would satisfy these tests.
One positive cell leaves total mass $16-11=5$ for the rest, which
can then contribute no less than $-5$ to $q_2$. This contradicts
$\sum q_2=6$. Hence $V\le d$ through degree four on ten signs.
Padding by independent unused signs preserves both $V$ and the cap,
so this also covers all smaller dimensions. Combining with the
$k\le3$ argument leaves only $(9,5)$ on at most nine signs.

### Degree five on ten signs

Write $c=q_2$ and $h=q_3$. The enumeration checks

$$D=4(c+h)-5G\ge0.$$

Since $\sum(c+h)=20$, this gives $\sum G\le16$ and
$V\le5+16/32=11/2$. Equality requires every $D$ to vanish.
The zero-slack check `_ten` gives either a single nonzero coefficient
with $G=0$, or
$(1,-5,15,-5,1,0)$ or its reversal with $G=8$. The latter two must
both occur, once each, since only one of each endpoint is available.
The remaining aggregate is $(0,9,0,0,9,0)$. A monomial $Mt^i$
has score $5-2i$, so this determines the entire law.

### Degree five on nine signs

Use $D=8(c+h)-21G$ instead. Here are the exact finite inequalities
checked by `degree_five` and `_nine`.

1. Every row has $D\ge0$.
2. Among rows with $D\le64$ and $G\le0$, any with $\min(c,h)<0$
   has $D\ge42$, $\min(c,h)\ge-4$ and $c+h\ge-3$. A row with
   $G=0$ that is not a monomial has $\max(c,h)\ge10$ and
   $\min(c,h)<0$.
3. For $D\le64$ and $G>0$, put $t=\lfloor\max(c,h)/10\rfloor$.
   Then $7G\le16t$ and $\min(c,h)\ge-4t$. If $t=1$ and $7G=16$,
   the only possibilities, up to reversal, are
   $P=(1,-4,10,0,0,0)$ and $R=(0,0,10,-4,1,0)$.

Suppose $\sum G\ge32/7$. Then $\sum D\le160-96=64$. At most
one nonpositive row has a negative middle entry. Over positive rows
let $I$ sum the integers $t$ for $c\ge h$ and $J$ sum them for
$h>c$. The inequalities imply

$$
 6(I+J)\le20+3,\qquad 10I-4J\le10+4,\qquad 10J-4I\le10+4 .
$$

In particular $I+J\le3$. A sum of three would put at least two units on
one side and at most one on the other, giving $20-4>14$. Hence

$$
 \sum G\le \frac{16}7(I+J)\le\frac{32}7,\qquad
 V\le5+\frac{1}{7}=\frac{36}7 .
$$

For equality $I=J=1$ by the same one-sided bounds. There are exactly
two positive rows, each with $G=16/7$, and no negative-gain rows.
They consist of one of $P,R$ and one reversal. After subtracting these,
each middle entry remaining is either zero or four. A nonmonomial
neutral row would require at least ten on one side and have a negative
entry on the other. No second such row can occur by the $42$ bound,
so this is impossible. The residual consists of monomials. Thus the
pairs $P,P^{\rm rev}$, $R,P^{\rm rev}$ and $R,R^{\rm rev}$ give the
three laws displayed above up to negation. `extremal_law` checks this
subtraction against the scores of the explicit constructions.

### How many labels are needed

A binary partition with a nontrivial cell profile $q$ has retained
variance $U^2/[M(32-M)]$, using the opposite cell's mean and mass.
The maximum over the enumerated rows is at most $4$ on nine signs
and $289/64$ on ten. Both are attained as shown above.

In a three-cell partition with $\sum G>0$ some first cell can be
chosen with $G>0$. In the nine-sign case $\sum D<160$, in the
ten-sign case $\sum D<80$. Since $D\ge0$ every cell lies in the
corresponding short list. For each positive first row and each second
row from that list, form the unique residual

$$
 q^{(3)}=(1,5,10,10,5,1)-q^{(1)}-q^{(2)} .
$$

Keep it only if it too belongs to the list. The loop `_triples` checks
that every sum of gains is at most two. It finds two ordered triples
with positive sum on the 415-row list for nine signs and six on the
1931-row list for ten. In either dimension equality at two requires,
up to order, $(0,9,0,0,0,0)$, its reversal and $(1,-4,10,10,-4,1)$.
Equation (1) gives $5+2/32=81/16$. Together with the constructions
and the trivial one-label case this proves the table.

## Scope

The proof concerns one finite observation. It does not show that a
gain persists on arbitrary input distributions or under composition.
For any Boolean readout $g(F)$, conditioning gives
$\mathbb E[g(F)S]\le\mathbb E|T|\le\sqrt V$.
The first inequality is tight for the sign of the score. At ten signs
the four-label optimum gives $\mathbb E|T|=17/8<\sqrt5$.
The binary upper bounds above also control every Boolean readout at
cap five, by taking its own two cells. The unrestricted Family 192
existence theorem and a strict Boolean violation are outside this proof.
