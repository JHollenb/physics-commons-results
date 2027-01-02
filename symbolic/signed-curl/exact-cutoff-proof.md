# The exact cutoff for signed Maxwell curl on round spherical three-manifolds

Jacob Hollenbeck | Independent researcher | JHollenb

Let $K(m)$ have the definition in [Physics Commons issue #704 and its follow-up](https://github.com/OpenRSI-Foundation/physics-commons/issues/704#issuecomment-7749274158). The family consists of all oriented round quotients $S^3_R/\Gamma$ with $|\Gamma|\le m$, and degree $k$ denotes the lines $R\lambda=\pm(k+2)$ on coexact one-forms. Then

$$K(1)=0,\qquad K(m)=\max\{1,m-3\}\quad(m\ge2).$$

The proof uses the signed generating functions, oriented rigidity, equal-order bound and lower bounds in the [December 2026 note, pinned at `9671adf7be10`](https://github.com/JHollenb/physics-commons-results/blob/9671adf7be101acdfc0c86e2ffa2619f481ce36e/symbolic/signed-curl/README.md). The new step is to separate groups of different orders at the same sharp cutoff. Rescale to $R=1$ for the proof.

## Reduction

Write $F_\pm(z)=\sum_{k\ge0} a_{\pm,k}z^k$. For an element with oriented plane angles $\alpha,\beta$, put $u=\cos\alpha$, $v=\cos\beta$ and $x=(z+z^{-1})/2$. The two rational functions in the pinned note are

$$W(x)=\left\langle\frac{uv}{(x-u)(x-v)}\right\rangle,
\qquad V(x)=\left\langle\frac{\sin\alpha\sin\beta}{(x-u)(x-v)}\right\rangle,$$

where brackets are the normalized group average. In the convention of that note, $F_++F_-=2/(1+z^2)+(1-z^2)W/[z^2(1+z^2)]$ and $F_+-F_-=-V/z^2$. Agreement through degree $n-3$ implies $\Delta W,\Delta V=O(x^{-n})$ at infinity. A rational function with that decay and denominator of degree at most $n-1$ vanishes. For equal group orders $n\ge3$, the identity and, for even $n$, the unique involution cancel. The remaining reduced denominator degrees are at most $n-1$ for odd $n$ and $n-2$ for even $n$, as in the pinned note. Full signed-curl rigidity finishes that case.

The degree-zero multiplicities are the dimensions fixed by the two projections of $\Gamma$ to $SO(3)\times SO(3)$. The classification of free actions gives at least one cyclic projection. If both projections are cyclic, the group lies in a maximal torus. Freeness makes projection to either rotation plane injective, so the group is cyclic. A noncyclic projection fixes no nonzero vector in $\mathbb R^3$. A nontrivial cyclic projection fixes one dimension, and a trivial projection fixes three. Thus degree zero separates cyclic from noncyclic actions and separates one-sided noncyclic actions from noncyclic actions with two nontrivial projections. It also identifies which side is noncyclic. For cyclic actions of order greater than two, degree zero distinguishes the homogeneous lens actions $q\equiv\pm1$ from the other lens actions and distinguishes the two homogeneous orientations. The sphere and $\mathbb{RP}^3$ both give $(3,3)$ at degree zero and differ at degree one. [Bär, Corollary 5.7](https://arxiv.org/pdf/1702.02044#page=15) · [Scott, classification of spherical space forms](https://bpb-us-w2.wpmucdn.com/sites.uwm.edu/dist/0/158/files/2017/04/Scott.The-Geometries-of-3-Manifolds.1983-1jyfss5.pdf#page=55)

## Lens actions of different orders

For homogeneous lens spaces of orders $r<s$ in the same orientation, the degree $r-2$ multiplicities separate them. This is the first degree at which the weights $\pm r$ occur for the order-$r$ action, as computed in the pinned note. It lies within $s-3$. Consider the remaining lens spaces $L(p,q)$, with $q\not\equiv\pm1\pmod p$.

For $\epsilon\in\{+,-\}$ and $j\ge1$, let $N^p_\epsilon(j)$ count positive integers $a,b$ with $a+b=j$ and $a+\epsilon qb\equiv0\pmod p$. Set $N^p_\epsilon(j)=0$ for $j\le0$. The lens torus lattice consists of all integer pairs obeying $a+qb\equiv0$. The two curl weight rectangles, in plane coordinates, are

$$|a+b|\le k+2,\quad |a-b|\le k,\quad a+b\equiv k\pmod2,$$

and the rectangle with the two bounds interchanged. They follow from the weight sets of $\operatorname{Sym}^{k+2}\mathbb C^2\otimes\operatorname{Sym}^{k}\mathbb C^2$ and its factor swap, using $(a+b,a-b)$ as the two spin weights. Use the same sign convention for every lens action. Both rectangles contain all lattice vectors of $\ell_1$-norm at most $k$ and parity $k$. At norm $k+2$ the first also contains the two quadrants with $ab>0$, and the second the two with $ab<0$. The axis contributes four vectors at every positive multiple of $p$, and the origin contributes one. Extending $a_{\pm,k}=0$ to negative $k$, we get

$$
\frac{a_{\epsilon,k}-a_{\epsilon,k-2}-\mathbf1_{k=0}}{2}
=N^p_{-\epsilon}(k)+N^p_\epsilon(k+2)+2\mathbf1_{k>0,\ p\mid k}.
\tag{1}
$$

Suppose two orders $r<s$ have the same signed prefixes through $s-3$. They must have the same parity. Indeed, in the even quotient the antipodal map kills every odd degree. For an odd order $p$ with $q\not\equiv\pm1$, one of the residues $q,p-q$ in $[1,p-1]$ is even and lies in $[2,p-2]$. With $b=1$ it gives an off-axis weight of odd norm $j\le p-1$ in one quadrant, hence a nonzero odd line at degree $j-2\le p-3$.

Fix a sign and set $d_p=\gcd(p,\epsilon q-1)$ with the twist of the order-$p$ specimen. Solving $j+(\epsilon q-1)b\equiv0\pmod p$ gives

$$
\begin{aligned}
N^p(j)+N^p(p-j)&=d_p\mathbf1_{d_p\mid j} &&(0<j<p),\\
N^p(p)&=d_p-1,\\
N^p(p+j)&=N^p(j)+d_p\mathbf1_{d_p\mid j} &&(0<j<p).
\end{aligned}
\tag{2}
$$

For the first identity, reflect residues $b\mapsto p-b$. For $0<j<p$ neither boundary $b=0$ nor $b=j$ solves the congruence, since $q$ is a unit. The last two identities follow by counting solutions in an additional period. By (1), the prefixes determine identical $N$ values through $j=r$ for both signs, since the first axis term from order $r$ would enter at $j=r+2$.

These common values force $d_r=d_s$ separately for each sign. If $d_r=1$, the values at $r-1$ and $r-2$ are both one by (2), since $N^r(1)=N^r(2)=0$ for a nonhomogeneous lens space. Hence $d_s$ divides two consecutive integers and is one. If $d_r>1$, the values at $r$ and $r-d_r$ are positive, because $N^r(r-d_r)=d_r-N^r(d_r)$ and $N^r(d_r)\le d_r-1$. It follows that $d_s\mid d_r$. The value $N^s(r)=d_r-1$ also implies $d_s\ge d_r-1$. A proper divisor could satisfy both inequalities only for $d_r=2,d_s=1$, which is impossible since the two orders have the same parity.

Write $d=d_r=d_s$ and $\delta=s-r$. If $d>1$, the positive value at $r$ implies $d\mid\delta$; for $d=1$ this also holds. Equation (2) gives $N^s(\delta)=1$ from $N^s(r)=d-1$. If $\delta=2$, both signs have $d\mid2$. For odd orders the count $N^s(2)$ is zero. For even orders both signs would have $d=2$, so neither order is divisible by four: one of $q-1,q+1$ is always divisible by four. Two integers congruent to two modulo four cannot differ by two.

Otherwise $\delta\ge4$. At $j=r+2$, equation (1) requires $N^s(j)-N^r(j)=2$ for each sign. Equation (2) gives a nonpositive difference. When $d\nmid2$ both counts vanish. When $d\mid2$, the smaller-order count is $d+N^r(2)$ and the larger-order count is $d-N^s(\delta-2)$. This contradiction separates the two orders through degree $s-3$.

## One-sided noncyclic actions

Let the two different deck-group orders be $n'<n$. Both are divisible by four. In a one-sided action the deck group is binary dihedral, tetrahedral, octahedral or icosahedral. Its image in $SO(3)$ has even order $h=n/2$. In the orientation fixed by degree zero, one signed spectrum is $(k+1)i_{k+2}$, where $i_j$ is the dimension fixed in $\operatorname{Sym}^j\mathbb C^2$. With $y=\cos(2\theta)$ for spin angle $\theta$, the even character is $1+2\sum_{t=1}^{l}T_t(y)$ at $j=2l$. These characters form a polynomial basis ordered by degree $l$. The prefix through $n-3$ supplies moments through $h-1$, using the last even $k=n-4$ and the known $i_0=1$.

The two normalized cosine measures are supported on the union of the cosines for cyclic groups of orders $h,h'=n'/2$. These lists have at most $h/2+1$ and $h'/2+1$ entries and share $1,-1$. The union has size at most $(h+h')/2\le h-1$. Polynomial interpolation on this union recovers the mass at $y=1$, which is $1/h$ or $1/h'$. Therefore the moments separate the two orders.

## Noncyclic actions with two nontrivial projections

Lift $\Gamma$ to $H\subset SU(2)\times SU(2)$ acting by $(a,b):x\mapsto axb^{-1}$. By the classification and degree-zero distinction, take its projections to be noncyclic binary polyhedral $L$ and a cyclic group $C_B$. Goursat's description gives $H$ as pairs with the same image in a cyclic quotient $C_d$. Write $f:L\to C_d$ for the left homomorphism and label a generator of $C_B$ so the right homomorphism takes it to $1$. The left projection to $SO(3)$ has even order, so $|\Gamma|$ is even. Every free involution in $SO(4)$ equals $-I$, which supplies both $(-1,1)$ and $(1,-1)$ in $H$. Therefore $f(-1)=0$ and $2d\mid B$. Put $\ell=B/(2d)$. Then $n=|L|\ell$ is divisible by four. The right projection to $SO(3)$ is nontrivial, so $B>2$. [Mecchia and Seppi, §2.2](https://arxiv.org/pdf/1307.0641#page=4)

For even $a$, denote by $P(a)$ the set of real cosines of the $a$th roots of unity. It has size $a/2+1$, and $P(a)\cap P(b)=P(\gcd(a,b))$. If $C\le L$ is cyclic of order $a$, the image of $H\cap(C\times C_B)$ is a cyclic group of order $a\ell$. Indeed it lies in a rotation torus, and freeness makes the projection to either rotation plane injective. Consequently its possible poles occur only at $P(a\ell)$. It suffices to take one set for each order of a maximal cyclic subgroup of $L$. These orders are

| $L$ | $|L|$ | Orders of maximal cyclic subgroups |
| --- | ---: | --- |
| Binary dihedral $\mathrm{Dic}_r$ | $4r$ | $2r,4$ |
| Binary tetrahedral | 24 | $4,6$ |
| Binary octahedral | 48 | $4,6,8$ |
| Binary icosahedral | 120 | $4,6,10$ |

A double pole requires equal plane cosines, so one spin coordinate must be central. The elements with left coordinate central contribute only $P(2\ell)$. In a subgroup associated with $C\le L$, those with right coordinate central can be represented with right coordinate $1$. They form $C\cap\ker f$ and contribute $P(|C\cap\ker f|)\subseteq P(a)$. All these sets contain $1,-1$ when $C$ is maximal, since $-1\in\ker f$. Let $D$ bound the number of possible pole positions and $E$ bound the number marked for a possible second order. The reduced denominator has degree at most $D+E$. Remove both contributions at a position belonging to both lists if that position is absent in the relevant function. In particular $W$ has no pole at $0$, and $V$ has none at $1,-1$.

For the tetrahedral, octahedral and icosahedral cases the bounds $(D,E)$ are respectively

$$ (4\ell+1,\ell+4),\qquad(9\ell+1,\ell+7),\qquad(10\ell+1,\ell+8). $$

For example the tetrahedral position union is $P(4\ell)\cup P(6\ell)$ with overlap $P(2\ell)$, while the second-order union is contained in $P(2\ell)\cup P(4)\cup P(6)$. For the other two position unions add the sizes outside their common endpoints. The second-order unions are bounded by adding to $P(2\ell)$ the sizes of the $P(a)$ outside their common endpoints. In every case $D+E\le n/2$.

For $L=\mathrm{Dic}_r$, take generators $A,X$ with $A^{2r}=1$, $X^2=A^r=-1$ and $XAX^{-1}=A^{-1}$. The positions lie in $P(2r\ell)\cup P(4\ell)$, so $D=(r+2-g)\ell+1$ works, where $g=\gcd(r,2)$.

* If $d=1$, then $B=2\ell>2$, and $\ell$ is odd. Otherwise both factors contain a quaternion of angle $\pi/2$ and their pair fixes a point. In particular $\ell\ge3$. The second-order union lies in $P(2\ell)\cup P(2r)\cup P(4)$, so take $E=\ell+r+2-g$. Both lists include $0$ and $1,-1$. The larger estimate after removing the absent positions for each function is $D+E-2$. For odd $r\ge3$ this equals $(r+2)\ell+r\le2r\ell$. For even $r\ge2$ it equals $(r+1)\ell+r-1\le2r\ell$.
* If $d>1$, the relations and $f(-1)=0$ imply $d=2$: the two images have order at most two. If $f(A)\ne0$, the elements $X$ and $AX$ (both of angle $\pi/2$) cover both quotient classes, so one pairs with a right quaternion of that angle, violating freeness. Thus $f(A)=0$ and $f(X)=1$. The right quaternion of angle $\pi/2$ has exponent $B/4=\ell$ in $C_B$ and must map to zero. Hence $\ell$ is even and $\ell\ge2$. The second-order union is contained in $P(2\ell)\cup P(2r)$, of size $E=\ell+r+1-\gcd(\ell,r)$, since an outside cyclic subgroup has right-central intersection of order two. Again both lists include $0$ and $1,-1$. The estimate $D+E-2=(r+3-g)\ell+r-\gcd(\ell,r)$ is at most $2r\ell$. For odd $r\ge3$ use $(r-2)\ell\ge r-1$, and for even $r\ge2$ use $(r-1)\ell\ge r-1$.

Thus each of $W,V$ for a noncyclic action with two nontrivial projections has reduced denominator degree at most $n/2$. If two such actions have distinct orders $n'<n$, the denominators of their differences have degrees at most $(n+n')/2\le n-2$. Agreement through $n-3$ forces both differences to vanish. Full signed-curl rigidity would then give equal orders, a contradiction.

## Sharpness and exact replay

The sphere and $\mathbb{RP}^3$ require degree one as soon as $m\ge2$. Consecutive homogeneous lens spaces $L(m-1,1)$ and $L(m,1)$ first differ at degree $m-3$ for $m\ge3$. The separation results above attain both lower bounds, and $\mathcal F_1$ has just one class.

[Exact full-family enumeration](check_full_cutoffs.py) · [Outputs through order cap 128](full-cutoff-output-128.json) · [Independent arithmetic and pole-support checks](check_sharp_cutoff.py) · [Check output](sharp-cutoff-check-output.json)

The enumeration uses Goursat fiber products and exact rational traces of roots-of-unity characters. It includes orientation reversals and uses the pinned $2m-3$ certificate to identify duplicate representatives. The run through order cap 128 contains 2,869 oriented classes and matches the sharp formula at each cap. The all-orders argument above is independent of the enumeration. The supplemental checks verify the four dihedral slack inequalities algebraically, check the lens recurrence against an independent integer-weight implementation, check pole-support bounds for the mixed actions through order 512, and verify the extremal homogeneous-lens witness at cap 128. These finite tests are cross-checks; the all-orders argument is the proof. The geometric and representation-theoretic arguments remain available for specialist review.

Run the following from this directory using Python 3.10 or later. Both commands use only the Python standard library and the local replay scripts.

```sh
python3 -B check_full_cutoffs.py 128 | cmp - full-cutoff-output-128.json
python3 -B check_sharp_cutoff.py | cmp - sharp-cutoff-check-output.json
```

OpenAI Codex assisted with the proof and exact replay. Neither the enumeration nor the AI-assisted review substitutes for independent specialist review.
