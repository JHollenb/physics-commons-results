# The parabolic proof used for the registered Lean targets

The Lean construction reduces the binary shift of $\mathbb Z$ to diffeomorphism equivalence in the vacuum class. A second proof in this package uses the free group and obtains the stronger universal countable Borel lower bound. Both constructions use flat metrics with a common exactly Minkowski Cauchy slice. The theorem names required by PC-42 concern richness of the two registered classes.

## The metric family

In null coordinates $(u,v,y,z)=(t-x_1,t+x_1,x_2,x_3)$, set $Q=uv-y^2-z^2$. The null rotation with integer parameter $k$ acts by

$$N_k(u,v,y,z)=(u,v+2ky+k^2u,y+ku,z).$$

It preserves $Q$ and sends $s=y/u$ to $s+k$ when $u>0$. For a configuration $a\in\{0,1\}^{\mathbb Z}$, place five disjoint smooth bumps per unit cell in $(u,s,z)$. Their centres in cell $n$ have $s=n+i/12$ for $i=0,\ldots,4$. They have $u=1$ except for $i=3$, which has $u=9/8$, and $z=0$ except for $i=2$, which has $z=1/8$. Each bump is supported on a Euclidean ball of radius $1/100$, equals one at its centre before rescaling, and decreases strictly along rays away from its centre inside the ball. Their heights are $3,4,5,6$ on the first four types and $1+a(n)$ on the last. Write $b_a(u,s,z)$ for their sum. Near each point only one integer cell is active, and the bumps vanish in an open band around every cell boundary.

Take $\epsilon=2^{-20}$. Remove

$$C_a=\{u>0:\ Q\ge 1+\epsilon b_a(u,y/u,z)\}.$$

For fixed $u,y,z$ with $u>0$, the remaining $v$ values have the upper bound $c/u$, where $c=1+y^2+z^2+\epsilon b_a(u,y/u,z)$. The smooth function $c$ extends by $1+y^2+z^2$ near $u=0$, where all bumps vanish. Write $h(u)=e^{-1/u}$ when $u>0$ and $h(u)=0$ otherwise. For $u>0$, use

$$d=\frac{c-u w+\sqrt{(c-u w)^2+4u h(u)}}2,\qquad v=w-h(u)/d,$$

to map the full fibre $w\in\mathbb R$ onto $v<c/u$. Its inverse is $w=v+h(u)/(c-uv)$. The identity $d^2-(c-u w)d=u h(u)$ verifies both formulas. For $u\le0$ the chart is the identity in the fibre. Near a finite point with $u=0$, both denominators are positive and the flat cutoff $h$ gives smoothness across the junction. The resulting global chart to $\mathbb R^4\setminus C_a$ pulls back Minkowski space. It is Ricci-flat, agrees with Minkowski space in the registered spatial wedge, and depends continuously on $a$ in the compact-open $C^\infty$ topology since each local chart formula reads at most one label.

## Why this gives the exact registered relation

An arbitrary diffeomorphism isometry between two pulled-back metrics conjugates to an ambient Minkowski isometry between their open chart domains. Preservation of the flat connection makes that map affine. Its linear part preserves the future cone because every removed set lies in the strict future cone and contains full future hyperboloids sufficiently far from the vertex. More precisely, each future null linear functional $t-\omega\cdot x$ has infimum zero on these removed sets. A Lorentz linear part preserving the future cone permutes these functionals up to positive scale, so an affine map carrying one removed set onto another has zero translation vector.

On the cut boundary, the positive local maxima of $Q-1$ are exactly the marked centres. The first four heights are fixed and distinct, and the fifth is the data bit. An isometry carrying the cut onto another cut sends anchor type zero in cell zero to the same type in some cell $k$. For each other anchor type, the unique closest centre to type zero in the Lorentz-pairing ordering is in the same cell. The difference in the pairing for a centre shifted by an integer $n$ relative to the one in cell zero is proportional to $n^2+2n(i/12)$, which is positive for $n\ne0$ and $i\le3$. The four anchor vectors in cell zero are a basis, so the isometry is $N_k$. Comparing data heights then gives precisely $a(n)\mapsto a(n-k)$. Conversely $N_k$ implements that shift. The shift has a dense orbit and every orbit is meagre, which gives the required richness of both classes.

## The common Cauchy data

The parabolic construction also has a spacelike cut and a Cauchy surface at $t=-1$. Here is an analytic bound for this extra assertion. Along the cut write $H=Q-1-\epsilon b_a$. At a point in bump support, $0.99<u<1.135$, $|z|<0.135$, and $1\le Q<2$. Apply the real null rotation of parameter $-s$ at this point, so that $y'=0$ and $v'=(Q+z^2)/u$. Thus $t'=(u+v')/2<2$. For a nonzero future causal tangent $w$ the ambient inequality gives $dQ(w)\ge2(t'-|x'|)w^{t'}>w^{t'}/2$. Also $|du(w)|\le2w^{t'}$, $|ds(w)|=|dy'(w)|/u<2w^{t'}$, and $|dz(w)|\le w^{t'}$. The radial derivative of a unit normalized bump is bounded by $8/(e\rho)<300$ for $\rho=1/100$. The height is at most six, so $|db_a(w)|<9000w^{t'}$ and $dH(w)>0$. At points where the bump profile vanishes the cut is locally governed, to first order, by the future unit hyperboloid. Thus the cut is spacelike and future causal curves cannot cross from $C_a$ into its complement.

The complement is consequently a past set containing the whole region $t\le0$. An inextendible causal curve cannot have a finite past endpoint in ambient space, since that endpoint would belong to the past set. A future inextendible causal curve with $t$ bounded above by $-1$ would also have an endpoint in the domain by the spatial speed bound. Every inextendible causal curve crosses $t=-1$ exactly once. The induced metric and second fundamental form on that entire slice are $(\delta,0)$.
