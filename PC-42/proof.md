# A free-group reduction for spatially asymptotically flat vacuum spacetimes

Let $\eta=-dt^2+|dx|^2$ on $\mathbb R^{1,3}$. Write $\Gamma=F_2$ for the free group on two generators, and let $X=\{0,1\}^{\Gamma}$ carry the product topology. Use the left shift $(\gamma\cdot a)(h)=a(\gamma^{-1}h)$. Here $E_\infty$ denotes the orbit equivalence relation of this shift. [Dougherty, Jackson and Kechris, Proposition 1.8](https://authors.library.caltech.edu/records/r3tcq-5nk56)

**Theorem.** There is a continuous map $a\mapsto g_a$ from $X$ to smooth Lorentz metrics on a fixed $\mathbb R^4$, with its compact-open $C^\infty$ topology, such that:

1. Each $g_a$ is flat and satisfies the registered PC-42 spatial-end condition. It is globally hyperbolic and has a Cauchy surface with induced metric and second fundamental form $(\delta,0)$ on $\mathbb R^3$.
2. There is a smooth diffeomorphism $f$ with $f^*g_b=g_a$ exactly when $b=\gamma\cdot a$ for some $\gamma\in\Gamma$.

Consequently both registered classes are rich. The conclusion gives an $E_\infty$ lower bound already on a family with identical, exactly Minkowski Cauchy data. The spatial-end witnesses admit smooth extensions into Minkowski space. The result uses the end condition registered in PC-42, which prescribes a spatial wedge. [PC-42](https://openrsi.foundation/openrsi-physics/#commons/p/PC-42) · [Registered coordinate definitions](https://github.com/youn34756-ship-it/PC-42/blob/7facc36cad10b42a2173d33243d4f1f55fc1d1d7/submission/Solution.lean#L56-L100)

## 1. Discrete Lorentz group and marked centres

Regard the sphere of future null rays as $\mathbb{CP}^1$. The identity component of the Lorentz group acts there by Möbius transformations. In the Hermitian-matrix model of Minkowski space, $q=(t,x)$ corresponds to $tI+x\cdot\sigma$, where $\sigma$ are the Pauli matrices. The map $M\mapsto AMA^*$ for $A\in SL_2(\mathbb C)$ preserves the determinant, which is $t^2-|x|^2$, and the future cone. Future null rays correspond to projective classes of positive rank-one matrices. The kernel on Minkowski space is $\{I,-I\}$, so this realizes $PSL_2(\mathbb C)$ as the proper orthochronous Lorentz group. The same group acts on the unit future hyperboloid $\mathbb H^3$.

Take $r=1/4$, four disjoint closed disks $D_c=\{|z-c|\le r\}$ for $c=-3,-1,1,3$, and the two maps

$$A(z)=-1-\frac{r^2}{z+3},\qquad B(z)=3-\frac{r^2}{z-1}.$$

Each generator sends the exterior of its pole disk into the interior of its target disk. Each inverse switches the two disks and obeys the same rule. For a nonempty reduced word, start at $\infty$ and apply the letters from right to left. The output lies in the first letter's target disk. Indeed, after each letter the next letter is neither the inverse of that letter nor a map with that disk as its pole disk. Thus no nonempty reduced word acts as the identity. Each nonidentity element takes $\infty$ into the fixed compact union of the four disks, which isolates the identity in the group topology. The resulting free group is closed and discrete. To see closedness, any convergent sequence of its elements must eventually be constant, since differences of sufficiently late terms lie in a neighborhood containing the identity alone.

The action of this group on $\mathbb H^3$ is proper. The full hyperbolic isometry group acts properly, as its point stabilizers are compact and the action is transitive, and restriction to a closed subgroup preserves properness. A point stabilizer in $\Gamma$ is therefore finite. Torsion-freeness makes it trivial.

Fix $p_0\in\mathbb H^3$. Properness and trivial stabilizer give

$$\delta_0=\inf_{\gamma\ne 1} d(p_0,\gamma p_0)>0.$$

Choose distinct $p_1,p_2,p_3$ within distance $\delta_0/4$ of $p_0$ so that $p_0,p_1,p_2,p_3$ form a basis of $\mathbb R^{1,3}$. Moving small distances in three independent tangent directions at $p_0$ gives such vectors. If $\gamma\ne\gamma'$, the distance between $\gamma p_i$ and $\gamma' p_j$ is greater than $\delta_0/2$ by the triangle inequality. Within each cluster the positive minimum distance equals the minimum for the original four points. Choose $\rho>0$ less than a quarter of both lower bounds. The closed balls of radius $\rho$ around all marked points are pairwise disjoint and locally finite. For local finiteness, a ball meeting a compact set has its centre in a compact neighborhood of that set, and group properness leaves only finitely many such centres.

## 2. A smooth past domain and its metric

Define $\psi(d)=\exp(1-1/(1-d^2/\rho^2))$ for $0\le d<\rho$ and $\psi(d)=0$ for $d\ge\rho$. The function is smooth as a radial function of the squared distance and strictly decreasing away from the centre on the positive part. For $u=(1-d^2/\rho^2)^{-1}\ge1$, differentiation gives $|\psi'(d)|=(2d/\rho^2)u^2e^{1-u}\le 8/(e\rho)<4/\rho$. Define

$$b_a(\xi)=\sum_{\gamma\in\Gamma}\left((1+a(\gamma))\psi(d(\xi,\gamma p_0))
+3\psi(d(\xi,\gamma p_1))+4\psi(d(\xi,\gamma p_2))+5\psi(d(\xi,\gamma p_3))\right).$$

The sum is locally finite, with at most one positive summand at each point. In particular $0\le b_a\le5$ and $\|db_a\|\le5\sup|\psi'|$. Its positive local maxima are precisely the marked centres. The heights $1,2$ encode the bit, and $3,4,5$ encode the three other types. Covariance under the shift follows by reindexing:

$$b_{\gamma\cdot a}(\gamma\xi)=b_a(\xi).$$

On $I^+(0)$ use $\tau=\sqrt{t^2-|x|^2}$ and $\xi=(t,x)/\tau$. The metric there is $-d\tau^2+\tau^2 h_{\mathbb H^3}$. Set $\epsilon=\rho/40$ and

$$C_a=\{(t,x)\in I^+(0):\ \tau\ge 1+\epsilon b_a(\xi)\},\qquad U_a=\mathbb R^{1,3}\setminus C_a.$$

The condition $\tau\ge1$ keeps the finite boundary away from the null cone, so $C_a$ is closed in Minkowski space. If $v=u\partial_\tau+w$ is a nonzero future causal tangent in $\tau\ge1$, then $u>0$ and $\tau|w|\le u$. For $H_a=\tau-1-\epsilon b_a(\xi)$,

$$dH_a(v)\ge u(1-\epsilon\|db_a\|/\tau)>u/2.$$

A future causal curve from $C_a$ stays in $I^+(0)$, has nondecreasing $\tau$, and cannot leave $C_a$. This makes $C_a$ a future set and $U_a$ a past set. The same derivative inequality holds at every point of the boundary and makes $dH_a$ timelike there. Thus the boundary is smooth and spacelike.

At fixed $x$ the vertical line meets $C_a$ in $[T_a(x),\infty)$, with a unique threshold. At $\tau=1$ the test function is nonpositive, at $\tau=1+5\epsilon$ it is nonnegative, and between them it is strictly increasing along the vertical line. The implicit function theorem shows $T_a$ is smooth, and

$$\sqrt{1+|x|^2}\le T_a(x)\le\sqrt{(1+5\epsilon)^2+|x|^2}.$$

The map $F_a(s,x)=(T_a(x)-e^{-s},x)$ is a smooth diffeomorphism from $\mathbb R^4$ onto $U_a$, with inverse $(t,x)\mapsto(-\log(T_a(x)-t),x)$. Define $g_a=F_a^*\eta$.

Fix a compact set of $x$ values and enlarge it to a bounded open neighborhood with compact closure. At every possible threshold over this neighborhood, the bounds above and $\tau\ge1$ place $\xi$ in a fixed compact subset of $\mathbb H^3$. Only finitely many marked balls meet it. When two configurations agree on those finitely many group labels, the threshold equations coincide on the neighborhood, and consequently $T_a$, $F_a$ and all derivatives of $g_a$ agree there. It follows that $a\mapsto g_a$ is continuous in the topology induced by all compact-open derivative maps.

### Flatness and the exact PC-42 end

In ambient Cartesian coordinates the metric is constant, so its Christoffel symbols and curvature vanish. In the pulled-back coordinates, with $J^b{}_i=\partial_i(F_a)^b$ and inverse Jacobian $H^k{}_b$, the coefficients are $g_{ij}=J^b{}_i\eta_{bc}J^c{}_j$ and $\Gamma^k{}_{ij}=H^k{}_b\partial_iJ^b{}_j$. The connection formula follows by differentiating $g$, using symmetry of second derivatives and multiplying by the inverse metric. In matrix notation $\Gamma_i=J^{-1}\partial_iJ$. Differentiating the inverse gives $\partial_i\Gamma_j-\partial_j\Gamma_i=-[\Gamma_i,\Gamma_j]$, since $\partial_i\partial_jJ=\partial_j\partial_iJ$. Thus every curvature component and in particular the coordinate Ricci components in the registered definition are zero.

Take the spatial open set

$$W=\{(t,x): |x|>1/2,\ |t|<3|x|/4\}.$$

It is spacelike separated from the origin and therefore contained in every $U_a$. The end chart is $e_a=F_a^{-1}\rvert_W$ onto the open set $F_a^{-1}(W)$. Both directions are smooth, and $e_a^*g_a=\eta$ throughout $W$. Set the exterior radius to $1$, slope to $1/2$, decay exponent to $3/4$, and $K(t)=2$. These give the required region inside $W$. The metric difference vanishes on an open neighborhood of every point in that region, so all its registered derivatives vanish there. Since $\eta^{-1}=\eta$, the sums of absolute metric and inverse entries are at most $2$, the two time components equal $-1\le-1/2$, and the spatial quadratic form is $|w|^2\ge |w|^2/2$. This checks every term of `HasAsymptoticallyFlatEnd` with the indicated chart and constants. [Registered end predicate](https://github.com/youn34756-ship-it/PC-42/blob/7facc36cad10b42a2173d33243d4f1f55fc1d1d7/submission/Solution.lean#L56-L77)

### A Cauchy surface with fixed data

The slice $t=-1$ lies wholly in $U_a$. On every future-directed causal curve the coordinate $t$ increases, and in the time parametrization the spatial path has speed at most one. If an inextendible curve had a finite past time endpoint, its spatial path would converge there. The resulting point lies in the ambient causal past of any later point of the curve and belongs to the past set $U_a$, which would permit extension. If an inextendible curve stayed below $t=-1$ toward the future, it would have a finite future endpoint with $t\le-1$, again in $U_a$. Thus each inextendible causal curve meets the slice exactly once. This gives global hyperbolicity, and the constant Minkowski slice has induced data $(\delta,0)$.

## 3. Recovering the entire shift from isometry

Let $f^*g_b=g_a$ for a diffeomorphism of $\mathbb R^4$. The corresponding isometry $P=F_b\circ f\circ F_a^{-1}$ maps $U_a$ onto $U_b$. In Cartesian coordinates both flat Levi-Civita connections have zero coefficients. An isometry preserves these connections, so $\partial_i\partial_jP^k=0$ for all indices. Each $U_a$ is connected, hence $P$ is the restriction of one affine Poincaré map. It sends $C_a$ onto $C_b$. If it reversed the time orientation, $C_b$ would be both a future and a past set. Any two Minkowski points have a common future point, so a nonempty set with both properties is all of Minkowski space. This contradicts $C_b\cap\{t<0\}=\varnothing$. Thus $P$ is orthochronous.

### Recovering the origin

On $\partial C_a$ let $n$ be the future unit normal and use the shape operator $S(v)=\nabla_v n$. On the open region where $S=\mathrm{Id}$ the map $q\mapsto q-n(q)$ is locally constant, since its derivative on each tangent vector is $v-\nabla_v n$. It is therefore constant on each connected component of the interior of this locus. The value is the centre of that component's translated unit hyperboloid.

The undeformed unit hyperboloid outside the closed bump balls is connected. A compact path between two exterior points meets only finitely many balls and can be detoured through disjoint outer collars of these balls. The collars can be taken disjoint from all other balls because the separation of centres has a uniform positive margin over $2\rho$. This exterior is unbounded, since boundaries of balls about the unbounded orbit of centres can be approached from the exterior. On the exterior $n(q)=q$ and the centre is zero.

No point on a bump sphere belongs to the interior of the locus $S=\mathrm{Id}$. If such a point had a connected open neighborhood in the locus, the neighborhood would contain undeformed exterior points and points on the bump interior. Its centre would be zero by the exterior points. But then every point in that neighborhood would be a unit future vector, while the bump interior has $\tau=1+\epsilon b_a>1$. Thus the exterior is one whole component, and every other component is confined to a single closed bump patch, which is bounded. The unique unbounded component determines the origin by the intrinsic normal construction in the ambient affine space. The affine isometry $P$ preserves boundedness, future normals and the shape operator, so $P(0)=0$.

### Recovering the bits

Now $P$ is linear and preserves $\tau$, so $b_b(P\xi)=b_a(\xi)$. The height ranges distinguish the four centre types. Thus $Pp_0=\gamma p_0$ for some $\gamma\in\Gamma$. For $i=1,2,3$, the unique nearest point of type $i$ to $p_0$ is $p_i$. The unique nearest point of that type to $\gamma p_0$ is $\gamma p_i$, because within-cluster distances are below $\delta_0/4$ and across-cluster distances exceed $\delta_0/2$. Consequently $Pp_i=\gamma p_i$ for each $i$. The four vectors are a basis, so $P=\gamma$. Equality at the data centres now gives $b(h)=a(\gamma^{-1}h)$ for every label $h$. Conversely the covariance identity in Section 2 maps $C_a$ and $U_a$ to the corresponding sets for $\gamma\cdot a$, and conjugation by the two $F$ maps gives the required diffeomorphism.

## 4. The registered richness statements

The countable discrete group $\Gamma$ and the countable product $X$ are Polish, and the shift is continuous. Every orbit is countable and meagre because individual configurations have empty interior in $X$. A dense orbit is obtained by enumerating the finite binary patterns and placing each in one configuration on a separate translate of its finite support. At each stage there are only finitely many forbidden translates, since the support and the set of earlier sites are finite. The orbit of the resulting configuration meets every product cylinder.

Thus the shift meets both clauses of `PolishAction.GenericallyErgodic`. The map $a\mapsto g_a$ is continuous and hence Borel into the vacuum asymptotically flat subtype. Section 3 is the two-way equivalence required by `Rich`. The same map composed with the subtype inclusion gives `Rich` for the full asymptotically flat class. In particular the argument applies directly to both registered predicates. Since the source relation is universal among countable Borel equivalence relations, a Borel reduction of either spacetime relation to a hyperfinite countable Borel relation would contradict the strict separation of $E_\infty$ from the hyperfinite degrees. [Source paper](https://arxiv.org/html/2305.04818v2) · [Dougherty, Jackson and Kechris](https://authors.library.caltech.edu/records/r3tcq-5nk56)

Han's audited proof of both registered targets uses the dense translation relation of $\mathbb Z+\sqrt2\mathbb Z$. His later research note also obtains an $E_\infty$ lower bound using timelike slits. The result here is the independent smooth spacelike-boundary construction with an entire common flat Cauchy slice. The older notebook package includes a separate theorem on maximal vacuum developments and records its attribution. [Audited result](https://github.com/OpenRSI-Foundation/physics-commons/issues/156) · [Han's later construction](https://github.com/youn34756-ship-it/PC-42/blob/c5f4869334daae4f5fa32b3b5a6741b531d653f1/extensions/Problem6.md) · [Pinned notebook proof](https://github.com/JHollenb/jacobs-notebook/blob/cb008e9fa6ea5953e2fe0dd4e903641ba185a9dd/quantum/physics-commons/pc-42/proof.md)
