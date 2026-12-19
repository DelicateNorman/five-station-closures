# How many polarimetric arrays give the same closure traces?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal problem proposers. Results for review, 19 December 2026 UTC.

## 1. A five-station question

In a single snapshot with all cross correlations available, let $V_{ij}\in GL_2(\mathbb C)$ be the two-polarization visibility on a baseline. Require $V_{ji}=V_{ij}^\dagger$. There are no autocorrelations. For **four distinct** stations, measure every ordered trace
$$
 T_{ijkl}=\tfrac12\operatorname{tr}(V_{ij} V_{kj}^{-1} V_{kl} V_{il}^{-1}). \tag{1}
$$
Keep station and orientation labels. Count arrays up to
$$
 W_{ij}=\epsilon G_i V_{ij}G_j^\dagger,\qquad
 G_i\in GL_2(\mathbb C),\quad\epsilon=\pm1\text{ common}. \tag{2}
$$
This includes Jones calibration and the unavoidable simultaneous negation, which also preserves (1). We deliberately remove this extra discrete ambiguity before counting.

**Question.** Let $M_5$ be the largest integer $m$ such that some nonempty Euclidean open set of physical five-station input arrays has at least $m$ distinct classes in the fiber of (1) at every input. What is $M_5$? Physical here means invertible with the dagger relation. Section 2 describes sky realizability. No open set in the redundant space of output lists is required.

**Results for review.** We obtain
$$
                    256\ \le M_5\le\ 810\,496 .
$$
The lower bound holds with all measured traces nonzero and full local rank. It uses ordinary real visibility data (complex entries with the physical dagger condition). The upper bound counts complex solutions after fixing determinants and a conjugation slice. The two counts need not coincide. As a contrast we give a reconstruction argument for **six or more** stations: outside a proper real algebraic exceptional set there is only one class modulo (2).

The question is not a count of locally independent invariants. Broderick and Pesce [1] introduced closure traces. Samuel, Nityananda and Thyagarajan [2] use triangular advariants and Minkowski products and revisit the count in [1]. Kumar et al. [3] extend invariant constructions to incomplete graphs. In particular observables from two triangles need not be a single distinct-station square. Müller [4] uses the quadrilateral observable in polarimetric imaging. We address global ambiguity for exactly (1), not completeness of longer or repeated-station observables.

\newpage

# 2. Physical data and complexification

**Sky interpretation.** Arbitrary finite cross data here can be realized with positive brightness matrices, without prescribing zero spacing. For example put the stations at integer planar positions $(2^i,0)$, so that all nonzero directed differences are distinct by their powers of two. On the unit square with opposite sides identified, take the Fourier series with the required coefficients at those differences, zero at other nonzero frequencies and a sufficiently large constant times the identity at zero. It is Hermitian by reciprocity and positive definite everywhere by the triangle inequality. The same construction works with a common constant for any finite set of candidate arrays. Multiplying all positions by a common large factor and rescaling the square and density inversely in angle and by the corresponding area factor gives a small field of view. This example justifies the data model; we are not counting skies or imposing a sparse source prior.

**Complex problem.** Temporarily regard all ordered matrices $X_{ij}$ as independent. The station action becomes
$$
 X_{ij}\longmapsto A_i X_{ij} B_j^{-1}.
$$
Indeed the fixed locus of $X_{ij}\mapsto X_{ji}^\dagger$ is the physical space. It is Zariski dense: the real and imaginary parts of the upper-edge entries complexify to independent entries in both directions, with a transpose on reversal. For determinant-one matrices the same assertion follows in local holomorphic coordinates on one orientation and conjugate coordinates on the other. A generic conclusion will mean outside a proper algebraic subset, with real equations on this fixed locus.

Use the bipartite graph having row and column copies of every station and edges $ij$ for $i\ne j$. Thus its squares are exactly the allowed distinct-station quadrangles. It is connected for $n\ge3$. With independent row and column changes one can set the labels of a spanning tree to identity, by solving successively from the root. The remaining freedom is simultaneous conjugation. For $n=5$ there are 20 edges, 9 tree labels and **11 residual matrices**, called chords in the complex problem.

**Descent.** Suppose the only stabilizer of $X$ in this complex action is the common scalar $A_i=B_j=zI$. If $X$ and $W$ are physical and $W_{ij}=A_i X_{ij}B_j^{-1}$, reversing and taking daggers gives the same answer with $(B_i^{-\dagger},A_j^{-\dagger})$ in place of $(A_i,B_j)$. The two systems differ by a common scalar $z$. Thus $B_i^{-\dagger}=z A_i$ and $A_i^{-\dagger}=z B_i$, forcing $z$ real. Hence $W_{ij}=z A_iX_{ij}A_j^\dagger$, which is (2). The converse inclusion is immediate. This explains why counting complex orbits can give an **upper** bound after removing the common sign.

\newpage

# 3. Separate determinant and trace data

On the open set where every observed trace is nonzero, the trace of a loop matrix $D$ in (1) and that of $D^{-1}$ determine its determinant, since
$$
 \det D=\operatorname{tr}(D)/\operatorname{tr}(D^{-1}).
$$
The inverse uses the reversed order $(i,l,k,j)$. Thus if two arrays match, their entrywise determinant ratios $d_{ij}$ obey $d_{ij}/d_{kj}=d_{il}/d_{kl}$. The common ratio for rows $i,k$ multiplies consistently along triples of rows, by using one spare column outside the triple. It follows that $d_{ij}=a_i/b_j$ for nonzero scalars. We can align determinants by the complex station action. No claim of a physical square-root choice for the alignment is needed.

Now divide each directed edge of both arrays by the same square root of its aligned determinant. This common edgewise scaling multiplies corresponding traces by the same nonzero factors, preserves orbit comparisons and makes all matrices determinant one. Between determinant-one arrays, complex equivalence reduces to the action of $SL_2$ at the row and column vertices: all station determinants must coincide by connectivity, and their common scalar square root can be divided out.

For $SL_2$ edges, reversing a square does not change its trace and cyclic changes of the starting row preserve it. Thus there is one complex number per unordered pair of rows and unordered pair of disjoint columns. In the independent directed problem at $n=5$ there are $10\cdot3=30$ such coordinates. On the physical locus the square with rows and columns exchanged gives the conjugate. The real output space for this list is therefore of dimension 30, before asking about its attained rank.

For physical arrays near a particular determinant-one array, determinants can be stripped individually, using a local square root on each upper edge and its conjugate on the reversed edge. All ordered traces of any determinant-one alternative can then be restored by the **same** edge multipliers. These operations do not identify previously inequivalent alternatives since scalar factors commute with the gains.

**Rank bookkeeping.** The complex determinant part has rank $20-9=11$ by the ratio argument, also at the differential level (replace products by sums). These coordinates are independent of determinant-one variations in the local square-root chart. If the normalized trace map has rank 30, the full rank at a nonzero-trace input is therefore 41, since the determinants are recovered from traces and, conversely, locally their loop square roots suffice to undo trace normalization. The same rank holds over the reals on physical data by complexification. This agrees with the dimension count $4n^2-12n+1$ in [2] at $n=5$ without autocorrelations. Rank does not count the number of inverse branches.

\newpage

# 4. Two kinds of zero-trace data

Use the quaternion representation
$$
 (a,b,c,d)\longmapsto
 \begin{pmatrix}a+ib&c+id\\-c+id&a-ib\end{pmatrix}.
$$
Real unit quaternions are $SU(2)$; half trace is scalar part. Denote the imaginary basis by $\mathbf i,\mathbf j,\mathbf k$. Set all physical baselines from station 0 equal to identity. Give the other six upper edges, in order $12,13,14,23,24,34$, unit quaternions as follows. Reversed edges are their inverses. In this section a triangular product is a diagnostic of the special examples; it is **not** an additional input.

**Type A.** Put
$$
 p_1=(1,1,1),\ p_2=(1,-1,-1),\
 p_3=(-1,1,-1),\ p_4=(-1,-1,1),\qquad
 t=\sqrt{2\sqrt2-1}.
$$
For either $\eta=1$ or $-1$, take
$$
 V_{ij}=\frac{1}{\sqrt{2+2\sqrt2}}
 \left(1,\ \frac{\eta t}{4}(p_i-p_j)-\frac{1+\sqrt2}{4}p_i\times p_j\right).
$$
The two terms in the vector are orthogonal and the squared norm of the unnormalized quaternion is $2+2\sqrt2$. Each squared scalar part of the ten oriented triangle products is $(\sqrt2-1)/2$. In particular the three vectors of $12,13,14$ are independent: before division their Gram matrix has diagonal $1+2\sqrt2$ and off-diagonal $-1$. The vector inner product between edges $12$ and $34$ changes sign with $\eta$ and is nonzero (before division it is $-\eta t(1+\sqrt2)$).

**Type B.** Take
$$
 (1+\mathbf i)/\sqrt2,\quad (-1+\mathbf i)/\sqrt2,\quad
 \mathbf j,\quad -\mathbf j,\quad \mathbf k,\quad(1-\mathbf i)/\sqrt2 .
$$
Exactly the triangles $012,013,034,124,234$ have nonzero scalar part; its square is $1/2$. Their complementary pairs form a five-cycle.

**Shared observation.** All the measured quadrilateral traces vanish in both types, for both A signs. On unit quaternions (1) is simply the scalar part of the product around the directed cycle. The exact finite checks of these identities and of the submersion condition are detailed in §6.

\newpage

# 5. From signs to 256 distinct physical classes

Assign arbitrary independent signs to the six non-star edges, on both orientations. This preserves zero square traces, determinant one and the triangle zero pattern. We first count within a fixed labeling of each type.

For determinant-one physical arrays, the determinants of gains relating them satisfy $\det G_i\,\overline{\det G_j}=1$ for all distinct $i,j$. All are the same unit complex number and a common phase makes every gain special linear. With the star at 0 fixed to identities, (2) on the remaining edges reduces to
$$
                   W_{ij}=\epsilon C V_{ij} C^\dagger,\qquad C\in SL_2(\mathbb C).
$$
Indeed all gains except the root gain must equal $\epsilon G_0^{-\dagger}$. The Hermitian part of a real quaternion matrix is its scalar times identity. At least one of the six scalar parts is nonzero. On that edge the equation implies $CC^\dagger$ is a positive scalar matrix, hence identity by determinant. Thus $C$ acts by a single proper rotation of imaginary vectors. Conversely every such rotation is realized by unit quaternion conjugation.

* In A all scalar parts are nonzero and the unsigned ones coincide. The sign choices can differ only by simultaneous negation. A rotation cannot change the dot product between the vectors of edges $12,34$, so the two $\eta$ values remain distinct. This yields $2\cdot 2^5=64$ classes.
* In B fix the sign on $12$ positive using simultaneous negation. The other two nonzero scalar signs on $13,34$ must agree between equivalent arrays. The rotation fixes $\mathbf i$ and preserves the line of $\mathbf j$; only identity and rotation by $\pi$ about $\mathbf i$ are possible. The latter flips all three pure imaginary chords. Thus $2^5/2=16$ classes remain.
* Permute all five station labels of the B examples. The triangle support distinguishes at least $5!/10=12$ different patterns, since a five-cycle has ten symmetries. To justify using this diagnostic even after a permutation, first put the new star back to identities by station **unitaries** (multiply at leaf $i$ by the original $V_{0i}$). Triangle products then change only by conjugation. Each star meets nonzero triangles, so the same scalar-part argument above forces any remaining equivalence to be a rotation and common sign. Squared triangle scalar parts are therefore preserved. This also separates B from A. Relabeling preserves inequivalence within a group.

Taking one permutation per pattern gives $64+12\cdot16=256$ examples. At this stage the common output is special. The next step is essential to obtain an **open** ambiguity, where the determinants can be read from traces.

\newpage

# 6. The zero examples are regular for the normalized map

Let $\mathcal T:SL_2(\mathbb C)^{20}\to\mathbb C^{30}$ be the independent directed square map of §3. Each representative in §4 has **complex differential rank 30**. On the physical locus this is real rank 30 into the 15 complex coordinates. Indeed the differential intertwines reversal-dagger with conjugation and exchange of row and column pairs. A preimage of a fixed tangent vector can be averaged with its conjugate to give a fixed preimage. The independent oriented quaternion tangent bases used below span the complexified tangent space, not just the physical unitary variations.

**Finite certificate.** For the A cases work with $t$ as in §4, satisfying $t^4+2t^2-7=0$. Multiply the six quaternions before unit normalization by 8, giving scalar 8 and vector
$$
 2\eta t(p_i-p_j)-(3+t^2)(p_i\times p_j).
$$
In B omit the factors $1/\sqrt2$. These positive normalizations can be restored after multiplication: record the squared norms on both orientations. The program checks triangle scalar squares after clearing these factors and checks zero square scalars by polynomial remainder. The relation generates the minimal polynomial: $\mathbb Q(t)$ contains $\sqrt2$, and $2\sqrt2-1$ is not a square in $\mathbb Q(\sqrt2)$ since its norm is $-7$.

For the differential vary one **directed** variable by left multiplication with $I+\tau J$ to first order, $J=\mathbf i,\mathbf j,\mathbf k$. For the square $i,j,k,l$ the four factors at the unitary base point are the unit quaternions of $ij,jk,kl,li$. Put the insertion at the start for variable $ij$ and immediately before the third factor for $kl$. For the inverse variables $kj,il$ insert $-J$ just after their respective inverse factors. Cyclically move the insertion to the front. The scalar part of $J$ times the remaining product is minus its corresponding vector component. Thus one positive row scaling clears all four unit denominators. Importantly, the inverses are differentiated as inverses, not as daggers.

With $t=196$ modulo the prime 503 the defining polynomial vanishes and no squared norm vanishes. Elimination on the resulting $30\times60$ integer matrix has 30 pivots for each case. See the certificate output for the columns. A nonzero minor after this specialization cannot vanish in the number field. Sign changes only multiply rows in these tangent coordinates; permutations preserve the rank.

\newpage

# 7. An open set of physically different solutions

By the real submersion theorem the physical determinant-one square map has a local section through each of the 256 examples on a neighborhood of zero. Taking their finite intersection supplies one neighborhood for all the sections. We must still show these sections remain inequivalent. Distinct orbits at a limit alone would not suffice for a noncompact gain group.

Root all physical arrays continuously at station 0 by making each $V_{0i}=I$ using leaf gains $(V_{0i}^{-1})^\dagger$. This preserves determinant one. At each center at least one rooted chord has definite Hermitian part. If two different sections had equivalent values tending to their centers, §5 would give congruences with $C_j\in SL_2$ and a common sign at each step. Pass to a constant sign. On the definite chord, the Hermitian part on the first side remains uniformly positive or uniformly negative, while on the second it stays bounded. Hence $\|C_j\|$ is bounded, since $\pm C_j H_j C_j^\dagger\ge c C_j C_j^\dagger$ for the appropriate sign of the first Hermitian part $H_j$. The determinant condition gives a convergent subsequence with invertible limit. This would identify the centers, a contradiction. The argument works simultaneously for finitely many pairs.

By continuity and §3, taking physical inputs close to a center and allowing their edge determinants to vary now gives a Euclidean open set with at least 256 classes. Explicitly, strip their determinants, take the normalized trace list into the common neighborhood, use every section, and multiply every candidate by the same removed edge scalars. The normalized branches can be kept of rank 30. Nonzero values of all 15 complex outputs are available arbitrarily close to zero. Restrict to this nonempty open set, so the rank for the full map is 41. In particular the construction does not rely on poor rank or zero observed traces in the actual open set.

**Why the label count matters.** A relabeling is used to construct new inputs with the same *zero* trace vector. We do not identify relabeled inputs, and we do not permute the nearby target vector separately when comparing solutions. All sections are evaluated at exactly the same labeled data.

These arguments give the lower bound on $M_5$. To obtain a finite upper bound it suffices to bound the number on a dense generic set of inputs. Any proposed open set in the definition of $M_5$ meets that generic set. The next two sections do that over the complex numbers.

\newpage

# 8. Finite generic fibers modulo gauge

Use independent directed determinant-one variables. Section 6 shows that the map to 30 complex numbers is dominant. After setting the nine tree edges to identity, this is a polynomial map
$$
                  SL_2^{11}\longrightarrow \mathbb C^{30}.
$$
For a generic target, **every** preimage has full rank. Indeed the critical locus is algebraic; its image is constructible by Chevalley's theorem and has measure zero by Sard's theorem, hence its closure is proper. A dense constructible subset of an irreducible complex variety contains a nonempty Zariski open set.

At such a point the eleven chords have no common invariant line. Otherwise make them all upper triangular. Varying all eleven upper-right entries independently would give eleven kernel directions for traces of words, whereas the kernel has dimension $33-30=3$. An irreducible tuple has only scalar centralizer: the eigenspace of a commuting nonscalar matrix would give a common line. Its orbit under simultaneous conjugation has dimension three. It is open in the smooth fiber, since it is locally closed and has full dimension there. Thus there are finitely many orbits: each such orbit is dense in an irreducible component of the fiber and contains an open subset of it.

**Additional generic requirements.** Any fixed finite list of nonempty Zariski open, conjugation-invariant conditions on the chords can be imposed on *every* candidate for generic data. The complement has dimension at most 32; its full-rank part is covered by orbits of dimension three, so its image has dimension at most 29 by the fiber dimension theorem. Its critical part is already excluded. This also applies to gauge-invariant conditions before the tree reduction. We will use that three chosen chords have simple eigenvalues and no pair shares an eigenline. These are open conditions on three free matrices; the shared-line condition is closed by projection from a projective line.

**Back to physical data.** Each generic exclusion above can be made on the input by pullback under the dominant map. To apply it to general $GL_2$ arrays, take all choices of edgewise square roots. More formally, sending a nonzero scalar and determinant-one matrix to their product on each edge is a finite surjective map, with the square root satisfying a monic quadratic and the inverse scalar regular on the cover. A proper lower-dimensional exceptional set on the cover still has smaller dimension downstairs. The physical locus is dense in the algebraic sense of §2. Thus generic physical inputs enjoy these properties too. The original complex stabilizer is scalar by the tree and centralizer argument; multiplying edges by common factors does not affect it. Section 2 then prevents a complex class from splitting into multiple physical classes modulo (2).

\newpage

# 9. An upper bound by grouped degrees

Use the bipartite tree
$$
 \mathcal E=\{01,02,03,04,10,12,23,32,42\}
$$
with each digit pair denoting row then column. On the three chord matrices indexed by $\mathcal H=\{13,14,43\}$ impose **one generic affine scalar equation on each**.

**Eight representatives per orbit.** For a fixed generic tuple write the equation on a chosen matrix $Z$ after conjugating by $g$ as
$$
           L(g Z\operatorname{adj}g)+b\det g=0
$$
in the projective three-space of $g$. Here $L$ is an arbitrary complex linear form and $b$ a scalar. On rank-one $g$ the coefficient matrix $g Z\operatorname{adj}g$ vanishes just when $\ker g$ is an eigenline of $Z$. By §8 at most one of our three equations can vanish identically in its parameters there. Where none do, there are three independent conditions on the parameters over a two-dimensional rank-one locus. Where one does, there are two independent conditions over a locus of dimension at most one, since the kernel belongs to a finite set. Both incidences project to smaller-dimensional sets. Generic choices therefore avoid all singular $g$.

On the invertible locus the incidence is smooth, with independent parameter derivatives from the three constants. By generic smoothness (or Sard and constructibility as in §8), the three quadrics cut transversely or not at all for generic parameters. The projective Bézout number is eight; there are exactly eight distinct points, all invertible. They give distinct representatives because the projective centralizer is trivial. The same choices work on all the finitely many orbits. Since the orbit tangent is precisely the trace kernel, the resulting sliced solutions are isolated and nonsingular.

**Product count.** Put one copy of $\mathbb P^4$ for the four entries and a homogenizing coordinate of each of the eleven matrices. Write $x_e$ for its hyperplane class. A determinant equation costs $2x_e$ and an affine cut costs $x_e$. For a square with edge set $S$, replace inverse by adjugate on determinant one. Its trace equation is at most linear separately in the matrices of $S\setminus\mathcal E$, giving class $\sum_{e\in S\setminus\mathcal E}x_e$ after multihomogenization. The multihomogeneous Bézout bound on isolated nonsingular solutions is
$$
 2^{11}\left[\prod_e x_e^3\right]\!
 \prod_{e\in\mathcal H}x_e
 \prod_{S}\left(\sum_{e\in S\setminus\mathcal E}x_e\right)=2^{11}\cdot3166 .
$$
Here $S$ runs over the 30 squares. This is the top intersection number in the product; perturbing to generic sections keeps the isolated simple roots, so excess components at infinity do not invalidate the bound. The checker accumulates the coefficient one factor at a time. Dividing by eight gives $810\,496$.

\newpage

# 10. What an additional station changes

We prove generic uniqueness from the same observable for a complete array with six or more stations. We continue to work first with independent directed determinant-one labels. Fix the first five stations and consider adding **just a column**, with independent unknowns $U_i=X_{i5}$ for $0\le i<5$. A competitor has base labels $Y$ and new column $V_i$. Write
$$
 Z_{ij}=U_i U_j^{-1},\qquad
 W_{ij}=V_i V_j^{-1},\qquad A_{ji,k}=X_{jk}X_{ik}^{-1}
$$
and let $B_{ji,k}$ be the same expression for $Y$. For each distinct pair $i,j$, the three squares using the new column give
$$
 \operatorname{tr}(A_{ji,k} Z_{ij})=\operatorname{tr}(B_{ji,k} W_{ij})
               \qquad(k\ne i,j;\ 0\le k<5). \tag{3}
$$
By §8 we need consider only finitely many base representatives $Y$. For each ordered row pair the three linear forms on the left are independent and their common kernel in $2\times2$ matrices is generated by an invertible matrix, generically. This is an open condition and is unchanged by the row and column actions. It holds somewhere since the three $A$ can be set independently to the three imaginary quaternion basis matrices, leaving the scalar line as kernel. Finitely many such opens intersect by irreducibility. By §8 the condition applies on the right too.

Restriction of either triple of forms to $SL_2$ is a two-sheeted projection over the complement of a proper discriminant. A prescribed triple gives an affine line with invertible direction, so imposing determinant one gives a genuine quadratic. A line through zero gives distinct roots, showing the discriminant is nontrivial. Thus for generic $U$, **every** possible $W_{ij}$ in (3) is locally an invertible holomorphic function $\phi_{ij}(Z_{ij})$ of just that ratio. Reverse pairs can use the inverse relation; equivalently include both orientations in the finite list. The ratios on each left edge range over $SL_2$, so exceptional triples for either projection can be avoided simultaneously.

The constraints on $W$ are now identities or lower-dimensional obstructions. Over a small polydisk of choices of $U$ with no branching there are finitely many branch combinations. Each must satisfy
$$
             W_{ij} W_{jk}=W_{ik},\qquad W_{ij}W_{ji}=I .
$$
If these hold on an open set for one combination, the next section shows that it gives only gauge equivalence. Otherwise that combination works only on a proper analytic subset of the polydisk.

\newpage

## Rigidity of a persistent branch

Fix a center $(U_i^0,V_i^0)$ on such a branch. Write $U_i=U_i^0 g_i$ and normalize the germs to
$$
 \psi_{ij}(g)=(V_i^0)^{-1}
   \phi_{ij}(U_i^0 g (U_j^0)^{-1}) V_j^0 .
$$
They fix the identity. The relations imply $\psi_{ij}(g)\psi_{jk}(h)=\psi_{ik}(gh)$ for all $g,h$ near identity: take $g_i=g$, $g_j=I$, $g_k=h^{-1}$. Setting either argument to identity shows all ordered-pair germs coincide, since triples connect the ordered pairs. The common local homomorphism has invertible complex derivative on $\mathfrak{sl}_2$. It is locally conjugation by some $C\in SL_2$.

For clarity, the derivative preserves brackets. In the standard basis $H,E,F$ with $H=\operatorname{diag}(1,-1)$, the image of $H$ has adjoint eigenvalues $0,\pm2$ and is conjugate to $H$. After that conjugation the images of $E,F$ are reciprocal nonzero multiples by the bracket relations, realized by diagonal conjugation. A scalar adjusts the implementing matrix to determinant one. The local group map is determined by this derivative on exponentials, which cover a neighborhood of identity.

Undoing the normalization gives $W_{ij}=L_i Z_{ij} L_j^{-1}$ with $L_i=V_i^0 C (U_i^0)^{-1}$. Equation (3) holds for an open set of $Z_{ij}$, so $B_{ji,k}=L_j A_{ji,k} L_i^{-1}$ by the nondegenerate trace pairing and the linear span of any open subset of $SL_2$. Equivalently $Y_{ik}^{-1}L_i X_{ik}$ is independent of $i$ in column $k$, giving precisely a column gain to accompany the $L_i$. The same is true on the new column by the ratio equations. Thus every persistent branch is equivalent on the whole augmented array.

**Generic quantifier.** Existence of an inequivalent competitor is constructible over $\mathbb C$ by projection and complement applied to the polynomial equations, including the gauge equations. For each generic base, §10 and the germ argument exclude any open set of bad columns: a finite union of proper analytic sets cannot contain a polydisk. Thus the bad set cannot be dense in the joint space, since a dense constructible set would contain a nonempty open and have an open fiber over generic bases.

Adding a row is identical, by exchanging the bipartite sides and inverting the labels (the same square traces on $SL_2$). The row and column equivalences agree on the base up to a common central factor, removable by shifting all gains of one equivalence by that factor. No diagonal edge is required.

\newpage

# 11. Larger arrays and checks

For six stations the preceding argument treats all directed edges, since the extra row and column contain every nonbase edge. For $n\ge7$ proceed by induction: use three subarrays, each omitting a different station. Every edge belongs to at least one of them. Impose the generic conclusion inductively on all three subarrays and scalar stabilizers on the pairwise overlaps. These overlaps have at least five stations, so the stabilizer condition follows already from the generic five-station case and connectivity: after gains are scalar on five, each extra row and column is tied to them. For a competitor, adjust each of the second and third gain systems by a common central factor to agree on its overlap with the first. They already agree somewhere on their mutual overlap by the nonempty triple intersection. Hence its central factor is identity, and the gains glue. Finally §§2–3 descend the generic conclusion from directed $SL_2$ to physical $GL_2$ arrays, using nonzero traces to align determinants. This proves the six-and-above assertion.

**Scope.** For four stations without autocorrelations there are only six complex directed determinant-one square outputs against a normalized quotient of complex dimension twelve (twelve labels, seven tree edges, three conjugation dimensions after determinant normalization). Five stations are the first case where dimension allows finite generic ambiguity. Our six-station proof uses all distinct-station quadrangles. It does not cover sparse baselines, singular matrices, limited choices of loop orientation or stability under noise.

## Independent numerical and exact checks

The second rank check works modulo 137 at $t=38$ with $i=37$ representing a square root of $-1$. It constructs explicit two-channel matrices and differentiates each product, including the inverses via $-X^{-1}\dot X X^{-1}$. Fix the four star baselines. On each remaining unitary edge use right tangent directions $V J$ and $i V J$ with $J$ the imaginary quaternion basis. The corresponding reverse derivatives are $-J V^\dagger$ and $i J V^\dagger$. Before reduction, the first group gives real trace derivatives and the second purely imaginary ones. Removing the common $i$ from the second group gives two blocks, each of rank 15 for all three representatives. Omitting unit normalization only rescales the rows by nonzero factors. The computation encodes the reverse rule before specialization; modular arithmetic does not implement complex conjugation.

The audit also partitions the squares into prescribed edge slots to reproduce the coefficient in §9, independently of the forward polynomial multiplication. It checks rejection of damaged reciprocity, square, norm and rank inputs. The scripts certify the finite algebra, not the geometric arguments.

\newpage

# 12. Two different graphs

![](arrays.png)

The left graph encodes one triangle support in §5. For example $012$ leaves $34$ as its complementary pair. The right graph is the doubled station graph after complexification. Only the tree used to eliminate labels and the three sliced chords of §9 are shown.

**A direct way to read the degree count.** In the multihomogeneous system used for the upper bound, temporarily replace every equation by a product of general linear factors, with the indicated number in each projective block. Choose all factors independently. At a common zero one must choose a vanishing factor for each equation. No block can receive more factors than its dimension by general position, and the sum of dimensions equals the number of equations, so every block receives exactly that many. Each assignment gives one transverse point and different assignments give different points. Counting the assignments is exactly the coefficient rule. The count persists for generic forms of the same degrees: the bad locus of systems with a nontransverse common zero is closed by projective projection, and off it the count is locally constant by compactness and the implicit function theorem. The nonempty complex Zariski open complement is connected. This also explains why the coefficient is only an upper bound for isolated simple roots of a specialized system. The same argument in one block gives the three-quadric count.

## Sources

[1] A. E. Broderick and D. W. Pesce, [Closure Traces: Novel Calibration-insensitive Quantities for Radio Astronomy](https://doi.org/10.3847/1538-4357/abbd9d), ApJ 904, 126 (2020). [Preprint](https://arxiv.org/abs/2010.00612v1), §§2–3 and Appendix D.

[2] J. Samuel, R. Nityananda and N. Thyagarajan, [Invariants in Polarimetric Interferometry: A Non-Abelian Gauge Theory](https://doi.org/10.1103/PhysRevLett.128.091101), PRL 128, 091101 (2022). [Preprint](https://arxiv.org/abs/2108.11400v3), pp. 4–5 and Appendix IV.

[3] V. Kumar, R. Nityananda and J. Samuel, [Closure invariants for polarised radio interferometric observations: A graph theoretical approach](https://doi.org/10.1007/s12036-025-10081-9), J. Astrophys. Astron. 46, 56 (2025). [Preprint](https://arxiv.org/abs/2407.00583v1).

[4] H. Müller, [Prospects of directly using closure traces for imaging in very long baseline interferometry](https://doi.org/10.1051/0004-6361/202450437), A&A 689, A299 (2024). [Preprint](https://arxiv.org/abs/2407.20190v1), Eqs. (13)–(14).

We use standard dimension and smoothness theorems; for the constructibility input see the [Stacks Project, Tag 054K](https://stacks.math.columbia.edu/tag/054K).
