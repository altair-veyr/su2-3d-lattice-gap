# Doubling criteria and the cost of electric flux in three-dimensional Wilson $SU(2)$

> Versione Markdown generata automaticamente con pandoc da `paper.tex` (2 dic 2026). Il riferimento è il PDF: qualche formula o rimando può essere reso male.

**Abstract.** A small defect of the periodic partition function under cubic doubling
gives a gap for the full physical Wilson transfer matrix at every larger
square spatial side. We give an independent derivation with explicit
constants and credit the prior three-dimensional criterion of the
Sussman–Alpöge programme. Interval bounds on seeds of side three and
four are certified under stated hypotheses at four individual Wilson
couplings. A second criterion uses the average of all eight
centre-twisted partition functions. We prove its transfer
representation, propagate the two neutral magnetic blocks, and recover
the ordinary defect at twice the seed side. The first small-torus
application certifies, at $\beta=1.5$ and with stated hypotheses, a
flux-free defect bound below the two asymmetric thresholds (CFF2); a
refined projection (CFF4) lowers it below the symmetric one, and the
same pipeline gives bounds at the isolated couplings
$\beta=1.50,1.55,\dots,1.80$ (seven points, no interval between them),
below the symmetric threshold at $\beta=1.50,1.55,1.60,1.65$ and below
an asymmetric one at each of the seven points. A final section states a
conditional induction programme in the coupling and separates what is
proved from what is only numerical evidence; its key estimate is open.
The same spectral representation gives an exact necessary inequality
involving torelon energies. Its translation into a minimum seed size
uses numerical spectral inputs. We describe the two open inputs in a
fixed-physical-size route to the three-dimensional gap. Verification
within the project has been by model referees. No human expert review
has taken place.

# Setting and scope

Let $G=SU(2)$ and let $\mathbf n=(n_1,n_2,n_3)$ denote a periodic
lattice with labelled positively oriented links and one plaquette for
each site and coordinate plane. Use normalized Haar measure and the
weight $w(g)=\exp(\beta\operatorname{tr}(g)/2)$, with $\beta>0$. Write
$Z(\mathbf n)$ for its periodic partition function, $B=\log Z$, and
$D_i\mathbf n$ for the box obtained by doubling side $i$. Define

$$d_i(\mathbf n)=2B(\mathbf n)-B(D_i\mathbf n),\qquad
 \Delta(n)=8B(n,n,n)-B(2n,2n,2n).
$$

Multiplying every plaquette weight by a constant
leaves these differences invariant. Time can be any axis. For spatial
square side $M$ let $m_M=\log(\lambda_0/\lambda_1)$ denote the gap in
lattice units, using the two largest eigenvalues of the physical
transfer matrix counted with multiplicity. The physical space includes
the four electric centre sectors.

The earlier Sussman–Alpöge programme already formulated a quadratic
doubling criterion for three-dimensional gauge theory, including the
control of the $SU(2)$ flux sectors and a corresponding box inequality
along a cutoff trajectory (“Curvature Observables, Dynamics, and
Conditional Confinement in Three-Dimensional Lattice Yang–Mills Theory”
2026, Props. 19.4–19.6 and BM). The project derivation is independent
and uses a different recursion and constants. The present finite-volume
contributions are the seed bounds and the flux-free construction with an
explicit return to the ordinary trace. External priority for these
contributions remains to be established. The cited October manuscript is
an unsigned work in progress. We use the programme name to identify the
source.

We use <span class="smallcaps">proved</span> for a written derivation
(including explicit finite rational inequalities),
<span class="smallcaps">certified under stated hypotheses</span> for
numerical enclosures with implementation and arithmetic hypotheses,
<span class="smallcaps">numerical</span> for floating-point models and
Monte Carlo, and <span class="smallcaps">conjecture</span> for open
assertions. The review labels identify the scope of model checks.
Throughout, human expert review is absent. See
Section <a href="#sec:decl" data-reference-type="ref"
data-reference="sec:decl">9</a>.

# Transfer, twists and electric sectors

Let $z\in\{0,1\}^3$. For cyclically distinct axes $a,b,c$, a column of
normal $a$ consists of all $(b,c)$ plaquettes with the same base
coordinates in $b,c$ and arbitrary coordinate in $a$. In $Z[z]$ the
argument of $w$ is multiplied by $-1$ on the column of normal $a$ when
$z_a=1$. Then $Z[0]=Z$. All $Z[z]$ are positive as integrals of positive
weights.

<div id="thm:twist" class="theorem">

**Theorem 1** (Twist–trace identity). *For time axis $i$ and spatial
axes $j,k$, let $S_d$ flip the spatial links directed along $d$ on a
transverse cut, for $d=j,k$. Let $T_m$ be the physical Wilson transfer
matrix with the spatial weight twisted on one plaquette of each slice if
$m=1$. On the periodic slice $T_m$ is positive, self-adjoint and trace
class. The commuting involutions $S_j,S_k$ commute with $T_m$. For every
integer $n_i\ge1$,

$$Z[z]=\mathop{\mathrm{Tr}}_{\mathcal H_{\mathrm{phys}}}\bigl(S_k^{z_j}S_j^{z_k}T_{z_i}^{n_i}\bigr).
$$

The top eigenvalue of each $T_m$ is simple and its
eigenvector is even under both cuts.*

</div>

<span class="smallcaps">proved</span>. *Verification (model referee Day
2, using the earlier FF and twist reviews).*

<div class="proof">

*Proof.* A column can be moved by one lattice unit in either transverse
direction by a Haar-preserving change of link variables. For instance,
for normal 3, multiply the 2-links at $(c_1+1,c_2,x_3)$ by $-1$ for
every $x_3$. The $(1,2)$ plaquettes at the two adjacent columns change
sign. The $(2,3)$ plaquettes have two flipped links or none, and the
$(1,3)$ plane is unchanged. This works also for short periodic sides,
with signs counted by incidence multiplicity. A move in a coordinate of
period one is trivial. Thus each column can be placed independently, and
axis permutations permute the twist labels.

For the transfer construction fix $i$ and set $X=G^{E_s}$ for the
spatial links. Let $K$ on $L^2(X)$ have kernel
$\prod_{\ell\in E_s}w(U_\ell U_\ell'{}^{-1})$. At one link the spin-$h$
eigenvalue is $2I_{2h+1}(\beta)/\beta>0$, with multiplicity $(2h+1)^2$.
This follows from the character integral $I_{2h}-I_{2h+2}$ and the
Bessel recurrence. The trace is $w(1)=e^\beta$, by the absolutely
convergent character expansion at the identity. Thus the product
convolution is positive, injective and trace class. Its simultaneous
gauge invariance gives $[K,P_G]=0$, with $P_G$ the Haar average over
slice gauge transformations. The kernel of $M=P_G K P_G$ is equivalently

$$M(U',U)=\int\prod_y dV_y
 \prod_{y,\, d\in\{j,k\}}
 w\!\left(V_y U_d(y)V_{y+d}^{-1} U'_d(y)^{-1}\right).
$$

It is continuous
and strictly positive pointwise. Let $W_m$ be multiplication by the
spatial plaquette weight, with the fixed sign on the spatial plaquette
of the column for $m=1$. Each $W_m$ is bounded, boundedly invertible and
gauge invariant. Then $W_m^{1/2}M W_m^{1/2}$ is positive and trace class
and annihilates $\mathcal H_{\mathrm{phys}}^\perp$, where
$\mathcal H_{\mathrm{phys}}=P_GL^2(X)$. Its restriction is $T_m$, which
is injective there. This is the Wilson transfer construction with an
altered spatial multiplier (Lüscher 1977).

A cut flips either zero or two links of a spatial plaquette, so each
$W_m$ is invariant. Simultaneously flipping both kernel arguments leaves
$M$ invariant by centrality and cancellation of the two signs per
plaquette. Cuts commute with gauge averaging and with each other. The
strictly positive kernel gives a unique positive top eigenfunction.
Indeed the Rayleigh quotient improves on taking the absolute value of a
real sign-changing maximizer, while two linearly independent top
eigenfunctions would admit a sign-changing combination. Acting by a cut
preserves the norm and positivity of this eigenfunction, so its cut
eigenvalues are $+1$.

Place the temporal twist columns in the seam from $n_i-1$ to 0. In that
one step the signs on $(i,k)$ plaquettes of the column of normal $j$ are
obtained by replacing $U'_k(y)$ by $-U'_k(y)$ on the cut. The column of
normal $k$ acts on $U'_j$ in the same step. The $W_m^{1/2}$ factors are
invariant under these substitutions. Integrating the links in each step
gives the cyclic product of transfer kernels, with the last one replaced
by $T_m(S_k^{z_j}S_j^{z_k}U',U)$. Integration of the cyclic product is
the trace in <a href="#eq:twist" data-reference-type="eqref"
data-reference="eq:twist">[eq:twist]</a>. The diagonal formula also
holds at $n_i=1$ by the continuous, absolutely summable kernel expansion
of $K$ and gauge averaging. Restriction to $\mathcal H_{\mathrm{phys}}$
leaves the trace unchanged. ◻

</div>

Define the centre Fourier transform and average by

$$\widehat Z[f]=\frac18\sum_z(-1)^{f\cdot z} Z[z],
 \qquad \widehat Z=\widehat Z[0],\qquad R=Z/\widehat Z-1 .
$$

In direction $i$ put
$P_e=\tfrac14(1+(-1)^{e_j}S_j)(1+(-1)^{e_k}S_k)$, where $e=(f_k,f_j)$ in
spatial order $(j,k)$.
Equation <a href="#eq:twist" data-reference-type="eqref"
data-reference="eq:twist">[eq:twist]</a> gives

$$\widehat Z[f]=\tfrac12\sum_{m=0}^1(-1)^{f_i m}\mathop{\mathrm{Tr}}(P_eT_m^{n_i}).
$$

In particular $\widehat Z[f]\ge0$ whenever some
$f_i=0$. With $Y_m(t)=\mathop{\mathrm{Tr}}(P_0T_m^t)$ in direction $i$
and $t=n_i$, 

$$\widehat Z=\tfrac12(Y_0+Y_1),\qquad
 \rho_i=\frac{\widehat Z[\mathbf e_i]}{\widehat Z}=\frac{Y_0-Y_1}{Y_0+Y_1}\in[0,1].
$$

Here $\mathbf e_i$ is the $i$th unit twist vector.
Nonnegativity of its Fourier coefficient follows by taking time in a
different direction in <a href="#eq:proj" data-reference-type="eqref"
data-reference="eq:proj">[eq:proj]</a>. This is consistent with the
usual Fourier projection from temporal twists to electric flux (Forcrand
and Smekal 2002). If $z_i=0$,
<a href="#eq:twist" data-reference-type="eqref"
data-reference="eq:twist">[eq:twist]</a> gives $Z[z]\le Z$. For
$z=(1,1,1)$, dropping the cut insertion first gives
$Z[z]\le Z[\mathbf e_i]$, and reading that single twist along a
different time axis gives $Z[\mathbf e_i]\le Z$. Hence
$0<\widehat Z\le Z$ and $R\ge0$. This proof of the ordering includes the
triple twist. <span class="smallcaps">proved</span>. *Checked in the Day
2 and model twist reviews.*

# Ordinary doubling

<div id="lem:ordinary" class="lemma">

**Lemma 2** (Ordinary seed). *Let $n_0\ge1$, $C=147/5$, and
$\delta_s=-\log(97/98)$. Each row gives a bound for every integer
$M\ge n_0$. Hypotheses: the spatial slices are *square* periodic tori
$M\times M$ with $M\ge n_0$, and the coupling $\beta$ is fixed (the seed
bound is at that same $\beta$). No statement is made for rectangular
spatial tori, for $M<n_0$, or in infinite volume.*

<div class="center">

| *Seed hypothesis*                                       | *Resulting $m_M$ lower bound (strict)* |
|:--------------------------------------------------------|:---------------------------------------|
| *$\Delta(n_0)\le\epsilon_0\le\delta_s$, $\epsilon_0>0$* | *$n_0^{-1}\log[1/(C\epsilon_0)]$*      |
| *$\Delta(n_0)\le0.031$*                                 | *$(2n_0)^{-1}\log(500/147)$*           |
| *$\Delta(n_0)\le0.050$*                                 | *$(4n_0)^{-1}\log(500/147)$*           |

</div>

</div>

<span class="smallcaps">proved</span>. *Verification (model referees
R2/R3 for the ordinary argument and rational checks).*

<div class="proof">

*Proof.* At fixed section with time $t=n_i$, write $p_r=\lambda_r^t/Z$
and $P=\sum_r p_r^2=e^{-d_i}$. Thus $d_i\ge0$. Doubling time sends $p_r$
to $p_r^2/P$. The new purity $P'$ satisfies

$$1-P'=\frac{2\sum_{r<s}p_r^2p_s^2}{P^2}
 \le \frac{(1-P)^2}{2P^2}.
$$

Consequently
$d_i(D_i\mathbf n)\le F(d_i(\mathbf n))$, where

$$F(u)=-\log\bigl(1-(e^u-1)^2/2\bigr),\qquad
 0\le u<\log(1+\sqrt2).
$$

The function is increasing and convex on this
interval. In any direction pair the identity

$$d_i(D_j\mathbf n)=2d_i(\mathbf n)+d_j(D_i\mathbf n)-2d_j(\mathbf n)
$$

follows by commuting the two doublings.

On the path $(n,n,n)\to(2n,n,n)\to(2n,2n,n)\to(2n,2n,2n)$, denote the
directional defects by $x,y,z$ in order. Then $\Delta(n)=4x+2y+z$. At
the next scale the three defects are bounded above by

$$a=F(4x+2y+z),\quad b=F(4y+2z+a),\quad c=F(4z+2a+b).
$$

For $a$ the presquaring defect $d_1(n,2n,2n)$
is $z$ by permutation symmetry. For $b$,
<a href="#eq:rectangle" data-reference-type="eqref"
data-reference="eq:rectangle">[eq:rectangle]</a> gives
$d_2(4n,n,2n)\le 2z+a$ by applying it at $(2n,n,2n)$ and using the first
new defect bound $a$. For $c$ apply
<a href="#eq:rectangle" data-reference-type="eqref"
data-reference="eq:rectangle">[eq:rectangle]</a> at $(4n,2n,n)$,
bounding $d_3(4n,2n,n)=d_2(4n,n,2n)$ by $2z+a$ and $d_2(4n,2n,2n)$ by
$b$. These estimates imply
<a href="#eq:ordinarymap" data-reference-type="eqref"
data-reference="eq:ordinarymap">[eq:ordinarymap]</a>, on its domain. The
map as written in <a href="#eq:ordinarymap" data-reference-type="eqref"
data-reference="eq:ordinarymap">[eq:ordinarymap]</a> is looser than what
is actually proved: the argument gives $a\le F(z)$ and $b\le F(2z+a)$,
which are sharper because $z\le4x+2y+z$ and $2z+a\le 4y+2z+a$ by
monotonicity of $F$. The tighter map is the one used in the strict FF
construction below; the looser form is kept for simplicity and every
consequence drawn from it remains valid.

To pass to an intermediate integer size $n\le M\le2n$, the $\ell^p$
inequality gives $Z(v)\le Z(u)^{v/u}$ for $v\ge u$ in a single time
direction. Hence $B(\mathbf n)/|\mathbf n|$ decreases in each
coordinate. Comparing $(n,M,M)$ to $(n,n,n)$ and $(2n,M,M)$ to
$(2n,2n,2n)$ yields 

$$d_1(n,M,M)\le (M/2n)^2\Delta(n).
$$

Since
$p_0\ge P$ and $p_1\le1-p_0$ at time $n$ on the $M\times M$ slice,

$$e^{-nm_M}\le \frac{1-P}{P}=e^{d_1(n,M,M)}-1.
$$

For $u\le3/40$, the bounds $e^u-1\le u/(1-u)$ and
$-\log(1-v)\le v/(1-v)$ give $F(u)\le 3u^2/5$. If
$x,y,z\le\epsilon\le\delta_s$, the three arguments in
<a href="#eq:ordinarymap" data-reference-type="eqref"
data-reference="eq:ordinarymap">[eq:ordinarymap]</a> are at most
$7\epsilon\le3/40$. In fact each successive output is at most
$C\epsilon^2\le\epsilon$ since $C\delta_s<1/2$. Thus after $k$ steps
every defect is at most $\epsilon_k=C^{-1}(C\epsilon_0)^{2^k}$. At
$n=2^k n_0$ the right side of
<a href="#eq:gap" data-reference-type="eqref"
data-reference="eq:gap">[eq:gap]</a> is at most
$e^{7\epsilon_k}-1\le8\epsilon_k<(C\epsilon_0)^{2^k}$. This proves the
first row.

For the asymmetric bounds the monotone convex update
<a href="#eq:ordinarymap" data-reference-type="eqref"
data-reference="eq:ordinarymap">[eq:ordinarymap]</a> is bounded on
$4x+2y+z\le\delta$, $x,y,z\ge0$, by convex combinations of the vertex
updates. The vertex orbits start at $(\delta/4,0,0)$, $(0,\delta/2,0)$,
$(0,0,\delta)$ and the origin.
Appendix <a href="#app:arithmetic" data-reference-type="ref"
data-reference="app:arithmetic">10</a> gives the rational bounds. After
$J=1$ at $\delta=0.031$ or $J=2$ at $\delta=0.050$, all components are
at most $1/100$, so the symmetric argument applies from $2^J n_0$. On
prior intervals the same checks give $\Delta(n)\le0.050$, hence
<a href="#eq:gap" data-reference-type="eqref"
data-reference="eq:gap">[eq:gap]</a> implies $e^{-nm_M}<1/19$. This
yields the stated lower bound there as well. ◻

</div>

# Certified ordinary seeds

Use $c_0=2I_1(\beta)/\beta$ and denote by $Z_*$ the partition function
obtained with $w/c_0$ on every plaquette. On a given slice write $D$ for
the normalized electric convolution, diagonal in the physical spin
networks. Its eigenvalue on a network is the product over links of
$r_h=I_{2h+1}(\beta)/I_1(\beta)$. Write $W_*$ for multiplication by the
normalized spatial weight. The positive operator $A=D^{1/2}W_*D^{1/2}$
has the same nonzero spectrum as the normalized $T_0$. This follows from
the equality of nonzero spectra of the two products formed with
$D^{1/2}W_*^{1/2}$ and its adjoint. Thus
$Z_*(t,S)=\mathop{\mathrm{Tr}}A^t$ on a slice $S$ with time $t$.

## Enclosing the two moments

A finite orthogonal spin-network projection $P$ commuting with $D$ is
chosen sector by sector. Put $Q=1-P$ and write $H=PAP$, $X=PAQ$,
$C_Q=QAQ$, $Y=XX^*$. At side three the small-torus trace is enclosed via

$$\mathop{\mathrm{Tr}}A^3=\mathop{\mathrm{Tr}}H^3+3\mathop{\mathrm{Tr}}(HY)+3\mathop{\mathrm{Tr}}(C_QX^*X)+\mathop{\mathrm{Tr}}C_Q^3.
$$

At side four the corresponding exact identity is 

$$\begin{aligned}
 \mathop{\mathrm{Tr}}A^4={}&\mathop{\mathrm{Tr}}H^4+4\mathop{\mathrm{Tr}}(H^2Y)+2\mathop{\mathrm{Tr}}Y^2
  +4\mathop{\mathrm{Tr}}(HXC_QX^*)\\
 &+4\mathop{\mathrm{Tr}}(XC_Q^2X^*)+\mathop{\mathrm{Tr}}C_Q^4 .
\end{aligned}
$$

The finite block contains the vacuum, plaquette and
winding states, with additional finite networks as specified in the
calculation. The electric bound $r_{q/2}\le r_{1/2}^q$ follows from the
Bessel Turán inequality (Baricz 2010). It bounds weights of omitted
networks by their total doubled spin. Bounds on individual transition
rows and Cauchy–Schwarz give shell-wise upper bounds on $Y$ and the
mixed terms. A far-tail estimate uses the Araki–Lieb–Thirring trace
inequality (Araki 1990), for instance

$$\mathop{\mathrm{Tr}}(C_Q^p)\le\mathop{\mathrm{Tr}}\bigl((QDQ)^{p/2}(QW_*Q)^p(QDQ)^{p/2}\bigr)
 \quad (p\ge1)
$$

on the complementary space. Further bounds on moments
use the finite electric shells and magnetic majorants described in the
calculation records. Replacing a magnetic moment by one at $p\beta$
introduces the per-plaquette factor $c_0(p\beta)/c_0(\beta)^p$.
Suppression by electric weights must pay for its power in the slice
area.

For the larger cube a trial vector $v$ on its own spatial slice gives
$Z_*(2n,2n,2n)\ge (\langle v,Av\rangle/\langle v,v\rangle)^{2n}$. The
trial space includes plaquette products and, where used, larger discs
and recoupled plaquette pairs. A small-cube upper trace and a large-cube
lower Rayleigh quotient enter as

$$\Delta(n)\le8\log Z_*^{\rm up}(n,n,n)-\log Z_*^{\rm lo}(2n,2n,2n).
$$

All four flux sectors contribute to the small-cube upper bound. A single
neutral-sector trial is enough for the lower bound. The subtraction
yields the entire cubic defect, including all three seams. The
identities and inequalities above are
<span class="smallcaps">proved</span>. Model checks for their
implemented use are listed below.

## Values and arithmetic assumptions

<div id="tab:ordinary">

| $\beta$ | $n$ | Upper $\Delta(n)$ | Threshold  | Lower $m_M$ | Model review         |
|:-------:|:---:|:-----------------:|:----------:|:-----------:|:---------------------|
|  $1.0$  |  3  |    $0.0065411$    | $\delta_s$ |  $0.3996$   | R3, replay           |
| $1.465$ |  3  |   $0.04835283$    |  $0.050$   |   $0.102$   | R4, replay           |
|  $1.5$  |  3  |    $0.0341952$    |  $0.050$   |   $0.102$   | earlier version only |
|  $1.5$  |  4  |  $0.0390358186$   |  $0.050$   |   $0.076$   | R7, replay           |
| $1.508$ |  4  |  $0.0447458039$   |  $0.050$   |   $0.076$   | R8, replay           |

: <span class="smallcaps">certified under stated hypotheses</span>.
Upper bounds are rounded up and strict gap lower bounds are rounded
down. Each row applies at its listed coupling to every square spatial
side $M\ge n$.

</div>

The first two rows use integer/fraction intervals and the upward-rounded
electric kernel. They assume correct spin-network enumeration and kernel
implementation, including the compiler’s support for `FE_UPWARD` with
`-frounding-math -ffp-contract=off`. R3 and R4 repeated the relevant
computations in isolated copies on the same host. The third row is the
follow-up to R5’s review. Its mid-radius recoupling replaces a
postulated fixed radius by propagated binary64 error bounds and uses
rational estimates for omitted terms. The current row still depends on
the inherited kernels and tails, round-to-nearest, ordinary BLAS inner
products with error bound $\gamma_k=ku/(1-ku)$, $u=2^{-53}$, no Strassen
multiplication, and no overflow. R5 examined the earlier fixed-radius
version. The current arithmetic path has no full independent replay.

The side-four calculations split the complement into electric shells,
use a per-state magnetic bound and resolve the leading leakage rows.
They use outward-rounded integer endpoints for scalar combinations and
the same ordinary dot-product model for the strand contractions. The
small-torus bounds also use correctly rounded square roots and a cubic
magnetic tail with its inherited electric trace assumptions. Positive
reductions are inflated to cover their dot-product lengths and underflow
budget. R7 reproduced the trace and Rayleigh endpoints for $\beta=1.5$.
R8 reproduced the endpoints at $\beta=377/250$ and checked the orbit
reduction and the truncated-spin remainder. Each certificate assumes the
stated implementation and arithmetic model.

The entries at side four use the following small-log upper and large-log
lower endpoints, respectively: 

$$\begin{array}{c@{\quad}ll}
\beta=1.5 & 0.441969999048109439 & 3.49672417384940\\
\beta=1.508 & 0.454713180570951048 & 3.59295964067522 .
\end{array}
$$

The exact rational combination is $8$ times the first
endpoint minus the second. The margins under $0.050$ are at least
$0.0109641814$ and $0.0052541961$, respectively, under the same
hypotheses. The last two rows establish additional point values at side
four. Coverage of an interval of bare couplings would require a uniform
enclosure.

## Relation to the box inequality at one cutoff

<span class="smallcaps">proved</span> for the lattice comparison.
*Verification (documentary comparison with the October source and the
local reduction files).*

For a box of side $2n$ with time halved,
$2\log Z(n,2n,2n)-\log Z(2n,2n,2n)\le\Delta(n)$ by the interpolation in
Lemma <a href="#lem:ordinary" data-reference-type="ref"
data-reference="lem:ordinary">2</a>. This is the half-box defect on the
larger transverse slice. The cubic defect itself is the $X$ of the
earlier cubic criterion (“Curvature Observables, Dynamics, and
Conditional Confinement in Three-Dimensional Lattice Yang–Mills Theory”
2026, Props. 19.4–19.6). A row in
Table <a href="#tab:ordinary" data-reference-type="ref"
data-reference="tab:ordinary">1</a> therefore supplies a cutoff
inequality of the required lattice form. In the cutoff-trajectory
criterion, the side must be physically fixed, the grid and label must be
admissible, and a one-cutoff bound must leave room for a quantitative
cutoff tail (Section <a href="#sec:outlook" data-reference-type="ref"
data-reference="sec:outlook">7</a>).

# Flux-free doubling

The rotationally invariant input is $\widehat Z$. At fixed time it is
the half-sum of two neutral traces with different magnetic backgrounds.
Restricting only $T_0$ to its neutral sector would pick out a time
direction. (Notation: here $\widehat Z$ denotes the centre average
defined in <a href="#eq:proj" data-reference-type="eqref"
data-reference="eq:proj">[eq:proj]</a>; in the symbol $\widehat Z$ also
denotes the normalized $Z/c_0^{3V}$, a different object.) Define
$\widehat d_i$ and $\widehat\Delta$ by replacing $B$ in
<a href="#eq:defect" data-reference-type="eqref"
data-reference="eq:defect">[eq:defect]</a> by
$\widehat B=\log\widehat Z$. The block imbalance $\rho_i$ of
<a href="#eq:rho" data-reference-type="eqref"
data-reference="eq:rho">[eq:rho]</a> governs the departure from ordinary
purity. We use 

$$\mathcal L(r)=\log(1+r^2),\quad
 v(s,r)=\max\{(1+r^2)e^s-1,0\},\quad
 G(s,r)=-\log(1-v(s,r)^2)
$$

for $0\le r\le1$ and $v<1$. Both $G$ and $v$
increase weakly in each argument. The positive part allows interval
upper bounds to be substituted without evaluating a negative impurity.
Set $\operatorname{cap}(r)=\min(1,r)$ for nonnegative weight bounds.

<div id="lem:block" class="lemma">

**Lemma 3** (Block purity and propagation). *At each box and direction
$i$, 

$$\begin{aligned}
 \widehat d_i&\ge-\mathcal L(\rho_i), &
 \widehat d_i(D_i\mathbf n)&\le G(\widehat d_i,\rho_i)
 \quad(v<1),\\
 \rho_i(D_j\mathbf n)&\le 2\rho_i(\mathbf n)^2 e^{\widehat d_j(\mathbf n)} &&(j\ne i).
\end{aligned}
$$

Consequently for $i\ne j$, 

$$\widehat d_i(D_j\mathbf n)
 \le 2\widehat d_i(\mathbf n)+\widehat d_j(D_i\mathbf n)
     +2\mathcal L(\rho_j(\mathbf n)).
$$

*

</div>

<span class="smallcaps">proved</span>. *Verification (model FF referee
and Day 2).*

<div class="proof">

*Proof.* In direction $i$, set $t=n_i$, $P_m=Y_m(2t)/Y_m(t)^2$,
$A_+=(1+\rho_i)^2$, $A_-=(1-\rho_i)^2$ and
$J=A_+P_0+A_-P_1=2e^{-\widehat d_i}$. Block purities are at most one, so
$\eta=1+\rho_i^2-e^{-\widehat d_i}\ge0$. This proves the first
inequality and, by <a href="#eq:rectangle" data-reference-type="eqref"
data-reference="eq:rectangle">[eq:rectangle]</a> for $\widehat B$, also
<a href="#eq:hatrectangle" data-reference-type="eqref"
data-reference="eq:hatrectangle">[eq:hatrectangle]</a>. The two block
fractions at the doubled time are $p=A_+P_0/J$ and $q=A_-P_1/J$. With
$P_m'$ the purity after doubling and
$\widehat d_i'=\widehat d_i(D_i\mathbf n)$, 

$$\begin{aligned}
 e^{-\widehat d_i'}&=2(p^2P_0'+q^2P_1')\\
 &\ge 1+(p-q)^2
   -\frac{A_+^2(1-P_0)^2+A_-^2(1-P_1)^2}{J^2}
 \ge 1-\eta^2e^{2\widehat d_i}.
\end{aligned}
$$

Here we applied the single-block purity estimate from
Lemma <a href="#lem:ordinary" data-reference-type="ref"
data-reference="lem:ordinary">2</a> and used
$A_+(1-P_0)+A_-(1-P_1)=2\eta$. Since
$\eta e^{\widehat d_i}=v(\widehat d_i,\rho_i)$ this proves the second
inequality. For $j\ne i$ the numerator $\widehat Z[\mathbf e_i]$ in the
reading along $j$ is half a sum of two positive block traces by
<a href="#eq:proj" data-reference-type="eqref"
data-reference="eq:proj">[eq:proj]</a>. After doubling $j$ it is at most
twice its square before doubling. Dividing by
$\widehat Z(D_j\mathbf n)=\widehat Z(\mathbf n)^2e^{-\widehat d_j(\mathbf n)}$
gives <a href="#eq:transverse" data-reference-type="eqref"
data-reference="eq:transverse">[eq:transverse]</a>. ◻

</div>

<div id="thm:FF" class="theorem">

**Theorem 4** (FF, permutation-symmetric bound). *Fix $n\ge1$ and take
$\widehat x,\widehat y,\widehat z$ on the ordinary three-step path at
scale $n$, using projected defects. Write $\rho(t\mid A,B)$ for the
imbalance in the direction of extent $t$ with transverse sides $A,B$.
The five seed weights and return cost are 

$$\begin{aligned}
 r_0&=\rho(n\mid n,n), & r_1&=\rho(n\mid n,2n), & r_2&=\rho(n\mid2n,2n),\\
 r_3&=\rho(2n\mid n,2n), & r_4&=\rho(2n\mid n,n), & R_2&=R(2n,2n,2n).
\end{aligned}
$$

Define the following upper bounds in order down the
rows. 

$$\begin{aligned}
 g_x&=G(\widehat x,r_0),\quad g_y=G(\widehat y,r_1), &
 a&=G(\widehat z,r_2),\\
 B_1&=2\widehat z+a+2\mathcal L(r_3), &
 r_b&=\operatorname{cap}(2r_2^2e^{g_y}),\\
 b&=G(B_1,r_b), &
 r_{c,2}&=\operatorname{cap}(2r_3^2e^{g_y}),\\
 C_1&=2B_1+b+2\mathcal L(r_{c,2}), &
 r_h&=\operatorname{cap}(2r_1^2e^{g_x}),\\
 h&=G(2\widehat y+g_y+2\mathcal L(r_4),r_h), &
 r_c&=\operatorname{cap}(2r_b^2e^h),\\
 c&=G(C_1,r_c).
\end{aligned}
$$

If all evaluations are in the domain of $G$, then

$$\Delta(2n)\le 4a+2b+c+8\log(1+R_2).
$$

If this right-hand side meets one of the ordinary
thresholds, the corresponding strict gap of
Lemma <a href="#lem:ordinary" data-reference-type="ref"
data-reference="lem:ordinary">2</a> holds for the full physical transfer
matrix for every $M\ge2n$. The FF inputs are functions of partition
functions on $(n,n,n)$, $(2n,n,n)$, $(2n,2n,n)$ and $(2n,2n,2n)$, up to
permutations.*

</div>

<span class="smallcaps">proved</span>. *Verification (two referees from
different model families: Claude Sonnet (, with corrections of
misprints) and GPT (); the tighter map re-derived in the Day 2 review.
The GPT referee notes that the positivity of $\widehat Z[111]$ cannot be
deduced from positive blocks alone and that extending purity to magnetic
doubling is wrong; the theorem uses neither).*

<div class="proof">

*Proof.* Permutation invariance of $\widehat Z$ gives
$\widehat d_1(n,2n,2n)=\widehat z$, so squaring in direction 1 gives the
bound $a$ for $\widehat d_1(2n,2n,2n)$. Apply
<a href="#eq:hatrectangle" data-reference-type="eqref"
data-reference="eq:hatrectangle">[eq:hatrectangle]</a> at $(2n,n,2n)$
with $i=2,j=1$ to get $\widehat d_2(4n,n,2n)\le B_1$. Its imbalance is
at most $r_b$ by <a href="#eq:transverse" data-reference-type="eqref"
data-reference="eq:transverse">[eq:transverse]</a> because
$\widehat d_1(2n,n,2n)\le g_y$ by squaring and permutation. Thus
$\widehat d_2(4n,2n,2n)\le b$.

The symmetry $\widehat d_3(4n,2n,n)=\widehat d_2(4n,n,2n)$ gives the
same bound $B_1$. Doubling direction 2 in
<a href="#eq:hatrectangle" data-reference-type="eqref"
data-reference="eq:hatrectangle">[eq:hatrectangle]</a> at $(4n,2n,n)$
then gives $\widehat d_3(4n,4n,n)\le C_1$, using
$\rho_2(4n,2n,n)\le r_{c,2}$ from
<a href="#eq:transverse" data-reference-type="eqref"
data-reference="eq:transverse">[eq:transverse]</a> at $(2n,2n,n)$. Its
perpendicular imbalance $\rho_3(4n,2n,n)$ is at most $r_b$ by
permutation of the preceding bound for $b$. To double direction 2 again
for this weight, bound
$\widehat d_2(4n,n,n)\le 2\widehat y+g_y+2\mathcal L(r_4)$ using
<a href="#eq:hatrectangle" data-reference-type="eqref"
data-reference="eq:hatrectangle">[eq:hatrectangle]</a> at $(2n,n,n)$.
Its weight is at most $r_h$ by
<a href="#eq:transverse" data-reference-type="eqref"
data-reference="eq:transverse">[eq:transverse]</a> at the same box,
since $\widehat d_1(2n,n,n)\le g_x$. Thus $\widehat d_2(4n,2n,n)\le h$
and $\rho_3(4n,4n,n)\le r_c$. Squaring direction 3 proves the bound $c$.

The telescope gives $\widehat\Delta(2n)\le4a+2b+c$.
Equation <a href="#eq:fourier" data-reference-type="eqref"
data-reference="eq:fourier">[eq:fourier]</a> implies

$$\Delta(2n)=\widehat\Delta(2n)+8\log(1+R_2)-\log(1+R(4n,4n,4n)).
$$

The
last logarithm is nonnegative, giving
<a href="#eq:FFbound" data-reference-type="eqref"
data-reference="eq:FFbound">[eq:FFbound]</a>. The return term includes a
comparison of the two magnetic backgrounds as well as electric sectors.
It lets us use the ordinary lemma for subsequent scales and for all
intermediate integer sides. ◻

</div>

## First small-torus FF calculation

At $n=2$ the input geometries are $2^3$, $4\times2\times2$,
$4\times4\times2$, and $4^3$. For the CFF2 calculation, the signed
traces on the smaller slices are formed from the four electric sectors
in each magnetic background. Their enclosures use an explicit
spin-network block with electric shells and a magnetic remainder. Some
of the bounds on the larger boxes follow by propagating the odd trace
$Q_{m,k}(t)=\mathop{\mathrm{Tr}}(P_{k,-}T_m^t)$ at fixed magnetic bit.
Here $P_{k,-}$ is the odd projector for a specified product of time-cut
insertions indexed by $k$. By positivity $Q_{m,k}(2t)\le Q_{m,k}(t)^2$.
From <a href="#eq:twist" data-reference-type="eqref"
data-reference="eq:twist">[eq:twist]</a> removing this insertion changes
the partition function by $2Q_{m,k}(t)$. Dividing by a positive lower
bound for the ordinary partition function gives an upper bound on the
relative elementary twist deficit in the periodic magnetic background.
Repeating the operation with the other time reading controls twists on
$4^3$. Several-twist bounds combine elementary deficits in the
applicable backgrounds. The analytic ingredients are
<span class="smallcaps">proved</span> (model twist and Day 2 reviews).
The arithmetic pipeline is subject to the binary64 contraction and tail
assumptions of the source records.

#### Geometry of the candidate.

The CFF2 aggregator reads both a direct $4^2$ Rayleigh calculation and
an inherited $8^2$ alternative for its ordinary $4^3$ lower endpoint. At
$\beta=1.5$ the direct log lower endpoint $0.87586105547950/2$ exceeds
$3.49672417384940/8$ from the $8^2$ run. The divisor two is required
because the side-four Rayleigh driver still prints eight times the log
quotient. The aggregator takes a maximum. Consequently the larger-slice
option can be omitted from this maximum at this coupling. The imported
sector ceilings refer to the small $4^3$ trace. This source comparison
identifies why a certificate using only tori with sides at most four is
possible in this row. The referee found that the final bound does not
depend on this choice (see below).

#### CFF2 result at $\beta=1.5$.

At $\beta=1.5$ the flux-free (strict) map gives

$$\Delta(4)\le 0.013779427
$$

(<span class="smallcaps">certified under
stated hypotheses</span>), using only tori of side at most four: $2^3$,
$4\times2\times2$, $4\times4\times2$ and $4^3$. This bound lies below
the asymmetric thresholds $0.031$ and $0.050$, with margins
$0.017220573$ and $0.036220573$ (rounded down). It does *not* lie below
the symmetric threshold $\delta_s=-\log(97/98)\approx0.0102565$. No
Monte Carlo datum enters the upper bound. The binding ingredients are
the traces on the $2\times2$ and $2\times4$ slices and the Rayleigh
lower bound on the $4^2$ slice at time $4$. The $8^3$ torus and the
ordinary $4^3$ ceiling are not binding: omitting them leaves the result
identical to twelve digits. For comparison, the ordinary certificate at
the same coupling gives $\Delta(4)\le0.0390358186$ and uses $8^3$. The
certificate holds at this single coupling only.

*Hypotheses and review.* The result assumes the SU(2) twist–trace
identity (<span class="smallcaps">proved</span>, Day 2 review), the
strict FF theorem (two model referees, from different families), the
strands engine and the `double8` Rayleigh code, which have not been
independently reviewed, and binary64 BLAS without Strassen. Review
status: one model referee (Claude Sonnet 5.5), no human review. The
referee rebuilt the chain from scratch in exact and 80-digit arithmetic
(), reproducing the aggregator to the ninth decimal, and a rerun of the
CFF2 trace computation at $\beta=1.5$ coincides byte for byte with the
stored logs. Monte Carlo checks
(<span class="smallcaps">numerical</span>) of
$\mathop{\mathrm{Tr}}T_0^2$ on $2^3$, of $Z_{444}$ and of the twist
ratios on the $222$ and $422$ tori lie within the certified intervals.

*A resolution-limit remark.* The central Monte Carlo value of $r_2$ lies
above its certified ceiling ($9.46\times10^{-7}$ at $\beta=1.5$). This
is not a contradiction: the ceiling follows from
$\mathop{\mathrm{Tr}}X^2\le(\mathop{\mathrm{Tr}}X)^2$ with transverse
time, while the Monte Carlo estimate of the corresponding quantity,
$-0.016\pm0.03$, has no resolution below about $10^{-2}$
(<span class="smallcaps">numerical</span>).

#### Earlier attempt at $\beta=1.75$.

The first projected bound (CFF3) gave $\Delta(4)\le0.130918744$
(<span class="smallcaps">certified under stated hypotheses</span>),
above both thresholds; it is superseded by
Section <a href="#sec:grid" data-reference-type="ref"
data-reference="sec:grid">5.2</a>.

CFF2 was the project’s first certificate for this geometry; it did not
reach $\delta_s$. Model checks of identities, sector aggregation and
selected contractions are recorded in . The Monte Carlo comparisons in
carry statistical errors, including the error of the return term. The
reported percentiles propagate an assumed noise model through a
nonlinear map. They provide numerical diagnostics with the
interpretation recorded by Day 2.

## Flux-free certificates on a grid of couplings

The CFF3 attempt at $\beta=1.75$ failed to reach any threshold. Its
bottleneck was the upper bound on the $P_{422}$ trace on the $2\times2$
slice. The later stage CFF4 replaces it by a projection of the strand
transfer matrix onto the complete neutral basis up to electric energy
$8$, with a Temple-type eigenvalue bound, a magnetic remainder radius
and an electric tail $r_1^{10}$ (or the refined tail $\alpha$). Two
extensions (CFB, E10) apply the same pipeline at further couplings, the
latter with neutral energies up to $10$ and a refined tail at
$\beta=1.8$. All bounds are for $\Delta(4)$ through the strict FF map of
Theorem <a href="#thm:FF" data-reference-type="ref"
data-reference="thm:FF">4</a> (which needs only tori of side at most
four) and use directed rounding: upper bounds are rounded up and margins
down. Table <a href="#tab:grid" data-reference-type="ref"
data-reference="tab:grid">2</a> lists the results
(<span class="smallcaps">certified under stated hypotheses</span>).

<div id="tab:grid">

| $\beta$ | bound on $\Delta(4)$  | thresholds met                  | source and review                                           |
|:--------|:----------------------|:--------------------------------|:------------------------------------------------------------|
| $1.50$  | $0.008817$            | $\delta_s,0.031,0.050$          | CFF4; GPT referee, replayed                                 |
| $1.55$  | $0.002740$            | $\delta_s,0.031,0.050$          | CFB; static GPT, rational map recomputed by DeepSeek        |
| $1.60$  | $0.004795$            | $\delta_s,0.031,0.050$          | CFB; same                                                   |
| $1.65$  | $0.008483$            | $\delta_s,0.031,0.050$          | CFB; same                                                   |
| $1.70$  | $0.015231$            | $0.031,0.050$                   | CFB; same                                                   |
| $1.75$  | $0.026727$            | $0.031,0.050$                   | E10, recomputed by DeepSeek (CFF4: $0.028140$, GPT referee) |
| $1.80$  | $0.049415$            | $0.050$ only, margin $0.000585$ | E10 with refined tail; static GPT, recomputed by DeepSeek   |
| $1.85$  | $0.103901$            | none                            | E10; static GPT, recomputed by DeepSeek                     |
| $1.90$  | $0.236667$            | none                            | E10; static GPT, recomputed by DeepSeek                     |
| $2.00$  | outside domain of $G$ | –                               | E10                                                         |

: Strict FF upper bounds for $\Delta(4)$ at single couplings
(<span class="smallcaps">certified under stated hypotheses</span>).
Thresholds: $\delta_s\approx0.0102565$ (symmetric), $0.031$ and $0.050$
(asymmetric). The CFF4 bound at $\beta=1.5$ is $0.008817$ (with the
refined tail $\alpha$, $0.008546$). “Static” means a model reading of
the code and logs without re-running the computation.

</div>

*Review status.* The CFF4 values at $\beta=1.5$ and $1.75$ were checked
by a GPT-family referee (code audit, rational re-evaluation of the FF
map from the delivered logs, replay of both runs on the compute host,
and a proof of the margin to $\delta_s$ at $\beta=1.5$ from five terms
of the logarithm series). The CFB rows at $1.55$–$1.70$ were read
statically by a GPT-family model, and a DeepSeek session re-evaluated
the FF map from the printed log inputs in exact rational arithmetic; it
reproduced all nine CFB rows to better than $9\times10^{-9}$, always
from above, with differences consistent with the nine-decimal printing
of the inputs. That check does not cover the ingredient kernels. The E10
rows at $1.75$–$1.90$, and in particular the refined electric tail that
decides $\beta=1.8$, had a static GPT review of the core and the tail; a
DeepSeek session then recomputed the FF map from the E10 logs in
rational arithmetic (14 of 14 rows inside the rounding window),
recomputed the refined Bessel tails, confirmed interval containment, and
recounted the neutral basis (505 states up to $E=10$) with an
independent enumerator (). The $\beta=1.8$ row has a margin of
$5.9\times10^{-4}$ below $0.050$ and rests on one refinement step, so it
should be regarded as the most fragile entry. No human has reviewed any
of these results, and a replay on the same host tests reproducibility
only.

*Hypotheses.* All rows share (i) the SU(2) twist–trace identity
(<span class="smallcaps">proved</span>, two reviews), (ii) the strict FF
theorem (<span class="smallcaps">proved</span>, two model referees, see
below), (iii) the `strands` engine with Clebsch–Gordan enclosures by
declared radii, adapted to the $2\times2$ and $4\times2$ geometries by
string substitution in the source (, ; the assertions check that the
substitution happened, not that the engine is correct on those
geometries), together with the `double8` Rayleigh code, and (iv)
binary64 BLAS with ordinary inner products, no Strassen and no overflow
or unaccounted underflow. Items (iii) and (iv), including the
string-substituted geometries and `double8`, have not been independently
reviewed.

*What the certificates do not say.* Each row holds at its own coupling.
The coupling dependence is not controlled: the elementary bound
$0\le\partial_\beta\log Z_L\le3L^3$ gives
$|\partial_\beta\Delta(4)|\le1536$
(<span class="smallcaps">proved</span>), which extends the $\beta=1.5$
certificate below $\delta_s$ only to $[1.5,1.5000009]$. A continuous
band therefore remains open; a certificate on a band would need interval
enclosures in $\beta$ for the whole pipeline, or a bound on $\Delta'(4)$
that exploits cancellations between volumes. At $\beta=1.85$ and $1.9$
the strict FF map exceeds both asymmetric thresholds, and at $\beta=2.0$
the quantity $\widehat z$ puts the map outside its domain. This is a
limitation of this method at these couplings, not evidence that the gap
fails there. The Monte Carlo values of the strict FF defect
(<span class="smallcaps">numerical</span>) lie below the certified
bounds at the couplings where they exist.

# The torelon obstruction

<div id="prop:nogo" class="proposition">

**Proposition 5** (Necessary spectral inequality). *At fixed spatial
section $S$ let $E_j(S)=-\log(\lambda_j/\lambda_0)$ and
$N_S(t)=\sum_{j\ge1}e^{-tE_j(S)}$. Put $S_1=n\times n$,
$S_2=2n\times n$, and $S_3=2n\times2n$. Then

$$\Delta(n)\ge 4\log(1+N_{S_1}(n))
             +2\log(1+N_{S_2}(n))+\log(1+N_{S_3}(n)).
$$

In particular, if $E_T(n)$ is the bottom
excitation energy in either axial flux sector on $S_1$ and $E'_T(n)$ the
bottom in the short winding sector on $S_2$, then

$$\Delta(n)\ge4\log(1+2e^{-nE_T(n)})+2\log(1+e^{-nE'_T(n)}).
$$

*

</div>

<span class="smallcaps">proved</span>. *Verification (model no-go
referee under positive trace-class transfer, verified for Wilson here in
Theorem <a href="#thm:twist" data-reference-type="ref"
data-reference="thm:twist">1</a>).*

<div class="proof">

*Proof.* For section $S$, the directional defect at time $t$ is

$$d_S(t)=2\log(1+N_S(t))-\log(1+N_S(2t)).
$$

Since $N_S(2t)\le N_S(t)$,
this is at least $\log(1+N_S(t))$. Telescoping along the three sections
gives <a href="#eq:entropy" data-reference-type="eqref"
data-reference="eq:entropy">[eq:entropy]</a>. The character of a
fundamental loop winding around a spatial cycle is odd under that cut
and even under the other cut. Multiplying the positive vacuum by this
character gives a nonzero vector in the corresponding sector. The top
eigenvalue of the compact positive transfer restricted to each such
sector is attained. On $S_1$ the two axial sectors are orthogonal and
have equal spectra by rotation. The short axial sector on $S_2$ supplies
at least one more Boltzmann weight. Keeping these terms proves
<a href="#eq:torelon" data-reference-type="eqref"
data-reference="eq:torelon">[eq:torelon]</a>. ◻

</div>

There is an alternative necessary inequality using no effective string
input. On $S_1$ denote by $Z_{mathrm{el}=0}$ the untwisted-magnetic
trace projected to electric sector zero. The vacuum Boltzmann weight is
at most $Z_{mathrm{el}=0}/Z$, and the purity is at most the normalized
vacuum weight. Thus 

$$x\ge -\log(Z_{\mathrm{el}=0}/Z),\qquad
 Z_{\mathrm{el}=0}=\tfrac14\sum_{z:,z_i=0} Z[z]
$$

with time $i$. This
bounds the seed from below by a finite-volume twist ratio. Also
<a href="#eq:entropy" data-reference-type="eqref"
data-reference="eq:entropy">[eq:entropy]</a> gives
$nm_n\ge\log(\mu/(e^{\delta/4}-1))$ for a seed $\Delta(n)\le\delta$ and
first excited level of multiplicity $\mu$. For $\delta=0.031$ the lower
bound is greater than $4.856$ for $\mu=1$, and greater than $5.54$ for
$\mu=2$. These are single-section necessary bounds.
<span class="smallcaps">proved</span>. *Checked in the model no-go and
Day 2 reviews.*

## Effective string estimate and referee corrections

<span class="smallcaps">numerical</span>. *Verification (model no-go
referee, including a recomputation of the model thresholds).*

Let $a$ be the lattice spacing, $\sigma$ the string tension,
$s=na\sqrt\sigma$ and $t=n/\beta$. The model uses a winding ground state
with $nE_T=s^2\sqrt{1-\pi/(3s^2)}$, in the convention that $E_T$ is
dimensionless. Identifying the short-rectangle energy with the square
energy gives the axial ground-state estimate. The referee tested
additional contributions from transverse momenta and phonon levels. Its
report also discusses the diagonal flux sector, whose treatment requires
a separate spectral estimate. The accompanying script reproduces the
tabulated thresholds with the optional diagonal estimate disabled. The
model omits interactions among strings. Neither a controlled upper bound
on the actual winding energies in these boxes nor a rigorous
interpolation for $a\sqrt\sigma$ is supplied by these inputs. The
conversion uses the scale of Teper’s [string-tension fit,
Eq. (65)](https://arxiv.org/pdf/hep-lat/9804008).

<div id="tab:obstr">

|            |                     |        |                        |        |
|:-----------|:-------------------:|:------:|:----------------------:|:------:|
| $\delta$   | Axial ground states |        | With additional states |        |
|            |        $s_*$        | $t_*$  |         $s_*$          | $t_*$  |
| $\delta_s$ |       $2.725$       | $2.04$ |        $2.787$         | $2.09$ |
| $0.031$    |       $2.514$       | $1.88$ |        $2.571$         | $1.92$ |
| $0.050$    |       $2.417$       | $1.81$ |        $2.471$         | $1.85$ |

: <span class="smallcaps">numerical</span> crossover locations reported
in the model referee’s no-go table. The $t$ columns use
$\beta a\sqrt\sigma\simeq1.34$ as a continuum conversion. Digits show
numerical resolution of the estimates. The physical model error is
unquantified.

</div>

For $\delta=0.031$ this suggests $t\gtrsim1.9$ as a necessary size
within the model. The referee corrected the integer size suggested by
the original estimate at $\beta=5$ to $n\ge9$ in the numerical
conversion, since the inferred continuous lower endpoint already
exceeded eight before the extra states. The reported winding
contribution is about $19$–$41\%$ of the Monte Carlo defect at
$t=1.0$–$1.5$. At $t\ge1.6$ the Monte Carlo uncertainties exceed the
estimated lower contribution. This is compatible with a change near
$t\simeq1.5$–$2$ and leaves its cause unresolved. The obstruction is
quantitative and concerns the smallness of this particular ordinary
seed.

## Thermal units

<span class="smallcaps">numerical</span>. *Verification (local
thermal-scale study, pending independent review).*

For physical base side $\ell=na$ and critical temperature $T_c$ defined
in the infinite spatial area limit,

$$\ell T_c=(\ell\sqrt\sigma)(T_c/\sqrt\sigma)=n/N_{t,c}.
$$

The
thermal-scale study takes $s_*\simeq2.5$ as the ordinary reference at
$\delta=0.031$ and $s_*\simeq1.9$ as the tighter FF reference at
$\delta=0.050$. The latter comes from the $n=2$ numerical scan near
$\beta\simeq2.1$, with $s$ approximately $1.9$–$1.95$ and substantial
uncertainty from the projected defects. In the FF convention $\ell$ is
the input base side. The ordinary seed produced by FF has side $2\ell$.
Mapping both reference values to the interpolated thermal scales at
$\beta=4$ and $5$ gives

<div class="center">

| Reference |  $\ell_*T_c$ at $\beta=4$   |  $\ell_*T_c$ at $\beta=5$   |
|:----------|:---------------------------:|:---------------------------:|
| Ordinary  | $2.58\ (2.03\text{--}3.06)$ | $2.64\ (2.00\text{--}2.68)$ |
| FF base   | $1.96\ (1.54\text{--}2.33)$ | $2.00\ (1.51\text{--}2.04)$ |

</div>

Parentheses give the integer thermal-time bracketing ranges with the
quoted scale variation. The interpolation uses critical couplings from
[Liddle–Teper, Table 1](https://arxiv.org/pdf/0803.2128) and [von Smekal
et al., Table 1](https://arxiv.org/pdf/0908.4030). These estimates
motivate the approximate lengths $2.6/T_c$ and $2.0/T_c$. Their
comparison uses different criteria and couplings. It is a numerical
conversion with uncertain transport between couplings. Using a continuum
thermal scale changes the reference lengths to about $2.81/T_c$ and
$2.14/T_c$ in the same dimensionless comparison.

A separate ideal gas of glueballs and winding strings gives scalar model
roots in string units of $2.714$ (ordinary, $\delta=0.031$) and $1.929$
(neutral, $\delta=0.050$). The latter projects out odd total electric
flux, so pairs of torelons in the same flux class still contribute. The
exact FF map also charges for magnetic imbalance and the return to the
full trace. Finite-temperature confinement and smallness of the seed
test different spectral quantities. For example, on the confined side at
$\beta=4,n=4$ the reported Monte Carlo ordinary defect is $2.631(66)$,
well above the target $0.050$ at the quoted statistical resolution.

# Outlook

The Sussman–Alpöge comparison isolates two open inputs along its
admissible Wilson trajectory. Use $a_K=L^{-K}$ and $\beta_K=L^K b$, with
an admitted blocking factor $L$ and fixed label $b>0$. For fixed allowed
physical side $\ell_0=2L^j$, define the half-box defect

$$e_K(b,\ell_0)=2\log Z_K(\ell_0/2,\ell_0,\ell_0;b)-
                    \log Z_K(\ell_0,\ell_0,\ell_0;b).
$$

Both boxes use
the same section and bare coupling at a given cutoff.

#### First input.

<span class="smallcaps">conjecture</span> (open hypothesis in the
source). Establish <span class="upright">(Hess)</span> for the
interacting fluctuation functional appearing in the RG comparison. The
stated hypothesis contains coercivity of the full Hessian, weighted
bounds on its blocks, a uniform gradient bound, and compatibility of
restriction and boundary regularization between a box and its periodic
cover. The constants must be uniform in the specified backgrounds and
levels and satisfy the stated error budget. The project audit identifies
a proof of coercivity for the Gaussian quadratic part and leaves this
interacting estimate open. *Documentary audit only, with independent
review pending.*

#### Second input.

<span class="smallcaps">conjecture</span>. At one admissible physical
scale and label, establish $e_\infty(b,\ell_0)<0.069$. Equivalently
under the first input and the comparison hypotheses, establish
$e_{K_1}(b,\ell_0)<0.069-Q_{K_1}$ at one sufficiently late admitted
cutoff. A side on the order of $2/T_c$ is a numerical target for where
to look. It comes from the FF reference and offers no quantitative
prediction for the ordinary half-box criterion. The physical side must
also fit the prescribed geometry. *Independent review of the project
reduction and thermal diagnostics is pending.*

#### Conditional transfer across cutoffs.

The reported two-cutoff comparison removes a reference term proportional
to physical volume. The volumes in $e_K$ cancel that term. Under
<span class="upright">(Hess)</span> and the construction hypotheses,
BM(5) gives $|e_{K+1}-e_K|\le C L^{-K/10}$ and
$|e_K-e_\infty|\le Q_K=\sum_{k\ge K}CL^{-k/10}$ for $K$ beyond its
stated threshold. A one-cutoff bound with room for this tail persists at
later cutoffs and can be used with the BI propagation. This is a
<span class="smallcaps">proved</span> implication conditional on the
cited comparison in the provisional manuscript (“Curvature Observables,
Dynamics, and Conditional Confinement in Three-Dimensional Lattice
Yang–Mills Theory” 2026, Prop. 19.18 and BM(5)). *Checked against the
TeX source.* Applying the mechanism to FF additionally needs the twist
classes required by the projection and positive lower bounds for the
projected denominators. The comparison admits only certain twisted
rectangles. No such complete FF comparison is established here.

#### An alternative formulation at the same physical size.

A short-time bound on the vacuum-subtracted trace and a section-gap
bound control the ordinary seed. In physical units let $m_S$ be a gap
lower bound and $N_S(u)$ the corresponding vacuum-subtracted trace. For
$0<s<\tau$ at admissible times, 

$$N_S(\tau)\le e^{-(\tau-s)m_S}N_S(s)
     \le e^{-(\tau-s)m_S}(e^{d_S(s)}-1).
$$

The second inequality follows
from Proposition <a href="#prop:nogo" data-reference-type="ref"
data-reference="prop:nogo">5</a>’s proof. An upper bound for $d_S(s)$
can therefore be imported from the two-cutoff comparison for suitable
boxes, with its hypotheses. The remaining estimate at that physical
scale must control the gap strongly enough to make this bound small.
Without a short-time bound, the gap alone leaves the multiplicities
unrestricted. For the cubic criterion a sufficient condition is
$14\log(1+\epsilon)\le\delta$ with $N_S(\ell)\le\epsilon$ on each of the
three section shapes at base time $\ell$. For the half-box criterion one
can use only its own section and the bound $2\log(1+N_S(\ell_0/2))$.
These are <span class="smallcaps">proved</span> sufficiency statements
from the elementary trace inequalities (project reduction, pending
independent review). The fixed-coupling bounds in
Table <a href="#tab:ordinary" data-reference-type="ref"
data-reference="tab:ordinary">1</a> give no uniform estimate along the
ultraviolet trajectory. A continuum gap also requires a limit
construction that carries the spectral or correlation bound to the
physical continuum theory.

# An induction programme in the coupling

The certificates of
Section <a href="#sec:grid" data-reference-type="ref"
data-reference="sec:grid">5.2</a> cover single couplings in a short
window. A gap for every $\beta$ needs a mechanism that carries a seed to
arbitrarily weak coupling. This section states one as a conditional
theorem and collects the evidence for its key hypothesis. Everything
below the theorem is labelled; none of the evidence is a proof. All
items in this section are unreviewed by a human, and the numerical items
are unreviewed by any referee unless stated.

## The conditional theorem

Write $\Delta(N;\beta)=8\log Z_N(\beta)-\log Z_{2N}(\beta)$ for the
cubic defect on $N^3$ tori and fix a doubling threshold $\delta>0$ (for
instance $\delta=\delta_s$). Let $\phi:[\beta_0,\infty)\to\mathbb R$ be
continuous and strictly increasing with $\phi(\beta)\ge\beta+\eta$ for
some $\eta>0$, and set $I_0=[\beta_0,\phi(\beta_0))$. Let
$n:I_0\to\mathbb N$ be piecewise constant with finitely many pieces, and
let $\varepsilon_k\ge0$ with $S=\sum_k\varepsilon_k<\infty$. For
$b\in I_0$ put $\beta_k=\phi^k(b)$ and $N_k=2^kn(b)$.

-   (base) $\Delta(n(b);b)\le\delta-S$ for every $b\in I_0$.

-   (one-sided step)
    $\Delta(2N_k;\beta_{k+1})-\Delta(N_k;\beta_k)\le\varepsilon_k$ for
    every $b\in I_0$ and $k\ge0$.

-   (doubling) $\Delta(N;\beta)\le\delta$ implies a gap bound, uniform
    in the volume, at that $\beta$
    (Lemma <a href="#lem:ordinary" data-reference-type="ref"
    data-reference="lem:ordinary">2</a>).

<div id="prop:induction" class="proposition">

**Proposition 6** (Conditional induction). *Under H1–H3, for every
$\beta\ge\beta_0$ the transfer matrix of three-dimensional Wilson
$SU(2)$ has a gap bounded below uniformly in the spatial volume.*

</div>

<span class="smallcaps">proved</span>. *Verification (logic only;
written in , not reviewed by a different model).*

<div class="proof">

*Proof.* Continuity, strict monotonicity and $\phi(\beta)\ge\beta+\eta$
give a unique decomposition $\beta=\phi^k(b)$ with $b\in I_0$. By H1 and
H2,
$\Delta(N_k;\beta_k)\le\Delta(n(b);b)+\sum_{j<k}\varepsilon_j\le\delta$.
Apply H3 at $\beta_k=\beta$. The side $N_k$ is attached to $\beta$
through $b$, and the conclusion is at that single coupling. ◻

</div>

Three remarks fix the content. First, the identity
$\Delta(2N_k;\beta_{k+1})-\Delta(N_k;\beta_k)=E_k$ is trivial once $E_k$
is defined as the left side; the entire content lies in an upper bound
on $E_k$. The map $\phi$ must be fixed in advance and independent of the
defects, otherwise the argument is circular. Second, only the one-sided
bound is needed. Third, the physical content of H2 is a statement at
fixed physical box $\ell=Na$: the extensive part of $\log Z$ cancels in
$E_k$, and what remains is a finite-size difference of local
observables, which one expects to be $O(N^{-p})$ with $p=1$ if the
additive constant in $\phi(\beta)=2\beta+c+O(1/\beta)$ is known only to
$O(1)$ and $p=2$ if it is exact
(<span class="smallcaps">conjecture</span>, dimensional analysis in ).
The asymmetric thresholds $0.031$ and $0.050$ would require the
induction for the three anisotropic defects of the telescope, with three
steps.

#### Status of H1.

The certificates of Table <a href="#tab:grid" data-reference-type="ref"
data-reference="tab:grid">2</a> give $\Delta(4;\beta)\le\delta_s$ at
$\beta=1.5,\ldots,1.65$, but H1 asks for the bound $\delta-S$ on a whole
band $I_0$, which is of order $[\beta_0,2\beta_0+c)$ if
$\phi(\beta)=2\beta+c$. The bounds are available only at points, the
Lipschitz estimate $1536$ covers a width of $10^{-6}$, and the margins
below $\delta_s$ are at most $0.0075$. With the elementary Lipschitz
constant $24N^3=1536$ at $N=4$ (the same constant as above) and margins
of at most $0.0075$, consecutive points would have to be spaced by less
than $2\cdot0.0075/1536\approx10^{-5}$, that is, of the order of $10^5$
points per unit of $\beta$ for a continuous band. H1 is therefore
<span class="smallcaps">conjecture</span> on a band and
<span class="smallcaps">certified under stated hypotheses</span> only at
the listed points.

## Evidence on H2

None of the following proves H2. They show where its sign and size may
come from, and where it fails.

#### Gaussian model (<span class="smallcaps">numerical</span>).

For the zero-flux Maxwell Gaussian model with $\beta_{k+1}=2\beta_k$,
the step is computed exactly as a product over momenta in double
precision: $E_n=-1.154,-0.429,-0.0757,-0.0173,-0.0042$ for
$n=2,4,8,16,32$ and $n^2E_n\to-4.313$. This is a lattice Casimir energy
of an anisotropic geometry. The sign is negative and the decay is
$n^{-2}$, which would make $\sum\varepsilon_k$ finite with room to
spare. The model is abelian and Gaussian.

#### Perturbative $SU(2)$ (<span class="smallcaps">numerical</span>, one-loop hypotheses).

Under the one-loop hypotheses (flat saddle, flat measure, Gaussian
determinants), the same Casimir coefficient for $SU(2)$ is $C=-6.84$ ().
A first recomputation by a DeepSeek session gave about $-3.0$ (); its
reconciliation note traces this to a wrong operator weight on the
charged contribution and confirms $-6.84$. The sign is therefore
negative in all calculations. The constant mode of the torus contributes
a non-analytic correction $+1.93\,\lambda^{1/4}$ with
$\lambda=g^2\ell=4n/\beta$ (), which weakens the negative step; the
total remains negative while $\lambda\lesssim0.1$.

#### Monte Carlo for $SU(2)$ (<span class="smallcaps">numerical</span>).

In the first step from $n=2$ to $4$ is negative for both scales studied;
including the uncertainty of the scale setting, the sign is robust
(about $4\sigma$) at the smaller scale and not established at the larger
one. The additive constant $c$ in $\phi(\beta)=2\beta+c$ is not
determined: a direct scan (, $n=2,3,4$, $\beta$ up to $40$) gives
$E_2\approx-1.8$ (from $-1.35$ to $-1.84$ across fit models) and agrees
with the perturbative $-1.967$ within about $10$–$30\%$, but $E_3$ and
$E_4$ were not measured, so $c^*$ is not fixed this way. (An apparent
discrepancy in $C$, $-6.84$ versus about $-3.0$, was traced to an error
in the independent recomputation, ; $C=-6.84$ stands.) A mismatch of $c$
adds a term of relative size $3.5(c-c^*)/\beta$ that can reverse the
sign at moderate $\beta$.

#### Exact $Z_2$ gauge theory (<span class="smallcaps">numerical</span>, exact enumeration).

In three dimensions the $Z_2$ defect can be computed exactly on small
tori. The step from $\xi$ to $\xi/2$ in the correlation length is
negative only for $\ell/\xi\gtrsim4$, and positive below (). Hence H2,
if true, holds only in large boxes. The seeds sit at
$\ell m\approx9$–$12$ in this sense, which is within the favourable
range, but the statement of H2 would have to be formulated for such
boxes.

#### Spectral large-box theory (<span class="smallcaps">conjecture</span> with <span class="smallcaps">proved</span> pieces).

Under positive trace class transfer with simple vacuum,
$\Delta=\sum_iw_id_i$ with $d_i=2\log Q_i(\ell)-\log Q_i(2\ell)$ and
$Q_i=1+\sum_jg_je^{-tE_j}$ over the three slice shapes (). A free
dispersion favours $E<0$; the sign of the correction to the glueball
mass in $SU(2)$ is open. The gas model reproduces the sign of the first
Monte Carlo step at two sizes and underestimates its size.

## The upper part: reduction to a Hessian lemma

For the regime of weak coupling the programme reduces H2 to a lemma of
type (Hess) from the Sussman–Alpöge manuscript (“Curvature Observables,
Dynamics, and Conditional Confinement in Three-Dimensional Lattice
Yang–Mills Theory” 2026), as isolated in
Section <a href="#sec:outlook" data-reference-type="ref"
data-reference="sec:outlook">7</a>. In and (unreviewed) the Gaussian
part is shown positive on fibres at fixed block field. At the trivial
background and on the linear section the central mode drops out, the
deviation of the Hessian from its value at zero satisfies
$|(D^2S(B)-D^2S(0))[v,v]|\le64\rho\beta^{-1/2}\|v\|_2^2$, and the
coercivity margin is uniform in the volume for $\lambda\le8/129^2$
(<span class="smallcaps">proved</span> in the project note, *not
reviewed*). The corresponding estimate for the nonlinear chart and for
the full interacting density remains open, so (Hess) is not established
even at small $\lambda$.

## What is open: the crossover

The pieces fit together only if H2 holds across the range of
$\lambda=g^2\ell$ from the weak-coupling regime, where the perturbative
sign is negative (up to $\lambda\sim0.1$), to the strong-coupling side
of the seeds ($\lambda$ of order $5$ or larger), where the finite-size
correction is governed by the confining theory. For $\lambda$ between
about $0.1$ and $5$ none of the above is established: the perturbative
expansion has a $\lambda^{1/4}$ correction of unknown convergence, the
$Z_2$ model shows that the sign changes at small $\ell/\xi$, the Monte
Carlo covers few points, and the Hessian estimate stops at
$\lambda\le8/129^2$ for the linear section. This crossover is the core
of the problem. A gap for every $\beta$ from this programme, and the
continuum limit that would follow, are
<span class="smallcaps">conjecture</span>. An independent assessment of
the OpenAI four-dimensional construction records that it proves the
existence of a scaling limit of Wilson gauge theory but does not prove a
mass gap, and does not certify the full Yang–Mills problem (Yang–Mills
group 2026; yang-mills-group 2026); our results are three-dimensional
and lie further from that problem than that construction.

# Statement on methods and verification

The project used language models from the Claude and GPT families under
human coordination. Models derived the estimates, implemented the
algorithms and prepared the initial reports. Other model sessions served
as referees. Their work ranges from reading a proof or inspecting an
implementation to replaying calculations in isolated copies, sometimes
with a different model family. A replay on the same host tests
reproducibility within that environment. The model review labels
describe those activities. The coordinator organized the work and reran
selected checks. No human expert has reviewed the mathematical proofs,
the numerical kernels or the manuscript as a whole. Project records
document the underlying calculations. The present draft compares the
cited records and preserves the pending FF status. The literature
comparison is based on the cited versions and the project source copies.

# Rational bounds for the seed map

<span class="smallcaps">proved</span>. *Verification (model R3 replay of
the finite rational checks).*

For rational $0\le u\le1$, majorize $e^u-1$ by

$$E(u)=\sum_{k=1}^{12}\frac{u^k}{k!}
     +\frac{u^{12}}{12!}\frac{u/13}{1-u/13}.
$$

The bound follows by the
nonincreasing ratio of successive Taylor terms beyond degree twelve. Put
$v=E(u)^2/2$. For $v<1$, $F(u)\le v/(1-v)$. Round this last rational up
to a multiple of $10^{-9}$ and use it in place of each application of
$F$ in <a href="#eq:ordinarymap" data-reference-type="eqref"
data-reference="eq:ordinarymap">[eq:ordinarymap]</a>. The origin maps to
itself. For the three nonzero vertices, this yields the following
componentwise upper bounds, rounded upward to six decimal places after
taking the maximum over vertices. 

$$\begin{array}{ccl}
\toprule
\delta & J & (x_J,y_J,z_J)\ \text{componentwise ceiling}\\
\midrule
0.031 & 1 & (0.000496,\ 0.002084,\ 0.009266)\\
0.050 & 2 & (0.001026,\ 0.003394,\ 0.007583)\\
\bottomrule
\end{array}
$$

The upper orbits satisfy $4x+2y+z\le\delta$ before every
step, and intermediate inputs satisfy $v<1$. For the exact arithmetic,
see , functions `quadrature_upper` and `verify_threshold`.

# Calculation records

The following repository paths identify the arithmetic inputs and the
scope of the checks. The accompanying README links the records directly.
Paths refer to project source and log files. Replay needs their
documented kernels, build flags and input artifacts.

$3^3$ ordinary seeds.

:   For $\beta=1$, contains the directed-rounding trace calculation and
    the R3 review. For $\beta=1.465$, the table and interval driver are
    in , with the R4 review in . The $\beta=1.5$ current side-three log
    is . R5 predates its arithmetic revision.

$4^3$ ordinary seeds.

:   Read the combined log in with the R7 report in . For $\beta=1.508$
    the corresponding directories are and . R8 records which electric
    shared library was loaded and which cutoffs were used.

Twists and FF.

:   contains the twist–trace proof and the verification of the tighter
    recurrence. and supply the twist propagation used in aggregation.
    and describe the CFF2 inputs and enclosures. documents the distinct
    Monte Carlo diagnostic. The CFF4, CFB and E10 stages are in with the
    referee records and ; the second FF referee is . The CFF2 review is
    in . The induction programme is in with its evidence in the folders
    named in Section <a href="#sec:induction" data-reference-type="ref"
    data-reference="sec:induction">8</a>.

Obstruction and Outlook.

:   records the numerical corrections. gives the scale conversion and
    its uncertainties. The cutoff comparison and what remains open are
    cross-referenced to the manuscript in , and .

<div id="refs" class="references csl-bib-body hanging-indent"
entry-spacing="0">

<div id="ref-Araki1990" class="csl-entry">

Araki, Huzihiro. 1990. “On an Inequality of Lieb and Thirring.” *Letters
in Mathematical Physics* 19 (2): 167–70.
<https://doi.org/10.1007/BF01045887>.

</div>

<div id="ref-Baricz2010" class="csl-entry">

Baricz, Árpád. 2010. “Turán Type Inequalities for Modified Bessel
Functions.” *Bulletin of the Australian Mathematical Society* 82 (2):
254–64. <https://doi.org/10.1017/S000497271000002X>.

</div>

<div id="ref-SussmanAlpoge2026" class="csl-entry">

“Curvature Observables, Dynamics, and Conditional Confinement in
Three-Dimensional Lattice Yang–Mills Theory.” 2026. File `YM3/YMM2.pdf`
at commit 52cee13, revision of 27 October 2026;
<https://raw.githubusercontent.com/ethanwsussman/Yang--Mills-LLM-experiment/52cee131db140d7467cab4a263a1f04aa15a260f/YM3/YMM2.pdf>.

</div>

<div id="ref-deForcrandSmekal" class="csl-entry">

Forcrand, Philippe de, and Lorenz von Smekal. 2002. “’T Hooft Loops,
Electric Flux Sectors, and Confinement in SU(2) Yang-Mills Theory.”
*Physical Review D* 66 (1): 011504.
<https://doi.org/10.1103/PhysRevD.66.011504>.

</div>

<div id="ref-Luscher1977" class="csl-entry">

Lüscher, M. 1977. “Construction of a Selfadjoint, Strictly Positive
Transfer Matrix for Euclidean Lattice Gauge Theories.” *Communications
in Mathematical Physics* 54 (3): 283–92.
<https://doi.org/10.1007/BF01614090>.

</div>

<div id="ref-YMgroup2026" class="csl-entry">

Yang–Mills group. 2026. “Validation of the OpenAI Yang–Mills
Construction.” Assessment dated 10 November 2026;
<https://alexisdpc.github.io/yang-mills/references/assessment-1-2026-11-10.pdf>.

</div>

<div id="ref-OpenAIYMrepo" class="csl-entry">

yang-mills-group. 2026. “Wilson Yang–Mills Comparators.” Repository
`OpenAI-YM-20261104`, snapshot 24 November 2026;
<https://github.com/yang-mills-group/OpenAI-YM-20261104/tree/c1bb5a5566b2bad9d593980d470439f815895317>.

</div>

</div>
