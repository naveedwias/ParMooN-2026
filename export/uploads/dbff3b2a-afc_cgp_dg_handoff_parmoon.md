# Handoff: algebraic stabilisation with cGP(k)/dG(k) in time — everything needed to reimplement in ParMooN

This document describes the full set of methods implemented in **galerkit** (Python, branch
`feature/afc-variational-time`) for time-dependent convection–diffusion–reaction (CDR) problems. It
covers:
- algebraic flux correction (AFC) and related algebraic stabilisations in space;
- variational time discretisations cGP(k) and dG(k);
- the space-time limiter;
- the relaxations of the local bounds, in time and in space;
- the consistent-mass correction;
- the "limit to low order" variant.

The purpose is a **faithful reimplementation in ParMooN for comparison**. Everything needed is meant
to be here: formulas, conventions, defaults, test problems and reference numbers to compare against.
Details of the ParMooN API are *not* asserted; where ParMooN is mentioned, the hints are marked
`[verify in ParMooN]`.

Theory and the full measurement history: `docs/convection_diffusion/spacetime_afc_relaxation.md` (§1–§8).
The galerkit sources are listed in §16.

---

## 0. Scope and conventions

- Scalar CDR: `u_t − ε Δu + b·∇u + c u = f` in Ω × (0, T]. Dirichlet data g on Γ_D, homogeneous
  Neumann on Γ_N, initial value u₀. Coefficients ε, b, c constant in time (f and g may depend on t),
  with div b = 0 in all tests.
- Space: **P1 on simplices** (triangles, tetrahedra). Everything is algebraic, i.e. formulated on
  vertices and edges.
- Matrices:
  - A = Galerkin stiffness (diffusion + convection + reaction), assembled with natural boundary
    conditions on all vertices;
  - g = load vector;
  - M_C = consistent mass;
  - M_L = row-sum lumped mass, m_a = Σ_b (M_C)_ab.
- Dirichlet vertices are set strongly. All residuals and Jacobians below are taken on the **free**
  (non-Dirichlet) vertices, with the Dirichlet values inserted into the vectors.
- Edges e = (I, J) with I < J; S_a are the edge neighbours of a. Directed-edge quantities are written
  (a, b).
- Time slab I_n = (t_n, t_{n+1}], τ = t_{n+1} − t_n, reference interval [−1, 1].

---

## 1. Variational time discretisation cGP(k), dG(k)

Ahmed & Matthies, J. Sci. Comput. 67 (2016); Matthies & Schieweck (2011). On I_n the solution is
u(t) = Σ_j U^j φ_j(s), where φ_j is the Lagrange basis of the nodes s_j and U⁰ is the value carried in.

| scheme | nodes s_j | unknown levels | equations |
|---|---|---|---|
| cGP(k), k ≥ 1 | (k+1) Gauss–Lobatto points, s₀ = −1 < … < s_k = 1 | U¹…U^k (U⁰ = u(t_n)) | q = k |
| dG(k), k ≥ 0 | (k+1) right Gauss–Radau points s₁ < … < s_{k+1} = 1 (s₀ = −1 only labels U⁰ = u(t_n⁻)) | U¹…U^{k+1} | q = k+1 |

**Slab system** (M constant in time), for i = 1..q:

    Σ_{j=0..q} α_ij M U^j + τ/2 A U^i = τ/2 F(t_{n,i}) + τ/2 β_i (F(t_{n,0}) − A U⁰),       (1.1)

where t_{n,i} = t_n + τ(s_i + 1)/2. The coefficients are:
- **cGP:** D1_ij = φ_j′(s_i), D0_ij = β_i φ_j′(−1), with β_i = w₀ψ_i(−1)/w_i (ψ_i is the Lagrange basis of
  s₁..s_q, w the node quadrature weights). Then α = D1 + D0 and betaF = β.
- **dG:** D1_ij = φ_j′(s_i), D0_ij = β_i φ_j(−1) for j ≥ 1, D0_i0 = −β_i, with β_i = φ_i(−1)/w_i. Then
  α = D1 + D0 and betaF = 0.

dG(0) is backward Euler; cGP(1) is Crank–Nicolson.

**Coefficients for verification.** α is a q × (q+1) matrix (columns j = 0..q).

| scheme | nodes | α | betaF |
|---|---|---|---|
| dG(0) | −1, 1 | [[−0.5, 0.5]] | 0 |
| dG(1) | −1, −1/3, 1 | [[−1, 0.75, 0.25], [1, −2.25, 1.25]] | 0 |
| dG(2) | −1, −0.689898, 0.289898, 1 | [[−2.069694, 1.612372, 0.583920, −0.126599], [0.869694, −1.783920, 0.387628, 0.526599], [−1.5, 2.765986, −3.765986, 2.5]] | 0 |
| cGP(1) | −1, 1 | [[−1, 1]] | [1] |
| cGP(2) | −1, 0, 1 | [[−1.25, 1, 0.25], [2, −4, 2]] | [0.5, −1] |
| cGP(3) | −1, −0.447214, 0.447214, 1 | [[−2.150658, 1.809017, 0.427051, −0.085410], [1.650658, −2.927051, 0.690983, 0.585410], [−3.5, 5.590170, −5.590170, 3.5]] | [0.447214, −0.447214, 1] |

Expected nodal orders for smooth data: 2k (cGP(k)) and 2k+1 (dG(k)) at t_n; k+1 in L2(L2).
(The post-processing of A&M §5 is implemented but not needed here.)

---

## 2. Spatial algebraic stabilisations (stationary form)

The discrete problem is

    Σ_j (a_ij + b_ij(u)) u_j = g_i  (free i),   b_ij = b_ji ≤ 0,  b_ii = −Σ_j b_ij,

so B(u) is a graph Laplacian with edge weights b_e(u) ≤ 0, and B(u)u|_a = Σ_b b_ab (u_b − u_a) with a sign flip.
Artificial diffusion per edge: d_e = −max{a_IJ, 0, a_JI} ≤ 0.

| key | method | b_e(u) | Q / P (per vertex i) |
|---|---|---|---|
| `afc` (BJK) | Barrenechea, John & Knobloch 2017 | (1 − α_e) d_e | f_ij = d_ij (u_j − u_i); P^±_i = Σ_j f_ij^±; Q^±_i = q_i (u_i − u^{max/min}_i), q_i = γ_i Σ_j d_ij; R^± = min{1, Q^±/P^±}; α̃_ij = R⁺_i (f_ij > 0), R⁻_i (f_ij < 0), 1 (f = 0); α_ij = min(α̃_ij, α̃_ji) between free vertices, α̃_ij if j is Dirichlet. γ_i = max_j \|x_i − x_j\| / dist(x_i, ∂conv(patch_i)) (BJK17 (6.5), linearity preserving). Modification (2.4): for free i, Dirichlet j with a_ij < 0, set a_ji := 0 *for d only*. |
| `afc_kuzmin` | Kuzmin 2007 | (1 − α_e) d_e | the edge is limited at its upwind vertex o (a_ji ≤ a_ij ⇒ o = i); P^±_i = Σ_{owned edges} f^±; Q⁺_i = −Σ_j f_ij⁻, Q⁻_i = −Σ_j f_ij⁺ (all j); R = 1 at Dirichlet vertices; α_e = R^±_o by the sign of f seen from o. Raw A, no (2.4). |
| `afc_mc` | monolithic convex limiting (Kuzmin 2020), as in Ahmed & Jha 2027, eq. (8) | (1 − α_e) d_e | bar states ū_ij = (u_i + u_j)/2 + a_ij (u_j − u_i)/(2 d_ij), ū_ji likewise; f > 0: α = min{1, 2d(ū_ij − u^max_i)/f, 2d(u^min_j − ū_ji)/f}; f < 0: the same with max ↔ min. |
| `muas` | John & Knobloch 2022 | −max{β_ij a_ij, 0, β_ji a_ji} | P^±_i = Σ_{a_ij > 0} a_ij (u_i − u_j)^±; Q^±_i = Σ_j q_ij (u_j − u_i)^±, q_ij = max{\|a_ij\|, a_ji}; β_ij = 1 − R⁺_i (u_i > u_j), 1 − R⁻_i (u_i < u_j), 0. |
| `smuas` | Knobloch 2023 | as MUAS | P^±_i = Σ_{a_ij>0 or a_ji>0} p_ij {(u_i − u_j)^± + (u_i − u_ij)^±}; Q^±_i = Σ_j q_ij {(u_j − u_i)^± + (u_ij − u_i)^±}; weights (67): p_ij = max{a_ij, 0, a_ji}, q_ij = max{\|a_ij\|, a_ji}. The **reflected value** u_ij = u_i + ∇u_h\|_T · (x_i − x_j), with T the simplex of the patch of i entered by the ray x_i + t(x_i − x_j), t > 0; if the ray leaves the domain, u_ij := u_i. |
| `bbk` | Barrenechea, Burman & Karakatsani 2017, form of Ahmed & Jha 2027 eq. (7) | d_e max{ξ_I, ξ_J}^p, p = 10 | ξ_i = \|Σ_j (u_i − u_j)\| / Σ_j \|u_i − u_j\| (0 at Dirichlet vertices). |

All six satisfy the condition used for the time-node DMP: a_ij + b_ij(u) ≤ 0 at a strict local extremum
(assumption (A2) of Knobloch 2023). **Implement R = 1 at Dirichlet vertices for every method.**

`_ratio(Q, P)` = min{1, Q/P}, clipped to [0, 1], and 1 where P = 0.

---

## 3. Stage 1: spatial limiting at every time node

Insert K(u) = A + B(u) into (1.1) with the lumped (default) or consistent mass:

    Σ_j α_ij M U^j + τ/2 K(U^i) U^i = τ/2 F_i + τ/2 β_i (F_0 − K(U⁰) U⁰),   i = 1..q.          (3.1)

- Solve with Newton on the q-block system. The block Jacobian has entries α_ij M (i ≠ j) and
  α_ii M + τ/2 J_K(U^i) on the diagonal, where J_K(u) = d(K(u)u)/du is the stationary AFC Jacobian.
- Armijo line search: accept λ if ‖R(U + λΔ)‖ ≤ (1 − 10⁻⁴λ)‖R‖, halving down to λ_min = 10⁻⁴.
- If the line search fails, take one frozen-B fixed-point step (B evaluated at U).
- Initial guess: U^j = U⁰ (constant in time), with Dirichlet values at t_{n,j}.
- Stopping: ‖R‖₂ ≤ 10⁻¹⁰ on the free rows, at most 50 iterations.

**Reductions to test:** dG(0) + M_L is backward Euler with the stationary AFC operator of A + M_L/τ;
cGP(1) is Crank–Nicolson.

**Property:** for k ≥ 1 the time-node DMP *fails* (α has mixed signs; Bolley–Crouzeix). With 25
steps per revolution, stage 1 violates [0, 1] by up to 4–16% on rotating bodies.

---

## 4. Stage 2: space-time AFC (the time coupling limited like the spatial couplings)

Lumped mass m_a. The equations of row (a, i), i = 1..q:

    Σ_{j=0..q} α_ij m_a U^j + τ/2 [K(U^i)U^i]_a + τ/2 β_i [K(U⁰)U⁰]_a = τ/2 (F_i + β_i F_0)_a.          (4.1)

### 4.1 Low-order time coupling

- Between unknown levels 1 ≤ i < j ≤ q: d_ij = −max{α_ij, 0, α_ji} (symmetric, ≤ 0, scalar).
- To U⁰, per level and vertex: c_{i0,a} = α_i0 m_a + τ/2 β_i s_a, with s_a the row sum of A, and
  d_{i0,a} = −max{c_{i0,a}, 0} (one-sided).
- α^L = α[:, 1:] + Dᵗ: add d_ij to positions (i, j) and (j, i), subtract it from (i, i) and (j, j).
  α^L has non-positive off-diagonal entries and the row sums of α.

| scheme | α^L | d_ij |
|---|---|---|
| dG(1) | [[1, 0], [−2.5, 1.5]] | d₁₂ = −0.25 |
| dG(2) | [[4.962279, 0, −2.892585], [−2.367840, 1.498146, 0], [0, −4.292585, 5.792585]] | d₁₂ = −0.583920, d₁₃ = −2.765986, d₂₃ = −0.526599 |
| cGP(2) | [[1.25, 0], [−4.25, 2.25]] | d₁₂ = −0.25 |
| cGP(3) | [[7.826238, 0, −5.675580], [−3.354102, 1.703444, 0], [0, −6.175580, 9.675580]] | d₁₂ = −0.427051, d₁₃ = −5.590170, d₂₃ = −0.585410 |

### 4.2 Fluxes, residual and limiter

Fluxes of row (a, i):
- time fluxes to the other unknown levels: g_{a,ij} = d_ij m_a (U^j_a − U^i_a);
- the one-sided flux to U⁰: g_{a,i0} = d_{i0,a} (U⁰_a − U^i_a);
- **data fluxes (cGP only)**, the edge part of the explicit term, with k = A + B(U⁰) per directed edge:
  e_{ab,i} = −τ/2 β_i k_ab (U⁰_b − U⁰_a), for b ∈ S_a.

Residual (free rows; θ ∈ [0, 1] are the limiters):

    R_{a,i} = τ/2 [K(U^i)U^i]_a − d_{i0,a} U^i_a + Σ_{j≥1} α^L_ij m_a U^j_a
              − Σ θ g − Σ θ e − [τ/2 (F_i + β_i F_0)_a − (c_{i0,a} + d_{i0,a}) U⁰_a].          (4.2)

With every θ = 1 this is exactly the stage-1 system (3.1) with M_L (test this).

Zalesak/BJK-type limiter per space-time node (a, i):
- P⁺_{ai} = sum of the positive fluxes of the row (g and e); P⁻ = sum of the negative ones.
- Patch extrema u^{max/min}_{ai} over:
  - U^i_a and the spatial neighbours U^i_b;
  - all levels U^j_a, j = 1..q;
  - U⁰_a, and for cGP also U⁰_b, b ∈ S_a.
- q-weight q_{ai} = γ_t (d_{i0,a} + Σ_{j: pair (i,j)} d_ij m_a − τ/2 \|β_i\| Σ_b \|k_ab\|) ≤ 0.
- Q^±_{ai} = q_{ai} (U^i_a − Ũ^{max/min}_{ai}) and R^± = min{1, Q/P}. R = 1 at Dirichlet vertices.
- θ per **pair** (default): for a time flux between (a, i) and (a, j), θ = min{R⁺_i, R⁻_j} if g > 0 and
  min{R⁻_i, R⁺_j} if g < 0; one-sided for g_{i0} and e (R of the row itself).
- θ per **node** (`time_theta="node"`): one θ_a = min over the levels and both signs of R^±_{ai} for all
  time and data fluxes of vertex a.

**DMP** (time nodes, f = 0, c ≥ 0, lumped mass, β_i ≥ −1, any τ). At a strict extremum of the
space-time patch Q = 0, so every limited flux vanishes. The remaining row has non-positive
off-diagonal entries (using (A2) for the spatial part) and a non-negative row sum. **This holds for
every γ_t > 0.**

### 4.3 Options for Newton robustness (non-smooth spatial limiters BJK, MC, BBK with dG(2)/cGP(3))

- `reg = δ ∈ (0,1)`: R = φ_δ(Q/P) with φ_δ(x) = x for x ≤ 1−δ, x − (x−1+δ)²/(4δ) on (1−δ, 1+δ), and 1 for
  x ≥ 1+δ. C¹, φ_δ ≤ min{1, x}, so the DMP is kept. The Jacobian uses φ_δ′.
- `time_theta = "node"`: the frozen time blocks become convex combinations θα + (1−θ)α^L. These are
  positive stable for dG(1–3) and cGP(2–4). With θ per pair, cGP(3) has frozen blocks with Re λ < 0.
- `solver = "hybrid"`: Newton for 15 iterations; then Anderson acceleration (depth 10) of
  x ← x − P⁻¹R(x), with P the constant low-order slab matrix (α^L m, −d_i0, τ/2(A + D)); then Newton again.
- Recommended: node θ + δ = 0.5 makes dG(2) robust. cGP(3) improves but is not fully robust.
  **With the consistent-mass correction (§6) use pair θ**: node θ often fails to converge there.

**Exact Jacobian.** The galerkit code builds the exact generalised Jacobian on the current branch:
- θ·dg plus g·dθ;
- dθ through dR = (dQ − R dP)/P on the active keys, i.e. those with R ∈ [0, 1) **and Q·P ≥ 0**;
- dQ through the argmax/argmin vertex of the patch, or zero where clipped by G;
- min-selection between the two ends of each flux.

A finite-difference Jacobian is an acceptable first implementation in ParMooN. The results do not
depend on the Jacobian, only the iteration counts.

---

## 5. Relaxation of the time-limiter bounds (smoothness based)

    Ũ^max_{ai} = min{u^max_{ai} + ρ_a, G_max},   Ũ^min_{ai} = max{u^min_{ai} − ρ_a, G_min}.

G = (lo, hi) if `bounds` are given or f = 0 (the data range of u₀ and g at t = 0); otherwise ±∞.

ρ_a = ω · max{ρ_s, ρ_t, ρ_1, ρ_range, floor}, computed from **known data**: u_n = U⁰ and the history
u_{n−1}, u_{n−2}. So ρ is constant within the step.
- **ρ_s** = minmod magnitude over x ∈ {a} ∪ S_a of L_x(u_n): the smallest |L_x| if all L_x have the same
  sign, else 0.
- **ρ_t** = the same minmod for u_n − 2u_{n−1} + u_{n−2}.
- **ρ_1** (`relax="smooth1"` only) = |u_n − u_{n−1}|_a where ρ_s > 0.
- **ρ_range** (`flat="range"`, default) = max_{b ∈ S_a} |u_b − u_a| where ρ_s > 0.
- **floor** (`floor=(c, s)`, opt-in) = c · (max u_n − min u_n) · (h_a/ℓ)^s, with h_a the longest edge at a,
  ℓ the diagonal of the bounding box, and 1 < s < 2. Ungated.
- Default ω = 1. γ_t = 4 is recommended (§5.2).

### 5.1 Second differences L_x (`indicator`)

- `graph`: L_x = mean_{y∈S_x}(u_y − u_x). Linearity preserving only on point-symmetric stars.
- `reflect`: L_x = mean over the edges (x, y) with a reflected simplex of D_xy = u_y + u_xy − 2u_x
  (u_xy is the SMUAS reflected value); L_x = 0 if there is no such edge.
  - D vanishes for linear u on every mesh.
  - For u = ℓ + ½(z−x)ᵀH(z−x): H ⪰ 0 ⇒ D_xy ≥ ½vᵀHv, and H ⪯ 0 ⇒ D_xy ≤ ½vᵀHv (Lemma 3 of the note).
- `lsq`: least-squares quadratic fit u_z − u_x ≈ g·(z−x) + ½(z−x)ᵀH(z−x) over the 2-ring, in scaled
  coordinates (z − x)/h_x.
  - If the 2-ring has fewer than d + d(d+1)/2 + 2 points or the fit is rank deficient, use the 3-ring,
    then the 4-ring.
  - L_x = ½ mean_{y∈S_x} (y−x)ᵀH(y−x) if H is definite and rms(residual) ≤ ζ · rms(½(z−x)ᵀH(z−x)) with
    ζ = 0.5; otherwise 0.
- `reflect+lsq` (default): `reflect`, and `lsq` at the vertices without any reflected edge (the domain
  corners).

### 5.2 Measured effects to reproduce

- Without relaxation the time limiter clips smooth extrema (peak clipping): max-norm order about 1 in τ.
- `smooth` needs τ|u_t| ≲ ω λ₀ h² at extrema (Theorem A). With ε = 0.1 the threshold is τε/h² ≈ 1–2.6.
- `smooth1` removes most of this.
- Near the global bounds (a Gaussian foot at u ≈ 0 = G_min), Zalesak's sufficient condition limits
  anyway. **γ_t = 4** removes this: the Gaussian gap drops from 1.3e-5 to 3e-15.

---

## 6. Consistent-mass correction (`mass="consistent"`)

Since M_C − M_L has zero row sums:

    Σ_j α_ij [(M_C − M_L) U^j]_a = Σ_{b∈S_a} m_ab (V^i_b − V^i_a),   V^i = Σ_{j=0..q} α_ij U^j,

with m_ab = (M_C)_ab > 0. Add the antisymmetric edge fluxes f_{ab,i} = m_ab (V^i_a − V^i_b) to the rows:
+f at a, −f at b.
- Limit them with the same R^± of §4.2: θ_ab = min{R⁺_{ai}, R⁻_{bi}} if f > 0, min{R⁻_{ai}, R⁺_{bi}} if
  f < 0; in node mode θ = min(θ_a, θ_b).
- Include them in P^± of both end vertices.
- Add −Σ_j|α_ij| · Σ_b m_ab to the q-weight q_{ai}, before the factor γ_t.
- θ = 1 gives cGP/dG with M_C. Test: `limit_time=False` + consistent equals stage 1 with M_C to 1e-16.
- The DMP is unchanged.

---

## 7. Relaxation of the spatial limiter bounds (`relax_space="smooth"` or `"smooth1"`)

ρ is computed per step from u_n exactly as in §5, sharing indicator, flat, floor and ω, and is set on
the spatial operator for the whole step (constant ⇒ the Jacobian stays exact).

| limiter | change |
|---|---|
| BJK, MC | u^max_i → min{u^max_i + ρ_i, G_max}, u^min_i → max{u^min_i − ρ_i, G_min} in Q (BJK) or in the bar-state bounds (MC) |
| Kuzmin | Q⁺_i += W_i c⁺_i, Q⁻_i −= W_i c⁻_i with W_i = Σ_j \|d_ij\| |
| MUAS / SMUAS | Q⁺_i += Q̂_i c⁺_i, Q⁻_i −= Q̂_i c⁻_i with Q̂_i = Σ_j q_ij (MUAS) or 2Σ_j q_ij (SMUAS, two terms per edge) |
| BBK | none (no bounds; ξ = 1 at extrema) |

Here c⁺_i = min{ρ_i, (G_max − u_i)⁺} and c⁻_i = min{ρ_i, (u_i − G_min)⁺}. The derivatives are −1 / +1
on the branch where the G-term is the minimum.
- **Jacobian detail:** with clipping, Q can have the wrong sign. The active set must require Q·P ≥ 0,
  otherwise the Jacobian is wrong.
- **Global DMP kept** (the relaxation vanishes at G). Local bounds are relaxed by ρ.
- Use it together with stage 2 + consistent mass + time relaxation: stage 1 still violates the bounds
  through the time coupling.

**Theorem S** (note §6e). For the linearity-preserving limiters BJK and SMUAS, a relaxation of size
O(h^s), 1 < s < 2, makes the spatial limiter inactive along the unlimited Galerkin–M_C solution, for
smooth data away from G. Combined with the time limiter, the full scheme then reproduces cGP/dG–Galerkin
with consistent mass. Verified for BJK to 2e-14 (floor on, G moved away).

---

## 8. "Limit to low order" variant (`limiting="low"`), linear

Per slab:
- **Low-order slab L (an M-matrix for any τ):**

      Σ_{j≥1} α^L_ij m U^j − d_i0 U^i + τ/2 (1 + β_i) K_L U^i = τ/2(F_i + β_i F_0) − (α_i0 m + d_i0) U⁰,

  with d_i0 = −max{α_i0 m, 0} and K_L = A + D (D the graph Laplacian of the d_e). The explicit cGP term
  is taken implicitly; this needs β_i ≥ −1.
- **High-order slab H:** (1.1) with Galerkin in space (`high="galerkin"`, linear) or the stage-1 AFC slab
  (`high="afc"`). Use M_L or M_C (`mass`).
- **Limiting:** U^i_a = clip(U^{H,i}_a, ũ^min_{ai}, ũ^max_{ai}), with the bounds the extrema of U^L over the
  space-time patch of §4.2, optionally relaxed by ρ (§5) and clipped to G. Since U^L lies inside these
  bounds, this is nodal convex limiting towards U^L.
- Two factorisations per step length (reused). Bounds hold by construction. Not conservative.

---

## 9. Recommended configurations to compare

| name | galerkit call (CDRSolver.run) | properties |
|---|---|---|
| S1 | `stab=..., scheme="dg1"` (stage 1, M_L) | violates bounds in time for k ≥ 1 |
| S2 | `limiting="spacetime"` | time-node DMP; peak clipping |
| S2-R | `limiting="spacetime", relax="smooth1", gamma_t=4` | DMP; recovers stage 1 on smooth data |
| **S2-MR** | `limiting="spacetime", relax="smooth1", gamma_t=4, mass="consistent", relax_space="smooth"` | DMP; **BJK/MC reach the Galerkin–M_C accuracy**; use `stab="afc"` (BJK) |
| S2-MR-F | the same + `floor=(1.0, 1.5)` | Theorem S/C setting |
| LOW | `limiting="low", mass="consistent", relax="smooth1"` | linear, bounds exact; equals Galerkin from h = 1/32 on smooth data |

---

## 10. Test problems

1. **Rotating bodies** (John & Schmeyer 2008, LeVeque 1996).
   - Ω = (0,1)², ε = 10⁻²⁰, b = (0.5 − y, x − 0.5), c = f = 0, g = 0, T = 2π (one revolution).
   - u₀: slotted cylinder centred (0.5, 0.75), radius 0.15, slot half-width 0.0225 for y < 0.85, value 1;
     cone centred (0.5, 0.25): 1 − r/0.15;
     hump centred (0.25, 0.5): ¼(1 + cos(π r/0.15)).
   - Exact solution: u₀ rotated back by angle t. Bounds [0, 1].
2. **Translating, diffusing Gaussian** (exact solution):
   - b = (1, 0.5), x₀ = (0.3, 0.3), s² = σ² + 4εt, u = (σ²/s²)·exp(−\|x − x₀ − bt\|²/s²), f = 0, g = u on ∂Ω.
   - Variants: ε = 10⁻⁴, σ = 0.1, T = 0.4 (convergence studies); ε = 10⁻³, σ = 0.1, T = 0.4; ε = 0.1,
     σ = 0.15 (threshold study).
   - ∇u = −2(x − x₀ − bt)/s² · u (for H1 errors).
3. **Flat top:** u = exp(−(r/σ)^p) with r = \|x − x₀ − bt\|, same b and x₀, σ = 0.15, ε = 10⁻⁶ in the
   PDE, p = 2, 4, 6.
4. **Corner heat kernel:** b = 0, ε = 2·10⁻², σ = 0.2, u = (σ²/s²) exp(−\|x\|²/s²) centred at the corner
   (0, 0), Neumann on x = 0 and y = 0 (exact by symmetry), Dirichlet = u on x = 1 and y = 1, T = 0.4.
5. **3D:**
   - cube of ones on (0.2, 0.5)³, b = (1, 0.5, 0.25), ε = 10⁻⁶, g = 0, bounds [0, 1], T = 0.3;
   - Gaussian in 3D with amplitude (σ²/s²)^{3/2}, σ = 0.25, ε = 10⁻³, T = 0.2.

**Meshes:**
- `rectangle_mesh(n)`: n × n squares, diagonal (i,j)–(i+1,j+1);
- `distorted_rows_mesh(n, shift)`: BJK17 Fig. 4, odd rows of interior vertices shifted right by shift·h;
- `box_mesh(n)`: 6 Kuhn tetrahedra per cube;
- `layered_box_mesh(n, 0.5)`.

Time step: τ = h/2 for the convergence studies, or "steps per revolution" for rotating bodies.

---

## 11. Reference results (galerkit) to compare against

All runs are P1 in space. Error norms: L2 and H1 by quadrature against the exact solution; max error
at the vertices; AFC norm ‖e‖_h = (ε|e|₁² + d_h(u_h; e, e))^{1/2} with d_h = Σ_e |b_e(u_h)| (e_J − e_I)².

### 11.1 Gaussian, ε = 10⁻⁴, dG(1), τ = h/2, T = 0.4 — L2 error (order on the last refinement)

| method | h = 1/16 | 1/32 | 1/64 | 1/128 |
|---|---|---|---|---|
| Galerkin, M_C (no bounds) | 2.39e-2 | 3.93e-3 | 8.77e-4 | 2.14e-4 [2.03] |
| Galerkin, M_L | 8.58e-2 | 4.17e-2 | 1.28e-2 | 3.32e-3 [1.95] |
| BJK, S1 | 6.43e-2 | 3.09e-2 | 1.26e-2 | 3.35e-3 [1.92] |
| SMUAS, S1 | 6.69e-2 | 3.70e-2 | 1.48e-2 | 4.84e-3 [1.61] |
| upwind (α ≡ 0) | 8.56e-2 | 6.72e-2 | 4.80e-2 | 3.09e-2 [0.64] |
| BJK, S2 + M_C (no spatial relaxation) | 6.04e-2 | 2.17e-2 | 5.64e-3 | 9.88e-4 [2.51] |
| **BJK, S2-MR** | 3.76e-2 | 5.13e-3 | 8.99e-4 | 2.15e-4 [2.07] |
| **MC, S2-MR** | 4.12e-2 | 6.49e-3 | 1.01e-3 | 2.17e-4 [2.22] |
| Kuzmin, S2-MR | 5.10e-2 | 1.69e-2 | 4.05e-3 | 1.03e-3 [1.98] |
| SMUAS, S2-MR | 5.34e-2 | 1.99e-2 | 3.98e-3 | 2.45e-4 [4.02] |
| LOW (Galerkin + M_C) | 4.27e-2 | 4.32e-3 | 8.77e-4 | 2.15e-4 [2.03] |

H1 at h = 1/128 [order]:
- Galerkin M_C 0.0872 [1.00];
- BJK S1 0.175 [1.48], MC S1 0.183 [1.37], BBK S1 0.156 [1.54];
- Kuzmin / MUAS / SMUAS S1 ≈ 0.25 [0.86–0.92];
- BJK S2 + M_C 0.149 [1.60];
- BJK / MC / SMUAS / Kuzmin S2-MR 0.087 / 0.087 / 0.088 / 0.115;
- LOW 0.087 [1.00].

The energy norm equals ε^{1/2}·H1 (c = 0). Max error at h = 1/128: Galerkin 1.5e-4; S2-MR BJK 4.9e-4, MC 1.4e-3, SMUAS 3.0e-3, Kuzmin 1.6e-2;
BJK S1 3.9e-2. Raw data: `convergence_E.json`, `convergence_F.json` (analysis folder).

### 11.2 Rotating bodies, dG(1), bounds [0, 1]

| method | h = 1/32, 25 steps per rev. | h = 1/64, 100 | h = 1/128, 100 |
|---|---|---|---|
| SMUAS S1, L2 / max violation | 0.184 / 3.6e-2 | 0.153 / 4.1e-3 | 0.122 / 9.1e-2 |
| SMUAS S2-R, L2 / violation | 0.185 / 1e-10 | 0.153 / 1e-8 | 0.123 / 1e-7 |
| BJK S2 (lumped) | — | 0.153, max 0.894 | 0.129, max 0.991 |
| **BJK S2-MR** | 0.131 | **0.096**, max 0.994 | (running) |
| SMUAS S2-MR | 0.159 | 0.124 (2 steps not converged) | (running) |
| LOW (Galerkin + M_C) | 0.144 | 0.116, max 0.983 | (running) |
| Galerkin + M_C (no bounds) | — | 0.093, min −0.25, max 1.34 | — |

The time step matters only from h = 1/128 on: L2 is 0.145 (25 steps per revolution), 0.122 (100),
0.123 (400).

### 11.3 Bound violations, rotating bodies, n = 16, 25 steps per revolution, T = 0.8

- S1 (all six methods, dG(1)/cGP(2)): violations 1e-3 to 4e-2.
- S2, S2-R, S2 + M_C, S2-MR: ≤ 1e-8, Newton converged in every step (pair θ).

### 11.4 Newton (BJK, n = 16, second step, 25 steps per revolution)

dG(2) and cGP(3) with pair θ, δ = 0 stall at a residual of about 5e-4 / 1e-3. Node θ + δ = 0.5 converges
in 9 / 13 iterations.

---

## 12. Verification checklist (unit tests in galerkit)

1. dG(0) = backward Euler AFC; cGP(1) = Crank–Nicolson AFC (stage 1, all six methods).
2. Polynomials in time × linear in space are exact for cGP(k) and dG(k) (linearity-preserving limiters).
3. Superconvergence at t_n with an inactive limiter: cGP(2) order 4, dG(1) order 3.
4. Stage 2 with every θ = 1 equals stage 1 (M_L); with M_C, it equals stage 1 with M_C.
5. α^L has non-positive off-diagonal entries and the row sums of α.
6. The finite-difference Jacobian matches (all options: pair/node θ, δ, relaxations, mass fluxes,
   spatial relaxation for BJK/Kuzmin/MC/MUAS/SMUAS).
7. DMP at coarse τ for all six spatial methods (stage 2); stage 1 violates.
8. Relaxation: zero at jumps (step data), zero for linear data; global bounds kept.
9. Low-order slab: an M-matrix with bounded solution for τ = 0.05, 1, 20.
10. 3D (box meshes): items 1, 4, 6 and 7.

---

## 13. Pitfalls found during development

- The active set of the limiter Jacobian must require **Q·P ≥ 0** as soon as bounds can be clipped by G.
- Ties in the patch max/min: choose one arg-extremum consistently. The finite-difference check is then
  noisy at ties, which is fine.
- Newton stalls with BJK/MC/BBK × time limiter. The causes are the kink Q = P, and for cGP(3) with pair θ,
  frozen blocks with Re λ < 0. See §4.3.
- Node θ with mass fluxes: poor convergence. Use pair θ.
- The **global-bound effect**: near G, the limiter acts although nothing would be violated (P ≤ Q is
  sufficient, not necessary). It dominates the remaining gap on smooth data unless γ_t > 1.
- The smoothness indicator (1-ring minmod) only detects extrema resolved on about 3 vertices per σ.
  Under-resolved peaks stay clipped. That is by design.
- The h-scaling of the floor uses h_a/ℓ, where ℓ is the diameter of the bounding box.
- The relaxation must be computed from **known data** (u_n, history). Otherwise ρ depends on the
  unknowns and the Jacobian changes.

---

## 14. Suggested mapping to ParMooN `[verify in ParMooN]`

- **Matrices:** ParMooN assembles the CDR stiffness (Galerkin), the mass matrix and the load for P1. The
  AFC routines in ParMooN (FEM-FCT and AFC limiters, if present in your version) operate on the matrix
  entries a_ij; d_ij and the limiters of §2 can be written there edge-wise. Keep A without Dirichlet row
  modification for d_ij (BJK (2.4) only modifies d).
- **Time stepping:** ParMooN's standard schemes are θ-schemes and BDF2. cGP/dG needs a q-block system
  per slab: assemble the block matrix [α_ij M + δ_ij τ/2 K] and the right-hand side (1.1), and solve with a
  direct solver for the comparison.
- **Limiter:** all quantities of §4 are per vertex and time level. Implement P, Q, R and θ with the
  vertex-neighbour lists of the matrix sparsity pattern.
- **Reflected values (SMUAS / indicator):** they need the ray–simplex search of §2. ParMooN's SMUAS
  implementation (if present) can be reused.
- **Start order:** first S1 (dG(0), cGP(1) reductions), then S2 with a finite-difference Jacobian, then
  the options.

---

## 15. Where the theory is

`docs/convection_diffusion/spacetime_afc_relaxation.md`:
- §2–§4: exact inactivity criterion, reduction lemma, Theorems A and B (time relaxation);
- §6a: Theorem C (floor), degenerate extrema, γ_t;
- §6c: consistent mass;
- §6d: spatial relaxation results;
- §6e: Theorem S and the corollary (the full scheme reproduces Galerkin–M_C);
- §7: literature;
- §8: open problems.

## 16. galerkit source map

| topic | file / function |
|---|---|
| cGP/dG coefficients | `src/galerkit/core/variational_time.py` (`time_scheme`, `cgp`, `dg`) |
| spatial AFC operator, six methods, Jacobians, spatial relaxation | `src/galerkit/convection_diffusion/afc.py` (`AFCOperator.alpha`, `b_edges`, `jacobian`, `_relaxed_extrema`, `_relax_shift`, `reflection_operator`) |
| stage 1 | `src/galerkit/convection_diffusion/afc_time.py` (`run_afc_variational`, `_stage1_interval`) |
| stage 2, time limiter, relaxations, indicators, mass fluxes, solvers | `src/galerkit/convection_diffusion/afc_spacetime.py` (`SpaceTimeInterval`, `run_afc_spacetime`, `low_order_time_matrix`, `smoothness_relaxation`, `second_difference_operator`, `LSQHessianIndicator`, `SpatialRelaxation`, `_reg_ratio`, `_anderson`) |
| limit to low order | `src/galerkit/convection_diffusion/afc_limit_low.py` (`SlabPair`, `run_afc_limit_low`) |
| dispatch | `src/galerkit/convection_diffusion/solver.py` (`CDRSolver.run`: `limiting` = `space` / `spacetime` / `low`) |
| tests | `tests/test_cdr_afc_time.py`, `test_cdr_afc_spacetime.py`, `test_cdr_afc_limit_low.py`, `test_cdr_afc_time_3d.py` |
| studies and plots | `examples/convection_diffusion/2d/afc_variational_time/analysis/` (`convergence.py` A–F, `plot_convergence.py`, `compute.py`, `plot.py`) |
