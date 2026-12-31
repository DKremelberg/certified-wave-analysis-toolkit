# Mathematical method

## Problem class

On a finite partition of a compact time interval, consider

$$ (M z)' = Jz + F, \qquad Q(z) = \int a^T z\,dt. $$

Here M is symmetric, continuous and affine on each panel, J is skew-symmetric and affine on each panel, and F and a are polynomial vectors on each panel. All coefficients are rational. M is positive definite at both endpoints of every panel. Convexity then gives positive definiteness throughout each panel. The transformed unknown y = Mz solves a linear ODE with piecewise continuous bounded coefficients, so the exact solution exists uniquely with continuous y and z, and is absolutely continuous. Discontinuities of J, F and a at joins do not invalidate the integral identities. M and the trial histories must be continuous at joins.

## Rational bounds

The finite-dimensional matrices are interpreted as exact data, not rounded approximations to an unverified real operator. Exact LDLᵀ factorization checks positive definiteness. Exact triangular solves form the inverse, and multiplication verifies the inverse identity. For each endpoint positive matrix M_e, its smallest eigenvalue is at least 1/||M_e⁻¹||∞, because the inverse is symmetric. Taking the smaller endpoint bound supplies a positive common floor μ on the affine panel.

The time derivative M' is constant on the panel. Since it is symmetric, its spectral norm is at most its maximum absolute row sum. Set θ = ||M'||∞/(2μ). These bounds require no approximate eigenvalues.

For a rational polynomial p on a closed subinterval, transform to local x ∈ [0,1]. If the power coefficients are c_j and the degree is n, the Bernstein coefficients are

$$ b_k = \sum_{j=0}^{k} c_j {\binom{k}{j}}/{\binom{n}{j}}. $$

The Bernstein basis functions are nonnegative and sum to one. Therefore min b_k ≤ p(x) ≤ max b_k. Each range is computed with exact fractions, so subdivision improves the estimates without introducing rounding error. For a nonnegative rational radicand r, the lower dyadic square-root endpoint with precision b is floor(sqrt(r 2^(2b)))/2^b, calculated with integer division and integer square root. The next dyadic endpoint is an upper bound, unless the lower endpoint is already exact.

## Residual and signed adjoint correction

Let ẑ and λ̂ be continuous piecewise-affine trials with ẑ(0) = z(0) and λ̂(T) = 0. Define, using physical time derivatives,

$$r = (M\hat z)' - J\hat z - F, \qquad d = -M\hat\lambda' + J\hat\lambda - a.$$

The error e = z − ẑ satisfies (Me)' = Je − r. By skew-symmetry,

$$ a^T e = -(\hat\lambda^T M e)' - \hat\lambda^T r - d^T e. $$

The initial error and terminal adjoint vanish; the continuous joins cancel the interior boundary terms. Thus

$$ Q(z) = Q(\hat z) - \int \hat\lambda^T r\,dt - \int d^T e\,dt. $$

The trial integral and signed correction are polynomial integrals evaluated exactly. In particular, the derivative of Mẑ includes M'ẑ; the mass derivative is not dropped. The initial and terminal conditions used to remove the boundary term are enforced by the API.

## Time-ordered error bound

Write E = sqrt(eᵀMe). The error equation gives

$$ \tfrac12(E^2)' = -e^T r - \tfrac12 e^T M'e. $$

Cauchy–Schwarz in the mass norm yields E' ≤ θ E + ||r||_(M⁻¹). At zeros of E, use the integrated inequality (or a regularized square root followed by a limit). On a subpanel of duration h, let R and D bound the mass-dual norms of r and d, respectively. For constant M, the squared dual norm is the exact polynomial vᵀM⁻¹v. For changing M, use ||v||₂²/μ. Bernstein ranges and dyadic square-root ceilings give valid R and D over the entire subpanel.

Given an incoming upper bound E₀, for 0 ≤ s ≤ h,

$$ E(s) \le e^{\theta h}(E_0+sR). $$

A rational upper bound G on e^(θh) is obtained by reducing the nonnegative exponent to y ≤ 1/2, using e^y ≤ 1/(1−y), then squaring and rounding upward. The recurrence is

$$ E_1 \le G(E_0+hR), \qquad |\int_{\text{subpanel}} d^T e\,dt| \le DG(hE_0+Rh^2/2). $$

Accumulate the latter quantities over all subpanels. The initial E₀ is zero; the updated bound is rounded upward at each subpanel. This time ordering charges the earlier accumulated error and only the elapsed portion of new residual forcing. The same integral bound with the goal coefficient's dual norm gives a direct forward-only objective error estimate. The intersection of these two rigorously enclosed intervals is the final goal interval. Nonintersection raises an error rather than silently selecting one interval.

## What is verified by a saved certificate?

The JSON record is reproducible evidence for the particular rational problem, histories and arithmetic settings. The verifier reparses the problem, recomputes all positivity and range checks, all signed integrals and all energy estimates, and compares the complete canonical record. It does not trust a saved endpoint or a matching hash. Changing the problem and recomputing a new valid certificate is allowed, but constitutes certification of a different input model.

This is an implementation of established residual, adjoint and energy-estimate techniques, not a claim of priority for these methods. It does not bound spatial model error. For background, see R. Becker and R. Rannacher, *An optimal control approach to a posteriori error estimation in finite element methods*, Acta Numerica 10 (2001), 1–102, and M. T. Heath, *Scientific Computing: An Introductory Survey*, 2nd ed. (2002), for numerical linear algebra context. The inequalities actually used by CWAT are stated above so the software is inspectable without these references.
