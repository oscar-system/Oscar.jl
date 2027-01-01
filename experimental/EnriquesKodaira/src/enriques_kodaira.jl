#############################################
# Enriques-Kodaira classification of surfaces
#############################################


# A. Find canonical module via projection to P^3.
#    This is an alternative to the usual Ext computation
#    (see the function canonical_module). It will be
#    used in cases of larger codimension.
########################################################
function canonical_module_projection(X::AbsProjectiveVariety)
    I = defining_ideal(X)
    @req dim(I) == 3 "The given variety is not a surface."
    S = base_ring(I)
    n = ngens(S) - 1
    if !(n >= 4)
        return canonical_module(X)
    end
    K = coefficient_ring(S)
    vars_S = gens(S)

    T = identity_matrix(K, n + 1)
    I_proj = I
    f_in_S = zero(S)
    S_fib, z = graded_polynomial_ring(K, :z => 1:(n - 3))
    to_fib = hom(S, S_fib, vcat([zero(S_fib) for _ in 1:4], z))
    I_fib = ideal(S_fib, elem_type(S_fib)[])
    found_projection = false

    for attempt in 1:10
        if attempt == 1
            T = identity_matrix(K, n + 1)
        else
            found_invertible = false
            for _ in 1:20
                T = identity_matrix(K, n + 1)
                for i in 1:(n + 1), j in 1:(n + 1)
                    if i != j
                        T[i, j] = K isa FinField ? rand(K) : K(rand(-5:5))
                    end
                end
                if !iszero(det(T))
                    found_invertible = true
                    break
                end
            end
            !found_invertible && continue
        end

        phi = hom(S, S, [sum(T[i, j] * vars_S[j] for j in 1:(n + 1)) for i in 1:(n + 1)])
        I_proj = phi(I)

        # Algebraic disjointness & finiteness test: projection center V(x_0..x_3) misses X iff dim(I_fib) <= 0
        I_fib = to_fib(I_proj)
        if dim(I_fib) > 0
            continue
        end

        I_elim = eliminate(I_proj, vars_S[5:(n + 1)])
        elim_gens = minimal_generating_set(I_elim)
        if length(elim_gens) == 1
            f_in_S = first(elim_gens)
            found_projection = true
            break
        end
    end

    if !found_projection
        return canonical_module(X)
    end

    T_inv = inv(T)
    phi_inv = hom(S, S, [sum(T_inv[i, j] * vars_S[j] for j in 1:(n + 1)) for i in 1:(n + 1)])

    P3, y = graded_polynomial_ring(K, :y => 0:3)
    to_P3 = hom(S, P3, vcat(y, [zero(P3) for _ in 5:(n + 1)]))
    f = to_P3(f_in_S)
    d = total_degree(f)
    if d == 0
        return canonical_module(X)
    end
    A, _ = quo(P3, ideal(P3, [f]))

    # 3. Build standard monomial basis of the zero-dimensional fiber using deglex
    # (so leading monomials match `(z_deg, z_exps)` comparison in `coeffs_over_A`)
    ord_fib = deglex(S_fib)
    gb_fib = groebner_basis(I_fib; ordering = ord_fib)
    lm_fib = ideal(S_fib, [leading_monomial(g; ordering = ord_fib) for g in gb_fib])

    std_mons = elem_type(S)[one(S)]
    deg_cur = 1
    while true
        added = 0
        for m in monomials_of_degree(S_fib, deg_cur)
            if !(m in lm_fib)
                push!(std_mons, evaluate(m, vars_S[5:(n + 1)]))
                added += 1
            end
        end
        added == 0 && break
        deg_cur += 1
    end

    r = length(std_mons)
    std_mon_idx = Dict(m => idx for (idx, m) in enumerate(std_mons))
    gen_degs_R = [degree(Int, m) for m in std_mons]

    # 4. Lift each generator of gb_fib to a MONIC-in-z element rel_poly ∈ I_proj via `coordinates`
    J_sum = I_proj + ideal(S, vars_S[1:4])
    num_I = ngens(I_proj)
    fib_lifts = Tuple{elem_type(S), elem_type(S)}[]

    for g_f in gb_fib
        lc_f = leading_coefficient(g_f; ordering = ord_fib)
        g_monic = inv(lc_f) * g_f
        g_in_S = evaluate(g_monic, vars_S[5:(n + 1)])
        lm_z = evaluate(leading_monomial(g_monic; ordering = ord_fib), vars_S[5:(n + 1)])
        coords = coordinates(g_in_S, J_sum)
        rel_poly = sum(coords[idx] * gen(I_proj, idx) for idx in 1:num_I)
        push!(fib_lifts, (lm_z, rel_poly))
    end

    # Express h ∈ S in the A-span of std_mons via exact normal-form reduction
    function coeffs_over_A(h)
        cur = h
        while !iszero(cur)
            best_term = nothing
            best_key = nothing

            for (c, mon) in zip(coefficients(cur), monomials(cur))
                exps = exponent_vector(mon, 1)
                z_part = prod(vars_S[i]^exps[i] for i in 5:(n + 1))
                if !haskey(std_mon_idx, z_part)
                    z_exps = exps[5:(n + 1)]
                    key = (sum(z_exps), z_exps)
                    if best_key === nothing || key > best_key
                        best_key = key
                        best_term = (c, exps, z_part)
                    end
                end
            end

            best_term === nothing && break

            c, exps, z_part = best_term
            y_part = prod(vars_S[i]^exps[i] for i in 1:4)
            reduced_step = false
            for (lm_z, rel_poly) in fib_lifts
                ok, quot_z = divides(z_part, lm_z)
                if ok
                    cur -= c * y_part * quot_z * rel_poly
                    reduced_step = true
                    break
                end
            end
            !reduced_step && return nothing
        end

        row = zeros(A, r)
        for (c, mon) in zip(coefficients(cur), monomials(cur))
            exps = exponent_vector(mon, 1)
            y_part = prod(y[i]^exps[i] for i in 1:4)
            z_part = prod(vars_S[i]^exps[i] for i in 5:(n + 1))
            idx = get(std_mon_idx, z_part, nothing)
            idx === nothing && return nothing
            row[idx] += A(c * y_part)
        end
        return row
    end

    # 5. Build multiplication matrices M_k (r x r over A) for x_k (k = 5..n+1)
    mult_mats = [zero_matrix(A, r, r) for _ in 5:(n + 1)]
    for (k_idx, k) in enumerate(5:(n + 1)), i in 1:r
        row = coeffs_over_A(vars_S[k] * std_mons[i])
        row === nothing && return canonical_module(X)
        for j in 1:r
            mult_mats[k_idx][i, j] = row[j]
        end
    end

    # 6. Collect all A-relations among std_mons by evaluating generators of I_proj at x_k -> M_k
    rel_rows = Vector{elem_type(A)}[]
    rel_degs = Int[]

    for g in minimal_generating_set(I_proj)
        g_mat = zero_matrix(A, r, r)
        for (c, mon) in zip(coefficients(g), monomials(g))
            exps = exponent_vector(mon, 1)
            y_coeff = A(c * prod(y[i]^exps[i] for i in 1:4))
            term_mat = identity_matrix(A, r)
            for k_idx in 1:(n - 3)
                if !iszero(exps[4 + k_idx])
                    term_mat = term_mat * (mult_mats[k_idx]^exps[4 + k_idx])
                end
            end
            g_mat += y_coeff * term_mat
        end
        for i in 1:r
            row = [g_mat[i, j] for j in 1:r]
            if !all(iszero, row)
                push!(rel_rows, row)
                push!(rel_degs, degree(Int, g) + gen_degs_R[i])
            end
        end
    end

    for a in 1:(n - 3), b in (a + 1):(n - 3)
        comm = mult_mats[a] * mult_mats[b] - mult_mats[b] * mult_mats[a]
        for i in 1:r
            row = [comm[i, j] for j in 1:r]
            if !all(iszero, row)
                push!(rel_rows, row)
                push!(rel_degs, gen_degs_R[i] + 2)
            end
        end
    end

    F0_A = graded_free_module(A, gen_degs_R)
    if isempty(rel_rows)
        R_mod_A = F0_A
    else
        F1_A = graded_free_module(A, rel_degs)
        rel_mat_A = matrix(A, length(rel_rows), r, reduce(vcat, rel_rows))
        R_mod_A, _ = cokernel(hom(F1_A, F0_A, rel_mat_A))
    end

    # 7. Compute ω_R ≅ Hom_A(R, A(d - 4)) as a graded A-module
    omega_A = graded_free_module(A, [4 - d])
    omega_R_A, to_hom_A = hom(R_mod_A, omega_A)

    omega_R_A_min, min_to_omega = prune_with_map(omega_R_A)
    pres_A = presentation(omega_R_A_min)
    d1_A = map(pres_A, 1)
    d0_A = map(pres_A, 0)
    G0_A = codomain(d1_A)
    G1_A = domain(d1_A)
    s = rank(G0_A)
    omega_degs = [degree(Int, g) for g in gens(G0_A)]

    if s == 0
        return graded_free_module(S, Int[])
    end

    # Pre-extract matrix(phi_j) for each generator j of G0_A
    phi_mats = [matrix(to_hom_A(min_to_omega(d0_A(gens(G0_A)[j])))) for j in 1:s]

    # 8. Lift A-relations and adjoin x_k action relations directly over S = base_ring(I)
    lift_P3_to_S = hom(P3, S, vars_S[1:4])
    S_rel_rows = Vector{elem_type(S)}[]
    S_rel_degs = Int[]

    M_pres_A = matrix(d1_A)
    for i in 1:nrows(M_pres_A)
        push!(S_rel_rows, [lift_P3_to_S(lift(M_pres_A[i, j])) for j in 1:s])
        push!(S_rel_degs, degree(Int, gens(G1_A)[i]))
    end

    for (k_idx, k) in enumerate(5:(n + 1))
        Mk = mult_mats[k_idx]
        for j in 1:s
            target_mat = Mk * phi_mats[j]
            target_hom = hom(R_mod_A, omega_A, target_mat; check = false)
            img_in_omega = preimage(to_hom_A, target_hom)
            lift_G0 = preimage(d0_A, preimage(min_to_omega, img_in_omega))

            row_S = [-lift_P3_to_S(lift(lift_G0[l])) for l in 1:s]
            row_S[j] += vars_S[k]
            push!(S_rel_rows, row_S)
            push!(S_rel_degs, omega_degs[j] + 1)
        end
    end

    # Adjoin I_proj * F0_S so omega_S is annihilated by I_proj and prunes cleanly over S
    for g in minimal_generating_set(I_proj)
        g_deg = degree(Int, g)
        for j in 1:s
            row_S = zeros(S, s)
            row_S[j] = g
            push!(S_rel_rows, row_S)
            push!(S_rel_degs, omega_degs[j] + g_deg)
        end
    end

    # 9. Transform back to original coordinates of S = base_ring(I) and minimize over S
    F0_S = graded_free_module(S, omega_degs)
    if isempty(S_rel_rows)
        return prune(F0_S)
    end
    F1_S = graded_free_module(S, S_rel_degs)
    M_Sproj = matrix(S, length(S_rel_rows), s, reduce(vcat, S_rel_rows))
    M_S = map_entries(e -> phi_inv(e), M_Sproj)

    omega_S, _ = cokernel(hom(F1_S, F0_S, M_S))
    return prune(omega_S)
end

# B. Helper function
####################

# Fast graded component dimension using OSCAR's Hilbert function
  function ideal_component_dim(I::MPolyIdeal, d::Int)
    d < 0 && return 0
    S = base_ring(I)
    n = ngens(S) - 1
    dim_Sd = binomial(n + d, n)
    A, _ = quo(S, I)
    return dim_Sd - Int(hilbert_function(A, d))
end

# C. Set up cache
####################

# 1.
struct PlurigenusCache{R<:MPolyDecRing, I<:MPolyIdeal}
    S::R
    IX::I
    m_irrel::I
    a::Int
    L_cache::Dict{Int, I}
    IX_dim_cache::Dict{Int, Int}
end

# 2.
function init_plurigenus_cache(S::MPolyDecRing, IX::MPolyIdeal, M::OFPModule)
    # M is an S-module (e.g. from canonical_module(X)); view S/IX as an S-module
    R_mod = quotient_ring_as_module(IX)
    H, to_hom = hom(M, R_mod)
    H_pruned, from_pruned = prune_with_map(H)

    degs = [Int(degree(g)[1]) for g in gens(H_pruned)]
    idx = argmin(degs)
    phi = to_hom(from_pruned(H_pruned[idx]))

    lifted_gens = elem_type(S)[]
    a = nothing
    for g in gens(M)
        val = phi(g)
        img_raw = val isa FreeModElem ? val[1] : repres(val)[1]
        if !iszero(img_raw)
            img = img_raw isa MPolyQuoRingElem ? lift(img_raw) : img_raw
            if a === nothing
                a = Int(degree(img)[1]) - Int(degree(g)[1])
            end
            push!(lifted_gens, img)
        end
    end
    @assert a !== nothing "Hom(M, R) produced only the zero map."

    J = IX + ideal(S, lifted_gens)
    m_irrel = ideal(S, gens(S))
    L1 = ideal(S, minimal_generating_set(saturation(J, m_irrel)))

    return PlurigenusCache(S, IX, m_irrel, a, Dict(1 => L1), Dict{Int, Int}())
end

# 3.

function get_saturated_ideal!(cache::PlurigenusCache, m::Int)
    @assert m >= 1
    haskey(cache.L_cache, m) && return cache.L_cache[m]

    r = div(m, 2)
    s = m - r
    Lr = get_saturated_ideal!(cache, r)
    Ls = get_saturated_ideal!(cache, s)

    prod_ideal = (r == s) ? (Lr^2 + cache.IX) : (Lr * Ls + cache.IX)
    Lm = ideal(cache.S, minimal_generating_set(saturation(prod_ideal, cache.m_irrel)))

    cache.L_cache[m] = Lm
    return Lm
end

# 4.
function plurigenus!(cache::PlurigenusCache, m::Int)
    deg = m * cache.a
    deg < 0 && return 0

    Lm = get_saturated_ideal!(cache, m)
    dim_IX = get!(cache.IX_dim_cache, deg) do
        ideal_component_dim(cache.IX, deg)
    end
    dim_Lm = ideal_component_dim(Lm, deg)

    return dim_Lm - dim_IX
end

# 5.
function get_pluricanonical_generator(cache::PlurigenusCache, m::Int)
    deg = m * cache.a
    Lm = get_saturated_ideal!(cache, m)

    G_IX = groebner_basis(cache.IX)
    G_Lm = groebner_basis(Lm)

    for g in G_Lm
        if total_degree(g) == deg
            rem = reduce(g, G_IX)
            if !iszero(rem)
                return rem
            end
        end
    end

    error("Expected P_m == 1, found no non-zero section.")
end

# 6.
function pluricanonical_divisor_ideal(cache::PlurigenusCache, m::Int)
    F = get_pluricanonical_generator(cache, m)
    Lm = get_saturated_ideal!(cache, m)

    C = quotient(cache.IX + ideal(cache.S, [F]), Lm)
    return saturation(C, cache.m_irrel)
end

# 7.
function Ksquare(cache::PlurigenusCache, chi::Int, P_OX)
    shift = 2 * cache.a
    L2 = get_saturated_ideal!(cache, 2)
    P_quot = hilbert_polynomial(quo(cache.S, L2)[1])
    P_untwisted = P_OX - P_quot
    t = gen(parent(P_OX))
    P_2K = evaluate(P_untwisted, t + shift)
    return Int(P_2K(0)) - chi
end

# D. Classification
####################

# 1. Optimized is_bielliptic using precomputed invariants and early exits
function is_bielliptic(cache::PlurigenusCache, q::Int, K2::Int, P::Vector{Int})
    # 1. Fail-fast on irregularity
    q != 1 && return false

    # 2. Filter against the 4 valid (P_1, ..., P_6) bielliptic tuples
    P_tup = Tuple(P)
    valid_tuples = (
        (0, 1, 0, 1, 0, 1), # m = 2
        (0, 0, 1, 0, 0, 1), # m = 3
        (0, 0, 0, 1, 0, 0), # m = 4
        (0, 0, 0, 0, 0, 1)  # m = 6
    )
    !(P_tup in valid_tuples) && return false

    # 3. Inspect unique effective divisor D_m in |m K_X|
    m = findfirst(==(1), P)
    I_curr = saturation(pluricanonical_divisor_ideal(cache, m))

    # Empty divisor => m K_X ~ 0 => Minimal bielliptic
    is_one(I_curr) && return true

    # Minimal model (K^2 == 0) with non-empty D_m cannot be bielliptic
    K2 == 0 && return false

    # 4. Peel off m * Supp(D) iteratively over the base field k (no k_bar needed).
    # X is bielliptic iff D_m = m * Delta as divisors (every geometric component has
    # multiplicity divisible by m), which holds iff every peeling step leaves remainder >= 0.
    while !is_one(I_curr)
        J_red = saturation(radical(I_curr))
        J_m = saturation(J_red^m+cache.IX)

        # Every geometric component must appear with multiplicity >= m
        !is_subset(I_curr, J_m) && return false

        # Subtract m * Supp(D_curr) from D_curr via ideal quotient
        I_curr = saturation(quotient(I_curr, J_m))
    end

    return true
end

# 2. Main classification function
@doc raw"""
    enriques_kodaira(X::AbsProjectiveVariety)

Given a smooth, projective variety `X` in characteristic 0, return the Enriques-Kodaira type of `X`.

In particular, return the basic invariants and the first six plurigenera of `X`.

!!! note
    The function computes the most basic invariants and proceeds then by successively computing the first six plurigenera $P_1, ..., P_6$ if all are needed. In the output, we write -1 for each $P_m$ which was neither needed nor could it directly be inferred from the computed data. For example, the Castelnuovo criterion states that `X` is rational iff both the irregularity $q$ and $P_2$ are zero. So only $P_1$ and $P_2$ are needed. On the other hand, all plurigenera of a rational surface are known to be zero.

!!! note
    The function does not check smoothness. If you are uncertain, enter `is_smooth(X)` first.

!!! warning
    In algebraic geometry experiments which actually aim at finding or studying particular examples over $\mathbb C$, it is often convenient to first work over a finite field to speed up computations. Once promising examples and/or geometric evidence have been found, and no theoretical argument is known for deducing the corresponding results in characteristic zero, one has to verify the results by computations in characteristic zero. The implementation discussed here is based on surface theory over  $\mathbb C$ (on the computer, the surfaces are defined over an exact subfield of $\mathbb C$ which can be handled by OSCAR). In order to allow for experiments in finite characteristic in first tests, we do not force a characteristic-zero restriction. Note, however, that surface theory behaves differently in finite characteristic. So working with an algorithm based on characteristic zero theory does not allow us to draw conclusions with respect to surface classification in finite characteristic.

# Examples

```jldoctest
julia> X = bordiga()
Projective variety
  in projective 4-space over GF(31991) with coordinates [x, y, z, u, v]
defined by ideal with 4 generators

julia> L = Oscar.enriques_kodaira(X)
(kodaira_dim = -Inf, class = "rational", invariants = (pg = 0, q = 0, chi = 1, K2 = -1, KH = -2, deg = 6, pi = 3), plurigenera = [0, 0, 0, 0, 0, 0])

```

```jldoctest
julia> X = quintic_elliptic_scroll()
Projective variety
  in projective 4-space over GF(31991) with coordinates [x, y, z, u, v]
defined by ideal with 10 generators

julia> L = Oscar.enriques_kodaira(X)
(kodaira_dim = -Inf, class = "ruled surface over curve of genus 1", invariants = (pg = 0, q = 1, chi = 0, K2 = 0, KH = -5, deg = 5, pi = 1), plurigenera = [0, 0, 0, 0, 0, 0])
```

```jldoctest
julia> X = enriques_d9_pi6()
Projective variety
  in projective 4-space over GF(31991) with coordinates [x, y, z, u, v]
defined by ideal with 15 generators

julia> L = Oscar.enriques_kodaira(X)
(kodaira_dim = 0, class = "enriques", invariants = (pg = 0, q = 0, chi = 1, K2 = -1, KH = 1, deg = 9, pi = 6), plurigenera = [0, 1, 0, 1, 0, 1])
```

```jldoctest
julia> X = k3_d9_pi8()
Projective variety
  in projective 4-space over GF(31991) with coordinates [x, y, z, u, v]
defined by ideal with 6 generators

julia> L = Oscar.enriques_kodaira(X)
(kodaira_dim = 0, class = "K3", invariants = (pg = 1, q = 0, chi = 2, K2 = -5, KH = 5, deg = 9, pi = 8), plurigenera = [1, 1, 1, 1, 1, 1])

```

```jldoctest
julia> X = abelian_d10_pi6()
Projective variety
  in projective 4-space over GF(31991) with coordinates [x, y, z, u, v]
defined by ideal with 19 generators

julia> L = Oscar.enriques_kodaira(X)
(kodaira_dim = 0, class = "abelian", invariants = (pg = 1, q = 2, chi = 0, K2 = 0, KH = 0, deg = 10, pi = 6), plurigenera = [1, 1, 1, 1, 1, 1])

```

```jldoctest
julia> X = bielliptic_d10_pi6()
Projective variety
  in projective 4-space over GF(911) with coordinates [x, y, z, u, v]
defined by ideal with 26 generators

julia> Oscar.enriques_kodaira(X)
(kodaira_dim = 0, class = "bielliptic", invariants = (pg = 0, q = 1, chi = 0, K2 = 0, KH = 0, deg = 10, pi = 6), plurigenera = [0, 0, 1, 0, 0, 1])

```

```jldoctest
julia> X = elliptic_d7_pi6()
Projective variety
  in projective 4-space over GF(31991) with coordinates [x, y, z, u, v]
defined by ideal with 3 generators

julia> L = Oscar.enriques_kodaira(X)
(kodaira_dim = 1, class = "properly elliptic", invariants = (pg = 2, q = 0, chi = 3, K2 = 0, KH = 3, deg = 7, pi = 6), plurigenera = [2, 3, 4, 5, -1, 7])

```

```jldoctest
# Fermat quintic surface in P^3
julia> PP3 = projective_space(QQ, [:x0, :x1, :x2, :x3]);

julia> S = homogeneous_coordinate_ring(PP3);

julia> x0, x1, x2, x3 = gens(S);

julia> f = x0^5 + x1^5 + x2^5 + x3^5;

julia> X_min = variety(ideal(S, [f]))
Projective variety
  in projective 3-space over QQ with coordinates [x0, x1, x2, x3]
defined by ideal (x0^5 + x1^5 + x2^5 + x3^5)

julia> L = Oscar.enriques_kodaira(X_min)
(kodaira_dim = 2, class = "general type", invariants = (pg = 4, q = 0, chi = 5, K2 = 5, KH = 5, deg = 5, pi = 6), plurigenera = [4, 10, 20, 35, 55, 80])
```
"""
function enriques_kodaira(X::AbsProjectiveVariety)
    #  We use criteria involving plurigenera and and other invariants.
    # These are based on classical results on surfaces such as
    # Bombieri's theorem or Mumford (Kawamata-Viehweg) vanishing.
    # Kodaira's canonical bundle formula is helpful for
    # distinguishing the Enriques-Kodaira types of surfaces
    # with an elliptic fibration.
    # Note that some of what we do is wrong
    # in finite characterstic.

    I = defining_ideal(X)
    S = base_ring(I)
    @assert is_standard_graded(S)
    @req dim(I) == 3 "The given variety is not a surface."
    A, _ = quo(S, I)

    # 1. Extract cheapest invariants
    P_A = hilbert_polynomial(A)
    deg = Int(2 * coeff(P_A, 2))
    KH = -Int(2 * coeff(P_A, 1))
    chi = Int(coeff(P_A, 0))
    p_a = chi - 1
    pi = div(KH + deg, 2) + 1

    # 2. Setup M1 and Plurigenera Cache
    n = ngens(S) - 1
    M1 = n <= 5 ? canonical_module(X) : canonical_module_projection(X)
    cache = init_plurigenus_cache(S, I, M1)

    # 3. P1 = p_g, q
    P1 = plurigenus!(cache, 1)
    q = 1 + P1 - chi

    # 4. P2 & K^2
    P2 = plurigenus!(cache, 2)
    K2 = Ksquare(cache, chi, P_A)
    invariants = (pg = P1, q = q, chi = chi, K2 = K2, KH = KH, deg = deg, pi = pi)

    if p_a <= -2 # Short-cut: Sufficient condition (chi <= -1 => kappa = -Inf)
        return (
            kodaira_dim = -Inf,
            class = "ruled surface over curve of genus $q",
            invariants = invariants,
            plurigenera = zeros(Int, 6)
        )
    end

    if q == 0 && P2 == 0 # iff, Castelnuovo rationality criterion
        return (
            kodaira_dim = -Inf,
            class = "rational",
            invariants = invariants,
            plurigenera = zeros(Int, 6)
        )
    end

     if q == 0 && P1 == P2 == 1 # iff K3
        return (
            kodaira_dim = 0,
            class = "K3",
            invariants = invariants,
            plurigenera = ones(Int, 6)
        )
    end

    if q == 2 && P1 == P2 == 1 # iff abelian, Enriques / Chen-Hacon criterion
        return (
            kodaira_dim = 0,
            class = "abelian",
            invariants = invariants,
            plurigenera = ones(Int, 6)
        )
    end

    if q == 2 && P1 == 1 && P2 != 1 # Short-cut: Sufficient condition for kappa = 1
        return (
            kodaira_dim = 1,
            class = "properly elliptic",
            invariants = invariants,
            plurigenera = [P1, P2, -1, -1, -1, -1]
        )
    end

    # 5. P3
    P3 = plurigenus!(cache, 3)

     if P1 == q == 0 && P2 == 1 && P3 == 0 # iff Enriques; P3 == 0 excludes Dolgachev;
        return (
            kodaira_dim = 0,
            class = "enriques",
            invariants = invariants,
            plurigenera = [0, 1, 0, 1, 0, 1]
        )
    end


    if P1 == q == 0 && P2 == 1 && P3 != 0 # Sufficient condition for kappa = 1
        return (
            kodaira_dim = 1,
            class = "properly elliptic",
            invariants = invariants,
            plurigenera = [P1, P2, P3, -1, -1, -1]
        )
    end

    # 6. P4 & General Type check (skip comp. of P5 if !xxx)
    P4 = plurigenus!(cache, 4)

    if P2 >= 2 && P3>= 4 && P4 >= 7 # xxx; if otherwise, surface not of gen. type
        P5 = plurigenus!(cache, 5)
        if P5 - P4 - P3 + P2 >= 2 # iff for general type
            K2min = P2 - chi
            plurigenera = [P1, P2, P3, P4, P5 , chi + div(6 * (6 - 1), 2) * K2min]
            return (
                kodaira_dim = 2,
                class = "general type",
                invariants = invariants,
                plurigenera = plurigenera
            )
        end
    else
        P5 = -1
    end

    # 7. P6 & Ruled check
    P6 = plurigenus!(cache, 6)

    if P4 == P6 == 0 # Enriques criterion for ruled surfaces
        return (
            kodaira_dim = -Inf,
            class = "ruled surface over curve of genus $q",
            invariants = invariants,
            plurigenera = zeros(Int, 6)
        )
    end

    # 8. Decide between bielliptic and properly elliptic
    # Only compute P5 now if q == 1 (the sole case where bielliptic is possible)
    if q == 1 && P5 == -1
        P5 = plurigenus!(cache, 5)
    end

    P_vec = [P1, P2, P3, P4, P5, P6]

    if is_bielliptic(cache, q, K2, P_vec)
        return (
            kodaira_dim = 0,
            class = "bielliptic",
            invariants = invariants,
            plurigenera = P_vec
        )
    else
        # Note: If q != 1, P5 was skipped but kept as -1 to save a full saturation step
        return (
            kodaira_dim = 1,
            class = "properly elliptic",
            invariants = invariants,
            plurigenera = [P1, P2, P3, P4, P5, P6]
        )
    end
end
