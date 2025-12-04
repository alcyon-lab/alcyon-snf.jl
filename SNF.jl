include("extended_euclid.jl")
using LinearAlgebra

function row_swap!(B::Matrix{Int}, U::Matrix{Int}, i::Int, k::Int)
    B[i, :], B[k, :] = B[k, :], B[i, :]
    U[i, :], U[k, :] = U[k, :], U[i, :]
end

function col_swap!(B::Matrix{Int}, V::Matrix{Int}, j::Int, k::Int)
    B[:, j], B[:, k] = B[:, k], B[:, j]
    V[:, j], V[:, k] = V[:, k], V[:, j]
end

function row_add!(B::Matrix{Int}, U::Matrix{Int}, i::Int, k::Int, λ::Int)
    B[i, :] .+= λ .* B[k, :]
    U[i, :] .+= λ .* U[k, :]
end

function col_add!(B::Matrix{Int}, V::Matrix{Int}, j::Int, k::Int, λ::Int)
    B[:, j] .+= λ .* B[:, k]
    V[:, j] .+= λ .* V[:, k]
end

function row_comb!(B::Matrix{Int}, U::Matrix{Int},
                   i::Int, k::Int, a::Int, b::Int, c::Int, d::Int)
    old_k = copy(B[k, :])
    old_i = copy(B[i, :])
    B[k, :] .= a .* old_k .+ b .* old_i
    B[i, :] .= c .* old_k .+ d .* old_i

    old_uk = copy(U[k, :])
    old_ui = copy(U[i, :])
    U[k, :] .= a .* old_uk .+ b .* old_ui
    U[i, :] .= c .* old_uk .+ d .* old_ui
end

function col_comb!(B::Matrix{Int}, V::Matrix{Int},
                   j::Int, k::Int, a::Int, b::Int, c::Int, d::Int)
    old_k = copy(B[:, k])
    old_j = copy(B[:, j])
    B[:, k] .= a .* old_k .+ b .* old_j
    B[:, j] .= c .* old_k .+ d .* old_j

    old_vk = copy(V[:, k])
    old_vj = copy(V[:, j])
    V[:, k] .= a .* old_vk .+ b .* old_vj
    V[:, j] .= c .* old_vk .+ d .* old_vj
end

function smith_normal_form(A::Matrix{Int})
    m, n = size(A)
    B = copy(A)
    U = Matrix{Int}(I, m, m)
    V = Matrix{Int}(I, n, n)

    k = 1
    while k ≤ m && k ≤ n
        piv_found = false
        p_i, p_j = k, k
        best = typemax(Int)

        for i in k:m, j in k:n
            if B[i, j] != 0
                x = abs(B[i, j])
                if x < best
                    best = x
                    p_i, p_j = i, j
                    piv_found = true
                end
            end
        end

        if !piv_found
            break
        end

        if p_i != k
            row_swap!(B, U, p_i, k)
        end
        if p_j != k
            col_swap!(B, V, p_j, k)
        end

        for i in k+1:m
            if B[i, k] != 0
                a = B[k, k]
                b = B[i, k]

                d, x, y = extended_euclid(a, b)  
                c  = -b ÷ d
                d2 =  a ÷ d

                row_comb!(B, U, i, k, x, y, c, d2)
            end
        end

        for j in k+1:n
            if B[k, j] != 0
                a = B[k, k]
                b = B[k, j]

                d, x, y = extended_euclid(a, b)
                c  = -b ÷ d
                d2 =  a ÷ d

                col_comb!(B, V, j, k, x, y, c, d2)
            end
        end

        for i in k+1:m
            if B[i, k] != 0
                q = fld(B[i, k], B[k, k])
                if q != 0
                    row_add!(B, U, i, k, -q)
                end
            end
        end

        for j in k+1:n
            if B[k, j] != 0
                q = fld(B[k, j], B[k, k])
                if q != 0
                    col_add!(B, V, j, k, -q)
                end
            end
        end

        if B[k, k] < 0
            B[k, :] .*= -1
            U[k, :] .*= -1
        end

        k += 1
    end

    return U, B, V    # B = D_raw (diyagonal, ama henüz kanonik olmayabilir)
end

function smith_invariants_from_diag(diag_vals::Vector{Int})
    es = [abs(x) for x in diag_vals if x != 0]
    r = length(es)
    if r == 0
        return Int[]
    end

    G = Vector{Int}(undef, r)

    g1 = es[1]
    for i in 2:r
        g1 = gcd(g1, es[i])
    end
    G[1] = g1

    function gcd_products(k::Int)
        best = 0
        function dfs(start::Int, left::Int, acc::Int)
            if left == 0
                if best == 0
                    best = abs(acc)
                else
                    best = gcd(best, abs(acc))
                end
                return
            end
            for t in start:(r - left + 1)
                dfs(t + 1, left - 1, acc * es[t])
            end
        end
        dfs(1, k, 1)
        return best
    end

    for k in 2:r
        G[k] = gcd_products(k)
    end

    ds = Vector{Int}(undef, r)
    ds[1] = G[1]
    for k in 2:r
        ds[k] = div(G[k], G[k-1])
    end

    return ds
end

function canonicalize_diagonal(D_raw::Matrix{Int})
    m, n = size(D_raw)
    r = min(m, n)

    diag_vals = [D_raw[i, i] for i in 1:r]
    ds = smith_invariants_from_diag(diag_vals)

    D_can = zeros(Int, m, n)
    for i in 1:length(ds)
        D_can[i, i] = ds[i]
    end
    return D_can
end

function smith_normal_form_interface(py_array)
    A = Matrix{Int}(py_array)
    start_time = time()
    U, D_raw, V = smith_normal_form(A)
    D_can = canonicalize_diagonal(D_raw)
    duration = time() - start_time
    return D_can, duration
end
