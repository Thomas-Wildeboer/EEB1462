using LinearAlgebra, Statistics, Distributions, Random, Printf

function generate_coefficients(n::Int, kappa::Float64, trace::Float64)
    if kappa == 1
        return fill(trace / n, n)
    end
    r = (1 / kappa)^(1 / (n - 1))
    scale = trace * (1 - r) / (1 - r^n)
    return scale .* (r .^ (0:(n - 1)))
end

function generate_cov_matrix(
    m::Int;
    kappa::Float64 = 1.0,
    trace::Float64 = Float64(m)
)
    I(m) .* generate_coefficients(m, kappa, trace)
end

@inline step_z!(z::Vector{Float64}, th::Vector{Float64}, A, B) = (z .= A*z .+ B*th)

function write_newick(path::AbstractString, newick::AbstractString)
    open(path, "w") do io
        println(io, newick)
    end
end

function write_nexus(path::AbstractString,
                     tip_labels::Vector{String},
                     disc_chars::AbstractMatrix{Int};
                     k_states::Int)

    p_chars, n_tips = size(disc_chars)

    base_symbols = collect("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ")
    symbols_str = String(base_symbols[1:k_states])

    open(path, "w") do io
        println(io, "#NEXUS")
        println(io)

        # DATA block
        println(io, "BEGIN DATA;")
        @printf(io, "  DIMENSIONS NTAX=%d NCHAR=%d;\n", n_tips, p_chars)
        @printf(io, "  FORMAT DATATYPE=STANDARD SYMBOLS=\"%s\" MISSING=? GAP=-;\n", symbols_str)
        println(io, "  MATRIX")
        for i in 1:n_tips
            name = tip_labels[i]
            buf = IOBuffer()
            for j in 1:p_chars
                state_idx = disc_chars[j, i]
                c = base_symbols[state_idx]
                print(buf, c)
            end
            seq = String(take!(buf))
            @printf(io, "  %-20s %s\n", name, seq)
        end
        println(io, "  ;")
        println(io, "END;")
        println(io)
    end
end

function write_tnt_matrix(path::AbstractString,
                          tip_labels::Vector{String},
                          disc_chars::AbstractMatrix{Int};
                          k_states::Int)

    p_chars, n_tips = size(disc_chars)

    base_symbols = collect("01234")

    open(path, "w") do io
        println(io, "xread")

        # NCHAR NTAX
        println(io, "$(p_chars) $(n_tips)")

        # taxa rows
        for i in 1:n_tips
            name = tip_labels[i]
            buf = IOBuffer()
            for j in 1:p_chars
                s = disc_chars[j, i]
                c = base_symbols[s]
                print(buf, c)
            end
            seq = String(take!(buf))
            println(io, name, " ", seq)
        end

        println(io, ";")
        println(io, "proc/;")
    end
end

mutable struct NodeInfo
    parent::Int
    children::Vector{Int}
    start_time::Int
    end_time::Int
    label::String
end

mutable struct Lineage
    node_id::Int
    z::Vector{Float64}
    th::Vector{Float64}
    logN::Float64
end

function newick_subtree(node_id::Int, nodes::Vector{NodeInfo}; is_root::Bool=false)
    node = nodes[node_id]
    if isempty(node.children)
        bl = max(node.end_time - node.start_time, 1)
        label = node.label == "" ? "u$(node_id)" : node.label
        return "$(label):$(bl)"
    else
        child_strs = [newick_subtree(c, nodes) for c in node.children]
        inner = "(" * join(child_strs, ",") * ")"
        if is_root
            return inner * ";"
        else
            bl = max(node.end_time - node.start_time, 1)
            return inner * ":" * string(bl)
        end
    end
end

function simulate(G::AbstractMatrix,
                  E::AbstractMatrix,
                  omega::AbstractMatrix;
                  F::Float64,
                  K::Float64,
                  T::Int,
                  Sigma_theta,
                  lambda0::Float64,
                  K_lineages::Float64,
                  N_init::Int,
                  rng::AbstractRNG)

    m  = size(G, 1)
    Im = I(m)
    Omega  = Matrix(omega + G + E)
    Oinv = inv(Omega)
    A, B = Im - G * Oinv, G * Oinv

    Osel_inv = inv(Matrix(omega))
    Fhat     = F
    logK     = log(K)
    max_neg  = max(1.0, 0.5 * log(K))

    nodes = NodeInfo[]
    push!(nodes, NodeInfo(0, Int[], 0, T, ""))
    next_label_id = 1
    nodes[1].label = "t$(next_label_id)"

    actives = Lineage[]
    for i in 1:N_init
        if i == 1
            push!(actives, Lineage(1, zeros(m), zeros(m), logK))
        else
            parent = 1
            child_id = length(nodes) + 1
            next_label_id += 1
            label = "t$(next_label_id)"
            push!(nodes, NodeInfo(parent, Int[], 0, T, label))
            push!(nodes[parent].children, child_id)
            push!(actives, Lineage(child_id, zeros(m), zeros(m), logK))
        end
    end

    extinct_count = 0

    t_last = 0
    for t in 1:T
        t_last = t
        if isempty(actives)
            break
        end

        n_extant = length(actives)
        p_spec_t = clamp(lambda0 * (1 - n_extant / K_lineages), 0.0, 1.0)

        new_actives = Lineage[]

        for lin in actives
            # Brownian motion of the optimum
            lin.th .+= rand(rng, MvNormal(zeros(m), Sigma_theta))

            step_z!(lin.z, lin.th, A, B)

            lag = lin.z .- lin.th
            logR = log(Fhat) - 0.5 * dot(lag, Osel_inv * lag)
            lin.logN = min(logK, lin.logN + clamp(logR, -max_neg, 50.0))

            if lin.logN <= 0.0
                nodes[lin.node_id].end_time = t
                extinct_count += 1
                continue
            end

            if rand(rng) < p_spec_t
                nodes[lin.node_id].end_time = t

                next_label_id += 1
                child1_id = length(nodes) + 1
                child1_label = "t$(next_label_id)"

                next_label_id += 1
                child2_id = length(nodes) + 2
                child2_label = "t$(next_label_id)"

                push!(nodes, NodeInfo(lin.node_id, Int[], t, T, child1_label))
                push!(nodes, NodeInfo(lin.node_id, Int[], t, T, child2_label))

                push!(nodes[lin.node_id].children, child1_id)
                push!(nodes[lin.node_id].children, child2_id)

                push!(new_actives, Lineage(child1_id, copy(lin.z), copy(lin.th), lin.logN))
                push!(new_actives, Lineage(child2_id, copy(lin.z), copy(lin.th), lin.logN))
            else
                push!(new_actives, lin)
            end
        end

        actives = new_actives
    end

    for lin in actives
        nodes[lin.node_id].end_time = t_last
    end

    newick = newick_subtree(1, nodes; is_root=true)

    ntips = length(actives)
    tip_labels = [nodes[lin.node_id].label for lin in actives]
    tip_traits = zeros(m, ntips)
    tip_logN   = zeros(ntips)
    for (j, lin) in enumerate(actives)
        tip_traits[:, j] .= lin.z
        tip_logN[j] = lin.logN
    end

    return newick, tip_labels, tip_traits, tip_logN, extinct_count
end

function continuous_to_discrete(tip_traits::AbstractMatrix{<:Real};
                                q_low::Float64 = 0.2,
                                q_high::Float64 = 0.8)
    m, n = size(tip_traits)
    Z = Matrix{Float64}(tip_traits)

    disc = Matrix{Int}(undef, m, n)
    norm = Normal()

    # fixed thresholds in standard-normal units (same for all traits)
    lo = quantile(norm, q_low)
    hi = quantile(norm, q_high)

    for j in 1:m
        y = @view Z[j, :]

        # standardize trait j
        μ = mean(y)
        σ = std(y)
        σ == 0 && (σ = 1.0)
        y_std = (y .- μ) ./ σ

        # assign states: 1 (low), 2 (mid), 3 (high)
        @inbounds for i in 1:n
            v = y_std[i]
            s::Int=0
            if v <= lo
                s = 1
            elseif v <= hi
                s = 2
            else
                s = 3
            end
            disc[j, i] = s
        end
    end

    return disc
end

# parameters
n_reps = 50 

seed = 9999
rng = MersenneTwister(seed)

m = 100

kappa_list       = [1.0, 1500.0]
Sigma_theta_list = [1e-4 .* I(m), 1e-6 .* I(m)]
lambda0_list     = [1e-4, 1e-5]

omega = 200.0 .* I(m)
E     = Diagonal(ones(m))
F, K  = 2.0, 10000.0
T     = 1_000_000

K_lineages = 5.0
N_init     = 1

k_states = 5
p_chars  = m

for κ in kappa_list
    G = generate_cov_matrix(m; kappa = κ, trace = 15.0)

    for lambda0 in lambda0_list
        lambda0_tag = @sprintf("lambda0_%g", lambda0)

        for St in Sigma_theta_list

            St_scale = St[1,1]   # St = c*I
            combo_tag = @sprintf("kappa_%g_sigma_%g", κ, St_scale)

            for rep in 1:n_reps
                rng_rep = MersenneTwister(seed + rep)

                rep_tag = @sprintf("%s_%s_rep_%03d", combo_tag, lambda0_tag, rep)

                newick, tip_labels, tip_traits, tip_logN, ex = simulate(
                    G, E, omega;
                    F = F, K = K,
                    T = T,
                    Sigma_theta = St,
                    lambda0 = lambda0,
                    K_lineages = K_lineages,
                    N_init = N_init,
                    rng = rng_rep
                )

                print("$(rep_tag): extinct = $(ex), ntips = $(length(tip_labels))\n")

                disc_chars = continuous_to_discrete(tip_traits)

                write_newick("./results/" * rep_tag * ".tre", newick)

                write_nexus("./results/" * rep_tag * ".nex",
                            tip_labels, disc_chars;
                            k_states = k_states)

                write_tnt_matrix("./results/" * rep_tag * ".tnt",
                                    tip_labels, disc_chars;
                                    k_states = k_states)
            end
        end
    end
end