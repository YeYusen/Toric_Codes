module ToricCodes

using Plots

# Use the gr() backend for consistency and better performance
gr()

export ToricCode, A_s!, B_p!

# The main struct, now with state tracking for both primal errors and dual syndromes
mutable struct ToricCode
    N::Int
    M::Int
    flipped_h::Matrix{Bool}       # Primal lattice: true = flipped horizontal bond (red)
    flipped_v::Matrix{Bool}       # Primal lattice: true = flipped vertical bond (red)
    syndrome_vis::Matrix{Bool}    # Dual lattice: true = dashed syndrome at this vertex
    plt::Plots.Plot
end

# Forward declaration for the constructor
function ToricCode(N::Int, M::Int=N)
    # Initialize all states to false (no errors or syndromes)
    flipped_h = falses(N, M)
    flipped_v = falses(N, M)
    syndrome_vis = falses(N, M)
    plt = plot() # Placeholder

    # Create the struct instance
    tc = ToricCode(N, M, flipped_h, flipped_v, syndrome_vis, plt)
    
    # Perform the initial, clean draw
    redraw_plot!(tc)
    
    return tc
end

# Helper to draw a bond on the DUAL lattice with PBC
function draw_dual_bond!(plt, p1_center, p2_center, N, M; kwargs...)
    r1, c1 = p1_center; r2, c2 = p2_center
    if abs(r1 - r2) >= N - 1 # Horizontal wrap
        p_left, p_right = r1 < r2 ? (p1_center, p2_center) : (p2_center, p1_center)
        plot!(plt, [p_right[1], N], [p_right[2], p_right[2]]; label="", kwargs...)
        plot!(plt, [p_left[1], 0], [p_left[2], p_left[2]]; label="", kwargs...)
    elseif abs(c1 - c2) >= M - 1 # Vertical wrap
        p_bot, p_top = c1 < c2 ? (p1_center, p2_center) : (p2_center, p1_center)
        plot!(plt, [p_top[1], p_top[1]], [p_top[2], M]; label="", kwargs...)
        plot!(plt, [p_bot[1], p_bot[1]], [p_bot[2], 0]; label="", kwargs...)
    else # Standard bond
        plot!(plt, [r1, r2], [c1, c2]; label="", kwargs...)
    end
end

#=
This is the single source of truth for drawing. It completely regenerates
the plot based on the current state stored in the ToricCode object.
=#
function redraw_plot!(tc::ToricCode)
    N, M = tc.N, tc.M
    
    # Create a fresh plot canvas
    tc.plt = plot(
        aspect_ratio=:equal, legend=false, framestyle=:none,
        xticks=false, yticks=false, xlims=(-0.5, N + 0.5),
        ylims=(-0.5, M + 0.5), bg=:white
    )

    # Draw the base grid
    for j in 0:M; plot!(tc.plt, [0, N], [j, j], color=:black, lw=1); end
    for i in 0:N; plot!(tc.plt, [i, i], [0, M], color=:black, lw=1); end

    # Draw the flipped (red) bonds from state
    for r_idx in 1:N, c_idx in 1:M
        if tc.flipped_h[r_idx, c_idx]
            plot!(tc.plt, [r_idx - 1, r_idx], [c_idx - 1, c_idx - 1], color=:red, lw=3, label="")
        end
        if tc.flipped_v[r_idx, c_idx]
            plot!(tc.plt, [r_idx - 1, r_idx - 1], [c_idx - 1, c_idx], color=:red, lw=3, label="")
        end
    end

    # Draw the dashed syndromes from state
    for r_idx in 1:N, c_idx in 1:M
        if tc.syndrome_vis[r_idx, c_idx]
            r, c = r_idx - 1, c_idx - 1 # 0-indexed logic
            p_ur = (r + 0.5, c + 0.5)
            p_ul = (mod(r - 1, N) + 0.5, c + 0.5)
            p_lr = (r + 0.5, mod(c - 1, M) + 0.5)
            p_ll = (mod(r - 1, N) + 0.5, mod(c - 1, M) + 0.5)

            draw_dual_bond!(tc.plt, p_ul, p_ur, N, M; color=:dimgray, lw=2, style=:dash)
            draw_dual_bond!(tc.plt, p_ur, p_lr, N, M; color=:dimgray, lw=2, style=:dash)
            draw_dual_bond!(tc.plt, p_lr, p_ll, N, M; color=:dimgray, lw=2, style=:dash)
            draw_dual_bond!(tc.plt, p_ll, p_ul, N, M; color=:dimgray, lw=2, style=:dash)
        end
    end
end

"""
    B_p!(tc::ToricCode, p::Tuple{Int, Int})
Toggles the 4 qubits around plaquette `p` and redraws the lattice.
"""
function B_p!(tc::ToricCode, p::Tuple{Int, Int})
    N, M = tc.N, tc.M
    # Normalize inputs to be within the lattice bounds
    r = mod(p[1], N)
    c = mod(p[2], M)

    # Convert to 1-based Julia indices
    h_bot_idx = (r + 1, c + 1)
    h_top_idx = (r + 1, mod(c + 1, M) + 1)
    v_left_idx = (r + 1, c + 1)
    v_right_idx = (mod(r + 1, N) + 1, c + 1)

    # Toggle the state of the 4 qubits
    tc.flipped_h[h_bot_idx...] = !tc.flipped_h[h_bot_idx...]
    tc.flipped_h[h_top_idx...] = !tc.flipped_h[h_top_idx...]
    tc.flipped_v[v_left_idx...] = !tc.flipped_v[v_left_idx...]
    tc.flipped_v[v_right_idx...] = !tc.flipped_v[v_right_idx...]
    
    # Redraw the entire plot from the new state
    redraw_plot!(tc)
end

"""
    A_s!(tc::ToricCode, v::Tuple{Int, Int})
Toggles the 4 qubits around vertex `v` AND toggles the dual syndrome
visualization at `v`, then redraws the lattice.
"""
function A_s!(tc::ToricCode, v::Tuple{Int, Int})
    N, M = tc.N, tc.M
    # Normalize inputs to be within the lattice bounds
    r = mod(v[1], N)
    c = mod(v[2], M)
    
    # Convert to 1-based Julia indices
    v_idx = (r + 1, c + 1)
    h_right_idx = (r + 1, c + 1)
    h_left_idx = (mod(r - 1, N) + 1, c + 1)
    v_up_idx = (r + 1, c + 1)
    v_down_idx = (r + 1, mod(c - 1, M) + 1)
    
    # Toggle the state of the 4 primal qubits
    tc.flipped_h[h_right_idx...] = !tc.flipped_h[h_right_idx...]
    tc.flipped_h[h_left_idx...] = !tc.flipped_h[h_left_idx...]
    tc.flipped_v[v_up_idx...] = !tc.flipped_v[v_up_idx...]
    tc.flipped_v[v_down_idx...] = !tc.flipped_v[v_down_idx...]

    # Toggle the state of the dual syndrome visualization
    tc.syndrome_vis[v_idx...] = !tc.syndrome_vis[v_idx...]

    # Redraw the entire plot from the new state
    redraw_plot!(tc)
end

end # module ToricCodes