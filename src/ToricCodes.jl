module ToricCodes

using Plots

# Use the gr() backend for consistency and better performance
gr()

export ToricCode, A_s!, B_p!

# The main struct for the Toric Code
mutable struct ToricCode
    N::Int
    M::Int
    # true = flipped (red), false = not flipped (black/invisible)
    flipped_h::Matrix{Bool} # Horizontal qubits
    flipped_v::Matrix{Bool} # Vertical qubits
    plt::Plots.Plot
end

# Forward declaration for the constructor
function ToricCode(N::Int, M::Int=N)
    # Initialize qubit states to all false (not flipped)
    flipped_h = falses(N, M)
    flipped_v = falses(N, M)
    
    # Create a placeholder plot object
    plt = plot()

    # Create the struct instance
    tc = ToricCode(N, M, flipped_h, flipped_v, plt)
    
    # Perform the initial draw
    draw_plot_from_state!(tc)
    
    return tc
end

#=
This is the main drawing function. It completely regenerates the plot
based on the current state of the qubits.
=#
function draw_plot_from_state!(tc::ToricCode)
    N, M = tc.N, tc.M
    
    # Create a fresh plot canvas
    tc.plt = plot(
        aspect_ratio=:equal,
        legend=false,
        framestyle=:none,
        xticks=false,
        yticks=false,
        xlims=(-0.5, N + 0.5),
        ylims=(-0.5, M + 0.5),
        bg=:white
    )

    # --- THIS SECTION IS FIXED ---
    # Draw the base grid correctly with two simple loops.
    # Draw all horizontal grid lines
    for j in 0:M
        plot!(tc.plt, [0, N], [j, j], color=:black, lw=1)
    end
    # Draw all vertical grid lines
    for i in 0:N
        plot!(tc.plt, [i, i], [0, M], color=:black, lw=1)
    end
    # --- END OF FIX ---

    # Draw the flipped (red) bonds on top
    # Note: Using 1-based indexing for arrays and 0-based for plotting coordinates
    for r_idx in 1:N, c_idx in 1:M
        # Draw flipped horizontal bonds
        if tc.flipped_h[r_idx, c_idx]
            # h-qubit at (r_idx, c_idx) connects vertex (r_idx-1, c_idx-1) to (r_idx, c_idx-1)
            plot!(tc.plt, [r_idx - 1, r_idx], [c_idx - 1, c_idx - 1], color=:red, lw=3, label="")
        end
        
        # Draw flipped vertical bonds
        if tc.flipped_v[r_idx, c_idx]
            # v-qubit at (r_idx, c_idx) connects vertex (r_idx-1, c_idx-1) to (r_idx-1, c_idx)
            plot!(tc.plt, [r_idx - 1, r_idx - 1], [c_idx - 1, c_idx], color=:red, lw=3, label="")
        end
    end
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

"""
    B_p!(tc::ToricCode, p::Tuple{Int, Int})

Applies an X operator loop to plaquette `p`. This toggles the state
of the 4 surrounding qubits and redraws the lattice.
"""
function B_p!(tc::ToricCode, p::Tuple{Int, Int})
    r, c = p # 0-indexed plaquette coordinate
    N, M = tc.N, tc.M

    # Convert 0-based user coords to 1-based Julia indices with PBC
    # Plaquette (r,c) is bounded by h-qubits (r,c) & (r,c+1) and v-qubits (r,c) & (r+1,c)
    h_bot_idx = (mod(r, N) + 1, mod(c, M) + 1)
    h_top_idx = (mod(r, N) + 1, mod(c + 1, M) + 1)
    v_left_idx = (mod(r, N) + 1, mod(c, M) + 1)
    v_right_idx = (mod(r + 1, N) + 1, mod(c, M) + 1)

    # Toggle the state of the 4 qubits
    tc.flipped_h[h_bot_idx...] = !tc.flipped_h[h_bot_idx...]
    tc.flipped_h[h_top_idx...] = !tc.flipped_h[h_top_idx...]
    tc.flipped_v[v_left_idx...] = !tc.flipped_v[v_left_idx...]
    tc.flipped_v[v_right_idx...] = !tc.flipped_v[v_right_idx...]
    
    # Redraw the entire plot from the new state
    draw_plot_from_state!(tc)
end

"""
    A_s!(tc::ToricCode, v::Tuple{Int, Int})

Applies a Z operator star to vertex `v`. This toggles the state of the 4
surrounding qubits and redraws the lattice, then adds the dual syndrome plot.
"""
function A_s!(tc::ToricCode, v::Tuple{Int, Int})
    r, c = v # 0-indexed vertex coordinate
    N, M = tc.N, tc.M
    
    # Convert 0-based user coords to 1-based Julia indices with PBC
    # Vertex (r,c) is touched by h-qubits (r,c) & (r-1,c) and v-qubits (r,c) & (r,c-1)
    h_right_idx = (mod(r, N) + 1, mod(c, M) + 1)
    h_left_idx = (mod(r - 1, N) + 1, mod(c, M) + 1)
    v_up_idx = (mod(r, N) + 1, mod(c, M) + 1)
    v_down_idx = (mod(r, N) + 1, mod(c - 1, M) + 1)
    
    # Toggle the state of the 4 qubits
    tc.flipped_h[h_right_idx...] = !tc.flipped_h[h_right_idx...]
    tc.flipped_h[h_left_idx...] = !tc.flipped_h[h_left_idx...]
    tc.flipped_v[v_up_idx...] = !tc.flipped_v[v_up_idx...]
    tc.flipped_v[v_down_idx...] = !tc.flipped_v[v_down_idx...]

    # Redraw the entire primal lattice from the new state
    draw_plot_from_state!(tc)
    
    # Now, draw the dual syndrome on top of the updated plot
    p_ur_center = (r + 0.5, c + 0.5)
    p_ul_center = (mod(r - 1, N) + 0.5, c + 0.5)
    p_lr_center = (r + 0.5, mod(c - 1, M) + 0.5)
    p_ll_center = (mod(r - 1, N) + 0.5, mod(c - 1, M) + 0.5)

    draw_dual_bond!(tc.plt, p_ul_center, p_ur_center, N, M; color=:dimgray, lw=2, style=:dash)
    draw_dual_bond!(tc.plt, p_ur_center, p_lr_center, N, M; color=:dimgray, lw=2, style=:dash)
    draw_dual_bond!(tc.plt, p_lr_center, p_ll_center, N, M; color=:dimgray, lw=2, style=:dash)
    draw_dual_bond!(tc.plt, p_ll_center, p_ul_center, N, M; color=:dimgray, lw=2, style=:dash)
end

end # module ToricCodes