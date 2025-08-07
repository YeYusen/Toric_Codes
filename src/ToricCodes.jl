module ToricCodes

using Plots

export ToricCode, resize!, B_p!, A_s!

""" Small helpers """
@inline idx(i, N) = mod(i, N) + 1              # 0‑based → 1‑based mod index
@inline toggle!(M::AbstractMatrix, i, j) = (M[i, j] = !M[i, j])

############################
#  Data structure & create #
############################

"""
    ToricCode(nx::Int, ny::Int = nx)

Create an **nₓ × nᵧ** periodic square lattice (torus).  Internal edge
arrays store one entry per *bond* rather than per geometric line; i.e.

* `h_edges[y,x]`  toggles the bond from `(x, y)` to `(x+1 mod nx, y)`
* `v_edges[y,x]`  toggles the bond from `(x, y)` to `(x, y+1 mod ny)`

All indexing is 0‑based when you call `B_p!` and `A_s!`.
"""
mutable struct ToricCode
    nx::Int
    ny::Int
    h_edges::BitMatrix        # (ny × nx)
    v_edges::BitMatrix        # (ny × nx)
    dual_plaq::BitMatrix      # (ny × nx)
    plt::Plots.Plot
end

function ToricCode(nx::Int, ny::Int = nx)
    tc = ToricCode(nx, ny, falses(ny, nx), falses(ny, nx), falses(ny, nx), plot())
    redraw!(tc)
    tc
end

function resize!(tc::ToricCode, nx::Int, ny::Int = nx)
    tc.nx, tc.ny = nx, ny
    tc.h_edges   = falses(ny, nx)
    tc.v_edges   = falses(ny, nx)
    tc.dual_plaq = falses(ny, nx)
    redraw!(tc)
    tc
end

###############################
# Graphic back‑end (Plots.jl) #
###############################

function collect_segments(tc::ToricCode)
    black = Tuple{Vector{Float64}, Vector{Float64}}[]
    red   = Tuple{Vector{Float64}, Vector{Float64}}[]

    # horizontal bonds
    for y in 0:tc.ny-1, x in 0:tc.nx-1
        seg = ([x, x+1], [y, y])
        (tc.h_edges[y+1, x+1] ? push!(red, seg) : push!(black, seg))
    end
    # vertical bonds
    for y in 0:tc.ny-1, x in 0:tc.nx-1
        seg = ([x, x], [y, y+1])
        (tc.v_edges[y+1, x+1] ? push!(red, seg) : push!(black, seg))
    end
    black, red
end

function collect_dual_segments(tc::ToricCode)
    dashed = Tuple{Vector{Float64}, Vector{Float64}}[]
    for y in 0:tc.ny-1, x in 0:tc.nx-1
        tc.dual_plaq[y+1, x+1] || continue
        # centre (x+0.5, y+0.5)
        push!(dashed, ([x,   x+1], [y+0.5, y+0.5]))    # bottom
        push!(dashed, ([x+1, x+1], [y,     y+1  ]))    # right
        push!(dashed, ([x,   x+1], [y+0.5, y+0.5]))    # top (same y)
        push!(dashed, ([x,   x  ], [y,     y+1  ]))    # left
    end
    dashed
end

function redraw!(tc::ToricCode)
    black, red = collect_segments(tc)
    dashed     = collect_dual_segments(tc)

        # add ½‑cell padding so boundary bonds aren’t clipped by the axis box
    margin = 0.5
    plt = plot(; aspect_ratio = 1,
                 xlim = (-margin, tc.nx + margin),
                 ylim = (-margin, tc.ny + margin),
                 legend = false, framestyle = :none,
                 )

    for (xs, ys) in black
        plot!(plt, xs, ys, color = :black, linewidth = 2)
    end
    for (xs, ys) in red
        plot!(plt, xs, ys, color = :red, linewidth = 4)
    end
    for (xs, ys) in dashed
        plot!(plt, xs, ys, color = :gray, linewidth = 2, linestyle = :dash)
    end

    tc.plt = plt
end

############################
# Toric‑code operators      #
############################

"""
    B_p!(tc, (px, py))

Plaquette operator **Bᵖ** on plaquette `(px, py)` (0‑based, periodic).
"""
function B_p!(tc::ToricCode, p::Tuple{Int, Int})
    (px, py) = p
    @assert px ≥ 0 && py ≥ 0 "negative index"

    # horizontal edges: top and bottom
    toggle!(tc.h_edges, idx(py,   tc.ny), idx(px,   tc.nx))
    toggle!(tc.h_edges, idx(py+1, tc.ny), idx(px,   tc.nx))
    # vertical edges: left and right
    toggle!(tc.v_edges, idx(py, tc.ny),   idx(px,     tc.nx))
    toggle!(tc.v_edges, idx(py, tc.ny),   idx(px+1,   tc.nx))

    redraw!(tc)
    tc
end

"""
    A_s!(tc, (sx, sy))

Star operator **Aˢ** on site `(sx, sy)` (0‑based, periodic).
"""
function A_s!(tc::ToricCode, s::Tuple{Int, Int})
    (sx, sy) = s
    @assert sx ≥ 0 && sy ≥ 0 "negative index"

    # horizontal bonds incident to the site
    toggle!(tc.h_edges, idx(sy, tc.ny), idx(sx,   tc.nx))       # bond to +x
    toggle!(tc.h_edges, idx(sy, tc.ny), idx(sx-1, tc.nx))       # bond from −x

    # vertical bonds incident to the site
    toggle!(tc.v_edges, idx(sy,   tc.ny), idx(sx, tc.nx))       # bond to +y
    toggle!(tc.v_edges, idx(sy-1, tc.ny), idx(sx, tc.nx))       # bond from −y

    # dual plaquette centred at (sx+½, sy+½)
    toggle!(tc.dual_plaq, idx(sy, tc.ny), idx(sx, tc.nx))

    redraw!(tc)
    tc
end

end # module
