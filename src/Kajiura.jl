# Kajiura (1963) filter: smoothing of co-seismic seafloor deformation by the
# water column before it is used as an initial sea-surface elevation.
#
# The sea-surface response to an instantaneous seafloor uplift dz in water of
# constant depth h is dz filtered by 1/cosh(k h) in wavenumber space.
# Equivalently, in physical space, it is a convolution with Kajiura's Green's function
#
#     eta(x,y) = ∫∫ G(r/h) dz(x',y') dx' dy' / h^2
#
#     G(r) = 1/π Σ_{n≥0} (-1)^n (2n+1) / ((2n+1)^2 + r^2)^(3/2)
#
# where r is the horizontal distance between (x,y) and (x',y').
# The spatial form allows the local water depth to be used at each point,
# which handles variable bathymetry. See e.g. Kajiura (1963), Bull. Earthq.
# Res. Inst. 41, 535-571; Glimsdal et al. (2013), J. Geophys. Res. 118, 4993-5007.

"""
    kajiuraG(r; nterms=60, naverage=10)

Kajiura (1963) Green's function for the sea-surface response to an
instantaneous point uplift of the seafloor. `r` is the horizontal distance
divided by the water depth. The function is normalised so that
`∫∫ G(r) dA = 1` (with `dA` in units of depth²).

The alternating image series is summed with `nterms` terms and accelerated by
`naverage` rounds of averaging of partial sums (Euler transform). The defaults
are accurate to near machine precision for `r ≲ 8`. Beyond that, `G` is below
`1e-6` and loses relative precision.
"""
function kajiuraG(r::Real; nterms::Integer=60, naverage::Integer=10)
    nterms > naverage >= 0 || throw(ArgumentError("need nterms > naverage >= 0"))
    # `naverage` rounds of averaging neighbouring partial sums S_n is the same as a
    # binomial-weighted mean of the last naverage+1 partial sums, so only those are needed.
    r2 = float(r)^2
    first = nterms - naverage - 1          # 0-based index of the first partial sum used
    s = 0.0
    acc = 0.0
    wt = 1.0                               # binomial(naverage, t), updated incrementally
    for n in 0:nterms-1
        a = 2n + 1
        q = a * a + r2
        s += (iseven(n) ? a : -a) / (q * sqrt(q))
        if n >= first
            t = n - first
            acc += wt * s
            wt = wt * (naverage - t) / (t + 1)
        end
    end
    return acc / 2.0^naverage / pi
end

# Lookup table of kajiuraG on [0, rmax] with linear interpolation (the series is
# too expensive to evaluate for every pair of grid points).
# Lookup table of kajiuraG as a function of s = r^2 on [0, rmax^2], with linear
# interpolation. Tabulating in r^2 avoids a sqrt per neighbour, and G is smooth
# in r^2 (it is an even function of r).
struct KajiuraTable
    invds::Float64
    smax::Float64
    g::Vector{Float64}
end
function KajiuraTable(rmax::Real; ds::Real=1e-3)
    smax = float(rmax)^2
    n = ceil(Int, smax / ds)
    g = [kajiuraG(sqrt(i * ds)) for i in 0:n+1]
    return KajiuraTable(1 / ds, smax, g)
end

# Tables depend only on rmax, so keep the ones already built
const _kajiuratables = Dict{Float64,KajiuraTable}()
const _kajiuralock = ReentrantLock()
_kajiuratable(rmax::Float64) = lock(() -> get!(() -> KajiuraTable(rmax), _kajiuratables, rmax), _kajiuralock)

# G(r) for s = r^2, zero beyond rmax. Branch-free so the caller's loop can vectorise.
@inline function (t::KajiuraTable)(s::Float64)
    u = min(s, t.smax) * t.invds
    i = unsafe_trunc(Int, u)
    f = u - i
    @inbounds g = (1 - f) * t.g[i+1] + f * t.g[i+2]
    return ifelse(s <= t.smax, g, 0.0)
end

# Width associated with each node of a (possibly non-uniform) monotonic grid
function _cellwidths(x::AbstractVector)
    n = length(x)
    n == 1 && return [1.0]
    w = Vector{Float64}(undef, n)
    w[1] = abs(x[2] - x[1])
    w[n] = abs(x[n] - x[n-1])
    for i in 2:n-1
        w[i] = abs(x[i+1] - x[i-1]) / 2
    end
    return w
end

function _checkfilterinput(x, y, dz, H, rmax, resolution)
    size(dz) == (length(x), length(y)) || throw(DimensionMismatch("size(dz) = $(size(dz)) must be (length(x), length(y)) = $((length(x), length(y)))"))
    size(H) == size(dz) || throw(DimensionMismatch("size(H) = $(size(H)) must match size(dz) = $(size(dz))"))
    rmax > 0 || throw(ArgumentError("rmax must be positive"))
    resolution > 0 || throw(ArgumentError("resolution must be positive"))
    (length(x) > 1 && length(y) > 1) || throw(ArgumentError("x and y need at least two points"))
    (issorted(x) || issorted(x, rev=true)) && (issorted(y) || issorted(y, rev=true)) || throw(ArgumentError("x and y must be monotonic"))
end

# A tensor-product grid of sources. Level 0 is the input grid; level L+1 merges
# 2x2 blocks of level L into one node at the area-weighted centroid, carrying
# the area-weighted mean deformation. Because node areas are separable
# (ax[k]*ay[l]), every level is again a tensor grid.
struct _SourceLevel
    xs::Vector{Float64}   # east coordinate (projected: m, geographic: degrees)
    ys::Vector{Float64}   # north coordinate [m]
    ax::Vector{Float64}   # relative node width  (E-W)
    ay::Vector{Float64}   # relative node height (N-S), includes cos(lat) on geographic grids
    D::Matrix{Float64}    # deformation (area-weighted mean over the block)
    dxs::Float64          # smallest spacing of xs
    dys::Float64          # smallest spacing of ys [m]
end

function _SourceLevel(xs, ys, ax, ay, D)
    _SourceLevel(xs, ys, ax, ay, D, minimum(abs, diff(xs)), minimum(abs, diff(ys)))
end

function _coarsen(v::Vector{Float64}, w::Vector{Float64})
    n = cld(length(v), 2)
    vc = Vector{Float64}(undef, n)
    wc = Vector{Float64}(undef, n)
    for K in 1:n
        k1 = 2K - 1
        k2 = min(2K, length(v))
        ws = k2 == k1 ? w[k1] : w[k1] + w[k2]
        vc[K] = k2 == k1 ? v[k1] : (w[k1] * v[k1] + w[k2] * v[k2]) / ws
        wc[K] = ws
    end
    return vc, wc
end

function _coarsen(lev::_SourceLevel)
    xs, ax = _coarsen(lev.xs, lev.ax)
    ys, ay = _coarsen(lev.ys, lev.ay)
    nx, ny = size(lev.D)
    D = zeros(length(xs), length(ys))
    for l in 1:ny, k in 1:nx
        D[cld(k, 2), cld(l, 2)] += lev.ax[k] * lev.ay[l] * lev.D[k, l]
    end
    D ./= ax .* ay'
    return _SourceLevel(xs, ys, ax, ay, D)
end

# Core of the filter, shared by the projected and geographic versions.
#   escale(yt, ys): metres per unit of xs between north coordinates yt and ys [m]
#   dmax: largest node spacing of the input grid [m], used to pick the source level
#   resolution: sources are merged into blocks at most H/resolution wide
function _kajiura(dz, H, lev0::_SourceLevel, escale, dmax, rmax, Hmin, resolution)
    nx, ny = size(dz)
    G = _kajiuratable(rmax)
    smax = G.smax
    # level used for a node of depth h: largest L with 2^L * dmax <= h / resolution
    levelfor(h) = isfinite(resolution) ? max(0, floor(Int, log2(h / (resolution * dmax)))) : 0
    hmax = maximum(h -> h > Hmin ? h : zero(h), H; init=0.0)
    levels = [lev0]
    while length(levels) - 1 < levelfor(hmax) && length(levels[end].xs) >= 4 && length(levels[end].ys) >= 4
        push!(levels, _coarsen(levels[end]))
    end
    xt, yt = lev0.xs, lev0.ys
    out = Matrix{Float64}(undef, nx, ny)
    Threads.@threads for j in 1:ny
        for i in 1:nx
            h = H[i, j]
            if !(h > Hmin)
                out[i, j] = lev0.D[i, j]   # land / very shallow: no filtering
                continue
            end
            L = min(levelfor(h), length(levels) - 1)
            src = levels[L+1]
            snx, sny = size(src.D)
            I0 = ((i - 1) >> L) + 1    # source node containing the target
            J0 = ((j - 1) >> L) + 1
            invh2 = 1 / (h * h)
            R2 = smax * h * h          # (rmax*h)^2
            # +1: on coarse levels the target is not at the node centroid
            wj = min(sny, ceil(Int, sqrt(R2) / src.dys) + 1)
            xi = xt[i]
            yi = yt[j]
            num = 0.0
            den = 0.0
            for l in max(1, J0 - wj):min(sny, J0 + wj)
                oy = src.ys[l] - yi
                oy2 = oy * oy
                oy2 <= R2 || continue
                c = escale(yi, src.ys[l])
                # half-width of the circle on this row, in columns
                wi = min(snx, ceil(Int, sqrt(R2 - oy2) / (c * src.dxs)) + 1)
                rnum = 0.0
                rden = 0.0
                @inbounds @simd for k in max(1, I0 - wi):min(snx, I0 + wi)
                    oe = c * (src.xs[k] - xi)
                    w = G((oe * oe + oy2) * invh2) * src.ax[k]
                    rnum += w * src.D[k, l]
                    rden += w
                end
                num += src.ay[l] * rnum
                den += src.ay[l] * rden
            end
            out[i, j] = num / den
        end
    end
    return out
end

"""
    kajiurafilter(x, y, dz, H; rmax=6.0, Hmin=0.0, resolution=8)

Smooth the co-seismic seafloor deformation `dz` with the Kajiura (1963) filter,
for a grid in projected coordinates (`x`, `y` in metres, e.g. Easting and Northing).

At each wet node the deformation is convolved with Kajiura's Green's function
[`kajiuraG`](@ref) scaled by the local water depth `H[i,j]`. This is
equivalent to the `1/cosh(kH)` filter of linear wave theory, but also works
with variable depth. The kernel is truncated at `rmax` depths (about 99.96% of
its weight lies within 6 depths) and renormalised over the available
neighbours, which also handles the domain edges.

- `x`, `y`: monotonic vectors (or ranges) of node coordinates [m]
- `dz`: seafloor deformation, `size(dz) == (length(x), length(y))`
- `H`: water depth (positive in the ocean), same size as `dz` [m]
- Nodes with `H <= Hmin` (land) are returned unchanged.

Speed: where the grid spacing is finer than `H/resolution`, source nodes are
merged into blocks about `H/resolution` wide (area-weighted mean deformation at
the block centroid). This keeps the cost per node at roughly
`π (rmax*resolution)^2` kernel evaluations however fine the grid. The error this
introduces is typically below 1e-3 of the peak deformation for the default
`resolution = 8`. Grids that are already coarser than `H/resolution` are
filtered exactly; `resolution = Inf` always uses the full grid. Julia threads
(`julia -t auto`) are used when available.

Returns a new array the size of `dz`.
"""
function kajiurafilter(x::AbstractVector, y::AbstractVector, dz::AbstractMatrix, H::AbstractMatrix;
                       rmax::Real=6.0, Hmin::Real=0.0, resolution::Real=8)
    _checkfilterinput(x, y, dz, H, rmax, resolution)
    xs = Vector{Float64}(x)
    ys = Vector{Float64}(y)
    lev0 = _SourceLevel(xs, ys, _cellwidths(xs), _cellwidths(ys), Matrix{Float64}(dz))
    dmax = max(maximum(abs, diff(xs)), maximum(abs, diff(ys)))
    return _kajiura(dz, H, lev0, (yt, ys) -> 1.0, dmax, float(rmax), float(Hmin), float(resolution))
end

"""
    kajiurafilterGeo(lon, lat, dz, H; rmax=6.0, Hmin=0.0, resolution=8)

Same as [`kajiurafilter`](@ref) for a geographic grid (`lon`, `lat` in decimal
degrees). Distances are computed in metres using a local flat-earth
approximation around each node, which is accurate at the scale of the kernel
(a few water depths).
"""
function kajiurafilterGeo(lon::AbstractVector, lat::AbstractVector, dz::AbstractMatrix, H::AbstractMatrix;
                          rmax::Real=6.0, Hmin::Real=0.0, resolution::Real=8)
    _checkfilterinput(lon, lat, dz, H, rmax, resolution)
    earthradius = 6356750.52   # same as sphericDist
    m = earthradius * pi / 180 # metres per degree of latitude
    xs = Vector{Float64}(lon)
    la = Vector{Float64}(lat)
    ys = m .* la
    ay = _cellwidths(la) .* cosd.(la)        # cell area shrinks with cos(latitude)
    lev0 = _SourceLevel(xs, ys, _cellwidths(xs), ay, Matrix{Float64}(dz))
    dmax = m * max(maximum(abs, diff(xs)), maximum(abs, diff(la)))   # cos(lat) <= 1: upper bound
    escale(yt, ys) = m * cosd(0.5 * (yt + ys) / m)
    return _kajiura(dz, H, lev0, escale, dmax, float(rmax), float(Hmin), float(resolution))
end
