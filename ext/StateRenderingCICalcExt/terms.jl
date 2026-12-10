# ---------------------------------------------------------------------------
# The CI matrix by term (`compute: terms` in a run spec, `CICalc.ci_terms`): how big
# each Coulomb term is between a level's strongest determinants, and what each
# element adds to a state.
#
# Each stored level has its own rows: the determinants with the most weight summed over
# its states, which does not depend on the basis chosen within a degenerate level. The
# stored block is over every level's rows; a figure draws one level's.
#
# One stored block, two readings, nothing recomputed:
#   - sizes: |⟨i|H_t|j⟩| on a log scale in one hue. An off-diagonal element's phase
#     is the orbitals' Kramers gauge, so only its size is drawn; the diagonal is real
#     and its value is printed;
#   - contributions, for a state or a level: Re(c̄ᵢ ⟨i|H_t|j⟩ cⱼ), what the element
#     adds to the energy (`CICalc.term_contributions`). These are signed and free of
#     the gauge, and summed over a degenerate level they are free of the basis too.
#     They are drawn blue where the element lowers the energy and red where it raises
#     it, on a symmetric log scale.
# Below each set of panels, a strip gives the state's energy by term over the whole
# basis (the budget), so the panels show how much of it these determinants carry.
# ---------------------------------------------------------------------------

using CICalc: term_contributions

# the diverging pair: blue (lowers the energy) – neutral grey – red (raises it). The
# arms' steps match in OKLab lightness (0.37, 0.55, 0.77), and the poles stay at least
# 12.9 ΔE (OKLab ×100) apart under protan, deutan and tritan simulation. The sizes use
# the labelling figures' one-hue `_SEQ`.
const _TERMS_DIVERGING = cgrad([RGBf(0x0e / 255, 0x3d / 255, 0x7e / 255), RGBf(0x23 / 255, 0x70 / 255, 0xcd / 255),
                                RGBf(0x84 / 255, 0xb9 / 255, 0xf3 / 255), RGBf(0xef / 255, 0xef / 255, 0xef / 255),
                                RGBf(0xf0 / 255, 0x9a / 255, 0x99 / 255), RGBf(0xc6 / 255, 0x2f / 255, 0x33 / 255),
                                RGBf(0x76 / 255, 0x14 / 255, 0x18 / 255)])
const _LOWERS = RGBf(0x23 / 255, 0x70 / 255, 0xcd / 255)
const _RAISES = RGBf(0xc6 / 255, 0x2f / 255, 0x33 / 255)

const _TERM_TITLES = Dict("single_particle" => "single-particle ε", "ee" => "e–e repulsion",
                          "hh" => "h–h repulsion", "eh" => "e–h attraction",
                          "eh_exchange" => "e–h exchange")
const _COULOMB_TERMS = (:ee, :hh, :eh, :eh_exchange)

_stored_terms(res::CICalcResults, name) =
    _pick(get(res.extra, "terms", Dict{String,Any}()), String(name), "CI terms",
          "Add `terms:` to the run spec's `compute` (it covers every sector with two or " *
          "more carriers), or `store!(res, name, ci_terms(sol, V))`.")

# the stored states among `states` (sector numbering), as columns of the stored arrays
function _term_columns(T, name, states)
    st = collect(Int, T.states)
    cols = [findfirst(==(i), st) for i in states]
    any(isnothing, cols) && throw(ArgumentError(
        "the CI terms of $name are stored for states $(join(st, ", ")); raise " *
        "`compute: terms: {states: n}` to $(maximum(states)) or more to see states $(join(states, ", "))"))
    return Int.(cols)
end

# The stored level whose rows are drawn: `level`, or the one holding `states`, or the
# ground level. Each level has its own rows, so states of two levels are refused.
function _term_level(T, name, level, states)
    lv = collect(Int, T.level)
    L = maximum(lv)
    if states !== nothing
        ls = unique(lv[_term_columns(T, name, states)])
        length(ls) == 1 || throw(ArgumentError(
            "states $(join(states, ", ")) of $name are in $(length(ls)) stored levels " *
            "($(join((_states_text(T.states[lv .== l]) for l in ls), "; "))), each with its " *
            "own determinants: draw one level at a time"))
        level === nothing || level == only(ls) || throw(ArgumentError(
            "states $(join(states, ", ")) of $name are in stored level $(only(ls)), not $level"))
        return only(ls)
    end
    level === nothing && return 1
    1 <= level <= L || throw(ArgumentError(
        "the CI terms of $name are stored for $L level$(L == 1 ? "" : "s") (states " *
        "$(join(T.states, ", "))); raise `compute: terms: {states: n}` to see more"))
    return Int(level)
end
_states_text(s) = length(s) == 1 ? "state $(only(s))" : "states " * join(s, ", ")

# a symmetric log scale for signed values: linear within ±x0, a decade per unit beyond
_symlog(v, x0) = sign(v) * log10(1 + abs(v) / x0)

# ticks for a symlog colourbar: ±(the decades below `top`), and 0
function _symlog_ticks(top, x0)
    d = floor(Int, log10(top))
    vals = [10.0^k for k in d:-1:ceil(Int, log10(x0)) + 1]
    vals = vals[1:min(4, end)]
    v = [-vals; 0.0; reverse(vals)]
    return (_symlog.(v, x0), [x == 0 ? "0" : _fmt_mev(x) for x in v])
end
_fmt_mev(x) = (a = abs(x); s = a >= 1 ? @sprintf("%.0f", a) : a >= 1e-3 ? @sprintf("%.3g", a) : @sprintf("%.0e", a);
               (x < 0 ? "−" : "") * s)

"""
    plot_ci_terms(res::CICalcResults, name; state = nothing, level = nothing, terms,
                  decades = 4, size) -> Figure

The CI matrix of sector `name` by term, between one level's strongest determinants
(`compute: terms` in the run spec): one panel per Coulomb term (e–e and h–h repulsion,
e–h attraction and exchange). Rows and columns are the level's own determinants, those
with the most weight summed over its states, heaviest first. Each stored level has its
own; which level is drawn is `level` (numbered as stored, from the ground level), else
the one holding `state`, else the ground level.

- `state = nothing`: each element's size |⟨i|H_t|j⟩| in meV, on a log scale over
  `decades` decades below the largest, one colour scale for every panel so the terms
  compare. The diagonal (real) is printed. An off-diagonal element's phase depends on
  the orbitals' Kramers gauge, so only its size is drawn.
- `state = i` or a level's states `[i, j, …]`: what each element adds to that state's
  energy, Re(c̄ᵢ ⟨i|H_t|j⟩ cⱼ) in meV (averaged over the states given). Blue lowers the
  energy and red raises it, on a symmetric log scale. These are free of the gauge, and
  over a whole degenerate level free of the basis within it. The states must be in one
  stored level.

Below the panels, the states' (with `state = nothing`, the level's) energy by term over
the whole basis, so the panels show how much of each term these determinants carry.
`terms` picks the panels (default: the Coulomb terms not zero in this sector).
"""
plot_ci_terms(res::CICalcResults, name::AbstractString; size = nothing, kwargs...) =
    _single(pos -> draw_ci_terms!(pos, res, name; kwargs...), size)

"""
    draw_ci_terms!(pos, res::CICalcResults, name; state = nothing, level = nothing, terms,
                   decades = 4, title, titlesize = 12) -> (; layout, axes, size, terms, states, level)

[`plot_ci_terms`](@ref) drawn into a grid position `pos`. `axes` are the heatmap panels,
`terms` the terms drawn, `states` the states the contributions and the budget are of,
`level` the stored level whose determinants are the rows.
`titlesize` is the panels' (smaller for a narrow cell, as in the explorer).
"""
function draw_ci_terms!(pos, res::CICalcResults, name::AbstractString; state = nothing,
                        level = nothing, terms = nothing, decades::Real = 4, title = nothing,
                        titlesize::Real = 12)
    T = _stored_terms(res, name)
    tnames = Symbol.(collect(T.terms))
    asked = state === nothing ? nothing : collect(Int, state isa Integer ? [state] : state)
    asked !== nothing && isempty(asked) && throw(ArgumentError("no states given"))
    l = _term_level(T, name, level, asked)
    lstates = collect(Int, T.states[T.level .== l])           # the level's states
    r = T.rows[:, l]                                          # its own determinants
    block = _val(T.block)[:, r, r]
    nd = length(r)
    E = 1e3                                                   # eV → meV
    states = asked === nothing ? lstates : asked
    cols = _term_columns(T, name, states)
    # the panels: the terms asked for, or the Coulomb terms not zero in this sector
    want = terms === nothing ? collect(_COULOMB_TERMS) : collect(Symbol, terms)
    for t in want
        t in tnames || throw(ArgumentError("no term :$t; the stored terms are $(join(tnames, ", "))"))
    end
    zero_t = [t for t in want if maximum(abs, block[findfirst(==(t), tnames), :, :]) < 1e-12]
    shown = terms === nothing ? setdiff(want, zero_t) : want
    isempty(shown) && throw(ArgumentError("every Coulomb term of $name is zero"))
    idx = [findfirst(==(t), tnames) for t in shown]
    np = length(idx)

    contrib = state !== nothing
    vals = if contrib
        R = term_contributions(block, _val(T.amplitudes)[r, :], cols) .* (E / length(cols))
        [R[k, :, :] for k in idx]
    else
        [E .* abs.(block[k, :, :]) for k in idx]
    end
    top = maximum(maximum(abs, v) for v in vals)
    top > 0 || (top = 1.0)
    lo = top * 10.0^(-decades)

    gl = GridLayout(pos)
    sname = String(name)
    stxt = _states_text(states)
    ltxt = _states_text(lstates)
    ttl = title !== nothing ? title :
          contrib ? "$sname: what the elements add to $stxt (meV$(length(states) > 1 ? ", per state" : ""))" :
                    "$sname: the CI matrix by term between the $nd strongest determinants of $ltxt (|element|, meV)"
    Label(gl[1, 1:np+1], ttl; fontsize = 15, font = :bold, tellwidth = false)
    conf = collect(String, T.configurations[r])
    big = nd <= 24
    axes = Axis[]
    hm = nothing
    for (p, (k, v)) in enumerate(zip(idx, vals))
        t = tnames[k]
        ttlp = _TERM_TITLES[String(t)]
        if contrib                  # on a line of its own, so narrow panels keep their titles apart
            ttlp *= "\n" * _fmt_part_of(sum(v), E * mean_budget(T, k, cols))
        end
        ax = Axis(gl[2, p]; title = ttlp, titlesize, aspect = DataAspect(), yreversed = true,
                  xticks = big ? (1:nd, string.(1:nd)) : Makie.automatic,
                  yticks = big ? (1:nd, ["$c  $i" for (i, c) in enumerate(conf)]) : Makie.automatic,
                  xticklabelsize = 9, yticklabelsize = 9, xlabel = p == 1 ? "determinant" : "")
        p > 1 && hideydecorations!(ax; grid = false)
        Z = permutedims(v)                                  # x = column j, y = row i
        label = (plot, ij, _) -> _term_hover(T, t, conf, ij, v, contrib)
        hm = if contrib
            x0 = lo
            heatmap!(ax, 1:nd, 1:nd, _symlog.(Z, x0); colormap = _TERMS_DIVERGING,
                     colorrange = (-_symlog(top, x0), _symlog(top, x0)), inspector_label = label)
        else
            heatmap!(ax, 1:nd, 1:nd, map(z -> z < lo ? NaN : z, Z); colormap = _SEQ,
                     colorscale = log10, colorrange = (lo, top), nan_color = :transparent,
                     inspector_label = label)
        end
        # the diagonal, printed where it shows
        if nd <= 16
            for i in 1:nd
                d = contrib ? v[i, i] : E * real(block[k, i, i])
                abs(d) >= lo || continue
                dark = contrib ? abs(_symlog(d, lo)) > 0.6 * _symlog(top, lo) : log10(abs(d) / lo) > 0.6decades
                text!(ax, i, i; text = _fmt_cell(d), align = (:center, :center), fontsize = 8,
                      color = dark ? :white : _INK)
            end
        end
        # a term too small for the shared scale says so, rather than leaving a blank
        big_v = maximum(abs, v)
        big_v < lo && text!(ax, (nd + 1) / 2, (nd + 1) / 2;
                            text = "every element below\n" * _fmt_sum(lo) * "; the largest\n" * _fmt_sum(big_v),
                            align = (:center, :center), fontsize = 10, color = _MUTED)
        push!(axes, ax)
    end
    if contrib
        Colorbar(gl[2, np+1], hm; label = "meV (blue lowers the energy, red raises it)",
                 ticks = _symlog_ticks(top, lo), width = 10)
    else
        Colorbar(gl[2, np+1], hm; label = "|element| (meV)", width = 10)
    end
    for p in 2:np
        linkaxes!(axes[1], axes[p])
    end

    # the energy by term over the whole basis
    B = vec(sum(T.budget[:, cols]; dims = 2)) ./ length(cols)
    cterms = [k for k in eachindex(tnames) if tnames[k] in _COULOMB_TERMS]
    bax = Axis(gl[3, 1:np]; title = "$stxt over the whole basis, by term (meV" *
               (length(cols) > 1 ? ", per state" : "") * "); single-particle ε " *
               @sprintf("%.4f eV", B[findfirst(==(:single_particle), tnames)]),
               titlesize = 11, titlefont = :regular, yticks = (eachindex(cterms),
               [_TERM_TITLES[String(tnames[k])] for k in cterms]), yreversed = true,
               xgridcolor = _GRID, ygridvisible = false)
    b = E .* B[cterms]
    barplot!(bax, eachindex(cterms), b; direction = :x, color = [x < 0 ? _LOWERS : _RAISES for x in b],
             gap = 0.35)
    span = max(maximum(abs, b; init = 0.0), 1e-9)
    for (r, x) in enumerate(b)
        text!(bax, x, r; text = " " * _fmt_sum(x) * " ", fontsize = 10, color = _INK,
              align = (x < 0 ? :right : :left, :center))
    end
    xlims!(bax, -1.35span, 1.35span)
    vlines!(bax, [0.0]; color = _MUTED, linewidth = 1)
    rowsize!(gl, 3, Fixed(34 + 22length(cterms)))
    foot = String[]
    isempty(zero_t) || terms !== nothing ||
        push!(foot, "zero in this sector: " * join((_TERM_TITLES[String(t)] for t in zero_t), ", "))
    push!(foot, "rows: the $nd determinants with the most weight in $ltxt")
    push!(foot, contrib ?
          "a panel's title: what they carry, of the term's whole share" :
          @sprintf("blank: below %.0e of the largest; hover for each element", 10.0^(-decades)))
    Label(gl[4, 1:np+1], join(foot, ";  "); fontsize = 9, color = _MUTED, tellwidth = false)
    w = 200 + np * (60 + 26nd) + 90
    return (; layout = gl, axes, size = (max(w, 640), 200 + 26nd + 34 + 22length(cterms) + 80),
            terms = shown, states, level = l)
end

mean_budget(T, k, cols) = sum(T.budget[k, cols]) / length(cols)
# a value in meV: µeV below 0.01 meV, and an exact zero as 0
_fmt_sum(x) = abs(x) < 1e-9 ? "0 meV" :                   # round-off (1e-12 eV) is 0
    (a = abs(x); s = a >= 10 ? @sprintf("%.1f", x) : a >= 0.01 ? @sprintf("%.3f", x) :
     @sprintf("%.2g µ", 1e3x); replace(s, "-" => "−") * (a >= 0.01 ? " meV" : "eV"))
# "90.2 of 109.3 meV": the unit once when both share it
function _fmt_part_of(a, b)
    sa, sb = _fmt_sum(a), _fmt_sum(b)
    ua, ub = last(split(sa, ' ')), last(split(sb, ' '))
    return ua == ub ? first(rsplit(sa, ' '; limit = 2)) * " of " * sb : sa * " of " * sb
end

# a diagonal cell's value, short enough for the cell: 116, 8.6, 2e−3
_fmt_cell(x) = replace(abs(x) >= 10 ? @sprintf("%.0f", x) : abs(x) >= 0.1 ? @sprintf("%.1f", x) :
                       replace(@sprintf("%.0e", x), r"e([+-])0*(\d)" => s"e\1\2"), "-" => "−")

function _term_hover(T, t, conf, ij, v, contrib)
    j, i = round.(Int, Tuple(ij))                          # x = column, y = row
    (checkbounds(Bool, v, i, j)) || return ""
    head = _TERM_TITLES[String(t)]
    rows = "row $i: $(conf[i])\ncolumn $j: $(conf[j])"
    val = contrib ? "adds " * _fmt_sum(v[i, j]) : "|element| " * _fmt_sum(v[i, j])
    return "$head\n$rows\n$val"
end
