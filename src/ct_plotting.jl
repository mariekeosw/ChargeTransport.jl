##########################################################
# 2D plotting of simulation results.
#
# Everything is read from the ChargeTransport system `ctsys`, i.e. the plots show exactly what the simulation uses:
# the free electrons / holes are the species with negative / positive charge number that are not quantum carriers,
# the quantum carriers and their regions come from `data.quantumCarrierList`.
# The `figure_*` functions build a complete figure and return the GridVisualizer; save it with `save_figure`.
##########################################################

# keyword arguments shared by all 2D solution plots (title is added per plot)
const plot_kw_2D = (clear = false, xlabel = "width [m]", ylabel = "height [m]", levels = 0, colorbarticks = 10)
# density panels: same fixed colorbar range (1e0 … 1e20 cm⁻³)
const plot_kw_density = (; plot_kw_2D..., limits = (0, 20))

# indices of the free / quantum electrons and holes (quantum ones are 0, if there are no quantum carriers)
function _species(ctsys)
    data = ctsys.fvmsys.physics.data
    z = data.params.chargeNumbers
    quantum = [iicc.quantumCarrier for iicc in data.quantumCarrierList]
    free = [icc for icc in eachindex(z) if icc ∉ quantum]
    ifind(list, sign) = (i = findfirst(icc -> sign * z[icc] > 0, list); isnothing(i) ? 0 : list[i])
    qregions = isempty(data.quantumCarrierList) ? Int[] : data.quantumCarrierList[1].regions
    return (n = ifind(free, -1), p = ifind(free, 1), qn = ifind(quantum, -1), qp = ifind(quantum, 1), qregions = qregions)
end

# one subgrid per region and `f(ireg, nodes)` evaluated on its nodes (`nodes` are the node indices in the parent grid)
function _regionwise(f, grid, regions)
    grids = [ExtendableGrids.subgrid(grid, [ireg]) for ireg in regions]
    funcs = [f(ireg, subgrid_reg[ExtendableGrids.NodeParents]) for (ireg, subgrid_reg) in zip(regions, grids)]
    return grids, funcs
end

# colour limits; widened if the data is constant (e.g. in equilibrium), otherwise colorbarticks gets a zero step and crashes
function _limits(f; δ = 0.1)
    lo, hi = extrema(f)
    return hi - lo < 1.0e-12 ? (lo - δ, hi + δ) : (lo, hi)
end

# log10 of the density of species `icc` in region `ireg` in cm⁻³
_log10_density(solution, ireg, ctsys, icc) = log10.(get_density(solution, ireg, ctsys, icc) .* ufac"cm"^3)

"""
$(TYPEDSIGNATURES)

Electrostatic potential and quasi Fermi potentials of the free carriers in row 1 of `vis`.
"""
function plot_potentials!(vis, ctsys, solution)
    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data
    s = _species(ctsys)
    regions = data.params.regionsContinuity

    GridVisualize.scalarplot!(vis[1, 1], grid, solution[data.index_psi, :]; plot_kw_2D..., title = "Electrostatic potential [V]")
    for (col, icc, name) in ((2, s.n, "electrons"), (3, s.p, "holes"))
        grids, funcs = _regionwise((ireg, nodes) -> solution[icc, nodes], grid, regions)
        GridVisualize.scalarplot!(vis[1, col], grids, grid, funcs; plot_kw_2D..., title = "Quasi-fermi potential free $name [V]")
    end

    # quantum carriers just live in their own regions (row 2)
    for (col, icc, name) in ((1, s.qn, "electrons"), (2, s.qp, "holes"))
        icc == 0 && continue
        grids, funcs = _regionwise((ireg, nodes) -> solution[icc, nodes], grid, s.qregions)
        GridVisualize.scalarplot!(
            vis[2, col], grids, grid, funcs;
            plot_kw_2D..., title = "Quasi-fermi potential bounded $name [V]", limits = _limits(reduce(vcat, funcs))
        )
    end
    return vis
end

"""
$(TYPEDSIGNATURES)

log10 of the carrier densities [cm⁻³] (free carriers in row 1, quantum carriers in row 2 of `vis`),
computed region-wise with `get_density`. Interface nodes appear once per adjacent region, so the densities can jump there.
"""
function plot_densities!(vis, ctsys, solution)
    grid = ctsys.fvmsys.grid
    s = _species(ctsys)
    free_regions = ctsys.fvmsys.physics.data.params.regionsContinuity

    for (row, (icc_n, icc_p), regions, kind) in ((1, (s.n, s.p), free_regions, "free"), (2, (s.qn, s.qp), s.qregions, "bounded"))
        for (col, icc, name) in ((1, icc_n, "electron"), (2, icc_p, "hole"))
            icc == 0 && continue
            grids, funcs = _regionwise((ireg, nodes) -> _log10_density(solution, ireg, ctsys, icc), grid, regions)
            # free carriers: fixed colorbar range; bounded carriers are nearly constant in the well, so use their own range
            limits = row == 1 ? plot_kw_density.limits : _limits(reduce(vcat, funcs))
            GridVisualize.scalarplot!(
                vis[row, col], grids, grid, funcs;
                plot_kw_density..., limits, title = "Solution: log10 $kind $name density [cm⁻³] and flux"
            )
        end
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

Node fluxes (arrows) drawn on top of the density panels, so call it after [`plot_densities!`](@ref).
Quantum carriers are drawn on their own subgrid only, otherwise a thin quantum well falls between the raster points of the whole grid.
"""
function plot_fluxes!(vis, ctsys, solution)
    grid = ctsys.fvmsys.grid
    s = _species(ctsys)
    nf = VoronoiFVM.nodeflux(ctsys.fvmsys, solution)  # (space dimension, species, nodes)

    for (col, icc) in ((1, s.n), (2, s.p))
        GridVisualize.vectorplot!(vis[1, col], grid, nf[:, icc, :]; plot_kw_2D..., vscale = 0.75, rasterpoints = 10)
    end
    for (col, icc) in ((1, s.qn), (2, s.qp))
        icc == 0 && continue
        subgrid_reg = ExtendableGrids.subgrid(grid, s.qregions)
        nodes = subgrid_reg[ExtendableGrids.NodeParents]
        GridVisualize.vectorplot!(vis[2, col], subgrid_reg, nf[:, icc, nodes]; plot_kw_2D..., vscale = 0.75, rasterpoints = 10)
    end
    return nothing
end

# bulk recombination rates [cm⁻³ s⁻¹] per continuity region, with the mechanisms switched on in `data.bulkRecombination`
function _recombination_regionwise(ctsys, solution)
    data = ctsys.fvmsys.physics.data
    params = data.params
    (; q, k_B) = data.constants
    s = _species(ctsys)
    bulk = data.bulkRecombination
    unit = ufac"cm"^3 * ufac"s"

    return _regionwise(ctsys.fvmsys.grid, params.regionsContinuity) do ireg, nodes
        n = get_density(solution, ireg, ctsys, s.n)
        h = get_density(solution, ireg, ctsys, s.p)
        excess = n .* h .* (1 .- exp.(q .* (solution[s.n, nodes] .- solution[s.p, nodes]) ./ (k_B * params.temperature)))

        τn, τp = params.recombinationSRHLifetime[s.n, ireg], params.recombinationSRHLifetime[s.p, ireg]
        n0, p0 = params.recombinationSRHTrapDensity[s.n, ireg], params.recombinationSRHTrapDensity[s.p, ireg]

        kernelRad = bulk.bulk_recomb_radiative ? params.recombinationRadiative[ireg] : 0.0
        kernelAuger = bulk.bulk_recomb_Auger ? params.recombinationAuger[s.n, ireg] .* n .+ params.recombinationAuger[s.p, ireg] .* h : zero(n)
        kernelSRH = bulk.bulk_recomb_SRH == SRHStationary ? params.prefactor_SRH ./ (τp .* (n .+ n0) .+ τn .* (h .+ p0)) : zero(n)

        return [(kernelRad .+ kernelAuger .+ kernelSRH) .* excess ./ unit, kernelSRH .* excess ./ unit, kernelRad .* excess ./ unit, kernelAuger .* excess ./ unit]
    end
end

"""
$(TYPEDSIGNATURES)

log10 |R| of the total, SRH, radiative and Auger bulk recombination rate [cm⁻³ s⁻¹] in the 2x2 panels of `vis`.
"""
function plot_recombination!(vis, ctsys, solution)
    grid = ctsys.fvmsys.grid
    grids, rates = _recombination_regionwise(ctsys, solution)  # per region: [total, SRH, radiative, Auger]
    panels = (((1, 1), 1, "total"), ((1, 2), 2, "SRH"), ((2, 1), 3, "radiative"), ((2, 2), 4, "Auger"))
    for (pos, k, name) in panels
        funcs = [log10.(abs.(r[k]) .+ eps()) for r in rates]
        GridVisualize.scalarplot!(vis[pos...], grids, grid, funcs; plot_kw_2D..., title = "Solution: log10 |R| $name [cm⁻³ s⁻¹]")
    end
    return nothing
end

# recombination rates [cm⁻³ s⁻¹] of the bounded carriers per quantum region, same kernel as `addRecombinationQuantumCarriers!`
function _recombination_quantum_regionwise(ctsys, solution)
    data = ctsys.fvmsys.physics.data
    params = data.params
    (; q, k_B) = data.constants
    s = _species(ctsys)
    qw = data.quantumWellRecombination
    unit = ufac"cm"^3 * ufac"s"

    return _regionwise(ctsys.fvmsys.grid, s.qregions) do ireg, nodes
        n = get_density(solution, ireg, ctsys, s.qn)
        h = get_density(solution, ireg, ctsys, s.qp)
        excess = n .* h .* (1 .- exp.(q .* (solution[s.qn, nodes] .- solution[s.qp, nodes]) ./ (k_B * params.temperature)))

        τn, τp = params.recombinationSRHLifetime[s.qn, ireg], params.recombinationSRHLifetime[s.qp, ireg]
        n0, p0 = params.recombinationSRHTrapDensity[s.qn, ireg], params.recombinationSRHTrapDensity[s.qp, ireg]

        kernelRad = qw.qw_recomb_radiative ? params.recombinationRadiativeQuantum[ireg] : 0.0
        kernelAuger = qw.qw_recomb_Auger ? params.recombinationAuger[s.qn, ireg] .* n .+ params.recombinationAuger[s.qp, ireg] .* h : zero(n)
        kernelSRH = qw.qw_recomb_SRH == SRHStationary ? params.prefactor_SRH ./ (τp .* (n .+ n0) .+ τn .* (h .+ p0)) : zero(n)

        return [(kernelRad .+ kernelAuger .+ kernelSRH) .* excess .* unit, kernelSRH .* excess .* unit, kernelRad .* excess .* unit, kernelAuger .* excess .* unit]
    end
end

"""
$(TYPEDSIGNATURES)

log10 |R| of the total, SRH, radiative and Auger recombination rate [cm⁻³ s⁻¹] of the bounded carriers in the 2x2 panels of `vis`.
The panels are zoomed to the quantum regions, i.e. height and width are not to scale.
"""
function plot_recombination_quantum!(vis, ctsys, solution)
    qgrid = ExtendableGrids.subgrid(ctsys.fvmsys.grid, _species(ctsys).qregions)
    grids, rates = _recombination_quantum_regionwise(ctsys, solution)  # per region: [total, SRH, radiative, Auger]
    panels = (((1, 1), 1, "total"), ((1, 2), 2, "SRH"), ((2, 1), 3, "radiative"), ((2, 2), 4, "Auger"))
    for (pos, k, name) in panels
        funcs = [log10.(abs.(r[k]) .+ eps()) for r in rates]
        GridVisualize.scalarplot!(
            vis[pos...], grids, qgrid, funcs;
            plot_kw_2D..., title = "Solution: log10 |R| $name bounded [cm⁻³ s⁻¹]", limits = _limits(reduce(vcat, funcs))
        )
    end
    return nothing
end

##########################################################
# Figures
##########################################################
_rows(ctsys) = _species(ctsys).qn == 0 && _species(ctsys).qp == 0 ? 1 : 2

# log10 that maps zero (e.g. no doping, switched-off mechanism) to 0 instead of -Inf
_safelog10(x) = x > 0 ? log10(x) : 0.0

# region-wise (piecewise constant) parameter `value(ireg)` as one panel of `vis`
function _parameter_panel!(vis, pos, ctsys, regions, value, title)
    grid = ctsys.fvmsys.grid
    grids, funcs = _regionwise((ireg, nodes) -> fill(Float64(value(ireg)), length(nodes)), grid, regions)
    return GridVisualize.scalarplot!(
        vis[pos...], grids, grid, funcs;
        clear = false, title, xlabel = "width [m]", ylabel = "height [m]", levels = 0, colorbarticks = 5, colorbar = :horizontal,
        limits = _limits(reduce(vcat, funcs))
    )
end

"""
$(TYPEDSIGNATURES)

Region-wise material parameters as set in `data.params`: density of states, band edge energies, mobilities,
doping and dielectric constant.
"""
function figure_params(ctsys; Plotter)
    params = ctsys.fvmsys.physics.data.params
    s = _species(ctsys)
    n, h = s.n, s.p
    rc, rp = params.regionsContinuity, params.regionsPoisson
    cm, eV = ufac"cm", ufac"eV"
    vis = GridVisualize.GridVisualizer(; Plotter, layout = (2, 4), resolution = (2500, 1000), levels = 0, colorbarticks = 10)
    panel!(pos, regions, value, title) = _parameter_panel!(vis, pos, ctsys, regions, value, title)

    panel!((1, 1), rc, r -> _safelog10(params.densityOfStates[n, r] * cm^3), "log10 DoS electrons N_c [cm⁻³]")
    panel!((1, 2), rc, r -> _safelog10(params.densityOfStates[h, r] * cm^3), "log10 DoS holes N_v [cm⁻³]")
    panel!((1, 3), rc, r -> params.bandEdgeEnergy[n, r] / eV, "Conduction band edge E_c [eV]")
    panel!((1, 4), rc, r -> params.bandEdgeEnergy[h, r] / eV, "Valence band edge E_v [eV]")
    panel!((2, 1), rc, r -> params.mobility[n, r] / (cm^2 / (ufac"V" * ufac"s")), "Electron mobility [cm² V⁻¹ s⁻¹]")
    panel!((2, 2), rc, r -> params.mobility[h, r] / (cm^2 / (ufac"V" * ufac"s")), "Hole mobility [cm² V⁻¹ s⁻¹]")
    panel!((2, 3), rc, r -> _safelog10((params.doping[n, r] + params.doping[h, r]) * cm^3), "log10 doping (Nd or Na) [cm⁻³]")
    panel!((2, 4), rp, r -> params.dielectricConstant[r], "Dielectric permittivity ε_s")  # exists in all Poisson regions
    return vis
end

"""
$(TYPEDSIGNATURES)

Region-wise recombination coefficients as set in `data.params`: SRH lifetimes and trap densities, radiative and Auger coefficients.
"""
function figure_params_recombination(ctsys; Plotter)
    params = ctsys.fvmsys.physics.data.params
    s = _species(ctsys)
    n, h = s.n, s.p
    rc = params.regionsContinuity
    cm, ns, sec = ufac"cm", ufac"ns", ufac"s"
    vis = GridVisualize.GridVisualizer(; Plotter, layout = (2, 4), resolution = (4000, 1000), levels = 0, colorbarticks = 10)
    panel!(pos, value, title) = _parameter_panel!(vis, pos, ctsys, rc, value, title)

    panel!((1, 1), r -> params.recombinationSRHLifetime[n, r] / ns, "SRH lifetime τ_n [ns]")
    panel!((1, 2), r -> params.recombinationSRHLifetime[h, r] / ns, "SRH lifetime τ_p [ns]")
    panel!((1, 3), r -> _safelog10(params.recombinationSRHTrapDensity[n, r] * cm^3), "log10 SRH trap density n [cm⁻³]")
    panel!((1, 4), r -> _safelog10(params.recombinationSRHTrapDensity[h, r] * cm^3), "log10 SRH trap density p [cm⁻³]")
    panel!((2, 1), r -> _safelog10(params.recombinationRadiative[r] / (cm^3 / sec)), "log10 radiative coeff. [cm³ s⁻¹]")
    panel!((2, 2), r -> _safelog10(params.recombinationAuger[n, r] / (cm^6 / sec)), "log10 Auger coeff. C_n [cm⁶ s⁻¹]")
    panel!((2, 3), r -> _safelog10(params.recombinationAuger[h, r] / (cm^6 / sec)), "log10 Auger coeff. C_p [cm⁶ s⁻¹]")
    if !isempty(s.qregions) # only defined in the quantum carrier regions
        _parameter_panel!(
            vis, (2, 4), ctsys, s.qregions, r -> _safelog10(params.recombinationRadiativeQuantum[r] / (cm^3 / sec)),
            "log10 radiative coeff. bounded [cm³ s⁻¹]"
        )
    end
    return vis
end

"""
$(TYPEDSIGNATURES)

Grid plot of each grid in `grids` next to each other with the given `titles`.
"""
function figure_grids(grids, titles; Plotter)
    vis = GridVisualize.GridVisualizer(; Plotter, layout = (1, length(grids)), resolution = (850 * length(grids), 500))
    for (i, (grid, title)) in enumerate(zip(grids, titles))
        GridVisualize.gridplot!(vis[1, i], grid; title, xlabel = "width [m]", ylabel = "height [m]")
    end
    return vis
end

"""
$(TYPEDSIGNATURES)

Electrostatic potential of an (equilibrium) solution.
"""
function figure_potential(ctsys, solution; Plotter, title = "Electrostatic potential [V]")
    vis = GridVisualize.GridVisualizer(; Plotter, layout = (1, 1), resolution = (800, 500))
    GridVisualize.scalarplot!(vis[1, 1], ctsys.fvmsys.grid, solution[ctsys.fvmsys.physics.data.index_psi, :]; plot_kw_2D..., title)
    return vis
end

"""
$(TYPEDSIGNATURES)

Electrostatic potential and quasi Fermi potentials (row 1: free carriers, row 2: quantum carriers).
"""
function figure_solution(ctsys, solution; Plotter)
    rows = _rows(ctsys)
    vis = GridVisualize.GridVisualizer(; Plotter, layout = (rows, 3), resolution = (2500, 500 * rows))
    plot_potentials!(vis, ctsys, solution)
    return vis
end

"""
$(TYPEDSIGNATURES)

Bulk recombination rates.
"""
function figure_recombination(ctsys, solution; Plotter)
    vis = GridVisualize.GridVisualizer(; Plotter, layout = (2, 2), resolution = (1700, 1000))
    plot_recombination!(vis, ctsys, solution)
    return vis
end

"""
$(TYPEDSIGNATURES)

Recombination rates of the bounded (quantum) carriers, zoomed to the quantum regions.
"""
function figure_recombination_quantum(ctsys, solution; Plotter)
    vis = GridVisualize.GridVisualizer(; Plotter, layout = (2, 2), resolution = (1700, 1000))
    plot_recombination_quantum!(vis, ctsys, solution)
    return vis
end

"""
$(TYPEDSIGNATURES)

Carrier densities with node fluxes on top (row 1: free carriers, row 2: quantum carriers; electrons left, holes right).
"""
function figure_densities(ctsys, solution; Plotter)
    rows = _rows(ctsys)
    vis = GridVisualize.GridVisualizer(; Plotter, layout = (rows, 2), resolution = (1700, 500 * rows))
    plot_densities!(vis, ctsys, solution)
    plot_fluxes!(vis, ctsys, solution)
    return vis
end

"""
$(TYPEDSIGNATURES)

Current-voltage curve.
"""
function figure_IV(biasValues, IV; Plotter)
    vis = GridVisualize.GridVisualizer(; Plotter, layout = (1, 1), resolution = (800, 500))
    GridVisualize.scalarplot!(
        vis[1, 1], biasValues, IV;
        clear = false, title = "IV curve", xlabel = "bias [V]", ylabel = "current [A]", markershape = :circle, markevery = 1
    )
    return vis
end

"""
$(TYPEDSIGNATURES)

Creates `folder` if needed and saves the figure `vis` as `folder/name`.
"""
function save_figure(Plotter, vis, folder, name)
    mkpath(folder)
    Plotter.save(joinpath(folder, name), GridVisualize.reveal(vis))
    return nothing
end
