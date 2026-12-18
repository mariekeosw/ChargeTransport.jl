##########################################################
##########################################################

"""
$(TYPEDSIGNATURES)

The statistics function ``\\mathcal{F}_\\alpha(\\eta)`` of carrier `icc` at the grid node `inode`.

During assembly ``\\eta`` is a `ForwardDiff.Dual`. Then ``\\mathcal{F}`` and ``\\mathcal{F}'`` are
computed once, stored in `data.statisticsCache` and combined by the chain rule. A stored entry
is reused only if it belongs to exactly the same value of ``\\eta``, hence it does not have to be
invalidated between Newton iterations. It has to be reset if `data.F` is changed
(done at the start of each `solve`). Not thread safe, i.e. only for serial assembly.
"""
@inline function cachedStatistics(data, icc, inode, eta::ForwardDiff.Dual{T, Float64}) where {T}
    cache = data.statisticsCache
    i = carrierIndex(icc)
    x = ForwardDiff.value(eta)
    if cache[1, i, inode] != x # also true for an empty entry (NaN)
        F = data.F[icc]
        cache[2, i, inode] = F(x)
        cache[3, i, inode] = derivativeStatistics(F, x)
        cache[1, i, inode] = x
    end
    return ForwardDiff.Dual{T}(cache[2, i, inode], cache[3, i, inode] * ForwardDiff.partials(eta))
end

# all other number types (e.g. postprocessing with Float64) are not cached
@inline cachedStatistics(data, icc, inode, eta) = data.F[icc](eta)

reset_statistics_cache!(data) = fill!(data.statisticsCache, NaN)

# charge carriers are given as integers or as VoronoiFVM quantities
carrierIndex(icc::Integer) = icc
carrierIndex(icc::VoronoiFVM.AbstractQuantity) = icc.id

##########################################################
##########################################################

"""
$(TYPEDSIGNATURES)

Defining locally the effective DOS for interior nodes (analogously for boundary nodes and edges).
"""
function get_DOS!(icc::QType, node::VoronoiFVM.Node, data)

    data.tempDOS1[icc] = data.params.densityOfStates[icc, node.region]

    return

end

# Defining locally the effective DOS for boundary nodes.
function get_DOS!(icc::QType, bnode::VoronoiFVM.BNode, data)

    data.tempDOS1[icc] = data.params.bDensityOfStates[icc, bnode.region]

    return

end

# Defining locally the effective DOS for edges.
function get_DOS!(icc::QType, edge::VoronoiFVM.Edge, data)

    data.tempDOS1[icc] = data.params.densityOfStates[icc, edge.region]
    data.tempDOS2[icc] = data.params.densityOfStates[icc, edge.region]

    return
end

# Calculate the DOS on a given interior region.
function get_DOS(icc::QType, ireg::Int, ctsys)

    data = ctsys.fvmsys.physics.data

    return data.params.densityOfStates[icc, ireg]
end

##########################################################
##########################################################

"""
$(TYPEDSIGNATURES)

Defining locally the band-edge energy for interior nodes (analogously for boundary nodes and edges).
"""
function get_BEE!(icc::QType, node::VoronoiFVM.Node, data)

    return data.tempBEE1[icc] = data.params.bandEdgeEnergy[icc, node.region]

end

# Defining locally the band-edge energy for boundary nodes.
function get_BEE!(icc::QType, bnode::VoronoiFVM.BNode, data)

    data.tempBEE1[icc] = data.params.bBandEdgeEnergy[icc, bnode.region]

    return

end

# Defining locally the band-edge energy for edges.
function get_BEE!(icc::QType, edge::VoronoiFVM.Edge, data)

    data.tempBEE1[icc] = data.params.bandEdgeEnergy[icc, edge.region]
    data.tempBEE2[icc] = data.params.bandEdgeEnergy[icc, edge.region]

    return

end

# Calculate the band-edge energy on a given interior region.
function get_BEE(icc::QType, ireg::Int, ctsys)

    data = ctsys.fvmsys.physics.data

    return data.params.bandEdgeEnergy[icc, ireg]

end
##########################################################
##########################################################

"""
$(TYPEDSIGNATURES)

The argument of the statistics function for interior nodes.
"""
function etaFunction!(u, node::VoronoiFVM.Node, data, icc)

    get_BEE!(icc, node::VoronoiFVM.Node, data)

    E = data.tempBEE1[icc]

    return data.params.chargeNumbers[icc] / (data.constants.k_B * data.params.temperature) * ((u[icc] - u[data.index_psi]) * data.constants.q + E)

end

"""
$(TYPEDSIGNATURES)

The argument of the statistics function for boundary nodes.
"""
function etaFunction!(u, bnode::VoronoiFVM.BNode, data, icc) # bnode.index refers to index in overall mesh


    get_BEE!(icc, bnode::VoronoiFVM.BNode, data)
    E = data.tempBEE1[icc]

    return data.params.chargeNumbers[icc] / (data.constants.k_B * data.params.temperature) * ((u[icc] - u[data.index_psi]) * data.constants.q + E)
end


"""
$(TYPEDSIGNATURES)

The argument of the statistics function for edges.
"""

function etaFunction!(u, edge::VoronoiFVM.Edge, data, icc)

    get_BEE!(icc, edge::VoronoiFVM.Edge, data)

    E1 = data.tempBEE1[icc];  E2 = data.tempBEE2[icc]

    return etaFunction(u[data.index_psi, 1], u[icc, 1], data.params.temperature, E1, data.params.chargeNumbers[icc], data.constants),
        etaFunction(u[data.index_psi, 2], u[icc, 2], data.params.temperature, E2, data.params.chargeNumbers[icc], data.constants)
end

"""
$(TYPEDSIGNATURES)

The argument of the statistics function for a given solution on a given interior region.
"""
function etaFunction(sol, ireg::Int, ctsys, icc::QType)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data

    Ecc = get_BEE(icc, ireg, ctsys)
    # view solution on respective grid
    solcc = view(sol[icc, :], subgrid(grid, [ireg]))
    solpsi = view(sol[data.index_psi, :], subgrid(grid, [ireg]))

    return @. data.params.chargeNumbers[icc] / (data.constants.k_B * data.params.temperature) * ((solcc - solpsi) * data.constants.q + Ecc)
end


"""
$(TYPEDSIGNATURES)

The argument of the statistics function for given ``\\varphi_\\alpha``
and ``\\psi``

``z_\\alpha / (k_B  T)   ( (\\varphi_\\alpha - \\psi) * q + E_\\alpha ).``

The parameters ``E_\\alpha`` and ``z_\\alpha`` are given as vectors.
This function may be used to compute the charge density, i.e. the
right-hand side of the Poisson equation.
"""
function etaFunction(psi, phi, temperature, E, z, constants)
    return @. z / (constants.k_B * temperature) * ((phi - psi) * constants.q + E)
end

##########################################################
##########################################################

"""

$(TYPEDSIGNATURES)

For given potentials, compute corresponding densities for interior nodes.

"""
function get_density!(u, node::VoronoiFVM.Node, data, icc)

    get_DOS!(icc, node, data)

    Ncc = data.tempDOS1[icc]
    eta = etaFunction!(u, node, data, icc) # calls etaFunction!(u,node::VoronoiFVM.Node,data,icc)

    return Ncc * cachedStatistics(data, icc, node.index, eta)

end

"""

$(TYPEDSIGNATURES)

For given potentials, compute corresponding densities for interior nodes.

"""
function get_density!(u, bnode::VoronoiFVM.BNode, data, icc)

    get_DOS!(icc, bnode, data)

    Ncc = data.tempDOS1[icc]
    eta = etaFunction!(u, bnode, data, icc) # calls etaFunction!(u,node::VoronoiFVM.BNode,data,icc)

    return Ncc * cachedStatistics(data, icc, bnode.index, eta)

end


"""

$(TYPEDSIGNATURES)

For given potentials, compute corresponding densities for edges.

"""
function get_density!(u, edge::VoronoiFVM.Edge, data, icc)

    get_DOS!(icc, edge, data)

    Ncc1 = data.tempDOS1[icc]
    Ncc2 = data.tempDOS2[icc]

    eta1, eta2 = etaFunction!(u, edge, data, icc) # calls etaFunction!(u, edge::VoronoiFVM.Edge, data, icc)

    return Ncc1 * cachedStatistics(data, icc, edge.node[1], eta1), Ncc2 * cachedStatistics(data, icc, edge.node[2], eta2)

end


"""

$(TYPEDSIGNATURES)

For given potentials, compute corresponding densities for given interior region corresponding
to a homogeneous set of parameters.

"""
function get_density(sol, ireg::Int, ctsys, icc::QType)

    data = ctsys.fvmsys.physics.data

    Ncc = get_DOS(icc, ireg, ctsys)
    eta = etaFunction(sol, ireg, ctsys, icc)

    return Ncc .* data.F[icc].(eta)

end


"""
$(TYPEDSIGNATURES)

The densities for given potentials  ``\\varphi_\\alpha``
and ``\\psi``

"""
function get_density(sol, data, icc, ireg, ; inode)

    N = data.params.densityOfStates[icc, ireg]
    E = data.params.bandEdgeEnergy[icc, ireg]
    z = data.params.chargeNumbers[icc]

    eta = etaFunction(sol[data.index_psi, inode], sol[icc, inode], data.params.temperature, E, z, data.constants)

    return N .* data.F[icc].(eta)
end
###########################################################
###########################################################

function emptyFunction()
end

"""
Function in case of an applied voltage equal to zero at one boundary.
"""
zeroVoltage(t) = 0.0

##########################################################
##########################################################
#---------------------------------------------------------------------------------------
# Used for poissonOnly = true, ipsi = 1 in that case
#---------------------------------------------------------------------------------------
poisson_breaction!(f, u, bnode, data) = poisson_breaction!(f, u, bnode, data, data.boundaryType[bnode.region])

# ψ0 from electro-neutrality, stored in params.bψEQ before the solve (same entry that OhmicContactDirichlet reads)
function poisson_breaction!(f, u, bnode, data, ::Type{OhmicContact})
    boundary_dirichlet!(f, u, bnode, species = 1, region = bnode.region, value = data.params.bψEQ[bnode.region])
    return
end

# no condition on ψ: natural homogeneous Neumann
poisson_breaction!(f, u, bnode, data, ::Type{InterfaceNone}) = nothing
#---------------------------------------------------------------------------------------


"""
$(TYPEDSIGNATURES)
Master breaction! function. This is the function which enters VoronoiFVM and hands over
for each boundary the chosen boundary model.

"""
breaction!(f, u, bnode, data) = breaction!(f, u, bnode, data, data.boundaryType[bnode.region])

#################################################################################################

breaction!(f, u, bnode, data, ::Type{OhmicContact}) = breaction!(f, u, bnode, data, data.calculationType)

breaction!(f, u, bnode, data, ::Type{OutOfEquilibrium}) = breaction!(f, u, bnode, data, data.ohmicContactModel)

"""
$(TYPEDSIGNATURES)

Creates ohmic boundary conditions via Dirichlet BC for the electrostatic potential ``\\psi``

``\\psi  = \\psi_0 + U``,

where ``\\psi_0`` contains some given value and ``U`` is an applied voltage.

``f[\\psi] =  -q/\\delta  \\sum_\\alpha{ z_\\alpha  (n_\\alpha - C_\\alpha) },``

where ``C_\\alpha`` corresponds to some doping w.r.t. the species ``\\alpha``.

The boundary conditions for electrons and holes are dirichlet conditions, where

`` \\varphi_{\\alpha} = U.```

"""
function breaction!(f, u, bnode, data, ::Type{OhmicContactDirichlet})

    params = data.params

    # DA: we get here an issue with the allocation, if we pass into boundary_dirichlet! something which is not of type Int,
    # as e.g. an AbstractQuantity
    ipsi = params.numberOfCarriers + 1 # data.index_psi
    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p

    Δu = params.contactVoltage[bnode.region] + data.contactVoltageFunction[bnode.region](bnode.time)
    ψ0 = params.bψEQ[bnode.region]

    if bnode.cellregions[1] ∈ data.params.regionsContinuity && bnode.cellregions[1] ∈ data.params.regionsPoisson
        boundary_dirichlet!(f, u, bnode, species = iphin, region = bnode.region, value = Δu)
        boundary_dirichlet!(f, u, bnode, species = iphip, region = bnode.region, value = Δu)
        boundary_dirichlet!(f, u, bnode, species = ipsi, region = bnode.region, value = ψ0 + Δu)
    elseif bnode.cellregions[1] ∈ data.params.regionsPoisson && bnode.cellregions[1] ∉ data.params.regionsContinuity
        boundary_dirichlet!(f, u, bnode, species = ipsi, region = bnode.region, value = ψ0 + Δu)
    else
        error(
            "Boundary condition not implemented for this combination of regionsContinuity and regionsPoisson."
        )
    end

    return

end


# This breaction! function is chosen when no interface model is chosen.
breaction!(f, u, bnode, data, ::Type{InterfaceNone}) = emptyFunction()

##########################################################
##########################################################
"""
$(TYPEDSIGNATURES)
Master bstorage! function. This is the function which enters VoronoiFVM and hands over
for each boundary the time-dependent part of the chosen boundary model.

"""
bstorage!(f, u, bnode, data) = bstorage!(f, u, bnode, data, data.modelType)

bstorage!(f, u, bnode, data, ::Type{Stationary}) = emptyFunction()

bstorage!(f, u, bnode, data, ::Type{InterfaceNone}) = emptyFunction()

# No bstorage! is used, if an ohmic contact model is chosen.
bstorage!(f, u, bnode, data, ::OuterBoundaryModelType) = emptyFunction()

##########################################################
##########################################################
"""
$(TYPEDSIGNATURES)
Master bflux! function. This is the function which enters VoronoiFVM and hands over
for each boundary the flux within the boundary.

"""
bflux!(f, u, bedge, data) = emptyFunction()


##########################################################
##########################################################

"""
$(TYPEDSIGNATURES)
Master reaction! function. This is the function which enters VoronoiFVM and hands over
reaction terms for concrete calculation type and bulk recombination model.

"""
function reaction!(f, u, node, data)
    reaction!(f, u, node, data, data.calculationType)
    data.customReaction!(f, u, node, data)
    return nothing
end

# Recombination for free electrons and holes
function addRecombination!(f, u, node, data)

    params = data.params
    ireg = node.region
    (; q, k_B) = data.constants

    # indices (∈ IN) of electron and hole quasi Fermi potentials used by user (passed through recombination)
    iphin = data.bulkRecombination.iphin
    iphip = data.bulkRecombination.iphip

    # based on user index and regularity of solution quantities or integers are used and depicted here
    iphin = data.chargeCarrierList[iphin] # free electrons
    iphip = data.chargeCarrierList[iphip] # free holes

    n = get_density!(u, node, data, iphin)
    p = get_density!(u, node, data, iphip)

    taun = params.recombinationSRHLifetime[iphin, ireg]
    n0 = params.recombinationSRHTrapDensity[iphin, ireg]
    taup = params.recombinationSRHLifetime[iphip, ireg]
    p0 = params.recombinationSRHTrapDensity[iphip, ireg]

    exponentialTerm = exp((q * u[iphin] - q * u[iphip]) / (k_B * data.params.temperature))
    excessDensTerm = n * p * (1.0 - exponentialTerm)

    # calculate recombination kernel. If user adjusted Auger, radiative or SRH recombination,
    # they are set to 0. Hence, adding them here, has no influence since we simply add by 0.0.
    kernelRad = params.recombinationRadiative[ireg]
    kernelAuger = (params.recombinationAuger[iphin, ireg] * n + params.recombinationAuger[iphip, ireg] * p)
    kernelSRH = params.prefactor_SRH / (taup * (n + n0) + taun * (p + p0))
    kernel = kernelRad + kernelAuger + kernelSRH

    ###########################################################
    ####       right-hand side of continuity equations     ####
    ####       for φ_n and φ_p (bipolar reaction)          ####
    ###########################################################
    f[iphin] = q * params.chargeNumbers[iphin] * kernel * excessDensTerm
    f[iphip] = q * params.chargeNumbers[iphip] * kernel * excessDensTerm
    return nothing
end

# Recombination for bounded electrons and holes (only called, if set_qw_recombination was used)
function addRecombinationQuantumCarriers!(f, u, node, data)

    params = data.params
    ireg = node.region
    (; q, k_B) = data.constants

    # indices (∈ IN) of bounded electron and hole quasi Fermi potentials used by user
    iphibn = data.chargeCarrierList[data.quantumWellRecombination.iphibn] # bounded electrons
    iphibp = data.chargeCarrierList[data.quantumWellRecombination.iphibp] # bounded holes

    n = get_density!(u, node, data, iphibn)
    p = get_density!(u, node, data, iphibp)

    exponentialTerm = exp((q * u[iphibn] - q * u[iphibp]) / (k_B * data.params.temperature))
    excessDensTerm = n * p * (1.0 - exponentialTerm)

    # each recombination process is only evaluated, if the user switched it on
    kernel = 0.0

    if data.quantumWellRecombination.qw_recomb_radiative
        kernel += params.recombinationRadiativeQuantum[ireg]
    end

    if data.quantumWellRecombination.qw_recomb_Auger
        kernel += params.recombinationAuger[iphibn, ireg] * n + params.recombinationAuger[iphibp, ireg] * p
    end

    if data.quantumWellRecombination.qw_recomb_SRH == SRHStationary
        taun = params.recombinationSRHLifetime[iphibn, ireg]
        n0 = params.recombinationSRHTrapDensity[iphibn, ireg]
        taup = params.recombinationSRHLifetime[iphibp, ireg]
        p0 = params.recombinationSRHTrapDensity[iphibp, ireg]
        kernel += params.prefactor_SRH / (taup * (n + n0) + taun * (p + p0))
    end

    ###########################################################
    ####       right-hand side of continuity equations     ####
    ####       for φ_bn and φ_bp (bipolar reaction)        ####
    ###########################################################
    f[iphibn] = q * params.chargeNumbers[iphibn] * kernel * excessDensTerm
    f[iphibp] = q * params.chargeNumbers[iphibp] * kernel * excessDensTerm

    return nothing
end

# capture of free carriers into the QW (escape is the negative part)
# free ↔ bound pairing via equal charge number (e.g. 1↔3, 2↔4)
# this is the simple approach by Hans (without blocking term)
# with blocking terms would also be nice to test, two options (especially when densities (?) are very high)
function addCaptureEscapeQuantumCarriers!(f, u, node, data)

    (; q, k_B) = data.constants
    params = data.params
    T = params.temperature

    τ_cap = params.captureTime

    for iicc in data.quantumCarrierList                 # bounded electrons and holes

        #node.region ∈ iicc.regions || continue          # only where the quantum carrier exists, is double
        iqc = data.chargeCarrierList[iicc.quantumCarrier]   # 3,4

        for icc in data.electricCarrierList             # free electrons and holes
            icc = data.chargeCarrierList[icc]           # 1,2
            params.chargeNumbers[icc] == params.chargeNumbers[iqc] || continue  # partner?

            z = params.chargeNumbers[icc]
            n = get_density!(u, node, data, icc)        # free carrier density

            # > 0: free → bound (capture), < 0: bound → free (escape); zero if φ_free == φ_bound
            Scap = n / τ_cap * (1.0 - exp(z * q * (u[iqc] - u[icc]) / (k_B * T)))

            # VoronoiFVM convention ∇⋅j + r(u) = 0, reason for sign convention
            f[icc] += q * z * Scap   # free carriers lost
            f[iqc] -= q * z * Scap   # bound carriers gained
        end
    end

    return nothing
end

#---------------------------------------------------------------------------------------
# Used for poissonOnly = true, ipsi = 1 in that case
#---------------------------------------------------------------------------------------
function poisson_reaction!(f, u, node, data)

    if node.region ∈ data.params.regionsContinuity && node.region ∈ data.params.regionsPoisson

        (; k_B, q) = data.constants
        params = data.params
        T = params.temperature

        for icc in data.electricCarrierList
            icc = data.chargeCarrierList[icc]
            get_DOS!(icc, node, data) # density of states
            get_BEE!(icc, node, data) # band edge energies

            eta = params.chargeNumbers[icc] / (k_B * T) * (data.tempBEE1[icc] - q * u[1])
            ncc = data.tempDOS1[icc] * cachedStatistics(data, icc, node.index, eta)

            # φ = 0 in equilibrium, u[1] = ψ (index_psi would be 3 in the full system)
            f[1] = f[1] - params.chargeNumbers[icc] * params.doping[icc, node.region]
            f[1] = f[1] + params.chargeNumbers[icc] * ncc
        end

        for iicc in data.quantumCarrierList # ∈ Array{QuantumCarrier, 1}
            # add quantum carriers only in defined regions (otherwise get NaN error)
            if node.region ∈ iicc.regions
                icc = iicc.quantumCarrier           # species number chosen by user
                icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})
                get_DOS!(icc, node, data) # density of states
                get_BEE!(icc, node, data) # band edge energies

                eta = params.chargeNumbers[icc] / (k_B * T) * (data.tempBEE1[icc] - q * u[1])
                ncc = data.tempDOS1[icc] * cachedStatistics(data, icc, node.index, eta)

                # φ = 0 in equilibrium, u[1] = ψ (index_psi would be 3 in the full system)
                f[1] = f[1] - params.chargeNumbers[icc] * params.doping[icc, node.region] # subtract doping
                f[1] = f[1] + params.chargeNumbers[icc] * ncc # add charge carrier
            end
        end

        f[1] = -q * f[1]

    elseif node.region ∈ data.params.regionsPoisson && node.region ∉ data.params.regionsContinuity
        # no RHS at all
    elseif node.region ∉ data.params.regionsPoisson && node.region ∉ data.params.regionsContinuity
        # no RHS at all
    else
        error("poisson_reaction!: region must be in regionsPoisson (with or without regionsContinuity).")
    end

    return
end
#---------------------------------------------------------------------------------------

"""
$(TYPEDSIGNATURES)
Function which builds right-hand side of Poisson equation, i.e. which builds
the space charge density.
"""
function RHSPoisson!(f, u, node, data, ipsi)

    # free electrons and holes entering right hand-side of Poisson in each layer
    for icc in data.electricCarrierList          # Array{Int64, 1}

        icc = data.chargeCarrierList[icc]   # Array{QType, 1}
        ncc = get_density!(u, node, data, icc)

        f[ipsi] = f[ipsi] - data.params.chargeNumbers[icc] * (data.params.doping[icc, node.region])  # subtract doping
        f[ipsi] = f[ipsi] + data.params.chargeNumbers[icc] * ncc   # add charge carrier

    end

    # bounded electrons and holes entering right hand-side of Poisson in each layer
    for iicc in data.quantumCarrierList
        # add quantum carriers only in defined regions
        if node.region ∈ iicc.regions
            icc = iicc.quantumCarrier

            ncc = get_density!(u, node, data, icc)

            f[ipsi] = f[ipsi] + data.params.chargeNumbers[icc] * ncc   # add charge carrier
        end
    end

    f[ipsi] = - data.constants.q * f[ipsi]

    return nothing
end

"""
$(TYPEDSIGNATURES)
Function which builds right-hand side of electric charge carriers.
"""
function RHSContinuityEquations!(f, u, node, data)

    # dependent on user information concerning recombination
    if data.bulkRecombination.bulk_recomb
        addRecombination!(f, u, node, data) # free electrons and holes
    end

    # bounded electrons and holes, only if explicitly enabled by set_qw_recombination
    if data.quantumWellRecombination.qw_recomb
        addRecombinationQuantumCarriers!(f, u, node, data)
    end

    # capture-escape free ↔ bound, independent of the recombination switches
    if any(node.region ∈ iicc.regions for iicc in data.quantumCarrierList)
        addCaptureEscapeQuantumCarriers!(f, u, node, data)
    end

    return nothing
end


"""
$(TYPEDSIGNATURES)
Sets up the right-hand sides. Assuming a bipolar semiconductor
the right-hand side for the electrostatic potential becomes
  ``f[ψ]  = - q ((p - N_a) - (n - N_d) ) = - q  \\sum  n_\\alpha  (n_\\alpha - C_\\alpha) ``
for some doping ``C_\\alpha`` w.r.t. to the species ``\\alpha``.
The right-hand sides for the charge carriers read as
``f[n_\\alpha] =  - z_\\alpha  q (G -  R) ``
for all charge carriers ``n_\\alpha``.
The recombination includes radiative, Auger and Shockley-Read-Hall
recombination. For latter recombination process the stationary simplification is implemented.
The recombination is only implemented for electron and holes and assumes
that the electron index is 1 and the hole index is 2.
"""
function reaction!(f, u, node, data, ::Type{OutOfEquilibrium})

    ipsi = data.index_psi

    if node.region ∈ data.params.regionsContinuity && node.region ∈ data.params.regionsPoisson

        RHSPoisson!(f, u, node, data, ipsi)

        # First, set RHS to zero for all icc - why do we need that?
        for icc in eachindex(data.chargeCarrierList) # Array{Int61, 1}, all chargeCarriers (also quantum carriers)
            icc = data.chargeCarrierList[icc]   # Array{QType, 1}
            f[icc] = 0.0
        end

        RHSContinuityEquations!(f, u, node, data)

    elseif node.region ∈ data.params.regionsPoisson && node.region ∉ data.params.regionsContinuity

        # no RHS at all

    else
        error("reaction!: region must be in regionsPoisson (with or without regionsContinuity).")
    end


    return

end

##########################################################
##########################################################

"""
$(TYPEDSIGNATURES)
Master storage! function. This is the function which enters VoronoiFVM. Only stationary
problems are supported, hence no storage term is passed.
"""
storage!(f, u, node, data) = storage!(f, u, node, data, data.modelType)

storage!(f, u, node, data, ::Type{Stationary}) = emptyFunction()

function DensityProduct(f, u, node, data)

    # indices (∈ IN) of electron and hole quasi Fermi potentials used by user (passed through recombination)
    iphin = data.bulkRecombination.iphin
    iphip = data.bulkRecombination.iphip

    # based on user index and regularity of solution quantities or integers are used and depicted here
    iphin = data.chargeCarrierList[iphin]
    iphip = data.chargeCarrierList[iphip]

    return f[1] = get_density!(u, node, data, iphin) * get_density!(u, node, data, iphip)

end

##########################################################
##########################################################
"""
$(TYPEDSIGNATURES)
Master flux functions which enters VoronoiFVM. Flux discretization scheme is chosen in two steps. First, we need
to see, if we are in or out of equilibrium. If, InEquilibrium, then
no flux is passed. If outOfEquilibrium, we choose the flux approximation
which the user chose for each charge carrier. For the displacement flux we use a finite difference approach.
"""
flux!(f, u, edge, data) = flux!(f, u, edge, data, data.calculationType)


# Finite difference discretization of the displacement flux.
function displacementFlux!(f, u, edge, data, ipsi = data.index_psi)

    params = data.params

    #ipsi = data.index_psi moved, now function argument, so it is usable for poisson equilibrium
    nodel = edge.node[2]   # left node
    nodek = edge.node[1]   # right node
    ireg = edge.region

    dpsi = u[ipsi, 2] - u[ipsi, 1]

    dielConst = params.dielectricConstant[ireg]
    f[ipsi] = - dielConst * dpsi

    return

end

#---------------------------------------------------------------------------------------
# Used for poissonOnly = true, ipsi = 1 in that case
#---------------------------------------------------------------------------------------
function poisson_flux!(f, u, edge, data)

    if edge.region ∈ data.params.regionsContinuity && edge.region ∈ data.params.regionsPoisson
        displacementFlux!(f, u, edge, data, 1)
    elseif edge.region ∈ data.params.regionsPoisson && edge.region ∉ data.params.regionsContinuity
        displacementFlux!(f, u, edge, data, 1)
    else
        error("flux!: region must be in regionsPoisson (with or without regionsContinuity).")
    end

    return
end
#---------------------------------------------------------------------------------------

function flux!(f, u, edge, data, ::Type{OutOfEquilibrium})


    if edge.region ∈ data.params.regionsContinuity && edge.region ∈ data.params.regionsPoisson

        # discretization of the displacement flux (LHS of Poisson equation)
        displacementFlux!(f, u, edge, data)

        # discretization of the carrier fluxes
        for icc in data.electricCarrierList # free electrons and holes, icc = 1,2
            chargeCarrierFlux!(f, u, edge, data, icc, data.fluxApproximation[icc])
        end

        for icc in data.quantumCarrierList
            icc = icc.quantumCarrier # bounded electrons and holes, icc = 3,4
            chargeCarrierFlux!(f, u, edge, data, icc, data.fluxApproximation[icc])
        end

    elseif edge.region ∈ data.params.regionsPoisson && edge.region ∉ data.params.regionsContinuity

        # discretization of the displacement flux (LHS of Poisson equation)
        displacementFlux!(f, u, edge, data)

        # no carrier fluxes

    else
        error("flux!: region must be in regionsPoisson (with or without regionsContinuity).")
    end

    return
end


# The classical Scharfetter-Gummel flux scheme. This also works for space-dependent
# band-edge energy, but not for space-dependent effective DOS.
function chargeCarrierFlux!(f, u, edge, data, icc, ::Type{ScharfetterGummel})

    params = data.params

    icc = data.chargeCarrierList[icc]
    ipsi = data.index_psi
    nodek = edge.node[1]   # left node
    nodel = edge.node[2]   # right node
    ireg = edge.region
    (; q, k_B) = data.constants

    j0 = k_B * params.temperature / q * params.mobility[icc, ireg]

    dpsi = u[ipsi, 2] - u[ipsi, 1]

    bp, bm = fbernoulli_pm(params.chargeNumbers[icc] * (dpsi * q) / (k_B * params.temperature))
    ncck, nccl = get_density!(u, edge, data, icc)

    f[icc] = - params.chargeNumbers[icc] * q * j0 * (bm * nccl - bp * ncck)

    return

end

# The excess chemical potential flux discretization scheme. This also works for space-dependent band-edge energy, but
# not for space-dependent effective DOS.
function chargeCarrierFlux!(f, u, edge, data, icc, ::Type{ExcessChemicalPotential})

    params = data.params

    icc = data.chargeCarrierList[icc]
    ipsi = data.index_psi
    nodek = edge.node[1]   # left node
    nodel = edge.node[2]   # right node
    ireg = edge.region
    (; k_B, q) = data.constants

    j0 = (k_B * params.temperature / q) * params.mobility[icc, ireg]

    dpsi = u[ipsi, 2] - u[ipsi, 1]

    etak, etal = etaFunction!(u, edge, data, icc)

    Q = params.chargeNumbers[icc] * ((dpsi * q) / (k_B * params.temperature)) + (etal - etak) - log(cachedStatistics(data, icc, edge.node[2], etal)) + log(cachedStatistics(data, icc, edge.node[1], etak))
    bp, bm = fbernoulli_pm(Q)

    ncck, nccl = get_density!(u, edge, data, icc)

    f[icc] = - params.chargeNumbers[icc] * q * j0 * (bm * nccl - bp * ncck)

    return

end

# Reconstructing the concentration gradients
function ConcentrationGradient(f, u, edge, data)

    # indices (∈ IN) of electron and hole quasi Fermi potentials used by user (passed through recombination)
    iphin = data.bulkRecombination.iphin
    iphip = data.bulkRecombination.iphip

    # based on user index and regularity of solution quantities or integers are used and depicted here
    iphin = data.chargeCarrierList[iphin]
    iphip = data.chargeCarrierList[iphip]

    nnk, nnl = get_density!(u, edge, data, iphin)
    npk, npl = get_density!(u, edge, data, iphip)

    f[iphin] = - data.params.chargeNumbers[iphin] * (nnl - nnk)
    f[iphip] = - data.params.chargeNumbers[iphip] * (npl - npk)
    return

end

# The excess chemical potential flux discretization scheme without force term for postprocessing
function ExcessChemicalPotentialDiffusive(f, u, edge, data)

    params = data.params

    for icc in data.chargeCarrierList

        nodek = edge.node[1]   # left node
        nodel = edge.node[2]   # right node
        ireg = edge.region
        (; k_B, q) = data.constants

        j0 = (k_B * params.temperature / q) * params.mobility[icc, ireg]


        etak, etal = etaFunction!(u, edge, data, icc)

        Q = params.chargeNumbers[icc] * 0.0 + (etal - etak) - log(cachedStatistics(data, icc, edge.node[2], etal)) + log(cachedStatistics(data, icc, edge.node[1], etak))
        bp, bm = fbernoulli_pm(Q)

        ncck, nccl = get_density!(u, edge, data, icc)

        f[icc] = - params.chargeNumbers[icc] * q * j0 * (bm * nccl - bp * ncck)

    end

    return
end

"""
$(TYPEDSIGNATURES)
Diffusion-enhanced Scharfetter-Gummel scheme by Bessemoulin-Chatard. It computes the flux of carrier ``\\alpha``
along the edge from node ``k`` to node ``l``:

``j_{\\alpha;k,l} = - z_\\alpha q \\mu_\\alpha U_T \\, g_{\\alpha;k,l} \\big( n_{\\alpha,l} B(-z_\\alpha \\frac{q(\\psi_l - \\psi_k)}{k_B T \\, g_{\\alpha;k,l}}) - n_{\\alpha,k} B(z_\\alpha \\frac{q(\\psi_l - \\psi_k)}{k_B T \\, g_{\\alpha;k,l}}) \\big)``,

where ``n_{\\alpha,k} = N_{\\alpha,k} \\mathcal{F}_\\alpha(\\eta_{\\alpha;k})``, ``U_T = k_B T / q``, ``B(x) = x / (e^x - 1)``.

The diffusion enhancement is

``g_{\\alpha;k,l} = \\frac{\\eta_{\\alpha;l} - \\eta_{\\alpha;k}}{\\log \\mathcal{F}_\\alpha(\\eta_{\\alpha;l}) - \\log \\mathcal{F}_\\alpha(\\eta_{\\alpha;k})}``.

For ``|\\eta_{\\alpha;l} - \\eta_{\\alpha;k}| < 10^{-5}``, the removable singularity is regularized with the an arithmetic mean approach

``g_{\\alpha;k,l} = \\frac{1}{2} \\Big( \\frac{\\mathcal{F}_\\alpha(\\eta_{\\alpha;k})}{\\mathcal{F}_\\alpha'(\\eta_{\\alpha;k})} + \\frac{\\mathcal{F}_\\alpha(\\eta_{\\alpha;l})}{\\mathcal{F}_\\alpha'(\\eta_{\\alpha;l})} \\Big)``.

This works for a space-dependent band-edge energy, but not for a space-dependent effective DOS.
The factor ``1/h_{k,l}`` is not included here; VoronoiFVM applies it through the edge factor.
"""
function chargeCarrierFlux!(f, u, edge, data, icc, ::Type{DiffusionEnhanced})

    params = data.params

    icc = data.chargeCarrierList[icc]
    ipsi = data.index_psi
    nodek = edge.node[1]   # left node
    nodel = edge.node[2]   # right node
    ireg = edge.region
    (; k_B, q) = data.constants


    dpsi = u[ipsi, 2] - u[ipsi, 1]

    etak, etal = etaFunction!(u, edge, data, icc) # calls etaFunction!(u, edge::VoronoiFVM.Edge, data, icc)

    # evaluate statistics function once per node
    Fk = cachedStatistics(data, icc, edge.node[1], etak)
    Fl = cachedStatistics(data, icc, edge.node[2], etal)

    # alternative approach: arithmetic mean of eta
    # but: if case is rarely used
    if abs(etal - etak) < 1.0e-5
        # derivatives F'(eta): ForwardDiff by default, F_{k-1} for the MacLeod Fermi-Dirac integrals
        dFk = derivativeStatistics(data.F[icc], etak)
        dFl = derivativeStatistics(data.F[icc], etal)

        # arithmetic mean regularization
        gk = Fk / dFk
        gl = Fl / dFl
        g = 0.5 * (gk + gl)
    else
        g = (etal - etak) / log(Fl / Fk) # saves one log evaluation
    end

    j0 = (k_B * params.temperature / q) * params.mobility[icc, ireg] * g

    bp, bm = fbernoulli_pm(params.chargeNumbers[icc] * (dpsi * q) / (k_B * params.temperature * g))

    # densities from the already evaluated statistics function  - saves one eta and F evaluation
    get_DOS!(icc, edge, data)
    ncck = data.tempDOS1[icc] * Fk
    nccl = data.tempDOS2[icc] * Fl

    f[icc] = - params.chargeNumbers[icc] * q * j0 * (bm * nccl - bp * ncck)

    return

end

# The diffusion enhanced scheme by Bessemoulin-Chatard for fluxes not based on a nonlinear diffusion
# but on a modified drift.
function chargeCarrierFlux!(f, u, edge, data, icc, ::Type{DiffusionEnhancedModifiedDrift})

    params = data.params

    icc = data.chargeCarrierList[icc]
    ipsi = data.index_psi
    nodek = edge.node[1]   # left node
    nodel = edge.node[2]   # right node
    ireg = edge.region
    (; k_B, q) = data.constants


    dpsi = u[ipsi, 2] - u[ipsi, 1]

    etak, etal = etaFunction!(u, edge, data, icc) # calls etaFunction!(u, edge::VoronoiFVM.Edge, data, icc)

    if abs(log(cachedStatistics(data, icc, edge.node[2], etal)) - log(cachedStatistics(data, icc, edge.node[1], etak))) < 1.0e-12 # regularization idea coming from Pietra-Jüngel scheme
        gk = exp(etak) / cachedStatistics(data, icc, edge.node[1], etak)
        gl = exp(etal) / cachedStatistics(data, icc, edge.node[2], etal)
        g = 0.5 * (gk + gl)
    else
        g = (etal - etak) / (log(cachedStatistics(data, icc, edge.node[2], etal)) - log(cachedStatistics(data, icc, edge.node[1], etak)))
    end

    j0 = (k_B * params.temperature / q) * params.mobility[icc, ireg]

    bp, bm = fbernoulli_pm(params.chargeNumbers[icc] * (dpsi * q) / (k_B * params.temperature * g))
    ncck, nccl = get_density!(u, edge, data, icc)

    f[icc] = - params.chargeNumbers[icc] * q * j0 * (bm * nccl - bp * ncck)

    return

end


# # The Koprucki-Gärtner scheme. This scheme is calculated by solving a fixed point equation
# # which arise when considering the generalized Scharfetter-Gummel scheme in case of Blakemore
# # statistics. Hence, it should be exclusively worked with, when considering the Blakemore
# # statistics. This also works for space-dependent band-edge energy, but not for
# # space-dependent effective DOS.
function chargeCarrierFlux!(f, u, edge, data, icc, ::Type{GeneralizedSG})

    max_iter = 300          # for Newton solver
    it = 0            # number of iterations (newton)
    damp = 0.1          # damping factor

    params = data.params

    # DA: we get issues with allocations, when allowing non Integer icc.
    #icc          = data.chargeCarrierList[icc]
    ipsi = data.index_psi
    nodek = edge.node[1]   # left node
    nodel = edge.node[2]   # right node
    ireg = edge.region
    (; k_B, q) = data.constants

    j0 = (k_B * params.temperature / q) * params.mobility[icc, ireg]

    dpsi = u[ipsi, 2] - u[ipsi, 1]
    etak, etal = etaFunction!(u, edge, data, icc)

    # use Sedan flux as starting guess
    Q = params.chargeNumbers[icc] * ((dpsi * q) / (k_B * params.temperature)) + (etal - etak) - log(cachedStatistics(data, icc, edge.node[2], etal)) + log(cachedStatistics(data, icc, edge.node[1], etak))
    bp, bm = fbernoulli_pm(Q)
    ncck, nccl = get_density!(u, edge, data, icc)

    jInitial = (bm * nccl - bp * ncck)

    implicitEq(j::Real) = (fbernoulli_pm(params.chargeNumbers[icc] * ((dpsi * q)) / (k_B * params.temperature) + params.γ * j)[2] * exp(etal) - fbernoulli_pm(params.chargeNumbers[icc] * ((dpsi * q) / (k_B * params.temperature)) - params.γ * j)[1] * exp(etak)) - j

    delta = 1.0e-18 + 1.0e-14 * abs(value(jInitial))
    oldup = 1.0
    while (it < max_iter)
        Fval = implicitEq(jInitial)
        dFval = ForwardDiff.derivative(implicitEq, jInitial)

        if isnan(value(dFval)) || value(abs(dFval)) < delta
            @show value(jInitial), value(Fval), value(dFval)
            error("singular derivative in exact SG scheme")
        end

        update = Fval / dFval
        jInitial = jInitial - damp * update

        if abs(update) < delta
            break
        end
        oldup = value(update)

        it = it + 1
        damp = min(damp * 1.2, 1.0)
    end

    f[icc] = - params.chargeNumbers[icc] * q * j0 * jInitial

    return

end

# ##########################################################
# recombination kernels for calculating recombination currents
# ##########################################################


function SRRecombination!(f, u, bnode, data)

    params = data.params

    # indices (∈ IN) of electron and hole quasi Fermi potentials specified by user (passed through recombination)
    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p

    n = get_density!(u, bnode, data, iphin)
    p = get_density!(u, bnode, data, iphip)

    (; k_B, q) = data.constants


    exponentialTerm = exp((q * u[iphin] - q * u[iphip]) / (k_B * params.temperature))
    excessDensTerm = n * p * (1.0 - exponentialTerm)

    if params.recombinationSRHvelocity[iphip, bnode.region] ≈ 0.0
        vp = 1.0e30
    else
        vp = 1.0 / params.recombinationSRHvelocity[iphip, bnode.region]
    end

    if params.recombinationSRHvelocity[iphin, bnode.region] ≈ 0.0
        vn = 1.0e30
    else
        vn = 1.0 / params.recombinationSRHvelocity[iphin, bnode.region]
    end

    kernelSRH = 1.0 / (vp * (n + params.bRecombinationSRHTrapDensity[iphin, bnode.region]) + vn * (p + params.bRecombinationSRHTrapDensity[iphip, bnode.region]))

    for icc in data.electricCarrierList
        icc = data.chargeCarrierList[icc]
        f[icc] = q * params.chargeNumbers[icc] * kernelSRH * excessDensTerm
    end

    return
end

function SRHRecombination!(f, u, node, data)

    params = data.params
    ireg = node.region
    (; k_B, q) = data.constants


    # indices (∈ IN) of electron and hole quasi Fermi potentials used by user (passed through recombination)
    iphin = data.bulkRecombination.iphin
    iphip = data.bulkRecombination.iphip

    # based on user index and regularity of solution quantities or integers are used and depicted here
    iphin = data.chargeCarrierList[iphin]
    iphip = data.chargeCarrierList[iphip]

    n = get_density!(u, node, data, iphin)
    p = get_density!(u, node, data, iphip)

    taun = params.recombinationSRHLifetime[iphin, ireg]
    n0 = params.recombinationSRHTrapDensity[iphin, ireg]
    taup = params.recombinationSRHLifetime[iphip, ireg]
    p0 = params.recombinationSRHTrapDensity[iphip, ireg]

    exponentialTerm = exp((q * u[iphin] - q * u[iphip]) / (k_B * data.params.temperature))
    excessDensTerm = n * p * (1.0 - exponentialTerm)

    kernelSRH = params.prefactor_SRH / (taup * (n + n0) + taun * (p + p0))
    ###########################################################
    ####       right-hand side of continuity equations     ####
    ####       for φ_n and φ_p (bipolar reaction)          ####
    ###########################################################
    f[iphin] = q * params.chargeNumbers[iphin] * kernelSRH * excessDensTerm
    f[iphip] = q * params.chargeNumbers[iphip] * kernelSRH * excessDensTerm

    return

end


function RadiativeRecombination!(f, u, node, data)

    params = data.params
    ireg = node.region
    (; k_B, q) = data.constants


    # indices (∈ IN) of electron and hole quasi Fermi potentials used by user (passed through recombination)
    iphin = data.bulkRecombination.iphin
    iphip = data.bulkRecombination.iphip

    # based on user index and regularity of solution quantities or integers are used and depicted here
    iphin = data.chargeCarrierList[iphin]
    iphip = data.chargeCarrierList[iphip]

    n = get_density!(u, node, data, iphin)
    p = get_density!(u, node, data, iphip)

    exponentialTerm = exp((q * u[iphin] - q * u[iphip]) / (k_B * data.params.temperature))
    excessDensTerm = n * p * (1.0 - exponentialTerm)

    # calculate recombination kernel. If user adjusted Auger, radiative or SRH recombination,
    # they are set to 0. Hence, adding them here, has no influence since we simply add by 0.0.
    kernelRad = params.recombinationRadiative[ireg]
    ###########################################################
    ####       right-hand side of continuity equations     ####
    ####       for φ_n and φ_p (bipolar reaction)          ####
    ###########################################################
    f[iphin] = q * params.chargeNumbers[iphin] * kernelRad * excessDensTerm
    f[iphip] = q * params.chargeNumbers[iphip] * kernelRad * excessDensTerm

    return

end
