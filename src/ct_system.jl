##########################################################
##########################################################
"""
$(TYPEDEF)

A struct holding all necessary information for building bulk recombination.
With help of this constructor we can read out the indices the user chooses for
electron and hole quasi Fermi potentials.

$(TYPEDFIELDS)

"""
mutable struct BulkRecombination

    """
    Index for FVM construction of electron quasi Fermi potential.
    """
    iphin::Int64

    """
    Index for FVM construction of hole quasi Fermi potential.
    """
    iphip::Int64

    """
    Boolean for general present recombination in bulk.
    """
    bulk_recomb::Bool

    """
    Boolean for present Auger recombination in bulk.
    """
    bulk_recomb_Auger::Bool

    """
    Boolean for present radiative recombination in bulk.
    """
    bulk_recomb_radiative::Bool

    """
    DataType for present SRH recombination in bulk. This needs to be a Type due to cases
    with or without mobile traps.
    """
    bulk_recomb_SRH::SRHModelType

    BulkRecombination() = new()

end


"""
$(SIGNATURES)

Corresponding constructor for the bulk recombination model.
"""
function set_bulk_recombination(;
        iphin = 1, iphip = 2,
        bulk_recomb_Auger = true,
        bulk_recomb_radiative = true,
        bulk_recomb_SRH = true,
    )

    bulkRecombination = BulkRecombination()

    bulkRecombination.iphin = iphin
    bulkRecombination.iphip = iphip

    bulkRecombination.bulk_recomb = any([bulk_recomb_Auger, bulk_recomb_radiative, bulk_recomb_SRH])

    bulkRecombination.bulk_recomb_Auger = bulk_recomb_Auger
    bulkRecombination.bulk_recomb_radiative = bulk_recomb_radiative

    if bulk_recomb_SRH == true
        bulkRecombination.bulk_recomb_SRH = SRHStationary
    else
        bulkRecombination.bulk_recomb_SRH = SRHOff
    end

    return bulkRecombination

end


###########################################################
###########################################################

"""
$(TYPEDEF)

A struct holding all necessary information for building the recombination of bounded
(quantum) charge carriers, analogously to `BulkRecombination`. Quantum well recombination is only
active, if the user explicitly sets it with `set_qw_recombination` and enables the quantum
carriers with `enable_quantum_carrier!`.

$(TYPEDFIELDS)

"""
mutable struct QuantumWellRecombination

    """
    Index for FVM construction of bounded electron quasi Fermi potential.
    """
    iphibn::Int64

    """
    Index for FVM construction of bounded hole quasi Fermi potential.
    """
    iphibp::Int64

    """
    Boolean for general present recombination of bounded carriers.
    """
    qw_recomb::Bool

    """
    Boolean for present Auger recombination of bounded carriers.
    """
    qw_recomb_Auger::Bool

    """
    Boolean for present radiative recombination of bounded carriers.
    """
    qw_recomb_radiative::Bool

    """
    DataType for present SRH recombination of bounded carriers.
    """
    qw_recomb_SRH::SRHModelType

    QuantumWellRecombination() = new()

end


"""
$(SIGNATURES)

Corresponding constructor for the recombination model of bounded (quantum) carriers.
"""
function set_qw_recombination(;
        iphibn = 3, iphibp = 4,
        qw_recomb_Auger = true,
        qw_recomb_radiative = true,
        qw_recomb_SRH = true,
    )

    quantumWellRecombination = QuantumWellRecombination()

    quantumWellRecombination.iphibn = iphibn
    quantumWellRecombination.iphibp = iphibp

    quantumWellRecombination.qw_recomb = any([qw_recomb_Auger, qw_recomb_radiative, qw_recomb_SRH])

    quantumWellRecombination.qw_recomb_Auger = qw_recomb_Auger
    quantumWellRecombination.qw_recomb_radiative = qw_recomb_radiative

    if qw_recomb_SRH == true
        quantumWellRecombination.qw_recomb_SRH = SRHStationary
    else
        quantumWellRecombination.qw_recomb_SRH = SRHOff
    end

    return quantumWellRecombination

end


###########################################################
###########################################################

"""
$(TYPEDEF)

A struct holding all information necessary on the quantum charge carriers which are
the index of the charge carrier and the respective region in which they are defined.
This struct along with all information necessary will be stored in an Array quantumCarrierList.

$(TYPEDFIELDS)

"""
mutable struct QuantumCarrier

    """
    Index for data construction of quantum charge carrier
    """
    quantumCarrier::Int64

    """
    Corresponding regions where the quantum charge carrier is assumed to be present.
    """
    regions::Array{Int64, 1}

    QuantumCarrier() = new()

end

"""
$(SIGNATURES)

This method takes the user information concerning present quantum charge carriers,
builds a struct of Type QuantumCarrier and add this struct to the quantumCarrierList.
"""
function enable_quantum_carrier!(data; quantumCarrier::Int64, regions::Array{Int64, 1})

    enableQuantum = QuantumCarrier()

    enableQuantum.quantumCarrier = quantumCarrier
    enableQuantum.regions = regions

    # set by default for the quantum carriers the Fermi Dirac integral of order 0 as statistics function
    #data.F[quantumCarrier] = FermiDiracZero

    push!(data.quantumCarrierList, enableQuantum)

    return

end

###########################################################
###########################################################

###########################################################
###########################################################
"""
$(TYPEDEF)

A struct holding the physical region dependent parameters for
a drift-diffusion simulation of a semiconductor device.

$(TYPEDFIELDS)

"""
mutable struct Params

    ###############################################################
    ####                   integer numbers                     ####
    ###############################################################
    """
    Number of subregions ``\\mathbf{\\Omega}_k`` within the domain ``\\mathbf{\\Omega}``.
    """
    numberOfRegions::Int64

    """
    Number of boundary regions ``(\\partial \\mathbf{\\Omega})_k`` such that
    `` \\partial \\mathbf{\\Omega} = \\cup_k (\\partial \\mathbf{\\Omega})_k``.
    Note that here are inner and outer boundaries calculated.
    """
    numberOfBoundaryRegions::Int64

    """
    Number of moving charge carriers.
    """
    numberOfCarriers::Int64

    ###############################################################
    ####                     real numbers                      ####
    ###############################################################
    """
    A given constant temperature.
    """
    temperature::Float64

    """
    The parameter of the Blakemore statistics (needed for the generalizedSG flux).
    """
    γ::Float64

    """
    Prefactor for stationary SRH recombination.
    """
    prefactor_SRH::Float64

    """
    Capture time of free carriers into the bounded (quantum) states, in seconds.
    """
    captureTime::Float64


    ###############################################################
    ####              number of boundary regions               ####
    ###############################################################

    """
    An array containing a constant value for the applied voltage.
    """
    contactVoltage::Array{Float64, 1}

    """
    An array containing a constant value for the electric potential
    in case of Dirichlet boundary conditions.
    """
    bψEQ::Array{Float64, 1}

    ###############################################################
    ####                  number of carriers                   ####
    ###############################################################
    """
    An array with the corresponding charge numbers
    ``z_\\alpha`` for all carriers ``\\alpha``.
    """
    chargeNumbers::Array{Float64, 1}

    ###############################################################
    ####    number of boundary regions x number of carriers    ####
    ###############################################################
    """
    An array with the corresponding boundary band-edge energy values
    ``E_\\alpha`` in each region for each carrier ``\\alpha``.
    """
    bBandEdgeEnergy::Array{Float64, 2}

    """
    An array with the corresponding boundary effective density of states values
    ``N_\\alpha`` for each carrier ``\\alpha``.
    """
    bDensityOfStates::Array{Float64, 2}


    """
    A 2D array with the corresponding boundary doping values for each carrier ``\\alpha``.
    """
    bDoping::Array{Float64, 2}


    ###############################################################
    ####   number of bregions x 2 (for electrons and holes!)   ####
    ###############################################################
    """
    A 2D array with the corresponding recombination surface boundary velocity values
    for electrons and holes.
    """
    recombinationSRHvelocity::Array{Float64, 2}


    """
    A 2D array with the corresponding recombination surface boundary density values
    for electrons and holes.
    """
    bRecombinationSRHTrapDensity::Array{Float64, 2}


    ###############################################################
    ####        number of regions x number of carriers         ####
    ###############################################################
    """
    A 2D array with the corresponding doping values for each carrier ``\\alpha`` on each region.
    """
    doping::Array{Float64, 2}

    """
    A 2D array with the corresponding effective density of states values ``N_\\alpha``
    for each carrier ``\\alpha`` on each region.
    """
    densityOfStates::Array{Float64, 2}

    """
    A 2D array with the corresponding band-edge energy values ``E_\\alpha``
    for each carrier ``\\alpha`` on each region.
    """
    bandEdgeEnergy::Array{Float64, 2}

    """
    A 2D array with the corresponding mobility values ``\\mu_\\alpha``
    for each carrier ``\\alpha`` on each region.
    """
    mobility::Array{Float64, 2}


    ###############################################################
    #### number of regions x 2 (for electrons and holes only!) ####
    ###############################################################
    """
    A 2D array with the corresponding SRH lifetimes ``\\tau_n, \\tau_p``
    for electrons and holes.
    """
    recombinationSRHLifetime::Array{Float64, 2}

    """
    A 2D array with the corresponding time-independent SRH trap densities
    ``n_{\\tau}, p_{\\tau}`` for electrons and holes.
    """
    recombinationSRHTrapDensity::Array{Float64, 2}

    """
    A 2D array with the corresponding Auger coefficients for electrons and holes.
    """
    recombinationAuger::Array{Float64, 2}

    ###############################################################
    ####                   number of regions                   ####
    ###############################################################
    """
    Regions in which the Poisson equation is solved.
    """
    regionsPoisson::Array{Int64, 1}

    """
    Regions in which the continuity equations of the charge carriers are solved.
    """
    regionsContinuity::Array{Int64, 1}

    """
    A region dependent dielectric constant.
    """
    dielectricConstant::Array{Float64, 1}

    """
    A region dependent array for the radiative recombination rate of the free carriers.
    """
    recombinationRadiative::Array{Float64, 1}

    """
    A region dependent array for the radiative recombination rate of the bounded (quantum) carriers.
    """
    recombinationRadiativeQuantum::Array{Float64, 1}

    ###############################################################
    Params() = new() # standard constructor

end

"""
$(TYPEDSIGNATURES)

Simplified constructor for Params which only takes the numberOfRegions, numberOfBoundaryRegions and numberOfCarriers as argument.

"""
function Params(numberOfRegions, numberOfBoundaryRegions, numberOfCarriers)

    @local_unitfactors K s

    params = Params()

    ###############################################################
    ####                   integer numbers                     ####
    ###############################################################
    params.numberOfRegions = numberOfRegions
    params.numberOfBoundaryRegions = numberOfBoundaryRegions
    params.numberOfCarriers = numberOfCarriers

    ###############################################################
    ####                     real numbers                      ####
    ###############################################################
    params.temperature = 300 * K
    params.γ = 0.27                 # parameter for Blakemore statistics
    params.prefactor_SRH = 1.0
    params.captureTime = 10.0e-12 * s

    ###############################################################
    ####              number of boundary regions               ####
    ###############################################################
    params.contactVoltage = zeros(Float64, numberOfBoundaryRegions)
    params.bψEQ = zeros(Float64, numberOfBoundaryRegions)

    ###############################################################
    ####                  number of carriers                   ####
    ###############################################################
    params.chargeNumbers = zeros(Float64, numberOfCarriers)

    ###############################################################
    ####     number of carriers x number of boundary regions   ####
    ###############################################################
    params.bBandEdgeEnergy = zeros(Float64, numberOfCarriers, numberOfBoundaryRegions)
    params.bDensityOfStates = ones(Float64, numberOfCarriers, numberOfBoundaryRegions)
    params.bDoping = zeros(Float64, numberOfCarriers, numberOfBoundaryRegions)

    ###############################################################
    ####   2 x number of bregions (for electrons and holes!)   ####
    ###############################################################
    params.recombinationSRHvelocity = zeros(Float64, 2, numberOfBoundaryRegions)
    params.bRecombinationSRHTrapDensity = zeros(Float64, 2, numberOfBoundaryRegions)

    ###############################################################
    ####        number of carriers x number of regions         ####
    ###############################################################
    params.doping = zeros(Float64, numberOfCarriers, numberOfRegions)
    params.densityOfStates = ones(Float64, numberOfCarriers, numberOfRegions)
    params.bandEdgeEnergy = zeros(Float64, numberOfCarriers, numberOfRegions)
    params.mobility = ones(Float64, numberOfCarriers, numberOfRegions)

    ###############################################################
    #### 2 x number of regions (for electrons and holes only!) ####
    ###############################################################
    params.recombinationSRHLifetime = zeros(Float64, numberOfCarriers, numberOfRegions)
    params.recombinationSRHTrapDensity = zeros(Float64, numberOfCarriers, numberOfRegions)
    params.recombinationAuger = zeros(Float64, numberOfCarriers, numberOfRegions)

    ###############################################################
    ####                   number of regions                   ####
    ###############################################################
    params.regionsPoisson = collect(1:numberOfRegions)
    params.regionsContinuity = collect(1:numberOfRegions)

    params.dielectricConstant = ones(Float64, numberOfRegions)
    params.recombinationRadiative = zeros(Float64, numberOfRegions)
    params.recombinationRadiativeQuantum = zeros(Float64, numberOfRegions)

    return params

end

"""
$(TYPEDSIGNATURES)

Deprecated!

Simplified constructor for Params which only takes the grid and the numberOfCarriers as argument.

"""
function Params(grid::ExtendableGrid, numberOfCarriers)
    @warn "Creating Params with a grid is deprecated and will be removed in future versions of ChargeTransport. Please call `Params(grid[NumCellRegions], grid[NumBFaceRegions], numberOfCarriers)`"
    return Params(grid[NumCellRegions], grid[NumBFaceRegions], numberOfCarriers)
end

###########################################################
###########################################################

###########################################################
###########################################################


###########################################################
###########################################################


"""
$(TYPEDEF)

A struct holding all data information including model and numerics information,
but also all physical parameters for a drift-diffusion simulation of a semiconductor device.

$(TYPEDFIELDS)

"""
mutable struct Data{
        TFuncs <: Function,
        TVoltageFunc <: Function,
        TParamsUser, TCustomReaction,
    }

    ###############################################################
    ####                   model information                   ####
    ###############################################################
    """
    An array with the corresponding distribution function ``\\mathcal{F}_\\alpha`` for all
    carriers ``\\alpha``.
    """
    F::Array{TFuncs, 1}

    """
    Cache for the statistics functions during assembly, see `cachedStatistics`. For each
    carrier and node it stores ``\\eta``, ``\\mathcal{F}(\\eta)`` and ``\\mathcal{F}'(\\eta)``.
    """
    statisticsCache::Array{Float64, 3}

    """
    A datatype containing the information, whether at least on quasi Fermi potential is
    assumed to be continuous or discontinuous.
    """
    qFModel::QFModelType

    """
    An array with the measure of each region of the domain.
    """
    regionVolumes::Array{Float64, 1}

    """
    An array of DataTypes with the type of boundary model for each boundary
    (interior and exterior).
    """
    boundaryType::Array{BoundaryModelType, 1}

    """
    An array containing predefined functions for the applied bias in dependence of time
    at each outer boundary.
    """
    contactVoltageFunction::Array{TVoltageFunc, 1}

    """
    A struct containing information concerning the bulk recombination model.
    """
    bulkRecombination::BulkRecombination

    """
    A struct containing information concerning the recombination model of bounded (quantum) carriers.
    """
    quantumWellRecombination::QuantumWellRecombination

    ###############################################################
    ####        Information on present charge carriers         ####
    ###############################################################

    """
    An array containing information on whether charge carriers are continuous or
    discontinuous. This is needed for building the AbstractQuantities which handle the
    indices of charge carriers on different regions.
    """
    isContinuous::Array{Bool, 1}

    """
    This list stores all charge carriers with the correct type needed for VoronoiFVM.
    """
    chargeCarrierList::Array{QType, 1}

    """
    This list stores all electric carrier indices, i.e. the one of electrons and holes.
    """
    electricCarrierList::Array{Int64, 1}

    """
    This list contains all defined quantum carriers as a struct of Type QuantumCarrier with
    all needed information on the quantum carriers.
    """
    quantumCarrierList::Array{QuantumCarrier, 1}

    """
    This variable stores the index of the electric potential. Based on the user choice we have
    with this new type the opportunity to simulate discontinuous unknowns.
    """
    index_psi::QType

    ###############################################################
    ####                 Numerics information                  ####
    ###############################################################
    """
    A DataType for the flux discretization method.
    """
    fluxApproximation::Array{FluxApproximationType, 1}

    """
    A DataType for equilibrium or out of equilibrium calculations.
    """
    calculationType::CalculationType

    """
    A DataType for the model type (only stationary calculations are supported).
    """
    modelType::ModelType

    """
    Possibility to change the implementation of the ohmic contact boundary model
    for the electric potential
    """
    ohmicContactModel::OhmicContactModelType

    ###############################################################
    ####             Templates for DOS and BEE                 ####
    ###############################################################

    """
    Within this template, information concerning the band-edge energy
    of each carrier is stored locally which saves allocations.
    We have two of such templates due to the two point flux approximation schemes.
    """
    tempBEE1::Array{Float64, 1}

    """
    See the description of tempBEE1.
    """
    tempBEE2::Array{Float64, 1}

    """
    Within this template, information concerning the effective DOS
    of each carrier is stored locally which saves allocations.
    We have two of such templates due to the two point flux approximation schemes.
    """
    tempDOS1::Array{Float64, 1}

    """
    See the description of tempDOS2.
    """
    tempDOS2::Array{Float64, 1}

    ###############################################################
    ####          Physical parameters as own structs           ####
    ###############################################################
    """
    A struct holding all region dependent parameter information. For more information see
    struct Params.
    """
    params::Params

    """
    A struct holding the dimensionless physical constants used for the simulations.
    """
    constants::Constants

    """
    A struct for user defined parameters. `nothing` by default.    
    """
    paramsuser::TParamsUser

    """
        Custom user defined reaction. Empty by default.
    """
    customReaction!::TCustomReaction

    ###############################################################
    Data{TFuncs, TVoltageFunc, TParamsUser, TCustomReaction}() where {TFuncs, TVoltageFunc, TParamsUser, TCustomReaction} = new()

end


"""
$(TYPEDSIGNATURES)

Simplified constructor for Data which only takes the grid
and the numberOfCarriers as argument. Here, all necessary information
including the physical parameters, but also some numerical information
are located.

"""
function Data(
        grid, numberOfCarriers;
        constants = ChargeTransport.constants,
        contactVoltageFunction = [zeroVoltage for i in 1:grid[NumBFaceRegions]],
        statfunctions::Type{TFuncs} = StandardFuncSet,
        paramsuser = nothing,
        customReaction! = (y, u, node, data) -> nothing
    ) where {TFuncs}

    numberOfBoundaryRegions = grid[NumBFaceRegions]
    numberOfRegions = grid[NumCellRegions]

    ###############################################################
    # save the type of the inserted contact voltage function
    TypeVoltageFunc = Union{}

    for ii in eachindex(contactVoltageFunction)
        TypeVoltageFunc = Union{TypeVoltageFunc, typeof(contactVoltageFunction[ii])}
    end

    # construct a data struct
    data = Data{TFuncs, TypeVoltageFunc, typeof(paramsuser), typeof(customReaction!)}()

    ###############################################################
    ####                   model information                   ####
    ###############################################################

    # Choose statistical relation between density and qF potential
    # options: Boltzmann, FermiDiracOneHalfBednarczyk,
    #          FermiDiracOneHalfTeSCA FermiDiracMinusOne, Blakemore
    data.F = TFuncs[ Boltzmann for i in 1:numberOfCarriers]
    data.statisticsCache = fill(NaN, 3, numberOfCarriers, num_nodes(grid))
    data.qFModel = ContQF

    data.regionVolumes = zeros(numberOfRegions)
    for ireg in 1:numberOfRegions
        subg = subgrid(grid, [ireg])
        data.regionVolumes[ireg] = sum(subg[ExtendableGrids.CellVolumes])
    end

    data.boundaryType = BoundaryModelType[InterfaceNone for i in 1:numberOfBoundaryRegions]
    data.contactVoltageFunction = contactVoltageFunction

    # bulkRecombination is a struct holding the input information
    data.bulkRecombination = BulkRecombination()
    data.bulkRecombination.bulk_recomb = false   # by default recombination is set off, if not set otherwise by user
    data.bulkRecombination.bulk_recomb_SRH = SRHOff

    # quantumWellRecombination is off by default, quantum recombination has to be enabled explicitly by the user
    data.quantumWellRecombination = QuantumWellRecombination()
    data.quantumWellRecombination.iphibn = 0
    data.quantumWellRecombination.iphibp = 0
    data.quantumWellRecombination.qw_recomb = false
    data.quantumWellRecombination.qw_recomb_Auger = false
    data.quantumWellRecombination.qw_recomb_radiative = false
    data.quantumWellRecombination.qw_recomb_SRH = SRHOff

    ###############################################################
    ####        Information on present charge carriers         ####
    ###############################################################
    # default values for most simple case
    data.isContinuous = Bool[true for ii in 1:numberOfCarriers]
    data.chargeCarrierList = QType[ii  for ii in 1:numberOfCarriers]
    data.electricCarrierList = Int64[ii for ii in 1:2]                       # electrons and holes
    data.quantumCarrierList = QuantumCarrier[]
    data.index_psi = numberOfCarriers + 1

    ###############################################################
    ####                 Numerics information                  ####
    ###############################################################
    ## Following choices are possible for the flux discretization scheme: ScharfetterGummel,
    ## ExcessChemicalPotential, DiffusionEnhanced, GeneralizedSG
    data.fluxApproximation = FluxApproximationType[ExcessChemicalPotential for i in 1:numberOfCarriers]
    data.calculationType = OutOfEquilibrium      # do performances InEquilibrium or OutOfEquilibrium
    data.modelType = Stationary                  # only stationary problems are supported
    data.ohmicContactModel = OhmicContactDirichlet

    ###############################################################
    ####             Templates for DOS and BEE                 ####
    ###############################################################

    data.tempBEE1 = zeros(Float64, numberOfCarriers)
    data.tempBEE2 = zeros(Float64, numberOfCarriers)
    data.tempDOS1 = ones(Float64, numberOfCarriers)
    data.tempDOS2 = ones(Float64, numberOfCarriers)

    ###############################################################
    ####          Physical parameters as own structs           ####
    ###############################################################
    data.params = Params(grid[NumCellRegions], numberOfBoundaryRegions, numberOfCarriers)
    data.paramsuser = paramsuser
    data.customReaction! = customReaction!
    ###############################################################

    data.constants = constants

    return data

end

###########################################################
###########################################################


"""
$(TYPEDEF)

A struct holding all information necessary for a drift-diffusion type system.

$(TYPEDFIELDS)

"""
mutable struct System

    """
    A struct holding all data information, see Data
    """
    data::Data

    """
    A struct holding system information for the finite volume system.
    """
    fvmsys::VoronoiFVM.AbstractSystem

    """
    Keyword arguments used for building fvmsys (e.g. unknown_storage, assembly),
    reused for the Poisson-only system in the alternative equilibrium solve.
    """
    kwargs::Any

    ###############################################################
    System() = new()

end


"""
$(SIGNATURES)

System constructor which builds all necessary information needed based on the input parameters
with special regard to the quasi Fermi potential model. This is the main struct in which all
information on the input data, but also on the solving system, are stored.

"""
function System(grid, data; kwargs...)

    # We have currently two cases, where we use the discontinuous qF framework:
    # 1. interface charge carriers are defined
    # 2. the user chooses by themselves at least one discontinuous qF

    if all(data.isContinuous) == false
        data.qFModel = DiscontQF
    end

    # At this point, we choose a system based on usual integer indexing or quantity indexing.
    ctsys = build_system(grid, data, data.qFModel; kwargs...)

    # store the keyword arguments for systems built later from ctsys (e.g. poisson_system)
    ctsys.kwargs = kwargs

    return ctsys

end


"""
$(TYPEDSIGNATURES)

The core of the system constructor. Here, the system for continuous quasi Fermi potentials is build.

"""
function build_system(grid, data, ::Type{ContQF}; kwargs...)

    #################################################################################
    ##### Set the recombinations parameters correctly based on user information #####

    # put Auger, radiative and SRH recombination on or off (based on user information)
    if data.bulkRecombination.bulk_recomb_Auger == false
        data.params.recombinationAuger .= 0.0
    end

    if data.bulkRecombination.bulk_recomb_radiative == false
        data.params.recombinationRadiative .= 0.0
    end

    if data.bulkRecombination.bulk_recomb_SRH == SRHOff
        data.params.prefactor_SRH = 0.0
        # need to define at least one entry within each region to be non-zero. Otherwise get a NaN expression in reaction.
        for ireg in 1:grid[NumCellRegions]
            data.params.recombinationSRHTrapDensity[1, ireg] = 1.0
            data.params.recombinationSRHLifetime[1, ireg] = 1.0
        end
    end

    #################################################################################
    #####        Set carrier lists correctly based on user information          #####
    #####    Build system for VoronoiFVM and enable carriers accordingly        #####
    ctsys = System()
    ctsys.data = data

    physics = VoronoiFVM.Physics(
        data = data,
        flux = flux!,
        reaction = reaction!,
        storage = storage!,
        breaction = breaction!,
        bstorage = bstorage!,
        bflux = bflux!
    )

    ctsys.fvmsys = VoronoiFVM.System(grid, physics; kwargs...)

    data = ctsys.fvmsys.physics.data

    ######################################
    # continuous case = integer indexing
    data.chargeCarrierList = collect(1:data.params.numberOfCarriers)
    # data.electricCarrierList = [iphin, iphip]
    num_species_sys = data.params.numberOfCarriers + 1
    data.index_psi = num_species_sys

    quantumCarrierListHelp = Int64[]

    # store indices of quantum carriers
    for iicc in data.quantumCarrierList
        push!(quantumCarrierListHelp, iicc.quantumCarrier)
    end

    # put all non-quantum carriers present in the continuity regions
    for icc in data.chargeCarrierList
        if (icc ∉ quantumCarrierListHelp)
            enable_species!(ctsys, icc, data.params.regionsContinuity)
        end
    end

    # put quantum carriers present in QW region
    for iicc in data.quantumCarrierList
        enable_species!(ctsys, iicc.quantumCarrier, iicc.regions)
    end

    # enable lastly the electric potential on whole domain
    enable_species!(ctsys, data.index_psi, data.params.regionsPoisson)

    ######################################
    # Fill in boundary parameters. By default, we set the boundary values the same as the adjacent inner cell.
    for ibreg in 1:data.params.numberOfBoundaryRegions
        ibregIndex = findfirst(==(ibreg), grid[BFaceRegions]) # index of first b face with boundary region ibreg

        # as alternative, one could have:
        # ibface = grid[BFaceFaces][ibregIndex] # general face number of boundary face
        # icell = grid[FaceCells][1, ibface] # adjacent cell, by default the first entry is non-zero
        icell = grid[ExtendableGrids.BFaceCells][1, ibregIndex] # adjacent cell, by default the first entry is non-zero

        ireg = grid[CellRegions][icell] # region number to which the cell belongs

        for icc in data.chargeCarrierList # do it for each charge carrier
            if isone(data.params.bDensityOfStates[icc, ibreg])
                data.params.bDensityOfStates[icc, ibreg] = data.params.densityOfStates[icc, ireg]
            end

            if iszero(data.params.bBandEdgeEnergy[icc, ibreg])
                data.params.bBandEdgeEnergy[icc, ibreg] = data.params.bandEdgeEnergy[icc, ireg]
            end

            if iszero(data.params.bDoping[icc, ibreg])
                data.params.bDoping[icc, ibreg] = data.params.doping[icc, ireg]
            end
        end

    end

    # for detection of number of species
    VoronoiFVM.increase_num_species!(ctsys.fvmsys, num_species_sys)

    return ctsys

end


"""
$(TYPEDSIGNATURES)

System constructor for the poisson system. This system is used within the alternative base implementation of equilibrium_solve, where poissonOnly = true.

"""
function poisson_system(ctsys)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data

    sys = VoronoiFVM.System(
        grid;
        flux = poisson_flux!, reaction = poisson_reaction!, breaction = poisson_breaction!,
        data = data,
        species = [1],
        ctsys.kwargs...
    )

    return sys
end

###########################################################
###########################################################

function show_params(ctsys::System)

    params = ctsys.data.params
    for name in fieldnames(typeof(params))[1:end]
        @printf("%30s = ", name)
        println(getfield(params, name))
    end

    return
end

###########################################################
###########################################################

"""
$(TYPEDSIGNATURES)

Master function which applies the voltage ``\\Delta u``at the
boundary ibreg for the chosen contact model.

"""

set_contact!(ctsys, ibreg, ; Δu) = __set_contact!(ctsys, ibreg, Δu, ctsys.data.boundaryType[ibreg])

# For internal boundaries, do nothing
function __set_contact!(ctsys, ibreg, Δu, ::InterfaceModelType)
    return
end

function __set_contact!(ctsys, ibreg, Δu, ::Type{OhmicContact})

    ctsys.fvmsys.physics.data.params.contactVoltage[ibreg] = Δu
    ctsys.data.params.contactVoltage[ibreg] = Δu
    return

end


###########################################################
###########################################################
# Wrappers for methods of VoronoiFVM

enable_species!(ctsys::System, ispecies, regions) = VoronoiFVM.enable_species!(ctsys.fvmsys, ispecies, regions)
enable_boundary_species!(ctsys::System, ispecies, regions) = VoronoiFVM.enable_boundary_species!(ctsys.fvmsys, ispecies, regions)

unknowns(ctsys::System) = VoronoiFVM.unknowns(ctsys.fvmsys)

function solve(ctsys::System; kwargs...)
    reset_statistics_cache!(ctsys.data) # data.F may have changed since the last solve
    return VoronoiFVM.solve(ctsys.fvmsys; kwargs...)
end

VoronoiFVM.TestFunctionFactory(ctsys::System) = VoronoiFVM.TestFunctionFactory(ctsys.fvmsys)
integrate(ctsys::System, tf, solution) = VoronoiFVM.integrate(ctsys.fvmsys, tf, solution)
integrate(ctsys::System, F::Function, U; kwarges...) = VoronoiFVM.integrate(ctsys.fvmsys, F, U; kwarges...)
testfunction(factory::VoronoiFVM.TestFunctionFactory, bc0, bc1) = VoronoiFVM.testfunction(factory::VoronoiFVM.TestFunctionFactory, bc0, bc1)


# Solver Control and Newton Control are the same
function NewtonControl()

    control = VoronoiFVM.SolverControl()
    control.handle_exceptions = true # put by default handle exceptions to true

    return control
end

function SolverControl()

    control = VoronoiFVM.SolverControl()
    control.handle_exceptions = true # put by default handle exceptions to true

    return control
end
###########################################################
###########################################################

# Wrappers for GridVisualize

gridplot(grid::ExtendableGrid; Plotter, kwargs...) = GridVisualize.gridplot(grid::ExtendableGrid; Plotter, kwargs...)

###########################################################
###########################################################

"""
$(TYPEDSIGNATURES)

Function which calculates the equilibrium solution in case of non-present fluxes and zero bias.

"""

"""
$(TYPEDSIGNATURES)

Computes the solution in thermodynamic equilibrium by solving the nonlinear Poisson problem.

Before solving, the equilibrium potential `params.bψEQ` of all outer contact boundaries
(`data.boundaryType[ibreg] isa OuterBoundaryModelType`, e.g. `OhmicContact`) is set from the
electroneutral potentials `psi0Values` (one value per cell region), see [`set_contact_potentials!`](@ref).
"""
function equilibrium_solve!(ctsys::System; control = VoronoiFVM.NewtonControl(), psi0Values = electroNeutralSolutionBisection(ctsys))

    set_contact_potentials!(ctsys, psi0Values)

    return _equilibrium_solve_poisson!(ctsys; control, psi0Values)
end

"""
$(TYPEDSIGNATURES)

Sets `params.bψEQ` for all outer contact boundaries (`OuterBoundaryModelType`) from the
electroneutral potentials `psi0Values`:

1. A contact next to a semiconductor region gets the value of this region.
2. A contact next to an insulating region (e.g. air) gets the value of the contact it shares
   grid nodes with, i.e. of its electrode.
"""
function set_contact_potentials!(ctsys::System, psi0Values)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data
    params = data.params

    insulatingRegions = setdiff(params.regionsPoisson, params.regionsContinuity)

    contacts = [ibreg for ibreg in 1:params.numberOfBoundaryRegions if data.boundaryType[ibreg] isa OuterBoundaryModelType]

    bfaceregions = grid[BFaceRegions]
    bfacenodes = grid[BFaceNodes]
    region(ibreg) = grid[CellRegions][grid[ExtendableGrids.BFaceCells][1, findfirst(==(ibreg), bfaceregions)]]
    nodes(ibreg) = Set(bfacenodes[:, bfaceregions .== ibreg])

    # Set the equilibrium potential for contacts next to semiconductor regions (default ChargeTransport behavior)
    for ibreg in contacts
        if region(ibreg) ∉ insulatingRegions
            params.bψEQ[ibreg] = psi0Values[region(ibreg)]
        end
    end

    # Set the equilibrium potential for contacts next to insulating regions:
    # collect them first ...
    unset = Int[]
    for ibreg in contacts
        if region(ibreg) in insulatingRegions
            push!(unset, ibreg)
        end
    end

    # ... then let each one copy the value of a touching contact that already has a value.
    # Repeat the sweep, since a contact may only be connected via other insulating contacts.
    for _ in contacts
        for ibreg in copy(unset)
            for jbreg in contacts
                if jbreg ∉ unset && !isdisjoint(nodes(ibreg), nodes(jbreg))
                    params.bψEQ[ibreg] = params.bψEQ[jbreg]   # copy value of connected contact
                    filter!(!=(ibreg), unset)                 # ibreg now has a value
                    break                                     # one connected contact is enough
                end
            end
        end
    end
    return
end

function _equilibrium_solve_poisson!(ctsys; control, psi0Values)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data
    params = ctsys.fvmsys.physics.data.params
    ipsi = data.index_psi
    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p

    # We set zero voltage for each charge carrier at all outer boundaries for equilibrium calculations.
    for ibreg in grid[BFaceRegions]
        set_contact!(ctsys, ibreg, Δu = 0.0)
    end

    insulatingRegions = setdiff(params.regionsPoisson, params.regionsContinuity)

    # doping per region
    dopingAbs = zeros(num_cellregions(grid))
    for ireg in 1:num_cellregions(grid)
        if ireg in insulatingRegions
            dopingAbs[ireg] = -1.0
        else
            dopingAbs[ireg] = abs(params.doping[iphin, ireg] - params.doping[iphip, ireg])
        end
    end

    # electroneutral solution per node -> initial value
    cellnodes, cellregions = grid[CellNodes], grid[CellRegions]
    psi0Vector = zeros(num_nodes(grid)) # size of \psi0
    for ireg in sortperm(dopingAbs) # ascending: the strongest doping is written last
        nodes = unique(cellnodes[:, cellregions .== ireg]) # no duplicates
        psi0Vector[nodes] .= psi0Values[ireg]
    end

    # We use a smaller system with N unknowns for the equilibrium solution
    eqsys = poisson_system(ctsys)  # new function

    inival = VoronoiFVM.unknowns(eqsys)
    inival[1, :] .= psi0Vector # this initial estimate is particularly well-suited for heavily doped regions

    # Solution for the small system
    reset_statistics_cache!(ctsys.data)
    eqsol = VoronoiFVM.solve(eqsys; inival = inival, control = control)

    # Extend the solution to the full 3N system
    sol = VoronoiFVM.unknowns(ctsys.fvmsys, inival = 0.0)   # φn = φp = 0, if quantum species are active also φbn = φbp = 0
    sol[ipsi, :] .= eqsol[1, :]
    sol.history = VoronoiFVM.history(eqsol) # keep solver history (timing) of the Poisson solve, otherwise lost here
    #---------------------------------------------------------------------------------------

    # set now calculationType to OutOfEquilibrium for further calculations
    data.calculationType = OutOfEquilibrium

    # save changes on fvmsys of VoronoiFVM likewise in ctsys.data
    ctsys.data = ctsys.fvmsys.physics.data

    return sol
end

###########################################################
###########################################################

"""
Calculates current for stationary problem.
"""
function get_current_val(ctsys, U)

    factory = VoronoiFVM.TestFunctionFactory(ctsys.fvmsys)

    # left outer boundary = 1; right outer boundary = 2 (caution with order)
    tf = testfunction(factory, [1], [2])

    IEdge = VoronoiFVM.integrate_∇TxFlux(ctsys.fvmsys, tf, U)

    current = 0.0
    # no displacement as we have steady state, this way last one is taken out as it corresponds to electric potential
    for ii in 1:(length(IEdge) - 1)
        current = current + IEdge[ii]
    end

    return current

end

###########################################################
###########################################################

"""

$(SIGNATURES)

For given bias vector and given IV vector this method calculates the open circuit voltage
for solar cells under illumination.
"""

function compute_open_circuit_voltage(bias::Array{Float64, 1}, IV::Array{Float64, 1})

    # http://juliamath.github.io/Interpolations.jl/latest/control/#Gridded-interpolation-1
    interpolated_IV = Interpolations.interpolate((bias,), IV, Gridded(Linear()))

    return find_zero(interpolated_IV, (bias[1], bias[end]))
end


###########################################################
###########################################################
"""

$(TYPEDSIGNATURES)

Compute the electro-neutral solution ``\\psi_0`` for electrons and holes with a bisection approach.
In each cell region, the root of [`rhs_poisson_region`](@ref) (space charge density as a function of ``\\psi``)
is determined by bisection on the interval ``[-2E_c^{\\max}/q, \\, 2E_c^{\\max}/q]``.
This works for
arbitrary statistics functions `data.F`.

Returns a vector with one value per grid node. Nodes shared by several cell regions (interfaces)
receive the value of the more strongly doped region.
"""
function electroNeutralSolutionBisection(ctsys)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data
    (; q) = data.constants

    params = data.params

    # ! What would be a better guess here?
    a = -(2 * maximum(params.bandEdgeEnergy)) / q
    b = (2 * maximum(params.bandEdgeEnergy)) / q

    # storage for psi0
    psi0Values = zeros(num_cellregions(grid))

    # insulating regions: no mobile charge, no doping -> electroneutral potential undefined
    insulatingRegions = setdiff(params.regionsPoisson, params.regionsContinuity)

    for ireg in 1:num_cellregions(grid)
        if ireg in insulatingRegions
            psi0Values[ireg] = 0.0
        else
            # solve roots problem for every region separated
            psi0Values[ireg] = find_zero(ψ -> rhs_poisson_region(ctsys, ireg, ψ), (a, b), Roots.Bisection())
        end
    end

    return psi0Values

end

"""

$(TYPEDSIGNATURES)

Right-hand side of the Poisson equation, i.e. the space charge density, in the cell region `ireg`
as a function of the electrostatic potential `ψ` under **equilibrium conditions**, i.e. for vanishing
quasi Fermi potentials ``\\varphi_n = \\varphi_p = 0``:
```math
q \\Big(N_v \\, \\mathcal{F}_p\\Big(\\frac{E_v - q \\psi}{k_B T}\\Big) - N_c \\, \\mathcal{F}_n\\Big(\\frac{q \\psi - E_c}{k_B T}\\Big) + N_D - N_A\\Big).
```
Here, the statistics functions ``\\mathcal{F}_n`` and ``\\mathcal{F}_p`` are taken from `data.F`.
The root of this function in ``\\psi`` is the electro-neutral potential of the region, which is
used in [`electroNeutralSolutionBisection`](@ref) and for the Dirichlet values of the equilibrium
Poisson problem.
"""
function rhs_poisson_region(ctsys, ireg, ψ)

    data = ctsys.fvmsys.physics.data
    (; k_B, q) = data.constants
    params = data.params
    T = params.temperature

    # initialize rhs
    rhs = 0.0

    # free electrons and holes
    for icc in data.electricCarrierList
        icc = data.chargeCarrierList[icc] # 1,2
        eta = params.chargeNumbers[icc] / (k_B * T) * (params.bandEdgeEnergy[icc, ireg] - q * ψ)  # compute eta without quasi Fermi potentials

        rhs = rhs - params.chargeNumbers[icc] * (params.doping[icc, ireg])  # subtract doping
        rhs = rhs + params.chargeNumbers[icc] * params.densityOfStates[icc, ireg] * data.F[icc](eta)  # add charge carrier
    end

    # if quantum carriers are present
    for iicc in data.quantumCarrierList
        # add quantum carriers only in defined regions
        if ireg ∈ iicc.regions
            icc = iicc.quantumCarrier #data.quantumCarrierList[icc]

            eta = params.chargeNumbers[icc] / (k_B * T) * (params.bandEdgeEnergy[icc, ireg] - q * ψ)  # compute eta without quasi Fermi potentials

            rhs = rhs + params.chargeNumbers[icc] * params.densityOfStates[icc, ireg] * data.F[icc](eta)  # add charge carrier
        end
    end

    # multiply everything with elementary charge
    rhs = - q * rhs

    return rhs
end

###########################################################
###########################################################

"""

$(TYPEDSIGNATURES)

Compute the charge density for each region separately.
"""
function charge_density(ctsys, sol)
    return VoronoiFVM.integrate(ctsys.fvmsys, reaction!, sol)[ctsys.data.index_psi, :]
end


"""

$(TYPEDSIGNATURES)

Compute the charge density, i.e. the right-hand side of Poisson's equation.

"""
function charge_density(psi0, phi, temperature, EVector, chargeNumbers, dopingVector, dosVector, FVector)
    # https://stackoverflow.com/questions/45667291/how-to-apply-one-argument-to-arrayfunction-1-element-wise-smartly-in-julia
    return sum(-chargeNumbers .* dopingVector) + sum(chargeNumbers .* dosVector .* (etaFunction(psi0, phi, temperature, EVector, chargeNumbers) .|> FVector))
end
