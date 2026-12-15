module ChargeTransport
# for @compat
using Compat: @compat
# for documentation
using DocStringExtensions: DocStringExtensions, SIGNATURES, TYPEDEF,
    TYPEDFIELDS, TYPEDSIGNATURES
# grid initializer
using ExtendableGrids: ExtendableGrids, BFaceNodes, BFaceRegions, CellNodes,
    CellRegions, ExtendableGrid,
    NumBFaceRegions, NumCellRegions,
    num_cellregions, num_nodes, subgrid
using ForwardDiff: ForwardDiff
# visualizer wrapper
using GridVisualize: GridVisualize
# for interpolation of data
using Interpolations: Interpolations, Gridded, Linear
# local units and constants
using LessUnitful: @local_unitfactors, @ufac_str, @ph_str
# printing
using Printf: @printf
# for interpolation of data
using Roots: Roots, find_zero
# for using in computation of distribution functions
using SpecialFunctions: erfc, erfcinv
# PDE solver with a FVM spatial discretization
using VoronoiFVM: VoronoiFVM, TestFunctionFactory, boundary_dirichlet!,
    fbernoulli_pm, value

# re-export LessUnitful macros
export @local_unitfactors, @ufac_str, @ph_str

include("ct_constants.jl")

# mark public, but do not export (compat needed for julia < 1.11)
@compat public constants, teSCA_constants, pdelib_constants, unity_constants

##################################################################

export tiny_penalty_value
##################################################################

include("ct_distributions.jl")
include("ct_fermidirac_macleod.jl")

export Boltzmann, Blakemore, FermiDiracMinusOne, FermiDiracOneHalfBednarczyk, FermiDiracOneHalfTeSCA, GaussFermiPaasch, GaussFermiSimpson13, FermiDiracZero
export FermiDiracMinusOneHalfMacLeod, FermiDiracOneHalfMacLeod, FermiDiracThreeHalvesMacLeod, FermiDiracFiveHalvesMacLeod

##################################################################

include("ct_datatypes.jl")

export StandardFuncSet
export QType
export QFModelType, DiscontQF, ContQF

export OuterBoundaryModelType, OuterBoundaryModelType, InterfaceModelType
export OhmicContact
export InterfaceNone

export OhmicContactModelType, OhmicContactDirichlet

export ModelType, Stationary

export FluxApproximationType
export ScharfetterGummel, ExcessChemicalPotential, DiffusionEnhanced, DiffusionEnhancedModifiedDrift, GeneralizedSG
export ExcessChemicalPotentialDiffusive, ConcentrationGradient, DensityProduct

export InEquilibrium, OutOfEquilibrium

##################################################################

include("ct_physics.jl")

export get_BEE, get_DOS, etaFunction, get_density
export breaction!, bstorage!, reaction!, storage!, flux!
export poisson_flux!, poisson_reaction!, poisson_breaction!
export zeroVoltage
export storage!
export reaction!, SRHRecombination!, RadiativeRecombination!, SRRecombination!
##################################################################

include("ct_system.jl")
include("ct_plotting.jl")

export plot_potentials!, plot_densities!, plot_fluxes!, plot_recombination!
export figure_grids, figure_params, figure_params_recombination, figure_potential, figure_solution, figure_recombination, figure_recombination_quantum, figure_densities, figure_IV, save_figure

export Params, Data, System
export BulkRecombination, set_bulk_recombination
export QuantumWellRecombination, set_qw_recombination

export enable_quantum_carrier!

export equilibrium_solve!
export enable_species!, enable_boundary_species!
export solve
export unknowns, NewtonControl, SolverControl
export TestFunctionFactory, integrate, testfunction

export gridplot

export set_contact!, set_contact_potentials!
export compute_open_circuit_voltage
export electroNeutralSolutionBisection, rhs_poisson_region
export show_params
export get_current_val, charge_density

end # module
