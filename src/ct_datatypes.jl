"""
Type of statistics functions.

"""
const GaussFermiFunctionSet = Union{
    GaussFermiPaasch{Int64}, GaussFermiPaasch{Float64}, GaussFermiSimpson13,
}
const TrapFunctionSet = Union{
    typeof(FermiDiracMinusOne),
    GaussFermiFunctionSet,
}
const StandardFuncSet = Union{
    typeof(Boltzmann), typeof(Blakemore), typeof(FermiDiracMinusOne),
    typeof(FermiDiracOneHalfBednarczyk), typeof(FermiDiracOneHalfTeSCA), typeof(FermiDiracZero),
    typeof(FermiDiracMinusOneHalfMacLeod), typeof(FermiDiracOneHalfMacLeod),
    typeof(FermiDiracThreeHalvesMacLeod), typeof(FermiDiracFiveHalvesMacLeod),
    TrapFunctionSet,
}
##########################################################

"""
Type of charge carriers and the electric potential (corresponding to VoronoiFVM.jl).

"""
const QType = Union{
    VoronoiFVM.ContinuousQuantity{Int32}, VoronoiFVM.DiscontinuousQuantity{Int32},
    VoronoiFVM.InterfaceQuantity{Int32}, Int64,
}


##########################################################
##########################################################
############      Quasi Fermi potentials      ############


abstract type ContQF end

abstract type DiscontQF end

QFModelType = Union{Type{ContQF}, Type{DiscontQF}}

##########################################################
##########################################################

############    outer boundary conditions     ############
"""
Abstract type for ohmic contacts as outer boundary model.
"""
abstract type OhmicContact  end


############    inner boundary conditions     ############
"""
$(TYPEDEF)
Abstract type for no interface model.
"""
abstract type InterfaceNone end


##########################################################
"""
Possible types of outer boundary model.
"""
const OuterBoundaryModelType = Union{Type{OhmicContact}}


"""
Possible Types of interface model (interior boundary conditions).
"""
const InterfaceModelType = Union{Type{InterfaceNone}}

"""
Possible types of boundary models.
"""
const BoundaryModelType = Union{OuterBoundaryModelType, InterfaceModelType}

##########################################################
##########################################################

abstract type OhmicContactDirichlet end

"""
Possible mathematical types of ohmic contact boundary model.
"""
const OhmicContactModelType = Union{Type{OhmicContactDirichlet}}

##########################################################
##########################################################
"""
$(TYPEDEF)
Abstract type for stationary simulations.
"""
abstract type Stationary end

##########################################################
"""
Possible types which indicate the model type (only stationary problems are supported).
"""
const ModelType = Union{Type{Stationary}}

##########################################################
##########################################################
"""
$(TYPEDEF)
Abstract type for Scharfetter-Gummel flux discretization. Choose this one, when the Boltzmann
statistics function is chosen as statistics, check
D. Scharfetter and H. Gummel, “Large-signal analysis of a silicon Read diode oscillator”, IEEE Trans. Electr. Dev., vol. 16, pp. 64–77, 1969.
"""
abstract type ScharfetterGummel end


"""
$(TYPEDEF)
Abstract type for excess chemical potential flux discretization, check  Z. Yu, and R. Dutton,
“SEDAN III – A one-dimensional device simulator”,
http://www-tcad.stanford.edu/tcad/programs/sedan3.html, 1988.
"""
abstract type ExcessChemicalPotential end

"""
$(TYPEDEF)
Abstract type for diffusion enhanced flux discretization, check
M. Bessemoulin-Chatard, “A finite volume scheme for convection–diffusion equations with
nonlinear diffusion derived from the Scharfetter–Gummel scheme”, Numerische Mathematik,
vol. 121, pp. 637–670, 2012.
"""
abstract type DiffusionEnhanced end

abstract type DiffusionEnhancedNew end

abstract type DiffusionEnhancedModifiedDrift end


"""
$(TYPEDEF)
Abstract type for generalized Scharfetter-Gummel flux discretization. This flux approximation
results in an implicit equation which needs to be solved and is exact for all Blakemore type
statistics functions with abritary γ, check T. Koprucki and K. Gärtner.
“Discretization scheme for drift-diffusion equations with strong diffusion enhancement”.
In: 12th International Conference on Numerical Simulation of Optoelectronic Devices (NUSOD). 2012, pp. 103–104.
"""
abstract type GeneralizedSG end

##########################################################
"""
Possible types of flux discretization schemes.
"""
const FluxApproximationType = Union{
    Type{ScharfetterGummel}, Type{ExcessChemicalPotential},
    Type{DiffusionEnhanced}, Type{DiffusionEnhancedNew}, Type{DiffusionEnhancedModifiedDrift}, Type{GeneralizedSG},
}

##########################################################
##########################################################
"""
$(TYPEDEF)
Abstract type for equilibrium calculations.
"""
abstract type InEquilibrium end


"""
$(TYPEDEF)
Abstract type for out of equilibrium calculations.
"""
abstract type OutOfEquilibrium end

##########################################################
"""
Possible types for calculation type.
"""
const CalculationType = Union{Type{InEquilibrium}, Type{OutOfEquilibrium}}

##########################################################
##########################################################

abstract type SRHStationary end
abstract type SRHOff        end

##########################################################
"""
Possible type for SRH recombination without traps.
Here, additional SRH model can be included, possibly also with dynamic traps.
"""
const SRHWithoutTrapsType = Union{Type{SRHStationary}, Type{SRHOff}}

const SRHModelType = Union{SRHWithoutTrapsType}

##########################################################
