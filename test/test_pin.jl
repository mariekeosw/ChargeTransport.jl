# Stationary 1D GaAs p-i-n diode with ohmic contacts (van Roosbroeck system, Boltzmann statistics).
# Checks the full pipeline: grid -> system -> equilibrium -> bias loop -> current.

module PINDiode

using Test
using ChargeTransport
using ExtendableGrids

function pin_grid(refinementfactor, h_pdoping, h_intrinsic, h_ndoping)
    n = 3 * refinementfactor
    coord_p = collect(range(0.0, stop = h_pdoping, length = n))
    coord_i = collect(range(h_pdoping, stop = h_pdoping + h_intrinsic, length = n))
    coord_n = collect(range(h_pdoping + h_intrinsic, stop = h_pdoping + h_intrinsic + h_ndoping, length = n))
    return glue(glue(coord_p, coord_i), coord_n)
end

function main(; n = 3, unknown_storage = :sparse)

    @local_unitfactors μm cm s ns V K
    (; q, k_B, ε_0) = ChargeTransport.constants
    eV = q * V

    ## regions
    regionAcceptor, regionIntrinsic, regionDonor = 1, 2, 3
    numberOfRegions = 3
    bregionAcceptor, bregionDonor = 1, 2

    ## grid
    h_pdoping = h_intrinsic = h_ndoping = 2.0 * μm
    h_total = h_pdoping + h_intrinsic + h_ndoping
    w_device = 0.5 * μm
    z_device = 1.0e-4 * cm
    grid = simplexgrid(pin_grid(2^(n - 1), h_pdoping, h_intrinsic, h_ndoping))
    cellmask!(grid, [0.0], [h_pdoping], regionAcceptor)
    cellmask!(grid, [h_pdoping], [h_pdoping + h_intrinsic], regionIntrinsic)
    cellmask!(grid, [h_pdoping + h_intrinsic], [h_total], regionDonor)
    bfacemask!(grid, [0.0], [0.0], bregionAcceptor)
    bfacemask!(grid, [h_total], [h_total], bregionDonor)

    ## physical data
    iphin, iphip, numberOfCarriers = 1, 2, 2
    Ec, Ev = 1.424 * eV, 0.0 * eV
    Nc, Nv = 4.35195989587969e17 / cm^3, 9.139615903601645e18 / cm^3
    mun, mup = 8500.0 * cm^2 / (V * s), 400.0 * cm^2 / (V * s)
    εr = 12.9
    T = 300.0 * K
    Auger = 1.0e-29 * cm^6 / s
    SRH_TrapDensity = 1.0e10 / cm^3
    SRH_LifeTime = 1.0 * ns
    Radiative = 1.0e-10 * cm^3 / s
    Nd = 1.0 * Nc
    Na = 0.46 * Nv
    ni = sqrt(Nc * Nv) * exp(-(Ec - Ev) / (2 * k_B * T))

    data = Data(grid, numberOfCarriers)
    data.modelType = Stationary
    data.bulkRecombination = set_bulk_recombination(;
        iphin = iphin, iphip = iphip,
        bulk_recomb_Auger = true, bulk_recomb_radiative = true, bulk_recomb_SRH = true,
    )
    data.boundaryType[bregionAcceptor] = OhmicContact
    data.boundaryType[bregionDonor] = OhmicContact

    params = Params(grid[NumCellRegions], grid[NumBFaceRegions], numberOfCarriers)
    params.temperature = T
    params.chargeNumbers[iphin] = -1
    params.chargeNumbers[iphip] = 1
    for ireg in 1:numberOfRegions
        params.dielectricConstant[ireg] = εr * ε_0
        params.densityOfStates[iphin, ireg] = Nc
        params.densityOfStates[iphip, ireg] = Nv
        params.bandEdgeEnergy[iphin, ireg] = Ec
        params.bandEdgeEnergy[iphip, ireg] = Ev
        params.mobility[iphin, ireg] = mun
        params.mobility[iphip, ireg] = mup
        params.recombinationRadiative[ireg] = Radiative
        params.recombinationSRHLifetime[iphin, ireg] = SRH_LifeTime
        params.recombinationSRHLifetime[iphip, ireg] = SRH_LifeTime
        params.recombinationSRHTrapDensity[iphin, ireg] = SRH_TrapDensity
        params.recombinationSRHTrapDensity[iphip, ireg] = SRH_TrapDensity
        params.recombinationAuger[iphin, ireg] = Auger
        params.recombinationAuger[iphip, ireg] = Auger
    end
    params.doping[iphin, regionDonor] = Nd
    params.doping[iphin, regionIntrinsic] = ni
    params.doping[iphip, regionAcceptor] = Na
    data.params = params

    ctsys = System(grid, data, unknown_storage = unknown_storage)

    ## solver
    control = SolverControl()
    control.verbose = false
    control.maxiters = 50
    control.abstol = 1.0e-14
    control.reltol = 1.0e-14
    control.tol_round = 1.0e-8
    control.damp_initial = 0.5
    control.max_round = 3

    ## equilibrium and bias loop (the contact potentials bψEQ are set automatically)
    solution = equilibrium_solve!(ctsys, control = control)
    inival = solution
    biasValues = range(0, stop = 1.5 * V, length = 32)
    IV = zeros(0)
    for Δu in biasValues
        set_contact!(ctsys, bregionAcceptor, Δu = Δu)
        solution = solve(ctsys; inival = inival, control = control)
        inival .= solution
        push!(IV, abs(w_device * z_device * get_current_val(ctsys, solution)))
    end

    return solution[15], IV
end

function runtests()
    @testset "PIN diode (stationary, 1D)" begin
        refval = 1.5068426833371802
        val_sparse, IV = main(unknown_storage = :sparse)
        val_dense, _ = main(unknown_storage = :dense)
        @test val_sparse ≈ refval
        @test val_dense ≈ refval
        # a diode: current grows monotonically with forward bias
        @test issorted(IV)
        @test IV[end] > IV[1]
    end
    return
end

end # module

PINDiode.runtests()
