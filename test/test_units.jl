@testset "Distribution functions" begin

    @test Boltzmann(0.1) ≈ 1.1051709180756477
    @test Blakemore(0.1) ≈ 0.8511816057678475
    @test FermiDiracMinusOne(0.1) ≈ 0.52497918747894
    @test FermiDiracOneHalfBednarczyk(0.1) ≈ 0.8277989807317992
    @test FermiDiracOneHalfTeSCA(0.1) ≈ 0.833056882078161
    @test GaussFermiPaasch(2.0)(0.1) ≈ 0.5148909449738751
    @test GaussFermiSimpson13(2.0, 0.0, 1.0, 10_000)(0.1) ≈ 0.5151388501936096
    @test FermiDiracZero(0.1) ≈ 0.744396660073571

end

@testset "Cached statistics" begin

    using ForwardDiff: ForwardDiff, Dual, value, partials

    data = (F = [FermiDiracOneHalfMacLeod, Boltzmann], statisticsCache = fill(NaN, 3, 2, 4))

    # same value and partials as a direct evaluation, both for a new entry and a stored one
    for icc in 1:2, x in (-30.0, -1.5, 0.3, 12.0)
        eta = Dual{:test}(x, 2.0, -3.0)
        ref = data.F[icc](eta)
        for _ in 1:2
            val = ChargeTransport.cachedStatistics(data, icc, 1, eta)
            @test value(val) ≈ value(ref)
            @test collect(partials(val)) ≈ collect(partials(ref))
        end
    end

    # plain numbers bypass the cache
    ChargeTransport.reset_statistics_cache!(data)
    @test ChargeTransport.cachedStatistics(data, 1, 1, 0.1) == FermiDiracOneHalfMacLeod(0.1)
    @test all(isnan, data.statisticsCache)

end
