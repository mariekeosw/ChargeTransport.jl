using Documenter, ChargeTransport, VoronoiFVM

makedocs(
    sitename = "ChargeTransport.jl",
    modules = [ChargeTransport],
    clean = false,
    doctest = true,
    authors = "D. Abdel, Z. Amer, P. Farrell, J. Fuhrmann, P. Jaap",
    repo = "https://github.com/WIAS-PDELib/ChargeTransport.jl",
    pages = [
        "Home" => "general.md",
        "Changelog" => "changes.md",
        "Mathematical drift-diffusion models" => "backgroundinfo.md",
        "How to get started" => [
            "GaAs.md",
        ],
        "Types, Constructors and Methods" => "allindex.md",
    ]
)

deploydocs(
    repo = "github.com/WIAS-PDELib/ChargeTransport.jl.git"
)
