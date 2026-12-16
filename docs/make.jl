# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using NoiseTAI
using Documenter
using DocumenterCitations
import Pkg


PROJECT_TOML = Pkg.TOML.parsefile(joinpath(@__DIR__, "..", "Project.toml"))
VERSION = PROJECT_TOML["version"]
NAME = PROJECT_TOML["name"]
AUTHORS = join(PROJECT_TOML["authors"], ", ") * " and contributors"
GITHUB = "https://github.com/ARLQCI/NoiseTAI.jl"

bib = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"))

println("Starting makedocs")

PAGES = [
    "Home" => "index.md",
    "Overview" => "overview.md",
    "Tutorial: Noise Traces for the DC-8" => "tutorial.md",
    "How-to guides" => "howto.md",
    "API" => "api.md",
    "References" => "references.md",
]

makedocs(;
    modules = [NoiseTAI],  # fail if a docstring is missing from the API page
    authors = AUTHORS,
    sitename = "$NAME.jl",
    format = Documenter.HTML(;
        prettyurls = true,
        canonical = "https://ARLQCI.github.io/NoiseTAI.jl",
        edit_link = "master",
        size_threshold_warn = 150 * 1024,  # bytes; the API page is about 100 KiB
        footer = "[$NAME.jl]($GITHUB) v$VERSION docs powered by [Documenter.jl](https://github.com/JuliaDocs/Documenter.jl).",
        assets = ["assets/custom.css"],
    ),
    pages = PAGES,
    plugins = [bib],
)

println("Finished makedocs")

deploydocs(;
    repo = "github.com/ARLQCI/NoiseTAI.jl",
    devbranch = "master",
    push_preview = true
)
