# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Test
using ExplicitImports: check_no_implicit_imports, check_no_stale_explicit_imports
using NoiseTAI

@testset "ExplicitImports" begin
    @test check_no_implicit_imports(NoiseTAI) === nothing
    @test check_no_stale_explicit_imports(NoiseTAI) === nothing
end

include("platforms.jl")
include("test_density.jl")
include("test_kernel.jl")
include("test_realization.jl")
include("test_verification.jl")
include("test_write_trace.jl")
