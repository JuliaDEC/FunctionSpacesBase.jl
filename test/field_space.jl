using FunctionSpacesBase
using ForwardDiff: ForwardDiff
using Test

include("helpers/bases.jl")

@testset "a space with and without a basis, $T" for T in (Float32, Float64, BigFloat)
    b = Monomials{T}((2, 3))
    s = FieldSpace(b, (3, 4))
    @test s isa AbstractFieldSpace{T, 2}
    @test basis(s) === b
    @test (size(s), length(s), ndofs(s), eltype(s)) == ((3, 4), 12, 12, T)

    # The rank of the shape is free: it need not be the number of variables.
    @test size(FieldSpace(b)) === (12,)
    @test FieldSpace(b) isa AbstractFieldSpace{T, 2}
    @test size(FieldSpace(b, (2, 3, 2))) === (2, 3, 2)

    v = FieldSpace{T}((7,))
    @test v isa AbstractFieldSpace{T, 1}
    @test (size(v), length(v), ndofs(v), eltype(v)) == ((7,), 7, 7, T)
    @test basis(v) === nothing
end

@testset "a shape that does not fit the basis" begin
    b = Monomials{Float64}((2, 3))
    for shape in ((3, 3), (13,), (0,))
        @test_throws r"^DimensionMismatch: FieldSpace: the shape" FieldSpace(b, shape)
    end
end

@testset "element types" begin
    for T in (Int, Bool, Real, AbstractFloat, Number, Any, Complex, Complex{Int}, String)
        @test_throws r"^ArgumentError: FieldSpace: the element type" FieldSpace{T}((3,))
    end
    integers = Monomials{Int}((2, 3))
    @test_throws r"^ArgumentError: FieldSpace: the element type" FieldSpace(integers)
    Dual = ForwardDiff.Dual{Nothing, Float64, 2}
    for T in (Float16, ComplexF32, Dual)
        @test eltype(FieldSpace{T}((3,))) === T
    end
end

@testset "sizes" begin
    for shape in ((), (-1,), (3, -1), (true,), (2.0,), (:,), (big(2)^70,), (big(2)^70, 0),
        (2^32, 2^32))
        @test_throws r"^ArgumentError: FieldSpace: the shape" FieldSpace{Float64}(shape)
    end
    b = Monomials{Float64}((2, 3))
    @test_throws r"^ArgumentError: FieldSpace: the shape" FieldSpace(b, ())
    @test size(FieldSpace{Float64}((Int32(3), 0))) === (3, 0)
    @test length(FieldSpace{Float64}((Int32(3), 0))) === 0
    # The product of these sizes does not fit into an `Int32`.
    large = FieldSpace(Cosines{Float64}(2^32), (Int32(2)^16, Int32(2)^16))
    @test length(large) === 2^32
end
