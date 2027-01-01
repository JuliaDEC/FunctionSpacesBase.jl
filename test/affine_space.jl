using FunctionSpacesBase
using FunctionSpacesBase: coordinates, embed, extend, nunknowns, restrict
using ForwardDiff: ForwardDiff
using LinearAlgebra
using OffsetArrays: OffsetVector
using SparseArrays
using Test

# A vector with entries of their own, complex where T is.
wave(T, n, a) = T[(T <: Complex ? cis : cos)(a * k + k^2 / 7) for k in 1:n]

# Orthonormal columns without a zero entry. For a complex type they are not real.
function orthonormal_columns(T, n, m)
    A = [T(1 / (i + j)) + (i == j) + (T <: Complex ? T(im * i / (j + 2)) : 0)
         for i in 1:n, j in 1:m]
    return Matrix(qr(A).Q)[:, 1:m]
end

# The distance of two vectors against 50 eps, relative to 1 plus the norm of the expected one.
near(a, b) = norm(a - b) ≤ 50 * eps(real(float(eltype(b)))) * (1 + norm(b))

@testset "the four maps, $T, $make" for T in (Float32, Float64, BigFloat, ComplexF64),
    make in (Matrix, sparse)

    E, c₀ = make(orthonormal_columns(T, 7, 4)), wave(T, 7, 2)
    S = AffineSpace(E, c₀)
    y, v, w, c = wave(T, 4, 1), wave(T, 4, 3), wave(T, 7, 4), wave(T, 7, 5)
    @test (ndofs(S), nunknowns(S), eltype(S)) == (7, 4, T)
    @test all(x -> eltype(x) === T, (
        extend(S, y), embed(S, v), restrict(S, w), coordinates(S, c)))

    @test near(extend(S, y), c₀ + Matrix(E) * y)
    @test embed(S, zero(y)) == zeros(T, 7)
    @test near(embed(S, v), extend(S, y + v) - extend(S, y))
    @test near(dot(embed(S, v), w), dot(v, restrict(S, w)))
    @test near(coordinates(S, extend(S, y)), y)

    # The nearest point: the residual is orthogonal to the columns, and other points are farther.
    projected = extend(S, coordinates(S, c))
    @test near(restrict(S, c - projected), zero(y))
    @test all(norm(c - projected) < norm(c - projected - embed(S, x))
    for x in (v, -v, y, -y))
end

@testset "invalid input, $T, $make" for T in (Float32, Float64, BigFloat, ComplexF64),
    make in (Matrix, sparse)

    E, c₀ = make(orthonormal_columns(T, 7, 4)), wave(T, 7, 2)
    orthonormal = r"^ArgumentError: AffineSpace: the columns of E are not orthonormal"
    @test_throws orthonormal AffineSpace(E * (1 + T(1) / 1000), c₀)
    for bad in (T(NaN), T(Inf))
        broken = copy(E)
        broken[2, 3] = bad
        @test_throws orthonormal AffineSpace(broken, c₀)
        for i in (1, 7)
            vector = copy(c₀)
            vector[i] = bad
            @test_throws r"^ArgumentError: AffineSpace: an entry of c₀ is not finite" AffineSpace(
                E, vector)
        end
    end
    # Columns of the length 1 that are not orthogonal to each other.
    @test_throws orthonormal AffineSpace(E[:, [1, 2, 1]], c₀)
    for n in (6, 8)
        @test_throws r"^DimensionMismatch: AffineSpace: E has 7 rows" AffineSpace(E, wave(T, n, 2))
    end
end

@testset "the bound on the columns, $T" for T in (Float32, Float64, BigFloat)
    # |EᵀE - 1| is 2δ for a column of the length 1 + δ.
    column(δ) = reshape(T[1 + δ, 0], 2, 1)
    @test AffineSpace(column(16 * eps(T)), zeros(T, 2)) isa AffineSpace{T}
    @test_throws r"^ArgumentError: AffineSpace: the columns of E are not orthonormal" AffineSpace(
        column(64 * eps(T)), zeros(T, 2))
end

@testset "element types" begin
    refused = r"^ArgumentError: AffineSpace: the element type"
    @test_throws refused AffineSpace([1 0; 0 1], [0, 0])
    @test_throws refused AffineSpace(Real[1 0; 0 1], Real[0, 0])
    @test_throws r"^MethodError: no method matching .*AffineSpace\(::Matrix\{Float64\}, ::Vector\{Float32\}\)" AffineSpace(
        [1.0 0.0; 0.0 1.0], [0.0f0, 0.0f0])
end

@testset "no unknowns, no conditions, and no coefficients" begin
    for make in (Matrix, sparse)
        E, c₀ = make(orthonormal_columns(Float64, 7, 4)), wave(Float64, 7, 2)
        none = AffineSpace(E[:, 1:0], c₀)
        @test (ndofs(none), nunknowns(none)) == (7, 0)
        @test extend(none, Float64[]) == c₀
        @test isempty(coordinates(none, c₀))
        all_free = AffineSpace(make([0.0 1.0; 1.0 0.0]), [3.0, 4.0])
        @test extend(all_free, [1.0, 2.0]) == [5.0, 5.0]
        @test nunknowns(AffineSpace(make(zeros(0, 0)), Float64[])) == 0
    end
end

@testset "the space keeps copies" begin
    for make in (Matrix, sparse)
        E, c₀ = make(orthonormal_columns(Float64, 7, 4)), wave(Float64, 7, 2)
        S, y = AffineSpace(E, c₀), wave(Float64, 4, 1)
        before = extend(S, y)
        c₀ .= 0
        @test extend(S, y) == before
        E .= 0
        @test extend(S, y) == before
        extend(S, y) .= 0
        @test extend(S, y) == before
    end
end

@testset "vectors of a wrong length, and non-finite entries" begin
    S = AffineSpace(orthonormal_columns(Float64, 7, 4), wave(Float64, 7, 2))
    # The product of a matrix and a vector, and the difference of two vectors, refuse the length.
    product = r"^DimensionMismatch: incompatible dimensions for matrix multiplication"
    difference = r"^DimensionMismatch: a has size"
    cases = ((extend, 4, product), (embed, 4, product), (restrict, 7, product),
        (coordinates, 7, difference))
    for (f, n, message) in cases, wrong in (-1, 1)

        @test_throws message f(S, ones(n + wrong))
    end
    @test_throws r"^MethodError: no method matching .*extend\(.*, ::Matrix\{Float64\}\)" extend(
        S, ones(4, 1))
    @test_throws r"^ArgumentError: offset arrays are not supported" AffineSpace(
        [1.0 0.0; 0.0 1.0], OffsetVector([0.0, 0.0], -1))
    @test all(isnan, extend(S, [NaN, 0, 0, 0]))
    @test any(isnan, coordinates(S, [Inf; zeros(6)])) ||
          any(isinf, coordinates(S, [Inf; zeros(6)]))
end

@testset "the gradient in the unknowns, $make" for make in (Matrix, sparse)
    # The energy |c|⁴/4 + b⋅c has the gradient |c|² c + b.
    S = AffineSpace(make(orthonormal_columns(Float64, 7, 4)), wave(Float64, 7, 2))
    b, y = wave(Float64, 7, 6), wave(Float64, 4, 1)
    energy(c) = sum(abs2, c)^2 / 4 + dot(b, c)
    c = extend(S, y)
    gradient = ForwardDiff.gradient(z -> energy(extend(S, z)), y)
    @test isapprox(restrict(S, sum(abs2, c) * c + b), gradient; rtol = 50 * eps())
    # The control: without the term b the difference exceeds the bound.
    @test !isapprox(restrict(S, sum(abs2, c) * c), gradient; rtol = 50 * eps())
end
