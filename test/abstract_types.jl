using FunctionSpacesBase
using FunctionSpacesBase: interface_violations
using GeometricBase: GeometricBase
using LinearAlgebra: norm
using Test

include("helpers/bases.jl")

@testset "the verbs are those of GeometricBase" begin
    for name in (:basis, :nbasis, :degree, :order, :nodes, :nnodes, :weights, :coefficients,
        :evaluate, :evaluate!, :update!, :nconstraints)
        @test Base.isexported(FunctionSpacesBase, name)
        @test getglobal(FunctionSpacesBase, name) === getglobal(GeometricBase, name)
    end
    @test Base.ispublic(FunctionSpacesBase, :interface_violations)
    @test interface_violations === GeometricBase.interface_violations
end

@testset "exported and public names" begin
    for name in (:AbstractFieldBasis, :AbstractBasisTable, :AbstractFieldSpace,
        :AbstractCoordinateMap, :AbstractDiscreteField, :AbstractDeRhamComplex, :FieldSpace,
        :MultiFieldSpace, :FieldLayout, :AffineSpace, :ndofs, :derivative, :tabulate,
        :eval_and_derivs!, :assemble_dual!, :prolong!, :dynamical_fields, :algebraic_fields,
        :field_view)
        @test Base.isexported(FunctionSpacesBase, name)
    end
    for name in (:extend, :embed, :restrict, :coordinates, :nunknowns)
        @test Base.ispublic(FunctionSpacesBase, name)
        @test !Base.isexported(FunctionSpacesBase, name)
    end
end

const OPS = ((0, 0), (1, 0), (0, 1), (1, 1))

kinds(t, ops = OPS) = [v.kind for v in interface_violations(t, ops)]

@testset "conformance of a table, $T" for T in (Float32, Float64, BigFloat, ComplexF64)
    b = Monomials{T}((2, 3))
    t = tabulate(b, (T[1, 2, 4] / 5, T[1, 3] / 7))
    @test eltype(b) === eltype(t) === T

    @testset "a correct table" begin
        @test isempty(interface_violations(t, OPS))
        @test isempty(interface_violations(t, ((0, 0),)))
        @test isempty(interface_violations(t, ((Int32(1), 0),)))
        # Every value and the whole dual are zero for a derivative above the degree.
        @test isempty(interface_violations(t, ((3, 0),)))
        # A table without a point, and a table with one.
        @test isempty(interface_violations(tabulate(b, (T[], T[1])), OPS))
        @test isempty(interface_violations(tabulate(b, (T[1] / 3, T[1] / 7)), OPS))
    end

    # The rows are orthogonal to the coefficients c that interface_violations uses, so the values
    # Ec cancel to round-off and the dual does not. The tolerance has to cover the round-off of both.
    @testset "values that cancel" begin
        wave = T <: Complex ? cis : cos
        c = T[wave(k + k^2 / 7) for k in 1:2]
        E = T[sin(3q) for q in 1:5] * transpose([c[2], -c[1]])
        @test norm(E * c) ≤ 10 * eps(real(T)) * norm(E) * norm(c)
        @test isempty(interface_violations(MatrixTable{T}(E), ((0,),)))
    end

    # Each fault gives its own kind and no other, except that the dual of a table which evaluates
    # the wrong operators, or skips a point, is not the transpose of its evaluation.
    @testset "a faulty table" begin
        @test kinds(with_fault(t, :accumulates)) == [:overwrite]
        @test kinds(with_fault(t, :skips_last)) == [:overwrite, :transpose]
        @test kinds(with_fault(t, :first_operator)) ==
              [:operators, :operators, :operators, :transpose]
        @test kinds(with_fault(t, :scaled)) == [:transpose]
        @test kinds(with_fault(t, :overwrites), ((0, 0),)) == [:adds]
        @test kinds(with_fault(t, :reverses_dual)) == [:transpose]
        # The adjoint and the conjugation are faults for a complex type only.
        for fault in (:adjoint, :conjugates)
            @test kinds(with_fault(t, fault)) == (T <: Complex ? [:transpose] : [])
        end
        # The second call is tested although the dual itself is zero.
        @test kinds(with_fault(t, :overwrites), ((3, 0),)) == [:adds]
    end

    # The first entry of the dual is smaller than 100 eps(Float32) times its norm. The loss of the old
    # content has to show beside the whole dual, and the loss of its first entry too.
    @testset "a large dual" begin
        points = T.(range(0, 5, 8))
        large = tabulate(Monomials{T}((5, 5)), (points, points))
        @test isempty(interface_violations(large, OPS))
        @test kinds(with_fault(large, :overwrites)) == [:adds]
        @test kinds(with_fault(large, :overwrites_first)) == [:adds]
    end

    # For one point and one coefficient the scale of the comparison is 2|wEc|, so a relative fault δ
    # of the dual is reported above δ = 200 eps.
    @testset "the tolerance" begin
        E = fill(T(3) / 7, 1, 1)
        faulty(n) = MatrixTable{T}(E, (1 + n * eps(real(T))) * E)
        @test isempty(interface_violations(faulty(100), ((0,),)))
        @test kinds(faulty(300), ((0,),)) == [:transpose]
    end

    # A change of the input by one call does not enter the next comparison.
    @testset "a table that changes its input" begin
        v = only(interface_violations(ChangesInput(t, true, Int[]), OPS))
        @test (v.f, v.kind) === (:eval_and_derivs!, :input)
        # Each array of `u` alone.
        for k in eachindex(OPS)
            v = only(interface_violations(ChangesInput(t, false, [k]), OPS))
            @test (v.f, v.kind) === (:assemble_dual!, :input)
        end
        all_inputs(table) = ChangesInput(table, true, collect(eachindex(OPS)))
        @test kinds(all_inputs(t)) == [:input, :input]
        @test kinds(all_inputs(with_fault(t, :scaled))) == [:input, :transpose, :input]
        @test kinds(all_inputs(with_fault(t, :overwrites))) == [:input, :adds, :input]
    end

    @testset "the report" begin
        for (fault, f) in (:accumulates => :eval_and_derivs!, :first_operator =>
            :eval_and_derivs!,
            :scaled => :assemble_dual!, :overwrites => :assemble_dual!)
            v = first(interface_violations(with_fault(t, fault), OPS))
            @test propertynames(v) == (:f, :kind, :detail)
            @test v.f === f
            @test v.detail isa String && !isempty(v.detail)
        end
        @test occursin("(1, 0)",
            first(interface_violations(with_fault(t, :first_operator), OPS)).detail)
    end
end

@testset "operators and element types that interface_violations refuses" begin
    t = tabulate(Monomials{Float64}((2, 3)), ([0.2], [0.3]))
    for ops in ((), ((0,),), ((0, 0, 0),), ((-1, 0),), ((0, 0), (0, -1)), ((true, 0),),
        ((0.0, 0),), (0, 0))
        @test_throws r"^ArgumentError: interface_violations: the operators" interface_violations(t, ops)
    end
    integers = MonomialTable{Int, :none}(Monomials{Int}((2, 3)), [1], [2])
    @test_throws r"^ArgumentError: interface_violations: the element type" interface_violations(
        integers, OPS)
end

# The tolerances stay finite when the norms of the old content and the dual are each finite while
# their products or sum exceed `floatmax(T)`.
@testset "large finite norms whose sum overflows, $T" for T in (Float32, Float64)
    s = (floatmax(T) / 3) * 2
    t = tabulate(Monomials{T}((1, 0)), (T[-s, -s, s], T[0]))
    @test isempty(interface_violations(t, ((0, 0),)))
    @test kinds(with_fault(t, :overwrites), ((0, 0),)) == [:adds]
    @test kinds(with_fault(t, :scaled), ((0, 0),)) == [:transpose]
end

@testset "no prolongation between two kinds of basis" begin
    for (fine, coarse) in ((Monomials{Float64}((2, 2)), Cosines{Float64}(4)),
        (Cosines{Float64}(9), Monomials{Float64}((1, 1))),
        (Cosines{Float64}(9), Cosines{Float64}(4)))
        c_fine = fill(7.0, ndofs(fine))
        @test_throws r"^ArgumentError: prolong!: no prolongation from" prolong!(
            c_fine, fine, ones(ndofs(coarse)), coarse)
        @test c_fine == fill(7.0, ndofs(fine))
    end
end
