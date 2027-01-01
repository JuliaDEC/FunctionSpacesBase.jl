using FunctionSpacesBase
using ForwardDiff: ForwardDiff
using OffsetArrays: OffsetVector
using Test

include("helpers/allocations.jl")

const NAMES = (:a, :b, :c, :d, :e, :f)
const MIXED = ((6,), (4, 5), (2, 3, 4))
const MATRICES = ((3, 2), (4, 5), (2, 2))
const SIX = ((6,), (4, 5), (2, 3, 4), (1, 1), (0,), (9,))

# The first `nd` shapes belong to dynamical fields, the others to algebraic ones.
function multi_field_space(T, shapes, nd)
    spaces = map(FieldSpace{T}, shapes)
    names = NAMES[1:length(shapes)]
    return MultiFieldSpace(NamedTuple{names[1:nd]}(spaces[1:nd]),
        NamedTuple{names[(nd + 1):end]}(spaces[(nd + 1):end]))
end

# A space of another package: it has a method of `size` and nothing else.
struct OtherSpace{T} <: AbstractFieldSpace{T, 2} end
Base.size(::OtherSpace) = (2, 5)

literal_view(u, l) = field_view(u, l, :b)
val_view(u, l) = field_view(u, l, Val(:b))
function read_by_literal(u, l)
    v = field_view(u, l, :b)
    v[1] += 1
    return v[end]
end
function read_by_val(u, l)
    v = field_view(u, l, Val(:b))
    v[1] += 1
    return v[end]
end
function sum_by_names(u, l, names)
    s = zero(eltype(u))
    for name in names
        s += sum(field_view(u, l, name))
    end
    return s
end

@testset "layout, $T, $shapes" for T in (Float32, Float64, BigFloat),
    (shapes, nd) in ((MIXED, 2), (MATRICES, 2), (SIX, 2), (((2, 3),), 1))

    m = multi_field_space(T, shapes, nd)
    l = FieldLayout(m)
    names = NAMES[1:length(shapes)]
    @test keys(m) == keys(l) == names
    @test dynamical_fields(m) == dynamical_fields(l) == names[1:nd]
    @test algebraic_fields(m) == algebraic_fields(l) == names[(nd + 1):end]
    @test length(m) == length(l) == ndofs(m) == sum(prod, shapes)
    @test eltype(m) === T
    @test all(size(m[n]) == s for (n, s) in zip(names, shapes))
    @test_throws KeyError(:missing) m[:missing]

    # The views of all names, one after the other, are the whole vector in its order.
    u = T.(1:length(l))
    @test reduce(vcat, [vec(field_view(u, l, n)) for n in names]) == u
    for (n, s) in zip(names, shapes)
        v = field_view(u, l, n)
        @test size(v) == s
        @test v == field_view(u, l, Val(n))
        isempty(v) && continue
        # One entry of `u` changes with one entry of the view.
        v[end] = -1
        @test count(==(-1), u) == 1
        u .= 1:length(l)
    end
end

@testset "return types and allocations, $T, $shapes" for T in (Float32, Float64),
    shapes in (MIXED, MATRICES, SIX)

    l = FieldLayout(multi_field_space(T, shapes, 2))
    u = T.(1:length(l))
    for f in (literal_view, val_view)
        @test isconcretetype(only(Base.return_types(f, (typeof(u), typeof(l)))))
    end
    @test min_allocated(read_by_literal, u, l) == 0
    @test min_allocated(read_by_val, u, l) == 0
    @test min_allocated(collect, u) > 0
end

@testset "names at run time, $T" for T in (Float32, Float64)
    l = FieldLayout(multi_field_space(T, MATRICES, 2))
    u = T.(1:length(l))
    names = [:c, :a, :b]
    @test sum_by_names(u, l, names) == sum(u)
    @test min_allocated(sum_by_names, u, l, names) == 0
end

@testset "element type and storage of a view" begin
    l = FieldLayout(multi_field_space(Float64, MIXED, 2))
    dual = [ForwardDiff.Dual(Float64(x), 1.0) for x in 1:length(l)]
    @test eltype(field_view(dual, l, :b)) === eltype(dual)
    # A state that is itself a part of a larger array.
    parent = zeros(length(l) + 2)
    field_view(view(parent, 2:(length(l) + 1)), l, :b) .= 1
    @test findall(==(1), parent) == 8:27
end

@testset "invalid calls of field_view" begin
    l = FieldLayout(multi_field_space(Float64, MIXED, 2))
    u = zeros(length(l))
    @test_throws KeyError(:missing) field_view(u, l, :missing)
    @test_throws KeyError(:missing) field_view(u, l, Val(:missing))
    for n in (length(l) - 1, length(l) + 1, 0), name in (:a, Val(:a))

        @test_throws r"^DimensionMismatch: field_view: the vector has the length" field_view(
            zeros(n), l, name)
    end
    for name in (:a, Val(:a))
        @test_throws r"^ArgumentError: field_view: the vector does not use 1-based" field_view(
            OffsetVector(u, -1), l, name)
    end
end

@testset "invalid fields" begin
    s, s32 = FieldSpace{Float64}((3,)), FieldSpace{Float32}((3,))
    @test_throws r"^ArgumentError: MultiFieldSpace: there is no dynamical field" MultiFieldSpace((;))
    @test_throws r"^ArgumentError: MultiFieldSpace: there is no dynamical field" MultiFieldSpace(
        (;), (; a = s))
    @test_throws r"^ArgumentError: MultiFieldSpace: the name :a is in both" MultiFieldSpace(
        (; a = s, b = s), (; c = s, a = s))
    for fields in (((; a = s, b = s32),), ((; a = s), (; b = s32)), (
        (; a = s), (; c = s, b = s32)))
        @test_throws r"^ArgumentError: MultiFieldSpace: the field :b has the element type Float32" MultiFieldSpace(
            fields...)
    end
    for fields in (((; a = 3),), ((; b = s, a = zeros(3)),), ((; b = s), (; a = nothing)))
        @test_throws r"^ArgumentError: MultiFieldSpace: the field :a is not" MultiFieldSpace(fields...)
    end
end

@testset "a field space of another package" begin
    other = OtherSpace{Float64}()
    @test (length(other), ndofs(other), eltype(other)) == (10, 10, Float64)
    m = MultiFieldSpace((; a = FieldSpace{Float64}((3,)), b = other))
    l = FieldLayout(m)
    @test length(l) == 13
    @test field_view(collect(1:13), l, :b) == reshape(4:13, 2, 5)
end
