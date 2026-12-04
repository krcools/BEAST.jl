@testitem "assemble reuses archived terms with equal content" begin
    using CompScienceMeshes
    using LinearAlgebra

    m = meshrectangle(1.0, 1.0, 0.5, 3)
    X = raviartthomas(m)
    # disjoint from m, so that all interactions are regular
    Y = raviartthomas(CompScienceMeshes.translate(
        meshrectangle(1.0, 1.0, 0.25, 3), point(0.0, 0.0, 1.0)))
    @test numfunctions(X) != numfunctions(Y)

    calls = Ref(0)
    counting(a, x, y; kwargs...) = (calls[] += 1; assemble(a, x, y; kwargs...))
    DPS(x) = BEAST.DirectProductSpace([x])

    @hilbertspace j
    @hilbertspace k

    t = Maxwell3D.singlelayer(wavenumber=1.0)
    archive = Dict()
    A = assemble(@varform(t[k,j]), DPS(X), DPS(Y), archive; materialize=counting)
    @test calls[] == 1

    # equal but distinct operator and spaces are found in the archive
    t2 = Maxwell3D.singlelayer(wavenumber=1.0)
    X2, Y2 = raviartthomas(m), raviartthomas(Y.geo)
    @test X2 !== X && Y2 !== Y
    A2 = assemble(@varform(t2[k,j]), DPS(X2), DPS(Y2), archive; materialize=counting)
    @test calls[] == 1
    @test Matrix(A2) == Matrix(A)

    # a symmetric operator is found in the archive with test and trial swapped
    @test issymmetric(t2)
    At = assemble(@varform(t2[k,j]), DPS(Y2), DPS(X2), archive; materialize=counting)
    @test calls[] == 1
    @test Matrix(At) == transpose(Matrix(A))

    # a non-symmetric operator is not taken from the archive with test and trial swapped
    Id = BEAST.Identity()
    @test !issymmetric(Id)
    L1, L0 = lagrangec0d1(m), lagrangecxd0(m)
    assemble(@varform(Id[k,j]), DPS(L1), DPS(L0), archive; materialize=counting)
    @test calls[] == 2
    assemble(@varform(Id[k,j]), DPS(L0), DPS(L1), archive; materialize=counting)
    @test calls[] == 3

    # different content is assembled anew
    s = Maxwell3D.singlelayer(wavenumber=2.0)
    B = assemble(@varform(s[k,j]), DPS(X2), DPS(Y2), archive; materialize=counting)
    @test calls[] == 4
    @test !(Matrix(B) ≈ Matrix(A))
end
