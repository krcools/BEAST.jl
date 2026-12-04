@testitem "ContentKey identifies objects by content" begin
    using CompScienceMeshes

    CK = BEAST.ContentKey

    m = meshrectangle(1.0, 1.0, 0.5, 3)
    X1 = raviartthomas(m)
    X2 = raviartthomas(m)
    @test X1 !== X2

    # distinct objects with equal content
    @test isequal(CK(X1), CK(X2))
    @test hash(CK(X1)) == hash(CK(X2))
    @test isequal(CK(divergence(X1)), CK(divergence(X2)))
    t = Maxwell3D.singlelayer(wavenumber=1.0)
    @test isequal(CK((t, X1, X1)), CK((Maxwell3D.singlelayer(wavenumber=1.0), X2, X2)))

    d = Dict{Any,Any}(CK((t, X1, X1)) => 1)
    @test d[CK((t, X2, X2))] == 1

    # different content
    @test !isequal(CK(X1), CK(raviartthomas(meshrectangle(1.0, 1.0, 0.25, 3))))
    @test !isequal(CK(X1), CK(divergence(X1)))
    @test !isequal(CK(lagrangec0d1(m)), CK(lagrangecxd0(m)))
    @test !isequal(CK(t), CK(Maxwell3D.singlelayer(wavenumber=2.0)))
    @test !isequal(CK((t, X1, X2)), CK((t, X1, divergence(X2))))

    # the element type and type parameters are part of the content
    @test !isequal(CK(t), CK(Maxwell3D.singlelayer(wavenumber=1.0f0)))
    struct TypeParamOnly{N} end
    @test !isequal(CK(TypeParamOnly{1}()), CK(TypeParamOnly{2}()))
end
