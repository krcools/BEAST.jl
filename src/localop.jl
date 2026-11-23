

using CollisionDetection


abstract type LocalOperator <: Operator end


function allocatestorage(op::LocalOperator, test_functions, trial_functions,
    storage_trait::Type{Val{:bandedstorage}})

    T = scalartype(op, test_functions, trial_functions)

    M = Int[]
    N = Int[]
    V = T[]

    function store(v,m,n)
        push!(M,m)
        push!(N,n)
        push!(V,v)
    end

    function freeze()
        nrows = numfunctions(test_functions)
        ncols = numfunctions(trial_functions)
        return sparse(M,N,V, nrows, ncols)
    end

    return freeze, store
end

function allocatestorage(op::LocalOperator, testfunctions, trialfunctions,
    storage_trait::Type{Val{:sparsedicts}})

    T = scalartype(op, testfunctions, trialfunctions)

    m = numfunctions(testfunctions)
    n = numfunctions(trialfunctions)
    Z = ExtendableSparseMatrix(T,m,n)

    store(v,m,n) = (Z[m,n] += v)
    freeze() = SparseArrays.SparseMatrixCSC(Z)

    return freeze, store
end

function allocatestorage(op::LocalOperator, test_functions, trial_functions,
    storage_trait::Type{Val{:densestorage}})

    T = scalartype(op, test_functions, trial_functions)

    Z = zeros(T, numfunctions(test_functions), numfunctions(trial_functions))
    store(v,m,n) = (Z[m,n] += v)
    freeze() = Z

    return freeze, store
end

function assemble!(op::LocalOperator, tfs::Space, bfs::Space, store,
        threading::Type{Threading{:cellcoloring}};
        quadstrat=defaultquadstrat,
        kwargs...)

        assemble!(op, tfs, bfs, store, Threading{:multi}; quadstrat, kwargs...)
end

function assemble!(biop::LocalOperator, tfs::Space, bfs::Space, store,
        threading::Type{Threading{:multi}};
        quadstrat=defaultquadstrat,
        verbose=true,
        kwargs...)

        quadstrat = quadstrat(biop, tfs, bfs)

    numfunctions(tfs) == 0 && return
    numfunctions(bfs) == 0 && return
 
    if geometry(tfs) == geometry(bfs)
        return assemble_local_matched!(biop, tfs, bfs, store; quadstrat, verbose)
    end

    if CompScienceMeshes.refines(geometry(tfs), geometry(bfs))
        return assemble_local_refines!(biop, tfs, bfs, store; quadstrat, verbose)
    end

    if CompScienceMeshes.refines(geometry(bfs), geometry(tfs))
        return assemble_local_refinedby!(biop, tfs, bfs, store; quadstrat, verbose)
    end

    return assemble_local_mixed!(biop, tfs, bfs, store; quadstrat, verbose)
end

function _scatterlocal!(store, locmat, tad, bad, p, q)
    for i in axes(locmat, 1), j in axes(locmat, 2)
        for (m, a) in tad[p, i], (n, b) in bad[q, j]
            store(a * locmat[i, j] * b, m, n)
        end
    end
    return nothing
end

function _scatterlocal!(store, locmat, tad::AbstractVector, bad::AbstractVector, p, q)
    for i in axes(locmat, 1), j in axes(locmat, 2)
        for (m, a) in tad[p][i], (n, b) in bad[q][j]
            store(a * locmat[i, j] * b, m, n)
        end
    end
    return nothing
end

function _assemble_restricted_interaction!(
    biop,
    trefs,
    brefs,
    tcell,
    bcell,
    cell,
    tad,
    bad,
    p,
    q,
    qd,
    quadstrat,
    store,
    tol,
)
    # Skip pieces of the intersection that are negligible compared with the cells
    # themselves, e.g. when two cells only touch along an edge. The comparison is
    # relative, so that it does not depend on the unit of length.
    tol === nothing || volume(cell) < tol * min(volume(tcell), volume(bcell)) && return nothing

    testrestriction = restrict(trefs, tcell, cell)
    trialrestriction = restrict(brefs, bcell, cell)
    qr = quadrule(biop, trefs, brefs, cell, qd, quadstrat)
    zlocal = cellinteractions(biop, trefs, brefs, cell, qr)
    zlocal = testrestriction * zlocal * trialrestriction'
    _scatterlocal!(store, zlocal, tad, bad, p, q)
    return nothing
end

function assemble!(biop::LocalOperator, tfs::Space, bfs::Space, store,
    threading::Type{Threading{:single}};
    quadstrat=defaultquadstrat,
    verbose=true,
    kwargs...)

    quadstrat = quadstrat(biop, tfs, bfs)

    if geometry(tfs) == geometry(bfs)
        return assemble_local_matched!(biop, tfs, bfs, store; quadstrat, verbose)
    end

    if CompScienceMeshes.refines(geometry(tfs), geometry(bfs))
        return assemble_local_refines!(biop, tfs, bfs, store; quadstrat, verbose)
    end

    if CompScienceMeshes.refines(geometry(bfs), geometry(tfs))
        return assemble_local_refinedby!(biop, tfs, bfs, store; quadstrat, verbose)
    end

    return assemble_local_mixed!(biop, tfs, bfs, store; quadstrat, verbose)
end

function assemble_local_matched!(biop::LocalOperator, tfs::Space, bfs::Space, store;
    quadstrat=defaultquadstrat(biop, tfs, bfs), verbose=true)

    tels, tad, ta2g = assemblydata(tfs)
    bels, bad, ba2g = assemblydata(bfs)

    bg2a = zeros(Int, length(geometry(bfs)))
    for (i,j) in enumerate(ba2g) bg2a[j] = i end

    trefs = refspace(tfs)
    brefs = refspace(bfs)

    tgeo = geometry(tfs)
    bgeo = geometry(bfs)

    tdom = domain(chart(tgeo, first(tgeo)))
    bdom = domain(chart(bgeo, first(bgeo)))

    num_trefs = numfunctions(trefs, tdom)
    num_brefs = numfunctions(brefs, bdom)

    qd = quaddata(biop, trefs, brefs, tels, bels, quadstrat)

    verbose = verbose && length(tels) > 10_000
    verbose && print("dots out of 20: ")
    todo, done, pctg = length(tels), 0, 0
    locmat = zeros(scalartype(biop, trefs, brefs), num_trefs, num_brefs)
    for (p,cell) in enumerate(tels)
        P = ta2g[p]
        q = bg2a[P]
        q == 0 && continue

        qr = quadrule(biop, trefs, brefs, cell, qd, quadstrat)
        fill!(locmat, 0)
        cellinteractions_matched!(locmat, biop, trefs, brefs, cell, qr)

        _scatterlocal!(store, locmat, tad, bad, p, q)

        new_pctg = round(Int, (done += 1) / todo * 100)
        verbose && new_pctg > pctg + 4 && (print("."); pctg = new_pctg)
    end
end


# The interaction of the test functions on `tcell`, cell `P` of the refinement `tgeo`, with the
# trial functions on its parent `bcell`, over their intersection.
function _assemble_testchild_interaction!(biop, trefs, brefs, tcell, bcell, tgeo, P,
        tad, bad, p, q, qd, quadstrat, store)

    @assert overlap(tcell, bcell)

    isct = intersection(tcell, bcell)
    for cell in isct
        _assemble_restricted_interaction!(
            biop,
            trefs,
            brefs,
            tcell,
            bcell,
            cell,
            tad,
            bad,
            p,
            q,
            qd,
            quadstrat,
            store,
            nothing,
        )
    end
    return nothing
end

# A curved child cannot be located in its parent geometrically, but its parametric domain is
# mapped into the parent's affinely, which yields the restriction of the trial functions exactly.
# That of the test functions is the identity.
function _assemble_testchild_interaction!(biop, trefs, brefs,
        tcell::CompScienceMeshes.CurvilinearSimplex, bcell, tgeo, P,
        tad, bad, p, q, qd, quadstrat, store)

    tcellinbcell = CompScienceMeshes.chartinparent(tgeo, P)
    trialrestriction = restrict(brefs, bcell, tcell, tcellinbcell)
    qr = quadrule(biop, trefs, brefs, tcell, qd, quadstrat)
    zlocal = cellinteractions(biop, trefs, brefs, tcell, qr)
    _scatterlocal!(store, zlocal * trialrestriction', tad, bad, p, q)
    return nothing
end

# The interaction of the test functions on `tcell` with the trial functions on its child `bcell`,
# cell `Q` of the refinement `bgeo`, over their intersection.
function _assemble_trialchild_interaction!(biop, trefs, brefs, tcell, bcell, bgeo, Q,
        tad, bad, p, q, qd, quadstrat, store)

    @assert overlap(tcell, bcell)

    isct = intersection(tcell, bcell)
    for cell in isct
        _assemble_restricted_interaction!(
            biop,
            trefs,
            brefs,
            tcell,
            bcell,
            cell,
            tad,
            bad,
            p,
            q,
            qd,
            quadstrat,
            store,
            nothing,
        )
    end
    return nothing
end

# As for a curved test child: the parametric domain of the child yields the restriction of the
# test functions exactly, and that of the trial functions is the identity.
function _assemble_trialchild_interaction!(biop, trefs, brefs,
        tcell, bcell::CompScienceMeshes.CurvilinearSimplex, bgeo, Q,
        tad, bad, p, q, qd, quadstrat, store)

    bcellintcell = CompScienceMeshes.chartinparent(bgeo, Q)
    testrestriction = restrict(trefs, tcell, bcell, bcellintcell)
    qr = quadrule(biop, trefs, brefs, bcell, qd, quadstrat)
    zlocal = cellinteractions(biop, trefs, brefs, bcell, qr)
    _scatterlocal!(store, testrestriction * zlocal, tad, bad, p, q)
    return nothing
end

function assemble_local_refines!(biop::LocalOperator, tfs::Space, bfs::Space, store;
    quadstrat=defaultquadstrat(biop, tfs, bfs), verbose=true)

    # println("Using 'refines' algorithm for local assembly:")

    tgeo = geometry(tfs)
    bgeo = geometry(bfs)
    @assert CompScienceMeshes.refines(tgeo, bgeo)

    trefs = refspace(tfs)
    brefs = refspace(bfs)

    tgeo = geometry(tfs)
    bgeo = geometry(bfs)

    tdom = domain(chart(tgeo, first(tgeo)))
    bdom = domain(chart(bgeo, first(bgeo)))

    tels, tad, ta2g = assemblydata(tfs)
    bels, bad, ba2g = assemblydata(bfs)

    bg2a = zeros(Int, length(geometry(bfs)))
    for (i,j) in enumerate(ba2g) bg2a[j] = i end

    qd = quaddata(biop, trefs, brefs, tels, bels, quadstrat)

    verbose && print("dots out of 10: ")
    todo, done, pctg = length(tels), 0, 0
    for (p,tcell) in enumerate(tels)

        P = ta2g[p]
        Q = CompScienceMeshes.parent(tgeo, P)
        q = bg2a[Q]
        q == 0 && continue

        bcell = bels[q]
        _assemble_testchild_interaction!(biop, trefs, brefs, tcell, bcell, tgeo, P,
            tad, bad, p, q, qd, quadstrat, store)

        done += 1
        new_pctg = round(Int, done / todo * 100)
        if verbose && new_pctg > pctg + 9
            print(".")
            pctg = new_pctg
        end
    end # next cell in the test geometry

    verbose && println("")

end

# The mirror image of assemble_local_refines!: the trial geometry refines the test geometry, and
# every cell of the trial geometry lies in its parent in the test geometry.
function assemble_local_refinedby!(biop::LocalOperator, tfs::Space, bfs::Space, store;
    quadstrat=defaultquadstrat(biop, tfs, bfs), verbose=true)

    tgeo = geometry(tfs)
    bgeo = geometry(bfs)
    @assert CompScienceMeshes.refines(bgeo, tgeo)

    trefs = refspace(tfs)
    brefs = refspace(bfs)

    tels, tad, ta2g = assemblydata(tfs)
    bels, bad, ba2g = assemblydata(bfs)

    tg2a = zeros(Int, length(tgeo))
    for (i,j) in enumerate(ta2g) tg2a[j] = i end

    qd = quaddata(biop, trefs, brefs, tels, bels, quadstrat)

    verbose && print("dots out of 10: ")
    todo, done, pctg = length(bels), 0, 0
    for (q,bcell) in enumerate(bels)

        Q = ba2g[q]
        P = CompScienceMeshes.parent(bgeo, Q)
        p = tg2a[P]
        p == 0 && continue

        tcell = tels[p]
        _assemble_trialchild_interaction!(biop, trefs, brefs, tcell, bcell, bgeo, Q,
            tad, bad, p, q, qd, quadstrat, store)

        done += 1
        new_pctg = round(Int, done / todo * 100)
        if verbose && new_pctg > pctg + 9
            print(".")
            pctg = new_pctg
        end
    end # next cell in the trial geometry

    verbose && println("")

end

function assemble_local_matched!(biop::LocalOperator, tfs::subdBasis, bfs::subdBasis, store;
    quadstrat=defaultquadstrat(biop, tfs, bfs), verbose=true)

    tels, tad = assemblydata(tfs)
    bels, bad = assemblydata(bfs)

    trefs = refspace(tfs)
    brefs = refspace(bfs)

    qd = quaddata(biop, trefs, brefs, tels, bels, quadstrat)
    for (p,cell) in enumerate(tels)

        qr = quadrule(biop, trefs, brefs, cell, qd, quadstrat)
        locmat = cellinteractions(biop, trefs, brefs, cell, qr)

        _scatterlocal!(store, locmat, tad, bad, p, p)
    end
end


# The cells in an octree of balls around the mean of their vertices, which for curvilinear cells
# are all their interpolation nodes.
function elementstree(elements, expansion_ratio=1.1)

    ncells = length(elements)

    @assert !isempty(elements)
    P = eltype(elements[1].vertices)
    T = coordtype(eltype(elements))

    points = zeros(P, ncells)
    radii = zeros(T, ncells)

    for i in 1 : ncells

        verts = elements[i].vertices

        bary = verts[1]
        for j in 2:length(verts)
            bary += verts[j]
        end

        points[i] = bary / length(verts)
        for j in eachindex(verts)
            radii[i] = max(radii[i], norm(verts[j]-points[i]))
        end
    end

    return Octree(points, radii, T(expansion_ratio))
end

struct MixedAssemblyVisitor{B,C,BR,TR,TA,BA,Q,O,S,T,QS}
    tcell::C
    bels::B
    brefs::BR
    trefs::TR
    tad::TA
    bad::BA
    p::Int
    qd::Q
    biop::O
    store::S
    tol::T
    quadstrat::QS
end

function (visitor::MixedAssemblyVisitor)(q)
    bcell = visitor.bels[q]
    overlap(visitor.tcell, bcell) || return false

    isct = intersection(visitor.tcell, bcell)
    for cell in isct
        _assemble_restricted_interaction!(
            visitor.biop,
            visitor.trefs,
            visitor.brefs,
            visitor.tcell,
            bcell,
            cell,
            visitor.tad,
            visitor.bad,
            visitor.p,
            q,
            visitor.qd,
            visitor.quadstrat,
            visitor.store,
            visitor.tol,
        )
    end
    return false
end

function _assemble_mixed_cell!(
    tree,
    tcell,
    p::Int,
    bels,
    brefs,
    trefs,
    tad,
    bad,
    qd,
    biop,
    store,
    tol,
    quadstrat,
)
    tc, ts = boundingbox(tcell.vertices)
    visitor = MixedAssemblyVisitor(
        tcell,
        bels,
        brefs,
        trefs,
        tad,
        bad,
        p,
        qd,
        biop,
        store,
        tol,
        quadstrat,
    )
    CollisionDetection.foreachsearchtree(visitor, tree, (tc, ts))
    return nothing
end

function _assemble_mixed_cells!(
    tels::AbstractVector{C},
    tree,
    bels,
    brefs,
    trefs,
    tad,
    bad,
    qd,
    biop,
    store,
    tol,
    quadstrat;
    verbose=true,
) where {C}
    verbose && print("dots out of 10: ")
    todo, done, pctg = length(tels), 0, 0
    for (p, tcell) in enumerate(tels)
        _assemble_mixed_cell!(
            tree,
            tcell,
            p,
            bels,
            brefs,
            trefs,
            tad,
            bad,
            qd,
            biop,
            store,
            tol,
            quadstrat,
        )

        done += 1
        new_pctg = round(Int, done / todo * 100)
        if verbose && new_pctg > pctg + 9
            print(".")
            pctg = new_pctg
        end
    end
    verbose && println("")
    return nothing
end


"""
    assemble_local_mixed(biop::LocalOperator, tfs, bfs)

For use when basis and test functions are defined on different meshes
"""
function assemble_local_mixed!(biop::LocalOperator, tfs::Space{T}, bfs::Space{T}, store;
    quadstrat=defaultquadstrat(biop, tfs, bfs), verbose=true) where {T}

    tol = sqrt(eps(T))

    trefs = refspace(tfs)
    brefs = refspace(bfs)

    tr = assemblydata(tfs); tr == nothing && return
    br = assemblydata(bfs); br == nothing && return

    tels, tad = tr
    bels, bad = br

    qd = quaddata(biop, trefs, brefs, tels, bels, quadstrat)

    # store the bcells in an octree
    tree = elementstree(bels)

    _assemble_mixed_cells!(
        tels,
        tree,
        bels,
        brefs,
        trefs,
        tad,
        bad,
        qd,
        biop,
        store,
        tol,
        quadstrat;
        verbose,
    )
end


function cellinteractions_matched!(zlocal, biop, trefs, brefs, cell, qr)

    num_tshs = length(qr[1][3])
    num_bshs = length(qr[1][4])

    # zlocal = zeros(Float64, num_tshs, num_bshs)
    for q in qr

        w, mp, tvals, bvals = q[1], q[2], q[3], q[4]
        j = w * jacobian(mp)
        kernel = kernelvals(biop, mp)
        
        for n in 1 : num_bshs
            bval = bvals[n]
            for m in 1 : num_tshs
                tval = tvals[m]

                igd = integrand(biop, kernel, mp, tval, bval)
                zlocal[m,n] += j * igd
            end
        end
    end

    return zlocal
end

function cellinteractions(biop, trefs::U, brefs::V, cell, qr) where {U<:RefSpace{T},V<:RefSpace{T}} where {T}

    num_tshs = length(qr[1][3])
    num_bshs = length(qr[1][4])

    zlocal = zeros(T, num_tshs, num_bshs)
    for q in qr

        w, mp, tvals, bvals = q[1], q[2], q[3], q[4]
        j = w * jacobian(mp)
        kernel = kernelvals(biop, mp)

        for m in 1 : num_tshs
            tval = tvals[m]

            for n in 1 : num_bshs
                bval = bvals[n]

                igd = integrand(biop, kernel, mp, tval, bval)
                zlocal[m,n] += j * igd

            end
        end
    end

    return zlocal
end


@testitem "assemble!: zero sized block" begin
    using CompScienceMeshes

    fn = joinpath(dirname(pathof(BEAST)), "../examples/assets/sphere45.in")
    m1 = readmesh(fn)
    m2 = m1[Int[]]

    X = BEAST.DirectProductSpace([raviartthomas(m) for m in [m1, m2]])
    Id = BEAST.Identity()

    @hilbertspace j[1:2]
    @hilbertspace k[1:2]
    a = Id[k[1],j[1]] + Id[k[2],j[2]]

    A = assemble(a, X, X)
    M = AbstractMatrix(A)
    import BEAST.BlockArrays

    n1 = numfunctions(X[1])
    n2 = numfunctions(X[2])

    @test n2 == 0

    @test BlockArrays.blocksize(M) == (2,2)
    @test BlockArrays.blocksizes(M) == [(n1,n1) (n1,n2); (n2,n1) (n2,n2)]
end
