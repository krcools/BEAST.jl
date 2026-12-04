using .Variational



mutable struct DiscreteEquation
  equation
  trial_space_dict # dictionary mapping indices into trial space to FE spaces
  test_space_dict  # dictionary mapping indices into test space to FE spaces
end

struct DiscreteBilform
    bilform
    trial_space_dict # dictionary mapping indices into trial space to FE spaces
    test_space_dict  # dictionary mapping indices into test space to FE spaces
end

struct DiscreteLinform
    linform
    test_space_dict
end

function _expand_space_mappings(sms)
    esms = []
    for sm in sms
        if first(sm) isa Vector
            j = first(sm)
            X = last(sm)
            @assert X isa BEAST.DirectProductSpace
            append!(esms, [(ji => Xi) for (ji,Xi) in zip(j,X.factors)])
        else
            append!(esms, [sm])
        end
    end
    return esms
end


function discretise(bf::BilForm, space_mappings::Pair...)

    space_mappings = _expand_space_mappings(space_mappings)

    trial_space_dict = Dict()
    test_space_dict = Dict()
    for sm in space_mappings

        found = false
        sm.first.space == bf.trial_space && (dict = trial_space_dict; found = true)
        sm.first.space == bf.test_space  && (dict = test_space_dict;  found = true)
        @assert found "Vector $(sm.first) neither in test nor in trial space"

        @assert !haskey(dict, sm.first.idx) "multiple mappings for $(sm.first)"
        dict[sm.first.idx] = sm.second
    end

    # check that all symbols where mapped
    for p in eachindex(bf.trial_space) @assert haskey(trial_space_dict,p) end
    for p in eachindex(bf.test_space)  @assert haskey(test_space_dict, p) end

    DiscreteBilform(bf, trial_space_dict, test_space_dict)
end


function discretise(lf::LinForm, space_mappings::Pair...)
    space_mappings = _expand_space_mappings(space_mappings)
    test_space_dict = Dict()
    for sm in space_mappings

        found = false
        sm.first.space == lf.test_space  && (dict = test_space_dict;  found = true)
        @assert found "Vector $(sm.first) not found in test space"

        @assert !haskey(dict, sm.first.idx) "multiple mappings for $(sm.first)"
        dict[sm.first.idx] = sm.second
    end

    # check that all symbols where mapped
    for p in eachindex(lf.test_space)  @assert haskey(test_space_dict, p) end
 
    DiscreteLinform(lf, test_space_dict)
end


function discretise(eq, space_mappings::Pair...)
    space_mappings = _expand_space_mappings(space_mappings)

    trial_space_dict = Dict()
    test_space_dict = Dict()
    for sm in space_mappings

        found = false
        sm.first.space == eq.lhs.trial_space && (dict = trial_space_dict; found = true)
        sm.first.space == eq.lhs.test_space  && (dict = test_space_dict;  found = true)
        @assert found "Vector $(sm.first) neither in test nor in trial space"

        @assert !haskey(dict, sm.first.idx) "multiple mappings for $(sm.first)"
        dict[sm.first.idx] = sm.second
    end

    # check that all symbols where mapped
    for p in 1:length(eq.lhs.trial_space) @assert haskey(trial_space_dict,p) end
    for p in 1:length(eq.lhs.test_space)  @assert haskey(test_space_dict, p) end

    DiscreteEquation(eq, trial_space_dict, test_space_dict)
end


"""
    discr(eq, pairs...)

This macro provides syntactical sugar for the definition of a discretisation
of a varational formulation. Given a variational equation EQ: Find j ∈ X such
that for all k ∈ Y a(k,j) = f(k) can be discretised by stating:

    eq = @discretise EQ j∈X k∈Y
"""
macro discretise(eq, pairs...)
    r = :(BEAST.discretise($eq))
    for p in pairs
        x = p.args[2]
        X = p.args[3]
        push!(r.args, :($x=>$X))
    end
    return esc(r)
end


sysmatrix(eq::DiscreteEquation; materialize=BEAST.assemble) =
    assemble(eq.equation.lhs, eq.test_space_dict, eq.trial_space_dict, materialize=materialize)
rhs(eq::DiscreteEquation) = assemble(eq.equation.rhs, eq.test_space_dict)

assemble(dbf::DiscreteBilform; materialize=BEAST.assemble) = assemble(dbf.bilform, dbf.test_space_dict, dbf.trial_space_dict; materialize)
assemble(dlf::DiscreteLinform) = assemble(dlf.linform, dlf.test_space_dict)


function _spacedict_to_directproductspace(spacedict)
    xfactors = Vector{AbstractSpace}(undef, length(spacedict))
    for (p,x) in spacedict xfactors[p] = x end
    X = DirectProductSpace(xfactors)
end

function assemble(lform::LinForm, test_space_dict)
    X = _spacedict_to_directproductspace(test_space_dict)
    return assemble(lform, X)
end

scalartype(lf::LinForm) = scalartype(lf.terms...)
scalartype(lt::LinTerm) = scalartype(lt.coeff, lt.functional)

function assemble(lform::LinForm, X::DirectProductSpace;
    quadstrat=BEAST.defaultquadstrat)

    @assert !isempty(lform.terms)

    T = scalartype(lform, X)
    x = first(AbstractTrees.Leaves(X))
    spaceTimeBasis = isa(x, BEAST.SpaceTimeBasis)
    if spaceTimeBasis
        stagedtimestep = isa(x.time, BEAST.StagedTimeStep)
        if stagedtimestep
            stages = numstages(x.time)
            stagednumfunctions(X) = stages * numfunctions(X)
            U = NestedUnitRanges.nestedrange(spatialbasis(X), 1, stagednumfunctions)
        else
            U = NestedUnitRanges.nestedrange(spatialbasis(X), 1, numfunctions)
        end
    else 
        U = NestedUnitRanges.nestedrange(spatialbasis(X), 1, numfunctions)
    end
    
    N = Base.OneTo(tensordim(x,2))
    ax = _righthandside_axes(x, U, N)

    B = BlockArray{T}(undef, ax)
    fill!(B, 0)

    for t in lform.terms

        m = t.test_id
        x = X.factors[m]

        for op in reverse(t.test_ops) x = op[end](op[1:end-1]..., x) end
        b = assemble(t.functional, x; quadstrat)
        B[Block(m),Block(1)] += t.coeff * b
    end

    return B
end

function assemble(lf::LinForm, X::Space)
    # @assert length(lf.terms) == 1
    assemble(lf, BEAST.DirectProductSpace([X]))
end

struct SpaceTimeData{T} <: AbstractArray{Vector{T},1}
    data::Array{T,2}
end

Base.eltype(x::SpaceTimeData{T}) where {T} = Vector{T}
Base.size(x::SpaceTimeData) = (size(x.data)[1],)
Base.getindex(x::SpaceTimeData, i::Int) = x.data[i,:]

function td_assemble(lform::LinForm, test_space_dict)
    X = _spacedict_to_directproductspace(test_space_dict)
    return td_assemble(lform, X)
end

_righthandside_axes(x::SpaceTimeBasis, U, N) = (U,N,)
_righthandside_axes(x, U, N) = (U,)

td_assemble(lform::LinForm, X::DirectProductSpace) = assemble(lform, X)

function assemble(bilform::BilForm, test_space_dict, trial_space_dict;
    materialize=BEAST.assemble)

    X = _spacedict_to_directproductspace(test_space_dict)
    Y = _spacedict_to_directproductspace(trial_space_dict)

    return assemble(bilform, X, Y; materialize)
end

const _ARCHIVE_MISS = gensym(:archive_miss)

# Look up `key` in `archive`, first by identity (the cheap check), then by content.
# A hit on content is also stored under `key` so the next lookup of the same
# objects takes the fast path.
function _archive_get!(archive, key)
    z = get(archive, key, _ARCHIVE_MISS)
    z === _ARCHIVE_MISS || return z
    ck = ContentKey(key)
    ck === nothing && return _ARCHIVE_MISS
    z = get(archive, ck, _ARCHIVE_MISS)
    z === _ARCHIVE_MISS || (archive[key] = z)
    return z
end

function _archive_set!(archive, key, z)
    archive[key] = z
    ck = ContentKey(key)
    ck === nothing || (archive[ck] = z)
    return z
end

lift(a,I,J,U,V) = LiftedMaps.LiftedMap(a,I,J,U,V)
lift(a::ConvolutionOperators.AbstractConvOp ,I,J,U,V) =
    ConvolutionOperators.LiftedConvOp(a, U, V, I, J)


function assemble(bf::BilForm, X::DirectProductSpace, Y::DirectProductSpace,
    archive=Dict();
    materialize=BEAST.assemble, kwargs...)

    T = Int32
    @assert !isempty(bf.terms)

    Q = X.factors[1]
    while Q isa BEAST.DirectProductSpace
        Q = Q.factors[1]
    end
    spaceTimeBasis = isa(Q, BEAST.SpaceTimeBasis)

    if spaceTimeBasis
        if X[1] isa DirectProductSpace
            p = 1
        else
            p = [numstages(temporalbasis(ch)) for ch in X.factors]
        end
        lincombv = ConvolutionOperators.AbstractConvOp[]
    else
        p = 1
        lincombv = LinearMap[]
    end

    M = numfunctions.(spatialbasis(X).factors) .* p
    N = numfunctions.(spatialbasis(Y).factors) .* p

    MN = numfunctions(X)
    
    U = BlockArrays.blockedrange(M)
    V = BlockArrays.blockedrange(N)

    if !spaceTimeBasis
        U = NestedUnitRanges.nestedrange(X, 1, numfunctions)
        V = NestedUnitRanges.nestedrange(Y, 1, numfunctions)
    end

    for term in bf.terms

        x = X.factors[term.test_id]
        for op in reverse(term.test_ops)
            x = op[end](op[1:end-1]..., x)
        end

        y = Y.factors[term.trial_id]
        for op in reverse(term.trial_ops)
            y = op[end](op[1:end-1]..., y)
        end
        
        term.coeff == 0 && continue
        a = term.kernel
        z = if a isa BilForm
            assemble(a, x, y, archive; materialize, kwargs...)
        else
            z = _archive_get!(archive, (a,x,y))
            if z === _ARCHIVE_MISS && issymmetric(a)
                zt = _archive_get!(archive, (a,y,x))
                zt === _ARCHIVE_MISS || (z = transpose(zt))
            end
            if z === _ARCHIVE_MISS
                z = materialize(a, x, y; kwargs...)
                _archive_set!(archive, (a,x,y), z)
            end
            z
            # get!(archive, (a,x,y)) do
            #     if issymmetric(a) && haskey(archive, (a,y,x))
            #         @show "hello"
            #         return transpose(archive[(a,y,x)])
            #     end
            #     return materialize(a, x, y; kwargs...)
            # end
            # materialize(a, x, y; kwargs...)
        end
        # z = (a isa BilForm) ?
        #     assemble(a, x, y; materialize, kwargs...) :
        #     materialize(a, x, y; kwargs...)

        Smap = term.coeff * lift(z, Block(term.test_id), Block(term.trial_id), U, V)
        T = promote_type(T, eltype(Smap))
        push!(lincombv, Smap)
    end
    # @show length(archive)

    if spaceTimeBasis
        return sum(lincombv)
    else
        if length(lincombv) == 0
            return ZeroMap{T}(V,U)
        elseif length(lincombv) == 1
            return lincombv[1]
        else
            return LinearMaps.LinearCombination{T}(lincombv)
        end
    end
end

function assemble(bf::BilForm, X::Space, Y::Space)
    @assert length(bf.terms) == 1
    assemble(bf, BEAST.DirectProductSpace([X]), BEAST.DirectProductSpace([Y]))
end

function assemble(bf::BilForm, pairs::Pair...)
    dbf = discretise(bf, pairs...)
    assemble(dbf)
end

function assemble(bf::LinForm, pairs::Pair...)
    dbf = discretise(bf, pairs...)
    assemble(dbf)
end