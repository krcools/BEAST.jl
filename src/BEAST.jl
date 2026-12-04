module BEAST

using GraphsColoring
using OhMyThreads
using ProgressMeter
using Distributed
using LinearAlgebra
using SharedArrays
using SparseArrays
using FillArrays
using BlockArrays
using ExtendableSparse

using ConvolutionOperators
using SauterSchwabQuadrature
using SauterSchwab3D
using FastGaussQuadrature
using LinearMaps
using LiftedMaps

#using TimerOutputs

using AbstractTrees
using NestedUnitRanges

using Infiltrator
using TestItems

import LinearAlgebra: cross, dot
import LinearAlgebra: ×, ⋅

import SharedArrays: sdata

export dot

export planewave
export RefSpace, numfunctions, coordtype, scalartype, assemblydata, geometry, refspace, valuetype
export lagrangecxd0, lagrangec0d1, duallagrangec0d1, lagrangec0d2, unitfunctioncxd0, unitfunctionc0d1
export duallagrangecxd0
export lagrangec0, lagrangecx
export lagdimension
export restrict
export raviartthomas, raowiltonglisson, positions
export brezzidouglasmarini
export brezzidouglasmarini3d
export nedelecd3d
export nedelecc3d
export portcells, rt_ports, getindex_rtg, subset

export StagedTimeStep, numstages
export subdsurface, subdBasis, assemblydata, refspace

export spatialbasis, temporalbasis
export ⊗, ∏
export timebasisc0d1
export timebasiscxd0
export timebasisdelta
export timebasisshiftedlagrange
export TimeBasisDeltaShifted
export ntrace
export strace
export ttrace
export HH3DSingleLayerTDBIO
export HH3DDoubleLayerTDBIO
export ∂n, grad
export HH3DHyperSingularFDBIO
export DirichletTrace
export HH3DMonopole, gradHH3DMonopole
export HH3DLinearPotential

export HH3DSingleLayerNear
export HH3DDoubleLayerNear
export HH3DDoubleLayerTransposedNear
export HH3DHyperSingularNear

export HH2DSingleLayerNear
export HH2DDoubleLayerNear
export HH2DDoubleLayerTransposedNear
export HH2DHyperSingularNear

export NitscheHH3
export MWSingleLayerTDIO
export MWDoubleLayerTDIO
export MWFarField3DTD
export MWFarField3D
export MWSingleLayer3D, MWHyperSingular, MWWeaklySingular
export MWDoubleLayer3D
export PlaneWaveMW
export dipolemw3d, DipoleMW
export TangTraceMW, CrossTraceMW
export curl
export gradient
export MWSingleLayerField3D
export SingleLayerTrace
export DoubleLayerRotatedMW3D, MWDoubleLayerRotatedFarField3D
export MWSingleLayerPotential3D

export VIEOperator
export VSIEOperator

export gmres
export @hilbertspace, @varform, @discretise
export solve
export convolve
export marchonintime
export RungeKuttaConvolutionQuadrature
export laplace_to_z, inverse_z_transform, real_inverse_z_transform
export butcher_tableau_radau_2stages
export butcher_tableau_radau_3stages
export creategaussian
export derive, integrate
export fouriertransform
export assemble
export Identity
export shapevals
export NCross
export quadrule, elements
export blockassembler
export localoperator
export localoperator2
export assemble
export facecurrents
export potential
export get_scatter_parameters
export quaddata
export quadraturebuffer

export DofInterpolate


export kernelvals
export integrand
export shapevals
export ScalarTrace
export PlaneWaveDirichlet
export PlaneWaveNeumann

struct NormalVector end
struct TangentVector end

using CompScienceMeshes
using Combinatorics
using FFTW
using SparseArrays

function convolve end

function progressbar(workload, verbose; color=:white, kwargs...)
    return Progress(
        workload; barglyphs=BarGlyphs("[=> ]"), color=color, enabled=verbose, kwargs...
    )
end

"""
    QuadRuleAction

Supertype for the values [`integrate!`](@ref) dispatches on to decide what to do
with a quadrature rule once it has picked one for a given pair of elements: apply
it right away ([`ApplyIntegrate`](@ref), [`ApplyIntegrateNonConforming`](@ref)),
or hand it back to the caller unevaluated ([`ReturnQRule`](@ref)).
"""
abstract type QuadRuleAction end

"""
    ApplyIntegrate(qbuffer)

The standard `action` for [`integrate!`](@ref): evaluate the quadrature rule into
the output buffer right away, from within the same method/branch that built it.
Doing so lets the choice of which `integrate!` method to run for that rule resolve
statically, instead of through a dynamic dispatch on the union of possible
rule types a given quadrature strategy can produce.

When `qbuffer` is supplied, Sauter-Schwab rules reuse that scratch storage for
vertex reordering. Assembly code should pass a worker-local buffer.
"""
struct ApplyIntegrate{B} <: QuadRuleAction
    qbuffer::B
end

"""
    ReturnQRule()

`action` for [`integrate!`](@ref) that returns the built quadrature rule instead
of evaluating it. Used for introspection and for testing.
"""
struct ReturnQRule <: QuadRuleAction end

"""
    ApplyIntegrateNonConforming(qbuffer)

Like [`ApplyIntegrate`](@ref), but for the non-conforming-mesh rules
(`NonConformingOverlapQRule`, `NonConformingTouchQRule`). Their own `integrate!`
methods are reached only after the generic dispatcher has already stripped the
test/trial `Space` down to local refspaces, so there is no full `Space` left to
pass through the `ApplyIntegrate` path.
"""
struct ApplyIntegrateNonConforming{B} <: QuadRuleAction
    qbuffer::B
end

include("utils/polynomial.jl")
include("utils/specialfns.jl")
include("utils/combinatorics.jl")
include("utils/linearspace.jl")
include("utils/zeromap.jl")
include("utils/rank1map.jl")
include("utils/lagpolys.jl")
include("utils/butchertableau.jl")
include("utils/variational.jl")
include("utils/contenthash.jl")

include("bases/global/globaldofs.jl")
include("bases/dofs/lagdofs.jl")

include("bases/localbasis.jl")
include("bases/local/interpolate.jl")

include("bases/local/laglocal.jl")
include("bases/local/rtlocal.jl")
include("bases/local/rt2local.jl")
include("bases/local/ndlocal.jl")
include("bases/local/nd2local.jl")
include("bases/local/bdmlocal.jl")
include("bases/local/ncrossbdmlocal.jl")
include("bases/local/ndlcclocal.jl")
include("bases/local/ndlcdlocal.jl")
include("bases/local/bdm3dlocal.jl")
include("bases/local/rtqlocal.jl")
include("bases/local/gwplocal.jl")
include("bases/local/gwpdivlocal.jl")


include("bases/basis.jl")
include("bases/lincomb.jl")
include("bases/trace.jl")
include("bases/restrict.jl")
include("bases/divergence.jl")
include("bases/global/lagglobal.jl")
include("bases/global/gwpglobal.jl")
include("bases/global/gwpdivglobal.jl")

include("bases/lagrange.jl")
include("bases/rtspace.jl")
include("bases/rt2space.jl")
include("bases/rtxspace.jl")
include("bases/bcspace.jl")
include("bases/ndspace.jl")
include("bases/nd2space.jl")
include("bases/bdmdiv.jl")
include("bases/ncrossbdmspace.jl")
include("bases/ndlccspace.jl")
include("bases/ndlcdspace.jl")
include("bases/dual3d.jl")
include("bases/bdm3dspace.jl")
include("bases/rtqspace.jl")


include("bases/subdbasis.jl")

include("bases/timebasis.jl")
include("bases/stagedtimestep.jl")
include("bases/tensorbasis.jl")

include("bases/composedbasis.jl")
include("bases/local/localcomposedbasis.jl")

include("coloring.jl")

include("operator.jl")

include("quadrature/strategies/quadstrat.jl")
include("quadrature/quadstrats.jl")
include("quadrature/doublenumqstrat.jl")
include("quadrature/doublenumsauterqstrat.jl")
include("quadrature/doublenumwiltonsauterqstrat.jl")
include("quadrature/doublenumwiltonbogaertqstrat.jl")
include("quadrature/selfsauterdnumotherwiseqstrat.jl")
include("quadrature/nonconformingintegralopqstrat.jl")
include("quadrature/commonfaceoverlappingedgeqstrat.jl")
include("quadrature/strategies/cfcvsautercewiltonpdnumqstrat.jl")
include("quadrature/strategies/testrefinestrialqstrat.jl")
include("quadrature/strategies/trialrefinestestqstrat.jl")
include("quadrature/strategies/nonconftestbaryrefoftrialqstrat.jl")
include("quadrature/strategies/timedomain/nothingqstrat.jl")
include("quadrature/quadraturebuffer.jl")


include("excitation.jl")
include("gridfunction.jl")
include("localop.jl")
include("operators/quasilocalops.jl")
include("multiplicativeop.jl")
include("identityop.jl")
include("integralop.jl")
include("dyadicop.jl")
include("interpolation.jl")
include("operators/projectors.jl")
include("operators/theta.jl")
include("operators/interpolators.jl")

include("quadrature/rules/momintegrals.jl")
include("quadrature/doublenumints.jl")
include("quadrature/singularityextractionints.jl")
include("quadrature/SauterSchwabQuadrature1D.jl")
include("quadrature/sauterschwabints.jl")
include("quadrature/nonconformingoverlapqrule.jl")
include("quadrature/nonconformingtouchqrule.jl")
include("quadrature/rules/testrefinestrialqrule.jl")
include("quadrature/rules/trialrefinestestqrule.jl")
include("quadrature/rules/testinbaryrefoftrialqrule.jl")
include("quadrature/tellesquadrature.jl")
include("quadrature/tellesints.jl")

include("postproc.jl")
include("postproc/segcurrents.jl")
include("postproc/farfield.jl")

include("timedomain/tdintegralop.jl")
include("timedomain/tdexcitation.jl")
include("timedomain/motlu.jl")
include("timedomain/tdtimeops.jl")
include("timedomain/rkcq.jl")
include("timedomain/zdomain.jl")
include("timedomain/td_symmetric_quadstrat.jl")

include("quadrature/strategies/timedomain/excitation/numspacenumtimeqstrat.jl")

include("quadrature/rules/timedomain/excitation/multiquadqrule.jl")
include("quadrature/rules/timedomain/excitation/singlequad2qrule.jl")

# Support for Maxwell equations
include("maxwell/mwexc.jl")
include("maxwell/mwops.jl")
include("maxwell/qlmwops.jl")

include("maxwell/nxdbllayer.jl")
include("maxwell/wiltonints.jl")
include("maxwell/sauterschwabints_bdm_rt.jl")
#include("maxwell/sauterschwabints_rt.jl")
#include("maxwell/sauterschwabints_bdm.jl")
include("maxwell/nitsche.jl")
include("maxwell/farfield.jl")
include("maxwell/spotential.jl")
include("maxwell/nearfield.jl")
include("maxwell/maxwell.jl")
include("maxwell/sourcefield.jl")

# Support for the Helmholtz equation
include("helmholtz3d/hh3dexc.jl")
include("helmholtz3d/hh3dops.jl")
include("helmholtz3d/nitsche.jl")
include("helmholtz3d/hh3dnear.jl")
include("helmholtz3d/hh3dfar.jl")
include("helmholtz3d/hh3d_sauterschwabqr.jl")
include("helmholtz3d/helmholtz3d.jl")
include("helmholtz3d/wiltonints.jl")

include("helmholtz2d/hh2dexc.jl")
include("helmholtz2d/hh2dops.jl")
include("helmholtz2d/hh2dnear.jl")
include("helmholtz2d/helmholtz2d.jl")

#suport for Volume Integral equation
include("volumeintegral/vie.jl")
include("volumeintegral/vieexc.jl")
include("volumeintegral/vieops.jl")
include("volumeintegral/farfield.jl")
include("volumeintegral/vsie.jl")
include("volumeintegral/vsieops.jl")
include("volumeintegral/sauterschwab_ints.jl")


include("decoupled/dpops.jl")
include("decoupled/potentials.jl")

include("helmholtz3d/timedomain/tdhh3dops.jl")
include("helmholtz3d/timedomain/tdhh3dexc.jl")
include("helmholtz3d/timedomain/tdhh3dpp.jl")

include("maxwell/timedomain/mwtdops.jl")
include("maxwell/timedomain/mwtdexc.jl")
include("maxwell/timedomain/tdfarfield.jl")


include("solvers/solver.jl")
include("solvers/lusolver.jl")
include("solvers/itsolver.jl")
include("solvers/gmres.jl")
include("solvers/lu.jl")
include("solvers/cholesky.jl")

include("utils/plotlyglue.jl")

include("composedoperators/composedoperator.jl")
include("composedoperators/displacementmesh.jl")
include("composedoperators/potentials.jl")
include("composedoperators/trace.jl")
include("composedoperators/analytic_excitation.jl")

const x̂ = point(1, 0, 0)
const ŷ = point(0, 1, 0)
const ẑ = point(0, 0, 1)
export x̂, ŷ, ẑ

const n = NormalVector()
export n

export TangentTrace
#const to = TimerOutput()

end # module
