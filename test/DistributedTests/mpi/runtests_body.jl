module MPITestsBody

using PartitionedArrays
const PArrays = PartitionedArrays
using MPI

include("../PoissonTests.jl")
include("../AggregatesTests.jl")
include("../DistributedDiscreteGeometryPoissonTest.jl")
include("../DistributedLSDiscreteGeometryPoissonTest.jl")
include("../PeriodicDistributedDiscreteGeometryPoissonTest.jl")
include("../GeometricalDifferentiationTests.jl")
include("../SubdomainLevelSetsTests.jl")

if ! MPI.Initialized()
  MPI.Init()
end

function all_tests(distribute,parts)
  ranks = distribute(LinearIndices((prod(parts),)))

  t = PArrays.PTimer(ranks,verbose=true)
  PArrays.tic!(t)

  remote_roots = PoissonTests.RemoteRoots()
  PoissonTests.main(distribute,parts)
  PoissonTests.main(distribute,parts,cells=(16,16),ghost=2)
  PoissonTests.main(distribute,(prod(parts),1),cells=(24,24),geometry=:remotes)
  PoissonTests.main(distribute,parts,roots=remote_roots)
  PoissonTests.main(distribute,(prod(parts),1),cells=(12,12),geometry=:remotes,roots=remote_roots)
  PArrays.toc!(t,"Poisson")

  PArrays.tic!(t)
  DistributedDiscreteGeometryPoissonTest.main(distribute,parts)
  DistributedDiscreteGeometryPoissonTest.main(distribute,(prod(parts),1),cells=(24,24),geometry=:remotes)
  DistributedDiscreteGeometryPoissonTest.main(distribute,parts,roots=remote_roots)
  DistributedDiscreteGeometryPoissonTest.main(distribute,(prod(parts),1),cells=(12,12),geometry=:remotes,roots=remote_roots)
  PArrays.toc!(t,"DistributedDiscreteGeometryPoisson")

  PArrays.tic!(t)
  DistributedLSDiscreteGeometryPoissonTest.main(distribute,parts,cells=(21,21))
  DistributedLSDiscreteGeometryPoissonTest.main(distribute,parts,cells=(21,21),roots=remote_roots)
  PArrays.toc!(t,"DistributedLSDiscreteGeometryPoissonTest")

  PArrays.tic!(t)
  DistributedSubdomainLevelSetsTests.main(distribute,parts)
  PArrays.toc!(t,"DistributedSubdomainLevelSets")

  PArrays.tic!(t)
  PeriodicDistributedDiscreteGeometryPoissonTest.main(distribute,parts,cells=(31,31),geometry=:circle)
  PeriodicDistributedDiscreteGeometryPoissonTest.main(distribute,(prod(parts),1),cells=(31,31),geometry=:remotes)
  PeriodicDistributedDiscreteGeometryPoissonTest.main(distribute,parts,cells=(31,31),geometry=:circle,roots=remote_roots,ghost=1)
  PeriodicDistributedDiscreteGeometryPoissonTest.main(distribute,(prod(parts),1),cells=(31,31),geometry=:circle,roots=remote_roots,ghost=1)
  PArrays.toc!(t,"PeriodicDistributedDiscreteGeometryPoisson")

  if prod(parts) == 4
    DistributedAggregatesTests.main(distribute,parts)
    DistributedGeometricalDifferentitationTests.main(distribute,4)
  end
  PArrays.toc!(t,"Aggregates")

  display(t)
end

if MPI.Comm_size(MPI.COMM_WORLD) == 4
  with_mpi() do distribute
    all_tests(distribute,(2,2))
  end
elseif MPI.Comm_size(MPI.COMM_WORLD) == 1
  with_mpi() do distribute
    all_tests(distribute,(1,1))
  end
else
  MPI.Abort(MPI.COMM_WORLD,0)
end

end #module
