module DistributedDiscreteGeometryPoissonTestsSeq
using PartitionedArrays
include("../DistributedDiscreteGeometryPoissonTest.jl")
with_debug() do distribute
  # Local roots (default): requires enough ghost layers to contain the aggregates
  DistributedDiscreteGeometryPoissonTest.main(distribute,(2,2))
  DistributedDiscreteGeometryPoissonTest.main(distribute,(2,4),cells=(16,16),ghost=2)
  DistributedDiscreteGeometryPoissonTest.main(distribute,(4,1),cells=(24,24),geometry=:remotes)
  # Remote roots: single ghost layer
  roots = DistributedDiscreteGeometryPoissonTest.RemoteRoots()
  DistributedDiscreteGeometryPoissonTest.main(distribute,(2,2);roots)
  DistributedDiscreteGeometryPoissonTest.main(distribute,(4,1);cells=(12,12),geometry=:remotes,roots)
end
end
