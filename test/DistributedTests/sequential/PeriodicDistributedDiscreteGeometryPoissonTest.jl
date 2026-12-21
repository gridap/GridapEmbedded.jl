module PeriodicDistributedDiscreteGeometryPoissonTest
using PartitionedArrays
include("../PeriodicDistributedDiscreteGeometryPoissonTest.jl")
with_debug() do distribute
  # Local roots (default): requires enough ghost layers to contain the aggregates
  PeriodicDistributedDiscreteGeometryPoissonTest.main(distribute,(4,4),cells=(31,31),geometry=:circle)
  PeriodicDistributedDiscreteGeometryPoissonTest.main(distribute,(4,1),cells=(31,31),geometry=:remotes)
  # Remote roots: single ghost layer
  roots = PeriodicDistributedDiscreteGeometryPoissonTest.RemoteRoots()
  PeriodicDistributedDiscreteGeometryPoissonTest.main(distribute,(4,4);cells=(31,31),geometry=:circle,roots,ghost=1)
  PeriodicDistributedDiscreteGeometryPoissonTest.main(distribute,(4,1);cells=(31,31),geometry=:circle,roots,ghost=1)
  PeriodicDistributedDiscreteGeometryPoissonTest.main(distribute,(4,1);cells=(31,31),geometry=:remotes,roots,ghost=1)
end
end
