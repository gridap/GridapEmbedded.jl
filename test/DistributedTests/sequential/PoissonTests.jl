module PoissonTestsSeq
using PartitionedArrays
include("../PoissonTests.jl")
with_debug() do distribute
    # Local roots (default): requires enough ghost layers to contain the aggregates
    PoissonTests.main(distribute,(2,2))
    PoissonTests.main(distribute,(1,4),cells=(4,8),ghost=2)
    PoissonTests.main(distribute,(2,4),cells=(8,8),ghost=3)
    PoissonTests.main(distribute,(2,4),cells=(16,16),ghost=2)
    PoissonTests.main(distribute,(4,1),cells=(24,24),geometry=:remotes)
    # Remote roots: single ghost layer
    roots = PoissonTests.RemoteRoots()
    PoissonTests.main(distribute,(2,2);roots)
    PoissonTests.main(distribute,(1,4);cells=(4,8),roots)
    PoissonTests.main(distribute,(2,4);cells=(8,8),roots)
    PoissonTests.main(distribute,(4,1);cells=(12,12),geometry=:remotes,roots)
end
end
