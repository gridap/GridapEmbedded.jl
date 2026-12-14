module DistributedSubdomainLevelSetsTestsSeq
using PartitionedArrays
include("../SubdomainLevelSetsTests.jl")
with_debug() do distribute
  DistributedSubdomainLevelSetsTests.main(distribute,(2,2))
end
end
