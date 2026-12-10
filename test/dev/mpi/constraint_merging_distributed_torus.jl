using MPI
using PartitionedArrays

include("../constraint_merging_distributed.jl")
import .DistributedAgFEM4P4estMeshes as TestModule

if !MPI.Initialized()
  MPI.Init()
end

# Quarter of a torus (axis: vertical cube edge at x=y=-1) with Dirichlet BCs
# on its intersection with the faces x=-1 and y=-1 of the background cube.
el2, eh1, h = with_mpi() do distribute
  TestModule.run_single_test(distribute,
                             TestModule.QuarterTorus(),
                             num_parts=4,
                             initial_uniform_refs=4,
                             order=1,
                             problem=TestModule.in_fe_space(order=1),
                             write_solution=true,
                             num_ghost_layers=4)
end

MPI.Finalize()
