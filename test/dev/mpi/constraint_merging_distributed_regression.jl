using MPI
using PartitionedArrays
using Test

include("../constraint_merging_distributed.jl")
import .DistributedAgFEM4P4estMeshes as TestModule

MPI.Init()
@assert MPI.Comm_size(MPI.COMM_WORLD) == 4

el2, eh1, h = with_mpi() do distribute
  TestModule.run_single_test(distribute, TestModule.Popcorn();
    num_parts=4, initial_uniform_refs=5, order=1,
    problem=TestModule.in_fe_space(order=1), write_solution=false,
    num_ghost_layers=3)
end

@test el2 < 1e-8
@test eh1 < 1e-8
@test isfinite(h) && h > 0
MPI.Finalize()
