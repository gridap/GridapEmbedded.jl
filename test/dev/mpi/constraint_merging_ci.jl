using MPI
using PartitionedArrays
using Test

include("../constraint_merging_distributed.jl")
import .DistributedAgFEM4P4estMeshes as Cases

MPI.Init()

group = only(ARGS)
cases, nprocs = if group == "square"
  ([(Cases.SquareWithCoarseCuts(), 4, 1, 1)], 1)
elseif group == "flower"
  ([(Cases.Flower(), 7, 2, 3)], 4)
elseif group == "band"
  ([(Cases.SinusoidalBand(), 4, 3, 2)], 7)
elseif group == "3d"
  ([(Cases.Popcorn(), 4, 1, 3), (Cases.QuarterTorus(), 4, 2, 3)], 4)
else
  error("Unknown test group: $group")
end

@assert MPI.Comm_size(MPI.COMM_WORLD) == nprocs

with_mpi() do distribute
  for (geometry, refinements, order, ghost_layers) in cases
    @testset "$(typeof(geometry)), order $order, $nprocs ranks" begin
      el2, eh1, h = Cases.run_single_test(distribute, geometry;
        num_parts=nprocs, initial_uniform_refs=refinements, order=order,
        problem=Cases.in_fe_space(order=order), num_ghost_layers=ghost_layers)
      @test el2 < 1e-8
      @test eh1 < 1e-8
      @test isfinite(h) && h > 0
    end
  end
end

MPI.Finalize()
