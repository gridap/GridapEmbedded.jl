using MPI

# Run all groups, or pass group names to select individual MPI runs.
groups = isempty(ARGS) ? ["square", "flower", "band", "3d"] : ARGS
for group in groups
  nprocs = Dict("square" => 1, "flower" => 4, "band" => 7, "3d" => 4)[group]
  mpiexec() do cmd
    heap_hint = nprocs == 7 ? `--heap-size-hint=500M` : ``
    @time run(`$cmd -n $nprocs $(Base.julia_cmd()) --startup-file=no -O1 $heap_hint --project=$(dirname(Base.active_project())) $(joinpath(@__DIR__, "constraint_merging_ci.jl")) $group`)
  end
end
