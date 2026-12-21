
struct LocalRoots end
struct RemoteRoots end

"""
    struct DistributedAggregationStrategy{A,B}
      strategy::A
      roots::B
    end

    DistributedAggregationStrategy(strategy,roots=LocalRoots())

Distributed aggregation strategy, given by 

- `strategy`: a serial aggregation strategy, e.g. `AggregateCutCellsByThreshold`.
- `roots`: where the root of a cell can be, with respect to the local portion of the 
  background model of the processors sharing the cell. Either

  - `LocalRoots()`: the serial aggregation is run on each processor (including its ghost 
    cells), then the optimal root of each cut cell is selected among the candidates found 
    by the processors sharing the cell. It never looks for roots outside the local portion 
    of the background model, so the model needs enough ghost layers to contain the 
    aggregates. The cells are re-partitioned: each cell is owned by the processor owning 
    its root, and keeps a layer of ghost cells around it.

  - `RemoteRoots()`: the aggregates are propagated across processors, then the root cells 
    that are not in the local portion of the background model are fetched from their 
    owner and appended to it as (isolated) ghost cells. It works with a single ghost 
    layer, but only for conforming background models. The ownership of the cells is 
    preserved.
"""
struct DistributedAggregationStrategy{A,B}
  strategy::A
  roots::B
end

function DistributedAggregationStrategy(strategy)
  DistributedAggregationStrategy(strategy,LocalRoots())
end

"""
    bgmodel, cutgeo, aggregates = aggregate(strategy,cutgeo::DistributedEmbeddedDiscretization,args...)

Returns a new background model, the embedded discretization on it, and the root of each 
local cell (in local ids of the new model, zero when the cell has no local root).

A serial `strategy` is wrapped into a `DistributedAggregationStrategy` with default options.
"""
function aggregate(strategy, cutgeo::DistributedEmbeddedDiscretization, args...)
  aggregate(DistributedAggregationStrategy(strategy),cutgeo,args...)
end

function aggregate(
  strategy::DistributedAggregationStrategy,cutgeo::DistributedEmbeddedDiscretization,args...
)
  @notimplemented
end

###########################################################################################
###########################################################################################
###########################################################################################
###########################################################################################
# LocalRoots

function aggregate(
  strategy::DistributedAggregationStrategy{A,LocalRoots},
  cutgeo::DistributedEmbeddedDiscretization,
  in_or_out::Integer = IN
) where A
  aggregate(strategy,cutgeo,get_geometry(cutgeo),in_or_out)
end

function aggregate(
  strategy::DistributedAggregationStrategy{A,LocalRoots},
  cutgeo::DistributedEmbeddedDiscretization,
  geo,
  in_or_out::Integer = IN
) where A
  bgmodel = get_background_model(cutgeo)
  cell_gids = get_cell_gids(bgmodel)
  cell_indices = partition(cell_gids)

  # Root candidates: serial aggregation on each processor
  lcell_to_lroot, lcell_to_groot, lcell_to_value = map(
    local_views(cutgeo),_local_geometries(geo,cutgeo),cell_indices
  ) do cutgeo, geo, cell_indices
    aggregate(strategy.strategy,cutgeo,geo,local_to_global(cell_indices),in_or_out)
  end |> tuple_of_arrays

  # Each cell is owned by the processor owning its root
  lcell_to_owner = map(cell_indices,lcell_to_lroot) do cell_indices, lcell_to_lroot
    lcell_to_owner = collect(Int32,local_to_owner(cell_indices))
    for (lcell,lroot) in enumerate(lcell_to_lroot)
      if !iszero(lroot)
        lcell_to_owner[lcell] = lcell_to_owner[lroot]
      end
    end
    lcell_to_owner
  end

  # Select the optimal roots, and re-partition the cells accordingly
  find_optimal_roots!(lcell_to_groot,lcell_to_value,lcell_to_owner,cell_indices)
  agg_cell_indices = map(cell_indices,lcell_to_owner) do cell_indices, lcell_to_owner
    LocalIndices(
      global_length(cell_indices),part_id(cell_indices),
      collect(Int,local_to_global(cell_indices)),lcell_to_owner
    )
  end
  _check_local_roots(
    bgmodel,cutgeo,_local_geometries(geo,cutgeo),cell_indices,agg_cell_indices,lcell_to_groot
  )

  agg_bgmodel = DistributedDiscreteModel(local_views(bgmodel),PRange(agg_cell_indices))
  agg_cutgeo = DistributedEmbeddedDiscretization(local_views(cutgeo),agg_bgmodel)
  aggregates = _local_aggregates(lcell_to_groot,get_cell_gids(agg_bgmodel))

  return agg_bgmodel, agg_cutgeo, aggregates
end

_local_geometries(geo,cutgeo) = map(c -> geo,local_views(cutgeo))
_local_geometries(geo::DistributedDiscreteGeometry,cutgeo) = local_views(geo)

# Bring the root candidates of each cell to its owner, select the optimal one (i.e. the 
# one with minimum value) and send it back to the ghosts. Modifies the three input arrays, 
# that become consistent.
function find_optimal_roots!(lcell_to_root,lcell_to_value,lcell_to_owner,cell_indices)
  # Bring all root candidates to the owner of the cut cell
  roots_cache = PartitionedArrays.p_vector_cache(lcell_to_root,cell_indices)
  values_cache = PartitionedArrays.p_vector_cache(lcell_to_value,cell_indices)
  owners_cache = PartitionedArrays.p_vector_cache(lcell_to_owner,cell_indices)
  t1 = _exchange_ghost_to_owner!(lcell_to_root,roots_cache)
  t2 = _exchange_ghost_to_owner!(lcell_to_value,values_cache)
  t3 = _exchange_ghost_to_owner!(lcell_to_owner,owners_cache)
  wait(t1); wait(t2); wait(t3)

  # Select the optimal root for each owned cut cell
  map(
    lcell_to_root,lcell_to_value,lcell_to_owner,roots_cache,values_cache,owners_cache
  ) do lcell_to_root, lcell_to_value, lcell_to_owner, roots_cache, values_cache, owners_cache
    lids_rcv = roots_cache.local_indices_rcv
    roots_rcv = roots_cache.buffer_rcv
    values_rcv = values_cache.buffer_rcv
    owners_rcv = owners_cache.buffer_rcv
    for k in eachindex(roots_cache.neighbors_rcv)
      for (lcell,root,value,owner) in zip(lids_rcv[k],roots_rcv[k],values_rcv[k],owners_rcv[k])
        if lcell_to_value[lcell] > value
          lcell_to_root[lcell] = root
          lcell_to_value[lcell] = value
          lcell_to_owner[lcell] = owner
        end
      end
    end
  end

  # Scatter the optimal roots
  t1 = consistent!(PVector(lcell_to_root,cell_indices,roots_cache))
  t2 = consistent!(PVector(lcell_to_value,cell_indices,values_cache))
  t3 = consistent!(PVector(lcell_to_owner,cell_indices,owners_cache))
  wait(t1); wait(t2); wait(t3)

  return lcell_to_root, lcell_to_value, lcell_to_owner
end

# Sends the ghost values to their owners, without touching the owned values. The received 
# values are left in the buffers of the cache.
function _exchange_ghost_to_owner!(vector_partition,cache)
  buffer_snd = map(vector_partition,cache) do values, cache
    local_indices_snd = cache.local_indices_snd
    for (p,lid) in enumerate(local_indices_snd.data)
      cache.buffer_snd.data[p] = values[lid]
    end
    cache.buffer_snd
  end
  neighbors_snd, neighbors_rcv, buffer_rcv = map(cache) do cache
    cache.neighbors_snd, cache.neighbors_rcv, cache.buffer_rcv
  end |> tuple_of_arrays
  graph = ExchangeGraph(neighbors_snd,neighbors_rcv)
  exchange!(buffer_rcv,buffer_snd,graph)
end

# Checks that the local portions of the background model contain the aggregates, i.e. 
# that there are enough ghost layers. In the new partition, we need
#   - every cut cell to have a root,
#   - every cell to be local to its owner (the owner of its root),
#   - every owned cell to have all its neighbors in the local portion of the model.
function _check_local_roots(
  bgmodel,cutgeo,geos,cell_indices,agg_cell_indices,lcell_to_groot
)
  msg(reason) = """\n
  The local portions of the background model do not contain the aggregates: $reason.
  Increase the number of ghost layers of the background model, or use `RemoteRoots()` 
  instead, i.e.

    aggregate(DistributedAggregationStrategy(strategy,RemoteRoots()),cutgeo,args...)
  """
  function all_parts(f,args...)
    PartitionedArrays.getany(reduction(&,map(f,args...);init=true,destination=:all))
  end

  lcell_to_inoutcut = map(compute_bgcell_to_inoutcut,local_views(cutgeo),geos)
  all_aggregated = all_parts(
    cell_indices,lcell_to_inoutcut,lcell_to_groot
  ) do cell_indices, lcell_to_inoutcut, lcell_to_groot
    all(own_to_local(cell_indices)) do lcell
      lcell_to_inoutcut[lcell] != CUT || !iszero(lcell_to_groot[lcell])
    end
  end
  @assert all_aggregated msg("there are cut cells without a local root")

  n_own_cells = reduce(+,map(own_length,agg_cell_indices);init=0)
  n_cells = PartitionedArrays.getany(map(global_length,agg_cell_indices))
  @assert n_own_cells == n_cells msg("there are cells that are not local to the owner of their root")

  # Compare the number of neighbors of the owned cells before and after the re-partition. 
  # The former is complete, as long as the original model has one ghost layer.
  cell_graphs = map(GridapDistributed.compute_cell_graph,local_views(bgmodel))
  lcell_to_nnbors = map(cell_graphs) do graph
    Int32[ length(nzrange(graph,lcell)) for lcell in 1:size(graph,2) ]
  end
  lcell_to_nnbors_ref = map(copy,lcell_to_nnbors)
  consistent!(PVector(lcell_to_nnbors_ref,cell_indices)) |> wait
  has_ghost_layer = all_parts(
    agg_cell_indices,lcell_to_nnbors,lcell_to_nnbors_ref
  ) do agg_cell_indices, lcell_to_nnbors, lcell_to_nnbors_ref
    all(lcell -> lcell_to_nnbors[lcell] == lcell_to_nnbors_ref[lcell],own_to_local(agg_cell_indices))
  end
  @assert has_ghost_layer msg("there are aggregates touching the boundary of the local portion of their owner")

  nothing
end

###########################################################################################
###########################################################################################
###########################################################################################
###########################################################################################
# RemoteRoots

function aggregate(
  strategy::DistributedAggregationStrategy{A,RemoteRoots},
  cutgeo::DistributedEmbeddedDiscretization,
  args...
) where A
  aggregates, aggregate_owner = distributed_aggregate(strategy.strategy,cutgeo,args...)
  bgmodel = get_background_model(cutgeo)
  if has_remote_aggregation(bgmodel,aggregates)
    bgmodel = add_remote_aggregates(bgmodel,aggregates,aggregate_owner)
    cutgeo = change_bgmodel(cutgeo,bgmodel)
    aggregates = change_bgmodel(aggregates,get_cell_gids(bgmodel))
  end
  laggregates = _local_aggregates(aggregates,get_cell_gids(bgmodel))
  return bgmodel, cutgeo, laggregates
end

function distributed_aggregate(
  strategy::AggregateCutCellsByThreshold,
  cut::DistributedEmbeddedDiscretization,
  in_or_out=IN
)
  geo = get_geometry(cut)
  distributed_aggregate(strategy,cut,geo,in_or_out)
end

function distributed_aggregate(
  strategy::AggregateCutCellsByThreshold,
  cut::DistributedEmbeddedDiscretization,
  geo::CSG.Geometry,
  in_or_out=IN
)
  bgmodel = get_background_model(cut)
  facet_to_inoutcut = compute_bgfacet_to_inoutcut(bgmodel,geo)
  _distributed_aggregate_by_threshold(strategy.threshold,cut,geo,in_or_out,facet_to_inoutcut)
end

function _distributed_aggregate_by_threshold(threshold,cutgeo,geo,loc,facet_to_inoutcut)
  @assert loc in (IN,OUT)

  cutinorout = loc == IN ? (CUT_IN,IN) : (CUT_OUT,OUT)
  trian = Triangulation(cutgeo,cutinorout,geo)
  model = get_background_model(cutgeo)
  bgtrian = get_triangulation(model)
  cell_to_cut_meas = map(_get_cell_measure,local_views(trian),local_views(bgtrian))
  cell_to_meas = map(get_cell_measure,local_views(bgtrian))
  cell_to_unit_cut_meas = map(cell_to_cut_meas,cell_to_meas) do c_to_cm,c_to_m
    lazy_map(/,c_to_cm,c_to_m)
  end

  cell_to_inoutcut = compute_bgcell_to_inoutcut(cutgeo,geo)

  cell_to_coords = map(get_cell_coordinates,local_views(model))
  topo = get_grid_topology(model)
  D = num_cell_dims(model)
  cell_to_faces = map(t->get_faces(t,D,D-1),local_views(topo))
  face_to_cells = map(t->get_faces(t,D-1,D),local_views(topo))
  gids = get_cell_gids(model)

  _distributed_aggregate_by_threshold_barrier(
    threshold,cell_to_unit_cut_meas,facet_to_inoutcut,cell_to_inoutcut,
    loc,cell_to_coords,cell_to_faces,face_to_cells,gids
  )
end

function _distributed_aggregate_by_threshold_barrier(
  threshold,cell_to_unit_cut_meas,facet_to_inoutcut,cell_to_inoutcut,
  loc,cell_to_coords,cell_to_faces,face_to_cells,gids
)
  cell_to_root_centroid = map(cell_to_coords) do cell_to_coords
    map(i->sum(i)/length(i),cell_to_coords)
  end
  pv_root_centroid = PVector(cell_to_root_centroid,partition(gids))
  t_rc = consistent!(pv_root_centroid)

  ocell_to_touched = map(cell_to_unit_cut_meas) do c_to_m
    map(≥,c_to_m,Fill(threshold,length(c_to_m)))
  end
  cell_to_touched = _add_ghost_values(ocell_to_touched,gids)
  pv_touched = PVector(cell_to_touched,partition(gids))

  n_cells = map(length,cell_to_touched)
  touched_cells = map(findall,cell_to_touched)

  cell_to_cellin = map(n->zeros(Int32,n),n_cells)
  map(cell_to_cellin,touched_cells,local_to_global(gids)) do c_to_ci,cells,l_to_g
    gcells = lazy_map(Reindex(l_to_g),cells)
    c_to_ci[cells] = gcells
  end
  pv_cellin = PVector(cell_to_cellin,partition(gids))

  cell_to_neig = map(n->zeros(Int32,n),n_cells)
  cell_to_root_part = map(collect,local_to_owner(gids))
  pv_neig = PVector(cell_to_neig,partition(gids))
  pv_root_part = PVector(cell_to_root_part,partition(gids))

  wait(t_rc)
  c1 = map(array_cache,cell_to_faces)
  c2 = map(array_cache,face_to_cells)

  max_iters = 20
  for iter in 1:max_iters
    all_aggregated = _aggregate_one_step!(
      c1,c2,gids,
      cell_to_inoutcut,
      cell_to_touched,
      cell_to_neig,
      cell_to_cellin,
      cell_to_root_centroid,
      cell_to_root_part,
      cell_to_faces,
      face_to_cells,
      facet_to_inoutcut,
      loc
    )

    tt  = consistent!(pv_touched)
    tn  = consistent!(pv_neig)
    tci = consistent!(pv_cellin)
    trc = consistent!(pv_root_centroid)
    trp = consistent!(pv_root_part)
    reduction!(&,all_aggregated,all_aggregated,destination=:all)
    wait(tt); wait(tn); wait(tci); wait(trc); wait(trp);

    if PartitionedArrays.getany(all_aggregated)
      break
    end
  end

  return cell_to_cellin, cell_to_root_part, cell_to_neig
end

function _aggregate_one_step!(c1,c2,gids::PRange,
  cell_to_inoutcut,
  cell_to_touched,
  cell_to_neig,
  cell_to_cellin,
  cell_to_root_centroid,
  cell_to_root_part,
  cell_to_faces,
  face_to_cells,
  facet_to_inoutcut,
  loc)

  map(c1,c2,own_to_local(gids),
    cell_to_inoutcut,
    cell_to_touched,
    cell_to_neig,
    cell_to_cellin,
    cell_to_root_centroid,
    cell_to_root_part,
    local_to_global(gids),
    cell_to_faces,
    face_to_cells,
    facet_to_inoutcut) do c1,c2,own_cells,
        cell_to_inoutcut,
        cell_to_touched,
        cell_to_neig,
        cell_to_cellin,
        cell_to_root_centroid,
        cell_to_root_part,
        cell_to_gcell,
        cell_to_faces,
        face_to_cells,
        facet_to_inoutcut

    _aggregate_one_step!(
      c1,c2,own_cells,
      cell_to_inoutcut,
      cell_to_touched,
      cell_to_neig,
      cell_to_cellin,
      cell_to_root_centroid,
      cell_to_root_part,
      cell_to_gcell,
      cell_to_faces,
      face_to_cells,
      facet_to_inoutcut,
      loc)
  end
end

function _aggregate_one_step!(
  c1,c2,own_cells,
  cell_to_inoutcut,
  cell_to_touched,
  cell_to_neig,
  cell_to_cellin,
  cell_to_root_centroid,
  cell_to_root_part,
  cell_to_gcell,
  cell_to_faces,
  face_to_cells,
  facet_to_inoutcut,
  loc)

  all_aggregated = true
  for cell in own_cells
    if ! cell_to_touched[cell] && cell_to_inoutcut[cell] == CUT
      neigh_cell = _find_best_neighbor_from_centroid_distance(
        c1,c2,cell,
        cell_to_faces,
        face_to_cells,
        cell_to_touched,
        cell_to_root_centroid,
        facet_to_inoutcut,
        loc)
      if neigh_cell > 0
        cellin = cell_to_cellin[neigh_cell]
        centroid = cell_to_root_centroid[neigh_cell]
        part = cell_to_root_part[neigh_cell]
        neigh_gcell = cell_to_gcell[neigh_cell]

        cell_to_neig[cell] = neigh_gcell
        cell_to_cellin[cell] = cellin
        cell_to_root_centroid[cell] = centroid
        cell_to_root_part[cell] = part
      else
        all_aggregated = false
      end
    end
  end
  _touch_aggregated_cells!(cell_to_touched,cell_to_cellin)
  all_aggregated
end

function _find_best_neighbor_from_centroid_distance(
  c1,c2,cell,
  cell_to_faces,
  face_to_cells,
  cell_to_touched,
  cell_to_root_centroid,
  facet_to_inoutcut,
  loc
)
  faces = getindex!(c1,cell_to_faces,cell)
  dmin = Inf
  T = eltype(eltype(face_to_cells))
  best_neigh_cell = zero(T)
  for face in faces
    inoutcut = facet_to_inoutcut[face]
    if  inoutcut != CUT && inoutcut != loc
      continue
    end
    neigh_cells = getindex!(c2,face_to_cells,face)
    for neigh_cell in neigh_cells
      if neigh_cell != cell && cell_to_touched[neigh_cell]
        p = cell_to_root_centroid[neigh_cell]
        q = cell_to_root_centroid[cell]
        d = norm(p-q)
        if (1.0+1.0e-9)*d < dmin
          dmin = d
          best_neigh_cell = neigh_cell
        end
      end
    end
  end
  return best_neigh_cell
end

function _add_ghost_values(own_v,gids::PRange)
  lens = map(length,local_views(gids))
  eltypes = map(eltype,own_v)
  local_v = map(zeros,eltypes,lens)
  map(local_v,own_v,own_to_local(gids)) do l,o,o_to_l
    l[o_to_l] = o
  end
  PVector(local_v,partition(gids)) |> consistent! |> wait
  return local_v
end

function _get_cell_measure(trian1::Triangulation,trian2::Triangulation)
  if num_cells(trian1) == 0
    Fill(0.0,num_cells(trian2))
  else
    get_cell_measure(trian1,trian2)
  end
end

function add_remote_cells(model::DistributedDiscreteModel,remote_cells,remote_parts)
  D = num_cell_dims(model)
  gids = get_cell_gids(model)

  # Send the gids of the remote cells to their owners
  graph = ExchangeGraph(remote_parts)
  rcv_gids = allocate_exchange(remote_cells,graph)
  exchange!(rcv_gids,remote_cells,graph) |> wait

  # Gather the data of the requested cells, and send it back
  snd_coords, snd_entities = map(
    local_views(model),global_to_local(gids),rcv_gids
  ) do model, gid_to_lid, nbor_to_gids
    nbor_to_cells = JaggedArray(gid_to_lid[nbor_to_gids.data],nbor_to_gids.ptrs)
    _gather_cell_coordinates(model,nbor_to_cells), _gather_cell_entities(model,nbor_to_cells)
  end |> tuple_of_arrays

  rgraph = reverse(graph)
  rcv_coords = allocate_exchange(snd_coords,rgraph)
  rcv_entities = allocate_exchange(snd_entities,rgraph)
  t1 = exchange!(rcv_coords,snd_coords,rgraph)
  t2 = exchange!(rcv_entities,snd_entities,rgraph)
  wait(t1); wait(t2)

  # Append the remote cells
  _models = map(local_views(model),rcv_coords) do model, rcv_coords
    _append_isolated_cells(model,rcv_coords.data)
  end

  # Global vertex ids, that tell which vertices of the remote cells are repeated
  agids = add_remote_ids(gids,remote_cells,remote_parts)
  vertex_gids = get_face_gids(DistributedDiscreteModel(_models,agids),0)

  # Merge the repeated vertices, fill the face labeling
  models = map(
    local_views(model),_models,local_views(vertex_gids),rcv_entities
  ) do model, _model, vertex_ids, rcv_entities
    topo = _merge_vertices(get_grid_topology(_model),vertex_ids)
    labels = _append_face_labeling(get_face_labeling(model),topo,rcv_entities.data)
    UnstructuredDiscreteModel(get_grid(_model),topo,labels)
  end
  return DistributedDiscreteModel(models,agids)
end

# Node coordinates of the cells requested by each neighbor
function _gather_cell_coordinates(model::DiscreteModel,nbor_to_cells::JaggedArray)
  cell_to_coords = get_cell_coordinates(model)
  _gather_cell_values(cell_to_coords,nbor_to_cells)
end

# Entities of the faces of the cells requested by each neighbor. For each cell, we send
# the entities of its vertices, then of its edges, ..., then of the cell itself.
function _gather_cell_entities(model::DiscreteModel,nbor_to_cells::JaggedArray)
  D = num_cell_dims(model)
  topo, labels = get_grid_topology(model), get_face_labeling(model)
  d_to_cell_to_entities = map(0:D) do d
    lazy_map(Broadcasting(Reindex(get_face_entity(labels,d))),get_faces(topo,D,d))
  end
  cell_to_entities = lazy_map(vcat,d_to_cell_to_entities...)
  _gather_cell_values(cell_to_entities,nbor_to_cells)
end

# For each neighbor, the concatenation of the values of its cells.
function _gather_cell_values(cell_to_values,nbor_to_cells::JaggedArray)
  data = eltype(eltype(cell_to_values))[]
  ptrs = ones(Int32,length(nbor_to_cells)+1)
  cache = array_cache(cell_to_values)
  for (nbor,cells) in enumerate(nbor_to_cells)
    for cell in cells
      append!(data,getindex!(cache,cell_to_values,cell))
    end
    ptrs[nbor+1] = length(data)+1
  end
  JaggedArray(data,ptrs)
end

# Appends cells that do not share any vertex with the model, given the coordinates of
# their nodes. The cells are appended to the grid and to the topology separately: we
# cannot regenerate the topology from the grid, since that would lose the periodicity of
# the model (where several nodes of the grid are the same vertex of the topology).
# Only for first-order grids with a single cell type. The face labeling is left empty.
function _append_isolated_cells(model::DiscreteModel,rcoords::AbstractVector{<:Point})
  D = num_cell_dims(model)
  grid, topo = UnstructuredGrid(get_grid(model)), get_grid_topology(model)
  n = num_nodes(only(get_reffes(grid)))
  nremotes = div(length(rcoords),n)

  function append_cells(cell_to_ids,coords)
    cell_to_ids = Table(cell_to_ids)
    T = eltype(cell_to_ids.data)
    rcell_to_ids = Table(collect(T,length(coords) .+ (1:n*nremotes)),collect(Int32,1:n:n*nremotes+1))
    append_tables_globally(cell_to_ids,rcell_to_ids), vcat(coords,rcoords)
  end

  cell_types = vcat(get_cell_type(grid),ones(eltype(get_cell_type(grid)),nremotes))
  cell_nodes, node_coords = append_cells(get_cell_node_ids(grid),get_node_coordinates(grid))
  cell_vertices, vertex_coords = append_cells(get_faces(topo,D,0),get_vertex_coordinates(topo))

  agrid = UnstructuredGrid(node_coords,cell_nodes,get_reffes(grid),cell_types)
  atopo = UnstructuredGridTopology(vertex_coords,cell_vertices,cell_types,get_polytopes(topo))
  UnstructuredDiscreteModel(agrid,atopo,FaceLabeling(atopo))
end

# Merges the vertices that share a global id (the first one is kept). This glues the
# appended cells that share vertices. It has to be done in the topology, not in the grid.
function _merge_vertices(topo::GridTopology,vertex_ids)
  D = num_cell_dims(topo)
  l_to_g = local_to_global(vertex_ids)
  n_global, n_local = length(global_to_local(vertex_ids)), length(l_to_g)
  g_to_l = VectorFromDict(reverse(l_to_g),reverse(1:n_local),n_global)
  lnew_to_l = findall(map(==,g_to_l[l_to_g],1:n_local))
  g_to_lnew = VectorFromDict(reverse(l_to_g[lnew_to_l]),reverse(1:length(lnew_to_l)),n_global)
  l_to_lnew = g_to_lnew[l_to_g]

  cell_vertices = Table(get_faces(topo,D,0))
  cell_vertices = Table(collect(Int32,l_to_lnew[cell_vertices.data]),cell_vertices.ptrs)
  vertex_coords = get_vertex_coordinates(topo)[lnew_to_l]
  UnstructuredGridTopology(vertex_coords,cell_vertices,get_cell_type(topo),get_polytopes(topo))
end

# Face labeling of the appended topology: the faces of the old topology keep their ids and
# entities; the faces of the appended cells take the entities received from their owner
# (see `_gather_cell_entities` for the order).
function _append_face_labeling(labels::FaceLabeling,topo::GridTopology,rcv_entities)
  D = num_cell_dims(topo)
  d_to_cell_to_faces = [ get_faces(topo,D,d) for d in 0:D ]
  d_to_face_to_entity = map(0:D) do d
    face_to_entity = fill(Int32(UNSET),num_faces(topo,d))
    old_face_to_entity = get_face_entity(labels,d)
    face_to_entity[1:length(old_face_to_entity)] = old_face_to_entity
    face_to_entity
  end

  k = 0
  nold = num_faces(labels,D)
  for cell in (nold+1):num_faces(topo,D), d in 0:D
    for face in d_to_cell_to_faces[d+1][cell]
      d_to_face_to_entity[d+1][face] = rcv_entities[k += 1]
    end
  end
  @assert k == length(rcv_entities)

  FaceLabeling(d_to_face_to_entity,labels.tag_to_entities,labels.tag_to_name)
end

function add_remote_aggregates(model::DistributedDiscreteModel,aggregates,aggregate_owner)
  gids = get_cell_gids(model)
  remote_cells,remote_parts = _extract_remote_cells(gids,aggregates,aggregate_owner)
  remote_cells,remote_parts = _group_remote_ids(remote_cells,remote_parts)
  add_remote_cells(model,remote_cells,remote_parts)
end

function _extract_remote_cells(gids::PRange,aggregates,aggregate_owner)
  remote_aggids = map(aggregates,global_to_local(gids)) do agg,g_to_l
    ids = findall(agg) do i
      !iszero(i) && iszero(g_to_l[i])
    end
    unique(Reindex(agg),ids)
  end

  remote_cells = map(aggregates,remote_aggids) do agg,ids
    map(Reindex(agg),ids)
  end

  remote_parts = map(aggregate_owner,remote_aggids) do agg,ids
    map(Reindex(agg),ids)
  end

  return remote_cells, remote_parts
end

function _group_remote_ids(remote_ids,remote_parts)
  new_parts = map(sort∘unique,remote_parts)
  new_ids = map(remote_ids,remote_parts,new_parts) do ids,parts,uparts
    grouped_ids = map(i->Int[],1:length(uparts))
    for (id,p) in zip(ids,parts)
      j = findfirst(==(p),uparts)
      union!(grouped_ids[j],id)
    end
    map!(sort!,grouped_ids,grouped_ids)
  end
  return new_ids, new_parts
end

function _ungroup_remote_ids(remote_ids,remote_parts)
  new_ids = map(remote_ids) do ids
    reduce(append!,ids,init=eltype(eltype(ids))[])
  end
  new_parts = map(remote_ids,remote_parts) do ids,parts
    n = map(length,ids)
    parts_v = map((p,n)->Fill(p,n),parts,n)
    reduce(append!,parts_v,init=eltype(parts)[])
  end
  return new_ids, new_parts
end

function add_remote_ids(gids::PRange,remote_gids,remote_parts)
  new_gids, new_parts = _ungroup_remote_ids(remote_gids,remote_parts)
  lid_to_gid = map(vcat,local_to_global(gids),new_gids)
  lid_to_part = map(vcat,local_to_owner(gids),new_parts)
  p = map(lid_to_gid,lid_to_part,partition(gids)) do l_to_g,l_to_p,p
    l_to_g = collect(Int,l_to_g)
    l_to_p = collect(Int32,l_to_p)
    LocalIndices(length(gids),part_id(p),l_to_g,l_to_p)
  end
  return PRange(p)
end

function has_remote_aggregation(model::DistributedDiscreteModel,aggregates)
  gids = get_cell_gids(model)
  has_remote_aggregation(aggregates,gids)
end

function has_remote_aggregation(aggregates,gids::PRange)
  remote_aggregation = map(aggregates,global_to_local(gids)) do agg,g_to_l
    lazy_map(agg) do a
    iszero(a) || !iszero(g_to_l[a])
    end |> all |> !
  end
  reduction(|,remote_aggregation,destination=:all) |> PartitionedArrays.getany
end

function _local_aggregates(cell_to_gcellin,gids::PRange)
  map(_local_aggregates,cell_to_gcellin,global_to_local(gids))
end

function _local_aggregates(cell_to_gcellin,gcell_to_cell)
  T = eltype(cell_to_gcellin)
  map(cell_to_gcellin) do gcin
    iszero(gcin) ? gcin : T(gcell_to_cell[ gcin ])
  end
end

# change_bgmodel

function change_bgmodel(cell_to_gcellin, gids::PRange)
  map(change_bgmodel,cell_to_gcellin,local_to_global(gids))
end

function change_bgmodel(cell_to_gcellin, ncell_to_gcell)
  ncells = length(cell_to_gcellin)
  ncell_to_gcellin = zeros(Int,length(ncell_to_gcell))
  for (ncell,gcell) in enumerate(ncell_to_gcell)
    ncell_to_gcellin[ncell] = ncell > ncells ? gcell : cell_to_gcellin[ncell]
  end
  return ncell_to_gcellin
end

function change_bgmodel(
  cutgeo::DistributedEmbeddedDiscretization, model::DistributedDiscreteModel
)
  cuts = map(change_bgmodel,local_views(cutgeo),local_views(model))
  consistent_bgcell_to_inoutcut!(cuts,get_cell_gids(model))
  return DistributedEmbeddedDiscretization(cuts,model)
end

function change_bgmodel(
  cutgeo::DistributedEmbeddedDiscretization, model::DistributedDiscreteModel, cell_to_new_cell
)
  cuts = map(change_bgmodel,local_views(cutgeo),local_views(model),cell_to_new_cell)
  consistent_bgcell_to_inoutcut!(cuts,get_cell_gids(model))
  return DistributedEmbeddedDiscretization(cuts,model)
end

# The cells added to the background model (e.g. remote root cells) have no in/out/cut 
# flag in the local discretizations. We fetch it from the processor owning the cell.
function consistent_bgcell_to_inoutcut!(cuts,gids::PRange)
  n_ls = PartitionedArrays.getany(map(cut -> length(cut.ls_to_bgcell_to_inoutcut),cuts))
  for ls in 1:n_ls
    bgcell_to_inoutcut = map(cut -> cut.ls_to_bgcell_to_inoutcut[ls],cuts)
    consistent!(PVector(bgcell_to_inoutcut,partition(gids))) |> wait
  end
  return cuts
end

function change_bgmodel(
  cut::EmbeddedDiscretization,
  newmodel::DiscreteModel,
  cell_to_newcell=1:num_cells(get_background_model(cut))
)
  ls_to_bgc_to_ioc = map(cut.ls_to_bgcell_to_inoutcut) do bgc_to_ioc
    # New cells are flagged as OUT (i.e. inactive) until told otherwise. In distributed, 
    # their flag is fetched from their owner, see `consistent_bgcell_to_inoutcut!`.
    new_bgc_to_ioc = fill(Int8(OUT),num_cells(newmodel))
    new_bgc_to_ioc[cell_to_newcell] = bgc_to_ioc
    return new_bgc_to_ioc
  end
  subcells = change_bgmodel(cut.subcells,cell_to_newcell)
  subfacets = change_bgmodel(cut.subfacets,cell_to_newcell)
  EmbeddedDiscretization(
    newmodel, ls_to_bgc_to_ioc, subcells, cut.ls_to_subcell_to_inout,
    subfacets, cut.ls_to_subfacet_to_inout, cut.oid_to_ls, cut.geo
  )
end

function change_bgmodel(
  cut::EmbeddedFacetDiscretization,
  newmodel::DiscreteModel,
  facet_to_newfacet=1:num_facets(get_background_model(cut))
)
  nfacets = num_facets(newmodel)
  ls_to_bgf_to_ioc = map(cut.ls_to_facet_to_inoutcut) do bgf_to_ioc
    new_bgf_to_ioc = Vector{Int8}(undef,nfacets)
    new_bgf_to_ioc[facet_to_newfacet] = bgf_to_ioc
    return new_bgf_to_ioc
  end
  subfacets = change_bgmodel(cut.subfacets,facet_to_newfacet)
  EmbeddedFacetDiscretization(
    newmodel, ls_to_bgf_to_ioc, subfacets,
    cut.ls_to_subfacet_to_inout, cut.oid_to_ls, cut.geo
  )
end

function change_bgmodel(st::SubFaceData{Df},cell_to_newcell) where Df
  cell_to_bgcell = lazy_map(Reindex(cell_to_newcell),st.cell_to_bgcell)
  SubFaceData{Df}(
    st.cell_to_points,
    collect(Int32,cell_to_bgcell),
    st.point_to_coords,
    st.point_to_rcoords,
    st.cell_to_normal
  )
end
