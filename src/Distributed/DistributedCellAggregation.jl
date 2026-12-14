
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

  agg_bgmodel,agg_cutgeo,aggregates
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

  lcell_to_root, lcell_to_value, lcell_to_owner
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
  bgmodel,cutgeo,laggregates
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

  cell_to_cellin, cell_to_root_part, cell_to_neig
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
  best_neigh_cell
end

function _add_ghost_values(own_v,gids::PRange)
  lens = map(length,local_views(gids))
  eltypes = map(eltype,own_v)
  local_v = map(zeros,eltypes,lens)
  map(local_v,own_v,own_to_local(gids)) do l,o,o_to_l
    l[o_to_l] = o
  end
  PVector(local_v,partition(gids)) |> consistent! |> wait
  local_v
end

function _get_cell_measure(trian1::Triangulation,trian2::Triangulation)
  if num_cells(trian1) == 0
    Fill(0.0,num_cells(trian2))
  else
    get_cell_measure(trian1,trian2)
  end
end

function merge_nodes(model::DistributedDiscreteModel)
  node_gids = get_face_gids(model,0)
  cell_gids = get_cell_gids(model)
  models = map(local_views(model),local_views(node_gids)) do model,node_ids
    merge_nodes(model,node_ids)
  end
  DistributedDiscreteModel(models,cell_gids)
end

function merge_nodes(model::DiscreteModel,ids)
  l_to_g = local_to_global(ids)
  n_global = length(global_to_local(ids))
  n_local = length(l_to_g)
  g_to_l = VectorFromDict(reverse(l_to_g),reverse(1:length(l_to_g)),n_global)
  l_to_lparent = g_to_l[l_to_g]
  lnew_to_l = findall(map(==,l_to_lparent,1:n_local))
  l_to_lnew = zeros(Int,n_local)
  l_to_lnew[lnew_to_l] = 1:length(lnew_to_l)
  g_to_lnew = VectorFromDict(reverse(l_to_g[lnew_to_l]),
                             reverse(1:length(lnew_to_l)),
                             n_global)
  l_to_lnew = g_to_lnew[l_to_g]

  grid = get_grid(model)
  coords = get_node_coordinates(grid)
  conn = get_cell_node_ids(grid)
  reffes = get_reffes(grid)
  ctypes = get_cell_type(grid)

  coords = coords[lnew_to_l]
  conn = map(Broadcasting(Reindex(l_to_lnew)),conn) |> Table
  grid = UnstructuredGrid(coords,conn,reffes,ctypes)
  UnstructuredDiscreteModel(grid)
end

function add_remote_cells(model::DistributedDiscreteModel,remote_cells,remote_parts)
  # Send remote gids to owners
  snd_ids = remote_parts
  snd_remotes = remote_cells
  graph = ExchangeGraph(snd_ids)
  rcv_remotes = allocate_exchange(snd_remotes,graph)
  exchange!(rcv_remotes,snd_remotes,graph) |> wait

  # Send remote coordinates
  gids = get_cell_gids(model)
  snd_gids = rcv_remotes
  snd_lids = map(global_to_local(gids),snd_gids) do g_to_l,gids
    map(Reindex(g_to_l),gids)
  end
  snd_coords = map(local_views(model),snd_lids) do m,lids
    T = eltype(eltype(get_cell_coordinates(m)))
    coords = map(lids) do lids
      coords = map(Reindex(get_cell_coordinates(m)),lids)
      reduce(append!,coords,init=T[])
    end
    Vector{Vector{T}}(coords)
  end
  rgraph = reverse(graph)
  rcv_coords = allocate_exchange(snd_coords,rgraph)
  exchange!(rcv_coords,snd_coords,rgraph) |> wait

  # Build remote grids
  ncells = map(remote_cells) do cells
    sum(length,cells,init=0)
  end
  reffes = map(get_reffes,local_views(model))
  reffe = map(only,reffes)
  ctypes = map(n->ones(Int,n),ncells)
  coords = map(PartitionedArrays.getdata,rcv_coords)
  conn = map(ncells,reffe) do ncells,reffe
    n = num_nodes(reffe)
    data = 1:n*ncells
    ptrs = 1:n:n*ncells+1
    Table(data,ptrs)
  end
  rgrids = map(UnstructuredGrid,coords,conn,reffes,ctypes)

  # Build appended model
  lgrids = map(get_grid,local_views(model))
  _grids = map(lazy_append,lgrids,rgrids)
  _models = map(UnstructuredDiscreteModel,_grids)
  agids = add_remote_ids(gids,remote_cells,remote_parts)
  amodel = DistributedDiscreteModel(_models,agids) |> merge_nodes

  D = num_cell_dims(model)
  grids = map(get_grid,local_views(amodel))
  topos = map(get_grid_topology,local_views(amodel))
  d_to_dface_to_entity = map(topos) do topo
    [ fill(Int32(UNSET),num_faces(topo,d)) for d in 0:D ]
  end
  oldtopos = map(get_grid_topology,local_views(model))
  oldlabels = map(get_face_labeling,local_views(model))
  for d in 0:D
    _fill_labels!(d_to_dface_to_entity,
                  oldlabels,
                  oldtopos,
                  topos,
                  ncells,
                  d,D,
                  snd_lids,
                  rgraph)
  end
  labels = map(d_to_dface_to_entity,oldlabels) do d_to_dface_to_entity,ol
    FaceLabeling(d_to_dface_to_entity,ol.tag_to_entities,ol.tag_to_name)
  end
  models = map(UnstructuredDiscreteModel,grids,topos,labels)
  DistributedDiscreteModel(models,agids)
end

function _fill_labels!(d_to_dface_to_entity,llabels,ltopos,ntopos,nremotes,
                       d::Int,D::Int,snd_lids,rgraph)
  snd_labels = map(ltopos,llabels,snd_lids) do topo,labels,lids
    dface_to_entity = get_face_entity(labels,d)
    T = eltype(eltype(dface_to_entity))
    labels = map(lids) do lids
      faces = map(Reindex(get_faces(topo,D,d)),lids)
      labels = map(Reindex(dface_to_entity),faces)
      reduce(append!,labels,init=T[])
    end
    Vector{Vector{T}}(labels)
  end
  rcv_labels = allocate_exchange(snd_labels,rgraph)
  exchange!(rcv_labels,snd_labels,rgraph) |> wait
  rlabels = map(PartitionedArrays.getdata,rcv_labels)
  map(d_to_dface_to_entity,llabels) do d_to_dface_to_entity,l
    l_face_entity = get_face_entity(l,d)
    d_to_dface_to_entity[d+1][1:length(l_face_entity)] = l_face_entity
  end
  map(d_to_dface_to_entity,ntopos,nremotes,rlabels) do d_to_dface_to_entity,nt,nr,r
    nr > 0 && begin
      rf = reduce(vcat,get_faces(nt,D,d)[end-nr+1:end])
      d_to_dface_to_entity[d+1][rf] = r
    end
  end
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

  return remote_cells,remote_parts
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
  new_ids,new_parts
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
  new_ids,new_parts
end

function add_remote_ids(gids::PRange,remote_gids,remote_parts)
  new_gids,new_parts = _ungroup_remote_ids(remote_gids,remote_parts)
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

function change_bgmodel(cells::SubCellData,cell_to_newcell)
  cell_to_bgcell = lazy_map(Reindex(cell_to_newcell),cells.cell_to_bgcell)
  SubCellData(
    cells.cell_to_points,
    collect(Int32,cell_to_bgcell),
    cells.point_to_coords,
    cells.point_to_rcoords
  )
end

function change_bgmodel(facets::SubFacetData,cell_to_newcell)
  facet_to_bgcell = lazy_map(Reindex(cell_to_newcell),facets.facet_to_bgcell)
  SubFacetData(
    facets.facet_to_points,
    facets.facet_to_normal,
    collect(Int32,facet_to_bgcell),
    facets.point_to_coords,
    facets.point_to_rcoords
  )
end
