
function AgFEMSpace(
  bgmodel::DistributedDiscreteModel,
  f::DistributedFESpace,
  bgcell_to_bgcellin::AbstractArray{<:AbstractVector},
  g::DistributedFESpace=f
)
  bgmodel_gids = get_cell_gids(bgmodel)
  spaces = map(
    local_views(f),
    bgcell_to_bgcellin,
    local_views(g),
    local_views(bgmodel_gids)) do f,bgcell_to_bgcellin,g,gids
      AgFEMSpace(f,bgcell_to_bgcellin,g,local_to_global(gids))
  end
  trian = add_ghost_cells(get_triangulation(f))
  trian_gids = generate_cell_gids(trian)
  cell_to_cellin = _active_aggregates(bgcell_to_bgcellin)
  cell_to_ldofs = cell_ldof_to_mdof(spaces,cell_to_cellin)
  nldofs = map(num_free_dofs,spaces)
  gids = generate_gids(trian_gids,cell_to_ldofs,nldofs)
  vector_type = _find_vector_type(spaces,gids)
  DistributedSingleFieldFESpace(spaces,gids,trian,vector_type)
end

function _active_aggregates(bgcell_to_bgcellin::AbstractVector{<:AbstractVector})
  map(_active_aggregates,bgcell_to_bgcellin)
end

function _active_aggregates(bgcell_to_bgcellin)
  acell_to_bgcell = findall(!iszero,bgcell_to_bgcellin)
  bgcell_to_acell = zeros(Int,length(bgcell_to_bgcellin))
  bgcell_to_acell[acell_to_bgcell] = 1:length(acell_to_bgcell)
  acell_to_bgcellin = bgcell_to_bgcellin[ acell_to_bgcell ]
  bgcell_to_acell[ acell_to_bgcellin ]
end

function cell_ldof_to_mdof(
  spaces::AbstractArray{<:FESpace},
  cell_to_cellin::AbstractArray{<:AbstractVector})

  map(cell_ldof_to_mdof,spaces,cell_to_cellin)
end

function cell_ldof_to_mdof(
  space::FESpaceWithLinearConstraints,
  cell_to_cellin::AbstractVector)

  n_fdofs = num_free_dofs(space.space)
  n_fmdofs = num_free_dofs(space)
  n_mdofs = length(space.mDOF_to_dof)
  DOF_to_msDOF = FESpaces.generate_DOF_to_msDOF_map(
    space.space, space.mDOF_to_dof, space.sDOF_to_dof
  )
  cell_ldof_to_dof = get_cell_dof_ids(space.space)
  T = eltype(space.cell_to_mdofs.data)
  cell_ldof_to_mdof = Vector{Vector{T}}(undef,length(cell_ldof_to_dof))
  for (cell,ldof_to_dof) in enumerate(cell_ldof_to_dof)
    ldof_to_mdof = Vector{T}(undef,length(ldof_to_dof))
    for (ldof,dof) in enumerate(ldof_to_dof)
      DOF = _dof_to_DOF(dof,n_fdofs)
      msDOF = DOF_to_msDOF[DOF]
      ldof_to_mdof[ldof] = if msDOF <= n_mdofs
        _DOF_to_dof(msDOF,n_fmdofs)
      else
        mdofs = space.sDOF_to_mdofs[msDOF-n_mdofs]
        length(mdofs) == 1 ? only(mdofs) : zero(eltype(mdofs))
      end
    end
    cell_ldof_to_mdof[cell] = ldof_to_mdof
  end
  for (cell,ldof_to_mdof) in enumerate(cell_ldof_to_mdof)
    if cell_to_cellin[cell] != cell
     empty!(ldof_to_mdof)
    end
  end
  cell_ldof_to_mdof
end

function AgFEMSpace(
  f::DistributedSingleFieldFESpace,
  bgcell_to_bgroot::AbstractVector,
  g::DistributedSingleFieldFESpace = f
)
  bgmodel = get_background_model(get_triangulation(g))
  bgcell_to_gcell = local_to_global(get_cell_gids(bgmodel))
  AgFEMSpace(
    f,bgcell_to_bgroot,get_fe_basis(g),get_fe_dof_basis(g),bgcell_to_gcell
  )
end

struct DistributedLinearConstraintsCache
  sDOF_gids::PRange
  mddof_gids::PRange
end

function AgFEMSpace(
  f::DistributedSingleFieldFESpace,
  bgcell_to_bgroot::AbstractVector,
  shfns_g::DistributedCellField,
  dofs_g::DistributedCellDof,
  bgcell_to_gcell
)
  trian = get_triangulation(f)
  spaces = local_views(f)

  sDOF_gids, mfdof_gids, mddof_gids, mDOF_to_dof, sDOF_to_dof, sDOF_to_mdofs, sDOF_to_coeffs = generate_aggregated_space_constraints(
    trian, spaces, bgcell_to_bgroot, shfns_g, dofs_g, bgcell_to_gcell
  )

  nfmdofs = map(local_length, partition(mfdof_gids))
  aggspaces = map(
    spaces, mDOF_to_dof, sDOF_to_dof, sDOF_to_mdofs, sDOF_to_coeffs, nfmdofs
  ) do space, mDOF_to_dof, sDOF_to_dof, sDOF_to_mdofs, sDOF_to_coeffs, nfmdofs
    FESpaces.FESpaceWithLinearConstraints(
      space, mDOF_to_dof, sDOF_to_dof, sDOF_to_mdofs, sDOF_to_coeffs; n_fmdofs = nfmdofs
    )
  end

  metadata = DistributedLinearConstraintsCache(sDOF_gids, mddof_gids)
  return GridapDistributed.DistributedSingleFieldFESpace(
    aggspaces, mfdof_gids, get_triangulation(f), get_vector_type(f), metadata
  )
end

function generate_aggregated_space_constraints(
  trian::DistributedTriangulation, 
  spaces::AbstractArray{<:FESpace},
  bgcell_to_bgroot::AbstractVector,
  shfns_g::DistributedCellField,
  dofs_g::DistributedCellDof,
  bgcell_to_gcell
)
  cell_gids = GridapDistributed.generate_cell_gids(trian)

  # The following is the same as in serial, it's just some reindexing onto the triangulation
  cell_to_root, cell_to_dofs, dof_is_agg, fdof_to_cell, fdof_to_ldof, ltrians = map(
    spaces, bgcell_to_bgroot, bgcell_to_gcell, partition(cell_gids)
  ) do space, bgcell_to_bgroot, bgcell_to_gcell, cell_ids
    ltrian = get_triangulation(space)

    glue = get_glue(ltrian,Val(num_cell_dims(ltrian)))
    cell_to_bgcell = glue.tface_to_mface
    bgcell_to_cell = glue.mface_to_tface
    cell_to_bgroot = view(bgcell_to_bgroot,cell_to_bgcell)
    cell_to_root = Int32[
      iszero(bgroot) ? 0 : bgcell_to_cell[bgroot]
      for bgroot in cell_to_bgroot
    ]
    cell_to_gcell = bgcell_to_gcell[cell_to_bgcell]

    cell_to_dofs = get_cell_dof_ids(space)

    nfdofs = num_free_dofs(space)
    dof_is_agg, fdof_to_cell, fdof_to_ldof = AgFEM._allocate_fdof_to_data(nfdofs)
    AgFEM._fill_fdof_to_data!(
      dof_is_agg,fdof_to_cell,fdof_to_ldof,cell_to_root,cell_to_dofs,
      cell_to_gcell,local_to_owner(cell_ids)
    )

    return cell_to_root, cell_to_dofs, dof_is_agg, fdof_to_cell, fdof_to_ldof, ltrian
  end |> tuple_of_arrays

  # ghost dofs cannot see if one interior cell is around
  gids = GridapDistributed.generate_gids(cell_gids,spaces)
  consistent!(PVector(dof_is_agg, partition(gids))) |> wait

  function aggfem_callback(sDOF_to_dof, sDOF_gids)
    # Create aggdof to nldofs mapping (i.e count how many masters every slave dof has)
    ptrs, sDOF_to_nldofs = map(
      sDOF_to_dof,fdof_to_cell,cell_to_root,cell_to_dofs,partition(sDOF_gids)
    ) do sDOF_to_dof,fdof_to_cell,cell_to_root,cell_to_dofs,sDOF_ids
      ptrs = get_aggdof_ptrs(
        sDOF_to_dof,fdof_to_cell,cell_to_root,cell_to_dofs,own_to_local(sDOF_ids)
      )
      sDOF_to_nldofs = view(ptrs,2:length(ptrs))
      return ptrs, sDOF_to_nldofs
    end |> tuple_of_arrays
    consistent!(PVector(sDOF_to_nldofs, partition(sDOF_gids))) |> wait

    # Fill the info for the owned sDOFs
    # I.e the returned tables only have entries filled for the owned sDOFs
    sDOF_to_DOFs, sDOF_to_coeffs = map(
      spaces,ptrs,sDOF_to_dof,fdof_to_cell,fdof_to_ldof,cell_to_root,cell_to_dofs,
      local_views(shfns_g),local_views(dofs_g),partition(sDOF_gids),ltrians
    ) do space,ptrs,sDOF_to_dof,fdof_to_cell,fdof_to_ldof,cell_to_root,cell_to_dofs,shfns_g,dofs_g,sDOF_ids,ltrian

      cell_phys_shfns_g = get_array(change_domain(shfns_g,PhysicalDomain()))
      # Cells without a local root (ghost cells, whose rows are not computed here) are 
      # mapped to themselves, so that the array below is well defined on all cells.
      # TODO: Can we do this more elegantly?
      cell_to_root_or_self = map((cell,root) -> iszero(root) ? oftype(root,cell) : root, eachindex(cell_to_root), cell_to_root)
      cell_phys_root_shfns_g = lazy_map(Reindex(cell_phys_shfns_g),cell_to_root_or_self)
      root_shfns_g = GenericCellField(cell_phys_root_shfns_g,ltrian,PhysicalDomain())

      dofs_f = get_fe_dof_basis(space)
      shfns_f = get_fe_basis(space)
      cell_to_coeffs = dofs_f(root_shfns_g)
      cell_to_proj = dofs_g(shfns_f)

      sDOF_to_DOFs_data, sDOF_to_coeffs_data = AgFEM._allocate_aggdof_to_data(ptrs,cell_to_coeffs)
      aggdof_to_dofs!(
        sDOF_to_DOFs_data,ptrs,sDOF_to_dof,fdof_to_cell,cell_to_root,cell_to_dofs,own_to_local(sDOF_ids)
      )
      # Reindex the dofs with the "pas the end" indexing, as required by the callback of generate_distributed_constraints
      nf = num_free_dofs(space)
      nd = num_dirichlet_dofs(space)
      dof_to_DOF_reindex = PosNegReindex(Int32(1):Int32(nf),Int32(nf+1):Int32(nf+nd))
      T = eltype(sDOF_to_DOFs_data)
      sDOF_to_DOFs_data = map(sDOF_to_DOFs_data) do dof
        # Remote dofs are not reindexed. Before communication they have a 0 placeholder value.
        iszero(dof) ? zero(T) : T(evaluate(dof_to_DOF_reindex,dof))
      end
      aggdof_to_coeffs!(
        sDOF_to_coeffs_data,ptrs,sDOF_to_dof,fdof_to_cell,fdof_to_ldof,cell_to_coeffs,cell_to_proj,own_to_local(sDOF_ids)
      )
      return Table(sDOF_to_DOFs_data,ptrs), Table(sDOF_to_coeffs_data,ptrs)
    end |> tuple_of_arrays

    return sDOF_to_DOFs, sDOF_to_coeffs
  end

  return GridapDistributed.generate_distributed_constraints(
    cell_gids, spaces, aggfem_callback, dof_is_agg
  )
end

function generate_merged_space_constraints(
  trian::DistributedTriangulation,
  spaces::AbstractArray{<:FESpace},
  bgcell_to_bgroot::AbstractVector,
  shfns_g::DistributedCellField,
  dofs_g::DistributedCellDof,
  bgcell_to_gcell,
  amr_sDOF_to_dof,
  amr_sDOF_to_dofs,
  amr_sDOF_to_coeffs
)
  cell_gids = GridapDistributed.generate_cell_gids(trian)

  cell_to_root, cell_to_dofs, dof_is_amr, dof_is_agg, fdof_to_cell, fdof_to_ldof, ltrians = map(
    spaces, bgcell_to_bgroot, bgcell_to_gcell, amr_sDOF_to_dof, amr_sDOF_to_dofs, partition(cell_gids)
  ) do space, bgcell_to_bgroot, bgcell_to_gcell, amr_sDOF_to_dof, amr_sDOF_to_dofs, cell_ids
    ltrian = get_triangulation(space)

    glue = get_glue(ltrian,Val(num_cell_dims(ltrian)))
    cell_to_bgcell = glue.tface_to_mface
    bgcell_to_cell = glue.mface_to_tface
    cell_to_bgroot = view(bgcell_to_bgroot,cell_to_bgcell)
    cell_to_root = [
      iszero(bgroot) ? Int32(0) : Int32(bgcell_to_cell[bgroot])
      for bgroot in cell_to_bgroot
    ]
    cell_to_gcell = bgcell_to_gcell[cell_to_bgcell]
    cell_to_dofs = get_cell_dof_ids(space)
    nfdofs = num_free_dofs(space)

    # Fill dof_is_amr
    dof_is_amr = falses(nfdofs)
    dof_is_amr[amr_sDOF_to_dof] .= true

    # Fill dof_to_is_agg
    dof_is_agg, fdof_to_cell, fdof_to_ldof = AgFEM._allocate_fdof_to_data(nfdofs)
    AgFEM._fill_fdof_to_data!(
      dof_is_agg,fdof_to_cell,fdof_to_ldof,cell_to_root,cell_to_dofs,
      cell_to_gcell,local_to_owner(cell_ids)
    )

    return cell_to_root, cell_to_dofs, dof_is_amr, dof_is_agg, fdof_to_cell, fdof_to_ldof, ltrian
  end |> tuple_of_arrays

  gids = GridapDistributed.generate_gids(cell_gids,spaces)

  # Mark the free masters of well-posed hanging dofs. We only use the OWNED hanging dofs,
  # since for the ghost ones
  #   - we might not see all the cells around them, so `dof_is_agg` can be wrong.
  #   - their rows can be incomplete, if the coarse cell is not local.
  # The masters of an owned hanging dof are local but not always owned, so the marks are
  # then sent to the owners of the masters.
  dof_is_master_of_well_posed_hanging = map(
    dof_is_agg, amr_sDOF_to_dof, amr_sDOF_to_dofs, partition(gids)
  ) do dof_is_agg, amr_sDOF_to_dof, amr_sDOF_to_dofs, dof_ids
    marks = zeros(Int32,length(dof_is_agg))
    dof_to_owner = local_to_owner(dof_ids)
    for (sDOF, dof) in enumerate(amr_sDOF_to_dof)
      if dof_to_owner[dof] == part_id(dof_ids) # owned dof
        @check !isempty(amr_sDOF_to_dofs[sDOF]) "There are owned hanging dofs without masters."
        dof_is_agg[dof] && continue
        for master in amr_sDOF_to_dofs[sDOF]
          (master > 0) && (marks[master] = 1)
        end
      end
    end
    return marks
  end
  assemble!(PVector(dof_is_master_of_well_posed_hanging, partition(gids))) |> wait

  # Constraint set of each dof: hanging (1), aggregated (2) or none (0). Hanging dofs are never
  # aggregated, and neither are the masters of well-posed hanging dofs.
  # This is only right for the owned dofs, so we then send it to the ghosts.
  dof_to_constraint = map(
    dof_is_amr, dof_is_agg, dof_is_master_of_well_posed_hanging
  ) do dof_is_amr, dof_is_agg, marks
    map(dof_is_amr, dof_is_agg, marks) do is_amr, is_agg, mark
      is_amr ? Int32(1) : (is_agg && iszero(mark)) ? Int32(2) : Int32(0)
    end
  end
  consistent!(PVector(dof_to_constraint, partition(gids))) |> wait

  function aggfem_callback(sDOF_to_DOF, sDOF_gids)

    # Create aggdof to nldofs mapping (i.e count how many masters every slave dof has)
    ptrs, sDOF_to_nldofs = map(
      sDOF_to_DOF,fdof_to_cell,cell_to_root,cell_to_dofs,partition(sDOF_gids)
    ) do sDOF_to_DOF,fdof_to_cell,cell_to_root,cell_to_dofs,sDOF_ids
      ptrs = get_aggdof_ptrs(
        sDOF_to_DOF,fdof_to_cell,cell_to_root,cell_to_dofs,own_to_local(sDOF_ids)
      )
      sDOF_to_nldofs = view(ptrs,2:length(ptrs))
      return ptrs, sDOF_to_nldofs
    end |> tuple_of_arrays
    consistent!(PVector(sDOF_to_nldofs, partition(sDOF_gids))) |> wait

    # Fill the info for the owned sDOFs
    # I.e the returned tables only have entries filled for the owned sDOFs
    sDOF_to_DOFs, sDOF_to_coeffs = map(
      spaces,ptrs,sDOF_to_DOF,fdof_to_cell,fdof_to_ldof,cell_to_root,cell_to_dofs,
      local_views(shfns_g),local_views(dofs_g),partition(sDOF_gids),ltrians
    ) do space,ptrs,sDOF_to_DOF,fdof_to_cell,fdof_to_ldof,cell_to_root,cell_to_dofs,shfns_g,dofs_g,sDOF_ids,ltrian

      cell_phys_shfns_g = get_array(change_domain(shfns_g,PhysicalDomain()))
      # Cells without a local root (ghost cells, whose rows are not computed here) are 
      # mapped to themselves, so that the array below is well defined on all cells.
      # TODO: Can we do this more elegantly?
      cell_to_root_or_self = map((cell,root) -> iszero(root) ? oftype(root,cell) : root, eachindex(cell_to_root), cell_to_root)
      cell_phys_root_shfns_g = lazy_map(Reindex(cell_phys_shfns_g),cell_to_root_or_self)
      root_shfns_g = GenericCellField(cell_phys_root_shfns_g,ltrian,PhysicalDomain())

      dofs_f = get_fe_dof_basis(space)
      shfns_f = get_fe_basis(space)
      cell_to_coeffs = dofs_f(root_shfns_g)
      cell_to_proj = dofs_g(shfns_f)

      sDOF_to_DOFs_data, sDOF_to_coeffs_data = AgFEM._allocate_aggdof_to_data(ptrs,cell_to_coeffs)
      aggdof_to_dofs!(
        sDOF_to_DOFs_data,ptrs,sDOF_to_DOF,fdof_to_cell,cell_to_root,cell_to_dofs,own_to_local(sDOF_ids)
      )
      # Reindex the dofs with the "pas the end" indexing, as required by the callback of generate_distributed_constraints
      nf = num_free_dofs(space)
      nd = num_dirichlet_dofs(space)
      dof_to_DOF_reindex = PosNegReindex(Int32(1):Int32(nf),Int32(nf+1):Int32(nf+nd))
      T = eltype(sDOF_to_DOFs_data)
      sDOF_to_DOFs_data = map(sDOF_to_DOFs_data) do dof
        # Remote dofs are not reindexed. Before communication they have a 0 placeholder value.
        iszero(dof) ? zero(T) : T(evaluate(dof_to_DOF_reindex,dof))
      end
      aggdof_to_coeffs!(
        sDOF_to_coeffs_data,ptrs,sDOF_to_DOF,fdof_to_cell,fdof_to_ldof,cell_to_coeffs,cell_to_proj,own_to_local(sDOF_ids)
      )
      return Table(sDOF_to_DOFs_data,ptrs), Table(sDOF_to_coeffs_data,ptrs)
    end |> tuple_of_arrays

    sDOF_to_closeable = map(partition(sDOF_gids)) do sDOF_ids
      closeable = falses(length(sDOF_ids))
      closeable[own_to_local(sDOF_ids)] .= true
      return closeable
    end

    return sDOF_to_DOFs, sDOF_to_coeffs
  end

  # Adapt the precomputed AMR constraint tables passed to this function to the
  # merged slave ordering and DOF numbering; this callback does not regenerate them.
  function amr_callback(sDOF_to_DOF, sDOF_gids)

    amr_sDOF_to_DOFs, amr_sDOF_to_coeffs, _ = map(
      GridapDistributed.reindex_slave_tables,
      spaces, sDOF_to_DOF, amr_sDOF_to_dof, amr_sDOF_to_dofs, amr_sDOF_to_coeffs
    ) |> tuple_of_arrays

    return amr_sDOF_to_DOFs, amr_sDOF_to_coeffs
  end

  return GridapDistributed.generate_distributed_constraints(
    cell_gids, spaces, (amr_callback, aggfem_callback), dof_to_constraint
  )
end

function get_aggdof_ptrs(
  aggdof_to_fdof,
  fdof_to_cell,
  cell_to_root,
  cell_to_fdofs,
  aggdof_ids = eachindex(aggdof_to_fdof)
)
  ptrs = zeros(Int32, length(aggdof_to_fdof)+1)
  cache = array_cache(cell_to_fdofs)
  for aggdof in aggdof_ids
    fdof = aggdof_to_fdof[aggdof]
    cell = fdof_to_cell[fdof]
    root = cell_to_root[cell]
    dofs = getindex!(cache,cell_to_fdofs,root)
    ptrs[aggdof+1] = length(dofs)
  end
  return ptrs
end

function aggdof_to_dofs!(
  data, ptrs,
  aggdof_to_fdof,
  fdof_to_cell,
  cell_to_root,
  cell_to_fdofs,
  aggdof_ids = eachindex(aggdof_to_fdof)
)
  cache = array_cache(cell_to_fdofs)
  for aggdof in aggdof_ids
    fdof = aggdof_to_fdof[aggdof]
    cell = fdof_to_cell[fdof]
    root = cell_to_root[cell]
    dofs = getindex!(cache,cell_to_fdofs,root)
    s = ptrs[aggdof]-1
    e = s + length(dofs)
    @views data[s+1:e] .= dofs
  end
end

function aggdof_to_coeffs!(
  data, ptrs,
  aggdof_to_fdof,
  fdof_to_cell,
  fdof_to_ldof,
  cell_to_coeffs,
  cell_to_proj,
  aggdof_ids = eachindex(aggdof_to_fdof)
)
  z = zero(eltype(eltype(cell_to_coeffs)))
  cache2 = array_cache(cell_to_coeffs)
  cache3 = array_cache(cell_to_proj)

  for aggdof in aggdof_ids
    fdof = aggdof_to_fdof[aggdof]
    cell = fdof_to_cell[fdof]
    coeffs = getindex!(cache2,cell_to_coeffs,cell)
    proj = getindex!(cache3,cell_to_proj,cell)
    ldof = fdof_to_ldof[fdof]
    p = ptrs[aggdof]-1
    for b in axes(proj,2)
      coeff = z
      for c in axes(coeffs,2)
        coeff += coeffs[ldof,c]*proj[c,b]
      end
      data[p+b] = coeff
    end
  end
end
