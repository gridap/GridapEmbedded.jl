"""
    abstract type EmbeddedDiscretization <: GridapType
"""
abstract type AbstractEmbeddedDiscretization <: GridapType end

"""
    struct EmbeddedDiscretization{Dc,T} <: AbstractEmbeddedDiscretization

This structure contains all the required information to build integration `Triangulation`s 
for a cut model.

## Constructors

    cut(cutter::Cutter,background,geom)

## Properties

- `bgmodel::DiscreteModel`: the background mesh
- `geo::CSG.Geometry`: the geometry used to cut the background mesh
- `subcells::SubCellData`: collection of cut subcells, attached to the background mesh
- `subfacets::SubFacetData`: collection of cut facets, attached to the background mesh
- `ls_to_bgcell_to_inoutcut::Vector{Vector{Int8}}`: list of IN/OUT/CUT states for each cell 
   in the background mesh, for each node in the geometry tree.
- `ls_to_subcell_to_inoutcut::Vector{Vector{Int8}}`: list of IN/OUT/CUT states for each subcell 
   in the cut part of the mesh, for each node in the geometry tree.
- `ls_to_subfacet_to_inoutcut::Vector{Vector{Int8}}`: list of IN/OUT/CUT states for each subfacet 
   in the cut part of the mesh, for each node in the geometry tree.

## Methods

- [`Triangulation(cut::EmbeddedDiscretization,in_or_out)`](@ref)
- [`EmbeddedBoundary(cut::EmbeddedDiscretization)`](@ref)
- [`GhostSkeleton(cut::EmbeddedDiscretization)`](@ref)

"""
struct EmbeddedDiscretization{Dc,T} <: AbstractEmbeddedDiscretization
  bgmodel::DiscreteModel
  ls_to_bgcell_to_inoutcut::Vector{Vector{Int8}}
  subcells::SubCellData{Dc,Dc,T}
  ls_to_subcell_to_inout::Vector{Vector{Int8}}
  subfacets::SubFacetData{Dc,T}
  ls_to_subfacet_to_inout::Vector{Vector{Int8}}
  oid_to_ls::Dict{UInt,Int}
  geo::CSG.Geometry
end

function DiscreteModel(cut::EmbeddedDiscretization)
  @unreachable """
  The signature DiscreteModel(cutgeo) has been removed.
  Use Triangulation(cutgeo,ACTIVE) instead.
  """
  #DiscreteModel(cut,cut.geo)
end

function DiscreteModel(cut::EmbeddedDiscretization,geo)
  @unreachable """
  The signature DiscreteModel(cutgeo,geo) has been removed.
  Use Triangulation(cutgeo,ACTIVE,geo) instead.
  """
  #DiscreteModel(cut,geo,(IN,CUT))
end

function DiscreteModel(cut::EmbeddedDiscretization,name::String,in_or_out)
  @unreachable """
  The signature DiscreteModel(cutgeo,name,in_or_out) has been removed.
  Use Triangulation(cutgeo,ACTIVE_IN,name) or Triangulation(cutgeo,ACTIVE_OUT,name)  instead.
  """
  #geo = get_geometry(cut.geo,name)
  #DiscreteModel(cut,geo,in_or_out)
end

function DiscreteModel(cut::EmbeddedDiscretization,geo::CSG.Geometry,in_or_out)
  @unreachable """
  The signature DiscreteModel(cutgeo,geo,in_or_out) has been removed.
  Use Triangulation(cutgeo,ACTIVE_IN,geo) or Triangulation(cutgeo,ACTIVE_OUT,geo)  instead.
  """
  #pred = i-> i in in_or_out
  #bgcell_to_inoutcut = compute_bgcell_to_inoutcut(cut,geo)
  #cell_list = findall(pred, bgcell_to_inoutcut)
  #DiscreteModel(cut.bgmodel,cell_list)
end

function get_background_model(cut::EmbeddedDiscretization)
  cut.bgmodel
end

function get_geometry(cut::EmbeddedDiscretization)
  cut.geo
end

function compute_bgcell_to_inoutcut(cut::EmbeddedDiscretization,geo::CSG.Geometry)

  tree = get_tree(geo)

  function conversion(data)
    f,name,meta = data
    oid = objectid(f)
    ls = cut.oid_to_ls[oid]
    cell_to_inoutcut = cut.ls_to_bgcell_to_inoutcut[ls]
    cell_to_inoutcut, name, meta
  end

  newtree = replace_data(identity,conversion,tree)
  compute_inoutcut(newtree)
end

function compute_inoutcut(a::Leaf)
  first(a.data)
end

function compute_inoutcut(a::Node)
  cell_to_inoutcut_1 = compute_inoutcut(a.leftchild)
  cell_to_inoutcut_2 = compute_inoutcut(a.rightchild)
  op = first(a.data)
  if op  == :∪
    return _compute_inoutcut_union.(cell_to_inoutcut_1,cell_to_inoutcut_2)
  elseif op == :∩
    return _compute_inoutcut_intersection.(cell_to_inoutcut_1,cell_to_inoutcut_2)
  elseif op == :-
    return _compute_inoutcut_setdiff.(cell_to_inoutcut_1,cell_to_inoutcut_2)
  else
    @error "operation $op not implemented"
  end
end

function compute_inoutcut(a::UnaryNode)
  cell_to_inoutcut_1 = compute_inoutcut(a.leftchild)
  op = first(a.data)
  if op  == :!
    return _compute_inoutcut_complementary.(cell_to_inoutcut_1)
  else
    @error "operation $op not implemented"
  end
end

function _compute_inoutcut_union(inout_1,inout_2)
  inout_12 = (inout_1,inout_2)
  if (inout_1==OUT) && (inout_2==OUT)
    Int8(OUT)
  elseif (inout_12 == (CUT,CUT)) || (inout_12 == (CUT,OUT)) || (inout_12 == (OUT,CUT))
    Int8(CUT)
  else
    Int8(IN)
  end
end

function _compute_inoutcut_intersection(inout_1,inout_2)
  inout_12 = (inout_1,inout_2)
  if (inout_1==IN) && (inout_2==IN)
    Int8(IN)
  elseif (inout_12 == (CUT,CUT)) || (inout_12 == (CUT,IN)) || (inout_12 == (IN,CUT))
    Int8(CUT)
  else
    Int8(OUT)
  end
end

function _compute_inoutcut_setdiff(inout_1,inout_2)
  inout_12 = (inout_1,inout_2)
  if (inout_1==IN) && (inout_2==OUT)
    Int8(IN)
  elseif (inout_12 == (CUT,CUT)) || (inout_12 == (CUT,OUT)) || (inout_12 == (IN,CUT))
    Int8(CUT)
  else
    Int8(OUT)
  end
end

function _compute_inoutcut_complementary(inout_1)
  if (inout_1==OUT)
    Int8(IN)
  elseif (inout_1==IN)
    Int8(OUT)
  else
    Int8(CUT)
  end
end

function compute_inoutboundary(a::Leaf)
  d = first(a.data)
  d, ones(Int8,length(d))
end

function compute_inoutboundary(a::Node)
  cell_to_inoutcut_1, orientation1 = compute_inoutboundary(a.leftchild)
  cell_to_inoutcut_2, orientation2 = compute_inoutboundary(a.rightchild)
  op = first(a.data)
  if op  == :∪
    r1 = _compute_inoutcut_union.(cell_to_inoutcut_1,cell_to_inoutcut_2)
    r2 = _compute_orientation_union.(cell_to_inoutcut_1,cell_to_inoutcut_2,orientation1,orientation2)
    return r1, r2
  elseif op == :∩
    r1 = _compute_inoutcut_intersection.(cell_to_inoutcut_1,cell_to_inoutcut_2)
    r2 = _compute_orientation_intersect.(cell_to_inoutcut_1,cell_to_inoutcut_2,orientation1,orientation2)
    return r1, r2
  elseif op == :-
    r1 = _compute_inoutcut_setdiff.(cell_to_inoutcut_1,cell_to_inoutcut_2)
    r2 = _compute_orientation_setdiff.(cell_to_inoutcut_1,cell_to_inoutcut_2,orientation1,orientation2)
    return r1, r2
  else
    @error "operation $op not implemented"
  end
end

function compute_inoutboundary(a::UnaryNode)
  cell_to_inoutboundary_1, orientation1 = compute_inoutboundary(a.leftchild)
  op = first(a.data)
  if op  == :!
    r1 = _compute_inoutcut_complementary.(cell_to_inoutboundary_1)
    r2 = _compute_orientation_complementary.(cell_to_inoutboundary_1,orientation1)
    return r1, r2
  else
    @error "operation $op not implemented"
  end
end

function _compute_orientation_union(iob1,iob2,d1,d2)
  if iob1 == INTERFACE
    d1
  elseif iob2 == INTERFACE
    d2
  else
    d1
  end
end

const _compute_orientation_intersect = _compute_orientation_union

function _compute_orientation_setdiff(iob1,iob2,d1,d2)
  if iob1 == INTERFACE
    d1
  elseif iob2 == INTERFACE
    -d2
  else
    d1
  end
end

function _compute_orientation_complementary(iob1,d1)
  if iob1 == INTERFACE
    -d1
  else
    d1
  end
end

#function Triangulation(cut::EmbeddedDiscretization)
#  Triangulation(cut,cut.geo)
#end
#
#function Triangulation(cut::EmbeddedDiscretization,geo)
#  Triangulation(cut,geo,(CUT_IN,IN))
#end

# Restriction to a mask: `Triangulation`, `EmbeddedBoundary` and `GhostSkeleton` take an optional
# first argument, a mask on the background entities they select (cells for the first two, facets
# for the ghost skeleton), or a triangulation `Ωt` of the background model, which is turned into
# one. The mask is combined with the IN/OUT/CUT states, which are computed on the whole model, so
# the result is the one we would get filtering the unrestricted triangulation.

"""
    Triangulation([Ωt|cell_mask,]cut::EmbeddedDiscretization[,in_or_out=PHYSICAL_IN])

Creates a triangulation containing the cell and subcells of the embedded domain selected by
`in_or_out`. If a triangulation `Ωt` or a mask on the background cells is given, only the
cells (and subcells) whose background cell is in `Ωt` are kept.

- If only background cells are selected, the result will be a regular Gridap triangulation.
- If only subcells are selected, the result will be a [`SubCellTriangulation`](@ref).
- If both background cells and subcells are selected, the result will be an `AppendedTriangulation`, 
  containing a [`SubCellTriangulation`](@ref) and a regular Gridap triangulation.

"""
function Triangulation(cut::EmbeddedDiscretization,args...)
  Triangulation(Fill(true,num_cells(cut.bgmodel)),cut,args...)
end

function Triangulation(Ωt::Triangulation,cut::EmbeddedDiscretization,args...)
  Triangulation(bgcell_mask(Ωt),cut,args...)
end

"""
    EmbeddedBoundary([Ωt|cell_mask,]cut::EmbeddedDiscretization)

Creates a triangulation containing the cut facets of the embedded domain boundary.
The result is a [`SubFacetTriangulation`](@ref). If a triangulation `Ωt` or a mask on the 
background cells is given, only the subfacets whose background cell is in `Ωt` are kept.
"""
function EmbeddedBoundary(cut::EmbeddedDiscretization,args...)
  EmbeddedBoundary(Fill(true,num_cells(cut.bgmodel)),cut,args...)
end

function EmbeddedBoundary(Ωt::Triangulation,cut::EmbeddedDiscretization,args...)
  EmbeddedBoundary(bgcell_mask(Ωt),cut,args...)
end

"""
    GhostSkeleton([Ωt|facet_mask,]cut::EmbeddedDiscretization[,in_or_out=ACTIVE_IN])

Creates a triangulation containing the ghost facets. Ghosts facets are defined as the facets 
of the **background mesh** that are adjacent to at least one `CUT` background cell.
If a triangulation `Ωt` or a mask on the background facets is given, only the ghost facets 
in the mask are kept. A facet is in `Ωt` if all its cells are.

Mostly used for CUT-FEM stabilisation. 
"""
function GhostSkeleton(cut::EmbeddedDiscretization,args...)
  GhostSkeleton(Fill(true,num_facets(cut.bgmodel)),cut,args...)
end

function GhostSkeleton(Ωt::Triangulation,cut::EmbeddedDiscretization,args...)
  GhostSkeleton(bgfacet_mask(Ωt),cut,args...)
end

# Mask on the cells of the background model of `Ωt`, true for the cells of `Ωt`.
function bgcell_mask(Ωt::Triangulation)
  model = get_background_model(Ωt)
  D = num_cell_dims(model)
  mask = fill(false,num_cells(model))
  mask[get_glue(Ωt,Val(D)).tface_to_mface] .= true
  return mask
end

# Mask on the facets of the background model of `Ωt`, true for the facets whose cells
# are all in `Ωt`.
function bgfacet_mask(Ωt::Triangulation)
  model = get_background_model(Ωt)
  D = num_cell_dims(model)
  cell_mask = bgcell_mask(Ωt)
  facet_to_cells = get_faces(get_grid_topology(model),D-1,D)
  return map(cells -> all(Reindex(cell_mask),cells),facet_to_cells)
end

# Mask on the d-faces of `model`, true for the d-faces where the level set `f` is defined.
# Level sets defined on a subdomain extend this method (see LevelSetCutters/DiscreteGeometries.jl).
function get_domain_mask(model::DiscreteModel,f,d::Integer)
  Fill(true,num_faces(model,d))
end

function Triangulation(mask::AbstractVector{Bool},cut::EmbeddedDiscretization)
  Triangulation(mask,cut,PHYSICAL_IN,cut.geo)
end

function Triangulation(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,in_or_out)
  Triangulation(mask,cut,in_or_out,cut.geo)
end

function Triangulation(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,name::String)
  geo = get_geometry(cut.geo,name)
  Triangulation(mask,cut,PHYSICAL_IN,geo)
end

function Triangulation(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,geo::CSG.Geometry)
  Triangulation(mask,cut,PHYSICAL_IN,geo)
end

#function Triangulation(cut::EmbeddedDiscretization,name::String,in_or_out)
#  Triangulation(cut,in_or_out,name)
#end
#
#function Triangulation(cut::EmbeddedDiscretization,geo::CSG.Geometry,in_or_out)
#  Triangulation(cut,in_or_out,geo)
#end

function Triangulation(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,in_or_out,name::String)
  geo = get_geometry(cut.geo,name)
  Triangulation(mask,cut,in_or_out,geo)
end

function Triangulation(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,in_or_out::Tuple,geo::CSG.Geometry)
  trian1 = Triangulation(mask,cut,in_or_out[1],geo)
  trian2 = Triangulation(mask,cut,in_or_out[2],geo)
  num_cells(trian1) == 0 ? trian2 : lazy_append(trian1,trian2)
end

function Triangulation(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,in_or_out::CutInOrOut,geo::CSG.Geometry)
  bgcell_to_inoutcut = compute_bgcell_to_inoutcut(cut,geo)
  subcell_to_inoutcut = lazy_map(Reindex(bgcell_to_inoutcut),cut.subcells.cell_to_bgcell)
  subcell_to_inout = compute_subcell_to_inout(cut,geo)
  subcell_to_mask = lazy_map(Reindex(mask),cut.subcells.cell_to_bgcell)
  subcell_to_keep = lazy_map(
    (m,a,b) -> m && a==CUT && b==in_or_out.in_or_out, subcell_to_mask, subcell_to_inoutcut, subcell_to_inout
  )
  newsubcells = findall(subcell_to_keep)
  st = SubCellData(cut.subcells,newsubcells)
  SubCellTriangulation(st,cut.bgmodel)
end

function Triangulation(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,in_or_out::Integer,geo::CSG.Geometry)
  bgcell_to_inoutcut = compute_bgcell_to_inoutcut(cut,geo)
  cell_to_mask = collect(Bool,(bgcell_to_inoutcut .== in_or_out) .& mask)
  Triangulation(cut.bgmodel,cell_to_mask)
end

function compute_bgcell_to_active_inoutcut(
  cut::EmbeddedDiscretization, in_or_out, geo::CSG.Geometry
)
  compute_bgcell_to_active_inoutcut(cut, in_or_out.in_or_out, geo)
end

# Deals with the phantom cut issue (see Issue #115)
function compute_bgcell_to_active_inoutcut(
  cut::EmbeddedDiscretization, in_or_out::Integer, geo::CSG.Geometry
)
  @check in_or_out in (IN,OUT,CUT)
  
  bgcell_to_inoutcut = compute_bgcell_to_inoutcut(cut, geo)
  if in_or_out == CUT
    # CUT cells are always genuinely cut (no phantom issue), so no filtering needed
    return bgcell_to_inoutcut
  end

  subcell_to_inout  = compute_subcell_to_inout(cut, geo)
  subcell_to_bgcell = cut.subcells.cell_to_bgcell

  keep = isequal(in_or_out)
  bgcell_to_true_cut = fill(false, length(bgcell_to_inoutcut))
  for (bgcell,io) in zip(subcell_to_bgcell, subcell_to_inout)
    bgcell_to_true_cut[bgcell] |= keep(io)
  end

  out = -Int8(in_or_out) # IN → OUT, OUT → IN
  map(bgcell_to_inoutcut, bgcell_to_true_cut) do ioc, is_true_cut
    ifelse(ioc == CUT, ifelse(is_true_cut, ioc, out), ioc)
  end
end

function Triangulation(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,in_or_out::ActiveInOrOut,geo::CSG.Geometry)
  cell_to_inoutcut = compute_bgcell_to_active_inoutcut(cut, in_or_out, geo)
  cell_to_mask = map((i,m) -> m && (i==CUT || i==in_or_out.in_or_out), cell_to_inoutcut, mask)
  Triangulation(cut.bgmodel,cell_to_mask)
end

function compute_subcell_to_inout(cut::EmbeddedDiscretization,geo::CSG.Geometry)

  tree = get_tree(geo)

  function conversion(data)
    f,name,meta = data
    oid = objectid(f)
    ls = cut.oid_to_ls[oid]
    subcell_to_inout = cut.ls_to_subcell_to_inout[ls]
    subcell_to_inout, name, meta
  end

  newtree = replace_data(identity,conversion,tree)
  compute_inoutcut(newtree)
end

function compute_inout(a::Leaf)
  first(a.data)
end

function compute_inout(a::Node)
  cell_to_inout_1 = compute_inout(a.leftchild)
  cell_to_inout_2 = compute_inout(a.rightchild)
  op = first(a.data)
  if op  == :∪
    return _compute_inout_union.(cell_to_inout_1,cell_to_inout_2)
  elseif op == :∩
    return _compute_inout_intersection.(cell_to_inout_1,cell_to_inout_2)
  elseif op == :-
    return _compute_inout_setdiff.(cell_to_inout_1,cell_to_inout_2)
  else
    @error "operation $op not implemented"
  end
end

function compute_inout(a::UnaryNode)
  cell_to_inout_1 = compute_inout(a.leftchild)
  op = first(a.data)
  if op  == :!
    return _compute_inout_complementary.(cell_to_inout_1)
  else
    @error "operation $op not implemented"
  end
end

function _compute_inout_union(inout_1,inout_2)
  if (inout_1==IN) || (inout_2==IN)
    Int8(IN)
  else
    Int8(OUT)
  end
end

function _compute_inout_intersection(inout_1,inout_2)
  if (inout_1==IN) && (inout_2==IN)
    Int8(IN)
  else
    Int8(OUT)
  end
end

function _compute_inout_setdiff(inout_1,inout_2)
  if (inout_1==IN) && (inout_2==OUT)
    Int8(IN)
  else
    Int8(OUT)
  end
end

function _compute_inout_complementary(inout_1)
  if (inout_1==IN)
    Int8(OUT)
  else
    Int8(IN)
  end
end

function EmbeddedBoundary(mask::AbstractVector{Bool},cut::EmbeddedDiscretization)
  EmbeddedBoundary(mask,cut,cut.geo)
end

function EmbeddedBoundary(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,name::String)
  geo2 = get_geometry(cut.geo,name)
  EmbeddedBoundary(mask,cut,geo2)
end

function EmbeddedBoundary(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,geo::CSG.Geometry)

  function conversion(data)
    f,name,meta = data
    oid = objectid(f)
    ls = cut.oid_to_ls[oid]
    cell_to_inoutcut = cut.ls_to_subfacet_to_inout[ls]
    cell_to_inoutcut, name, meta
  end

  tree = get_tree(geo)
  newtree = replace_data(identity,conversion,tree)
  subfacet_to_inoutcut, orientation = compute_inoutboundary(newtree)
  subfacet_to_mask = lazy_map(Reindex(mask),cut.subfacets.cell_to_bgcell)
  newsubfacets = findall(lazy_map((m,i) -> m && i==INTERFACE, subfacet_to_mask, subfacet_to_inoutcut))
  neworientation = orientation[newsubfacets]
  fst = SubFacetData(cut.subfacets,newsubfacets,neworientation)
  SubFacetTriangulation(fst,cut.bgmodel)
end

function EmbeddedBoundary(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,name1::String,name2::String)
  geo1 = get_geometry(cut.geo,name1)
  geo2 = get_geometry(cut.geo,name2)
  EmbeddedBoundary(mask,cut,geo1,geo2)
end

function EmbeddedBoundary(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,geo1::CSG.Geometry,geo2::CSG.Geometry)

  function conversion(data)
    f,name,meta = data
    oid = objectid(f)
    ls = cut.oid_to_ls[oid]
    cell_to_inoutcut = cut.ls_to_subfacet_to_inout[ls]
    cell_to_inoutcut, name, meta
  end

  tree1 = get_tree(geo1)
  tree2 = get_tree(geo2)
  newtree1 = replace_data(identity,conversion,tree1)
  newtree2 = replace_data(identity,conversion,tree2)
  subfacet_to_inoutcut1, orientation = compute_inoutboundary(newtree1)
  subfacet_to_inoutcut2 = compute_inoutcut(newtree2)
  subfacet_to_mask = lazy_map(Reindex(mask),cut.subfacets.cell_to_bgcell)
  subfacet_to_keep = lazy_map(
    (m,i,j) -> m && (i==INTERFACE) && (j==INTERFACE), subfacet_to_mask, subfacet_to_inoutcut1, subfacet_to_inoutcut2
  )
  newsubfacets = findall(subfacet_to_keep)
  neworientation = orientation[newsubfacets]
  fst = SubFacetData(cut.subfacets,newsubfacets,neworientation)
  SubFacetTriangulation(fst,cut.bgmodel)
end

function GhostSkeleton(mask::AbstractVector{Bool},cut::EmbeddedDiscretization)
  GhostSkeleton(mask,cut,ACTIVE_IN)
end

function GhostSkeleton(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,in_or_out)
  GhostSkeleton(mask,cut,in_or_out,cut.geo)
end

function GhostSkeleton(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,name::String)
  GhostSkeleton(mask,cut,ACTIVE_IN,name)
end

function GhostSkeleton(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,geo::CSG.Geometry)
  GhostSkeleton(mask,cut,ACTIVE_IN,geo)
end

function GhostSkeleton(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,in_or_out,name::String)
  geo = get_geometry(cut.geo,name)
  GhostSkeleton(mask,cut,in_or_out,geo)
end

function GhostSkeleton(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,in_or_out::Integer,geo::CSG.Geometry) 
  GhostSkeleton(mask,cut,ActiveInOrOut(in_or_out),geo)
end

function GhostSkeleton(mask::AbstractVector{Bool},cut::EmbeddedDiscretization,in_or_out,geo::CSG.Geometry)
  @notimplementedif in_or_out in (PHYSICAL_IN,PHYSICAL_OUT) """
    Not implemented but not needed in practice. Ghost stabilization can be integrated in full facets.
  """
  @assert in_or_out in (ACTIVE_IN,ACTIVE_OUT) || in_or_out.in_or_out in (IN,OUT,CUT)

  model = cut.bgmodel
  topo = get_grid_topology(model)
  D = num_cell_dims(model)

  cell_to_inoutcut = compute_bgcell_to_active_inoutcut(cut, in_or_out, geo)
  facet_to_cells = Table(get_faces(topo,D-1,D))
  facet_to_mask = fill(false,length(facet_to_cells))
  _fill_ghost_skeleton_mask!(facet_to_mask,facet_to_cells,cell_to_inoutcut,in_or_out.in_or_out)
  facet_to_mask .&= mask

  SkeletonTriangulation(model,facet_to_mask)
end

function _fill_ghost_skeleton_mask!(
  facet_to_mask,facet_to_cells::Table,cell_to_inoutcut,in_or_out
)
  for facet in eachindex(facet_to_cells)
    a = facet_to_cells.ptrs[facet]
    b = facet_to_cells.ptrs[facet+1]
    ncells_around = b-a
    ncells_around_cut = 0
    ncells_around_active = 0
    for cell_around in 1:ncells_around
      cell = facet_to_cells.data[a-1+cell_around]
      inoutcut = cell_to_inoutcut[cell]
      if (inoutcut == CUT)
        ncells_around_cut += 1
      end
      if (inoutcut == CUT) || (inoutcut == in_or_out)
        ncells_around_active += 1
      end
    end
    if (ncells_around_cut >0) && (ncells_around_active == 2)
      facet_to_mask[facet] = true
    end
  end
end
