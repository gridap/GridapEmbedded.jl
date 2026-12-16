
"""
    struct EmbeddedFacetDiscretization{Dc,Dp,T} <: AbstractEmbeddedDiscretization

This structure contains all the required information to build integration `Triangulations` 
for a cut model boundary.

## Constructors

    cut_facets(cutter::Cutter,background,geom)

## Properties

- `bgmodel::DiscreteModel`: the background mesh
- `geo::CSG.Geometry`: the geometry used to cut the background mesh
- `subfacets::SubFacetData`: collection of cut facets, attached to the background mesh
- `ls_to_facet_to_inoutcut::Vector{Vector{Int8}}`: list of IN/OUT/CUT states for each facet 
   in the background mesh, for each node in the geometry tree.
- `ls_to_subfacet_to_inoutcut::Vector{Vector{Int8}}`: list of IN/OUT/CUT states for each subfacet 
   in the cut part of the mesh, for each node in the geometry tree.

## Methods

- [`BoundaryTriangulation(cut::EmbeddedFacetDiscretization,in_or_out)`](@ref)
- [`SkeletonTriangulation(cut::EmbeddedFacetDiscretization,in_or_out)`](@ref)

"""
struct EmbeddedFacetDiscretization{Dc,Dp,T} <: AbstractEmbeddedDiscretization
  bgmodel::DiscreteModel{Dp,Dp}
  ls_to_facet_to_inoutcut::Vector{Vector{Int8}}
  subfacets::SubCellData{Dc,Dp,T}
  ls_to_subfacet_to_inout::Vector{Vector{Int8}}
  oid_to_ls::Dict{UInt,Int}
  geo::CSG.Geometry
end

function get_background_model(cut::EmbeddedFacetDiscretization)
  cut.bgmodel
end

function get_geometry(cut::EmbeddedFacetDiscretization)
  cut.geo
end

function SkeletonTriangulation(cut::EmbeddedFacetDiscretization)
  SkeletonTriangulation(cut,PHYSICAL_IN)
end

"""
    SkeletonTriangulation(cut::EmbeddedFacetDiscretization[, in_or_out=PHYSICAL_IN])
"""
function SkeletonTriangulation(
  cut::EmbeddedFacetDiscretization,
  in_or_out)

  facets = SkeletonTriangulation(cut.bgmodel)
  geo = cut.geo
  SkeletonTriangulation(facets,cut,in_or_out,geo)
end

function SkeletonTriangulation(cut::EmbeddedFacetDiscretization,name::String)
  SkeletonTriangulation(cut,PHYSICAL_IN,name)
end

function SkeletonTriangulation(cut::EmbeddedFacetDiscretization,geo::CSG.Geometry)
  SkeletonTriangulation(cut,PHYSICAL_IN,geo)
end

function SkeletonTriangulation(
  cut::EmbeddedFacetDiscretization,
  in_or_out,
  name::String)

  facets = SkeletonTriangulation(cut.bgmodel)
  geo = get_geometry(cut.geo,name)
  SkeletonTriangulation(facets,cut,in_or_out,geo)
end

function SkeletonTriangulation(
  cut::EmbeddedFacetDiscretization,
  in_or_out,
  geo::CSG.Geometry)

  facets = SkeletonTriangulation(cut.bgmodel)
  SkeletonTriangulation(facets,cut,in_or_out,geo)
end

function SkeletonTriangulation(
  facets::SkeletonTriangulation,
  cut::EmbeddedFacetDiscretization,
  in_or_out,
  name::String)

  geo = get_geometry(cut.geo,name)
  SkeletonTriangulation(facets,cut,in_or_out,geo)
end

function SkeletonTriangulation(
  facets::SkeletonTriangulation,
  cut::EmbeddedFacetDiscretization,
  in_or_out,
  geo::CSG.Geometry)

  facets1 = facets.⁺
  facets2 = facets.⁻
  trian1 = BoundaryTriangulation(facets1,cut,in_or_out,geo)
  trian2 = BoundaryTriangulation(facets2,cut,in_or_out,geo)
  SkeletonTriangulation(trian1,trian2)
end

function BoundaryTriangulation(
  cut::EmbeddedFacetDiscretization;
  tags=nothing)
  BoundaryTriangulation(cut,PHYSICAL_IN;tags=tags)
end

"""
    BoundaryTriangulation(cut::EmbeddedFacetDiscretization[, in_or_out=PHYSICAL_IN; tags=nothing])
"""
function BoundaryTriangulation(
  cut::EmbeddedFacetDiscretization,
  in_or_out;
  tags=nothing)

  facets = BoundaryTriangulation(cut.bgmodel;tags=tags)
  geo = cut.geo
  BoundaryTriangulation(facets,cut,in_or_out,geo)
end

function BoundaryTriangulation(
  cut::EmbeddedFacetDiscretization,
  name::String;
  tags=nothing)
  BoundaryTriangulation(cut,PHYSICAL_IN,name;tags=tags)
end

function BoundaryTriangulation(
  cut::EmbeddedFacetDiscretization,
  geo::CSG.Geometry;
  tags=nothing)
  BoundaryTriangulation(cut,PHYSICAL_IN,geo;tags=tags)
end

function BoundaryTriangulation(
  cut::EmbeddedFacetDiscretization,
  in_or_out,
  name::String;
  tags=nothing)

  facets = BoundaryTriangulation(cut.bgmodel;tags=tags)
  geo = get_geometry(cut.geo,name)
  BoundaryTriangulation(facets,cut,in_or_out,geo)
end

function BoundaryTriangulation(
  cut::EmbeddedFacetDiscretization,
  in_or_out,
  geo::CSG.Geometry;
  tags=nothing)

  facets = BoundaryTriangulation(cut.bgmodel;tags=tags)
  BoundaryTriangulation(facets,cut,in_or_out,geo)
end

function BoundaryTriangulation(
  facets::BoundaryTriangulation,
  cut::EmbeddedFacetDiscretization,
  in_or_out,
  name::String)

  geo = get_geometry(cut.geo,name)
  BoundaryTriangulation(facets,cut,in_or_out,geo)
end

function BoundaryTriangulation(
  facets::BoundaryTriangulation,
  cut::EmbeddedFacetDiscretization,
  in_or_out,
  geo::CSG.Geometry)

  n_bgfacets = num_facets(cut.bgmodel)
  bgfacet_to_mask = fill(false,n_bgfacets)
  bgfacet_to_mask[facets.glue.face_to_bgface] .= true
  bgfacet_to_lcell = fill(Int8(1),n_bgfacets)
  bgfacet_to_lcell[facets.glue.face_to_bgface] .= facets.glue.face_to_lcell

  bgfacet_to_inoutcut = compute_bgfacet_to_inoutcut(cut,geo)
  subfacet_to_inout = compute_subfacet_to_inout(cut,geo)
  BoundaryTriangulation(cut,in_or_out,bgfacet_to_mask,bgfacet_to_lcell,bgfacet_to_inoutcut,subfacet_to_inout)
end

"""
    InterfaceTriangulation([facets::SkeletonTriangulation,]cut::EmbeddedFacetDiscretization,in_or_out,geo_plus,geo_minus)
"""
function InterfaceTriangulation(
  cut::EmbeddedFacetDiscretization, in_or_out, geo_plus, geo_minus
)
  facets = SkeletonTriangulation(cut.bgmodel)
  InterfaceTriangulation(facets,cut,in_or_out,geo_plus,geo_minus)
end

function InterfaceTriangulation(
  facets::SkeletonTriangulation, cut::EmbeddedFacetDiscretization, 
  in_or_out, name_plus::String, name_minus::String
)
  geo_plus = get_geometry(cut.geo,name_plus)
  geo_minus = get_geometry(cut.geo,name_minus)
  InterfaceTriangulation(facets,cut,in_or_out,geo_plus,geo_minus)
end

function InterfaceTriangulation(
  facets::SkeletonTriangulation,
  cut::EmbeddedFacetDiscretization,
  in_or_out,
  geo_plus::CSG.Geometry,
  geo_minus::CSG.Geometry)

  bgfacet_to_mask = fill(false,num_facets(cut.bgmodel))
  bgfacet_to_mask[facets.⁺.glue.face_to_bgface] .= true
  subfacet_to_bgfacet = cut.subfacets.cell_to_bgcell

  # geo_plus seen from lcell a and geo_minus seen from lcell b, for (a,b) = (1,2) and (2,1)
  function states(a,b)
    lcell_a, lcell_b = Fill(Int8(a),length(bgfacet_to_mask)), Fill(Int8(b),length(bgfacet_to_mask))
    bgfacet_to_inoutcut = _compute_inoutcut_intersection.(
      _compute_bgfacet_to_inoutcut(cut,geo_plus,lcell_a),_compute_bgfacet_to_inoutcut(cut,geo_minus,lcell_b))
    subfacet_to_inout = _compute_inoutcut_intersection.(
      _compute_subfacet_to_inout(cut,geo_plus,lcell_a),_compute_subfacet_to_inout(cut,geo_minus,lcell_b))
    bgfacet_to_inoutcut, subfacet_to_inout
  end
  function has_pieces(bgfacet_to_inoutcut,subfacet_to_inout)
    mask = bgfacet_to_inoutcut .== IN
    mask[subfacet_to_bgfacet[subfacet_to_inout .== IN]] .= true
    mask
  end
  facets_12, subfacets_12 = states(1,2)
  facets_21, subfacets_21 = states(2,1)
  has_12 = has_pieces(facets_12,subfacets_12)
  has_21 = has_pieces(facets_21,subfacets_21)
  @notimplementedif any(bgfacet_to_mask .& has_12 .& has_21) "geo_plus on both sides of a facet"

  # ⁺ is the cell that sees geo_plus
  bgfacet_to_lcell = map(m -> m ? Int8(2) : Int8(1), has_21)
  bgfacet_to_inoutcut = map((l,a,b) -> l == 1 ? a : b, bgfacet_to_lcell, facets_12, facets_21)
  subfacet_to_inout = map((f,a,b) -> bgfacet_to_lcell[f] == 1 ? a : b, subfacet_to_bgfacet, subfacets_12, subfacets_21)

  plus = BoundaryTriangulation(
    cut,in_or_out,bgfacet_to_mask,bgfacet_to_lcell,bgfacet_to_inoutcut,subfacet_to_inout)
  minus = BoundaryTriangulation(
    cut,in_or_out,bgfacet_to_mask,Int8(3) .- bgfacet_to_lcell,bgfacet_to_inoutcut,subfacet_to_inout)
  return SkeletonTriangulation(plus,minus)
end

# Facets in `in_or_out` among the ones in `bgfacet_to_mask`, seen from the cells `bgfacet_to_lcell`
function BoundaryTriangulation(
  cut::EmbeddedFacetDiscretization,
  in_or_out::Tuple,
  bgfacet_to_mask::AbstractVector,
  bgfacet_to_lcell::AbstractVector,
  bgfacet_to_inoutcut::AbstractVector,
  subfacet_to_inout::AbstractVector)

  a = BoundaryTriangulation(
    cut,in_or_out[1],bgfacet_to_mask,bgfacet_to_lcell,bgfacet_to_inoutcut,subfacet_to_inout
  )
  b = BoundaryTriangulation(
    cut,in_or_out[2],bgfacet_to_mask,bgfacet_to_lcell,bgfacet_to_inoutcut,subfacet_to_inout
  )
  return iszero(num_cells(a)) ? b : lazy_append(a,b)
end

function BoundaryTriangulation(
  cut::EmbeddedFacetDiscretization,
  in_or_out::Integer,
  bgfacet_to_mask::AbstractVector,
  bgfacet_to_lcell::AbstractVector,
  bgfacet_to_inoutcut::AbstractVector,
  subfacet_to_inout::AbstractVector)

  mask = bgfacet_to_mask .& (bgfacet_to_inoutcut .== in_or_out)
  return BoundaryTriangulation(cut.bgmodel,mask,bgfacet_to_lcell)
end

function BoundaryTriangulation(
  cut::EmbeddedFacetDiscretization,
  in_or_out::ActiveInOrOut,
  bgfacet_to_mask::AbstractVector,
  bgfacet_to_lcell::AbstractVector,
  bgfacet_to_inoutcut::AbstractVector,
  subfacet_to_inout::AbstractVector)

  mask = bgfacet_to_mask .& ((bgfacet_to_inoutcut .== CUT) .| (bgfacet_to_inoutcut .== in_or_out.in_or_out))
  return BoundaryTriangulation(cut.bgmodel,mask,bgfacet_to_lcell)
end

function BoundaryTriangulation(
  cut::EmbeddedFacetDiscretization,
  in_or_out::CutInOrOut,
  bgfacet_to_mask::AbstractVector,
  bgfacet_to_lcell::AbstractVector,
  bgfacet_to_inoutcut::AbstractVector,
  subfacet_to_inout::AbstractVector)

  facet_mask = bgfacet_to_mask .& (bgfacet_to_inoutcut .== CUT)
  subfacet_mask = facet_mask[cut.subfacets.cell_to_bgcell] .& (subfacet_to_inout .== in_or_out.in_or_out)
  return SubFacetBoundaryTriangulation(cut,facet_mask,subfacet_mask,bgfacet_to_lcell)
end

function compute_bgfacet_to_inoutcut(cut::EmbeddedFacetDiscretization,geo::CSG.Geometry)
  _compute_inoutcut(cut,geo,cut.ls_to_facet_to_inoutcut)
end

function compute_subfacet_to_inout(cut::EmbeddedFacetDiscretization,geo::CSG.Geometry)
  _compute_inoutcut(cut,geo,cut.ls_to_subfacet_to_inout)
end

# Seen from the cells `bgfacet_to_lcell`: level sets are OUT on the cells outside their domain
function _compute_bgfacet_to_inoutcut(cut::EmbeddedFacetDiscretization,geo::CSG.Geometry,bgfacet_to_lcell)
  bgfacet_to_cell = _bgfacet_to_cell(cut,bgfacet_to_lcell)
  _compute_inoutcut(cut,geo,_restrict_to_domains(cut,cut.ls_to_facet_to_inoutcut,bgfacet_to_cell))
end

function _compute_subfacet_to_inout(cut::EmbeddedFacetDiscretization,geo::CSG.Geometry,bgfacet_to_lcell)
  subfacet_to_cell = _bgfacet_to_cell(cut,bgfacet_to_lcell)[cut.subfacets.cell_to_bgcell]
  _compute_inoutcut(cut,geo,_restrict_to_domains(cut,cut.ls_to_subfacet_to_inout,subfacet_to_cell))
end

function _compute_inoutcut(cut::EmbeddedFacetDiscretization,geo::CSG.Geometry,ls_to_values)
  function conversion(data)
    f,name,meta = data
    ls_to_values[cut.oid_to_ls[objectid(f)]], name, meta
  end
  newtree = replace_data(identity,conversion,get_tree(geo))
  compute_inoutcut(newtree)
end

# The `lcell`-th cell around each facet, 0 if there is none
function _bgfacet_to_cell(cut::EmbeddedFacetDiscretization,bgfacet_to_lcell)
  D = num_cell_dims(cut.bgmodel)
  bgfacet_to_cells = get_faces(get_grid_topology(cut.bgmodel),D-1,D)
  map((cells,lcell) -> lcell <= length(cells) ? cells[lcell] : zero(eltype(cells)), bgfacet_to_cells, bgfacet_to_lcell)
end

# Values of the level sets on the items (facets or subfacets) seen from `item_to_cell`
function _restrict_to_domains(cut::EmbeddedFacetDiscretization,ls_to_values,item_to_cell)
  D = num_cell_dims(cut.bgmodel)
  ls_to_values = copy(ls_to_values)
  for leaf in Leaves(get_tree(cut.geo))
    f = first(leaf.data)
    ls = cut.oid_to_ls[objectid(f)]
    cell_mask = get_domain_mask(cut.bgmodel,f,D)
    ls_to_values[ls] = map((v,c) -> iszero(c) || cell_mask[c] ? v : Int8(OUT), ls_to_values[ls], item_to_cell)
  end
  ls_to_values
end

"""
    struct SubFacetBoundaryTriangulation{Dc,Dp,T} <: Triangulation{Dc,Dp}

Triangulation of cut facets from the background mesh, i.e each of the facets 
in this triangulation is part of a background facet that has been cut by the geometry.

This differs from the the `SubFacetTriangulation` in that the facets in the `SubFacetTriangulation` 
are not cut background facets, but rather subfacets on the interior of a background cell.

They result from calling `Boundary` or `Skeleton` on an `EmbeddedFacetDiscretization` object.

    BoundaryTriangulation(cut::EmbeddedFacetDiscretization,in_or_out;tags=nothing)
    SkeletonTriangulation(cut::EmbeddedFacetDiscretization,in_or_out)

"""
struct SubFacetBoundaryTriangulation{Dc,Dp,T} <: Triangulation{Dc,Dp}
  facets::BoundaryTriangulation{Dc,Dp}
  subfacets::SubCellData{Dc,Dp,T}
  subfacet_to_facet::AbstractArray
  reffes::Vector{LagrangianRefFE{Dc}}
  cell_types::Vector{Int8}
  cell_ids
  cell_normals
  cell_ref_map
  subgrid

  function SubFacetBoundaryTriangulation(
    facets::BoundaryTriangulation{Dc,Dp},
    subfacets::SubCellData{Dc,Dp,T},
    subfacet_to_facet::AbstractArray) where {Dc,Dp,T}

    reffe = LagrangianRefFE(Float64,Simplex(Val{Dc}()),1)
    cell_types = fill(Int8(1),length(subfacets.cell_to_points))
    reffes = [reffe]
    glue = get_glue(facets,Val(Dc+1))
    subgrid = UnstructuredGrid(subfacets)

    cell_ids = lazy_map(Reindex(glue.tface_to_mface),subfacet_to_facet)
    cell_normals = lazy_map(Reindex(get_facet_normal(facets)),subfacet_to_facet)
    subfacet_to_facet_map = _setup_cell_ref_map(subfacets,subgrid)
    face_ref_map = lazy_map(Reindex(glue.tface_to_mface_map),subfacet_to_facet)
    cell_ref_map = lazy_map(∘,face_ref_map,subfacet_to_facet_map)

    new{Dc,Dp,T}(
      facets,
      subfacets,
      subfacet_to_facet,
      reffes,
      cell_types,
      cell_ids,
      cell_normals,
      cell_ref_map,
      subgrid)
  end
end

function SubFacetBoundaryTriangulation(
  cut::EmbeddedFacetDiscretization, facet_mask, subfacet_mask, facet_to_lcell
)
  bgmodel = get_background_model(cut)
  facets  = BoundaryTriangulation(bgmodel, facet_mask, facet_to_lcell)

  facet_to_bgfacet = facets.glue.face_to_bgface
  bgfacet_to_facet = Arrays.find_inverse_index_map(facet_to_bgfacet, num_facets(bgmodel))

  newsubfacets = findall(subfacet_mask)
  subfacets = SubCellData(cut.subfacets,newsubfacets)
  subfacet_to_facet = bgfacet_to_facet[subfacets.cell_to_bgcell]

  return SubFacetBoundaryTriangulation(facets,subfacets,subfacet_to_facet)
end

function get_background_model(a::SubFacetBoundaryTriangulation)
  get_background_model(a.facets)
end

function get_active_model(a::SubFacetBoundaryTriangulation)
  msg = """
  This is not implemented, but also not needed in practice.
  Embedded Grids implemented for integration, not interpolation.
  """
  @notimplemented  msg
end

function get_grid(a::SubFacetBoundaryTriangulation)
  a.subgrid
end

function get_glue(a::SubFacetBoundaryTriangulation{Dc},::Val{D}) where {Dc,D}
  if D == Dc
    tface_to_mface = a.subfacets.cell_to_bgcell
    tface_to_mface_map = _setup_cell_ref_map(a.subfacets,a.subgrid)
    FaceToFaceGlue(tface_to_mface,tface_to_mface_map,nothing)
  elseif D-1 == Dc
    tface_to_mface = a.cell_ids
    tface_to_mface_map = a.cell_ref_map
    FaceToFaceGlue(tface_to_mface,tface_to_mface_map,nothing)
  else
    nothing
  end
end

function get_facet_normal(trian::SubFacetBoundaryTriangulation)
  trian.cell_normals
end

