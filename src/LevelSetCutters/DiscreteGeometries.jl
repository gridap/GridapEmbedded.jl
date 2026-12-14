
"""
    struct DiscreteGeometry{D,T} <: CSG.Geometry
      tree::Node
      point_to_coords::Vector{Point{D,T}}
    end

## Constructors

    DiscreteGeometry(φh::FEFunction,model::DiscreteModel;name::String="")
    DiscreteGeometry(f::Function,model::DiscreteModel;name::String="")
    DiscreteGeometry(f::Function,Ω::Triangulation;name::String="")

"""
struct DiscreteGeometry{D,T} <: CSG.Geometry
  tree::Node
  point_to_coords::Vector{Point{D,T}}
end

get_tree(a::DiscreteGeometry) = a.tree

similar_geometry(a::DiscreteGeometry,tree::Node) = DiscreteGeometry(tree,a.point_to_coords)

function compatible_geometries(a::DiscreteGeometry,b::DiscreteGeometry)
  @assert a.point_to_coords === b.point_to_coords || a.point_to_coords == b.point_to_coords
  (a,b)
end

function compatible_geometries(a::DiscreteGeometry,b::AnalyticalGeometry)
  a, discretize(b,a.point_to_coords)
end

function compatible_geometries(b::AnalyticalGeometry,a::DiscreteGeometry)
  discretize(b,a.point_to_coords), a
end

function discretize(a::AnalyticalGeometry,model::DiscreteModel)
  discretize(a,get_grid(model))
end

function discretize(a::AnalyticalGeometry,grid::Grid)
  discretize(a,get_node_coordinates(grid))
end

function discretize(a::AnalyticalGeometry,point_to_coords::AbstractArray{<:Point})
  discretize(a,collect1d(point_to_coords))
end

function discretize(a::AnalyticalGeometry,point_to_coords::Vector{<:Point})
  tree = get_tree(a)
  j_to_fun, oid_to_j = _find_unique_leaves(tree)
  j_to_ls = [ fun.(point_to_coords) for fun in j_to_fun ]

  function conversion(data)
    f,name,meta = data
    oid = objectid(f)
    j = oid_to_j[oid]
    ls = j_to_ls[j]
    ls, name, meta
  end

  newtree = replace_data(identity,conversion,tree)
  DiscreteGeometry(newtree,point_to_coords)
end

function _find_unique_leaves(tree)
  i_to_fun = map(n->first(n.data),collect(Leaves(tree)))
  i_to_oid = map(objectid,i_to_fun)
  j_to_oid = unique(i_to_oid)
  j_to_i = collect(Int,indexin(j_to_oid,i_to_oid))
  j_to_fun = i_to_fun[j_to_i]
  oid_to_j = Dict{UInt,Int}( [oid=>j for (j,oid) in enumerate(j_to_oid)] )

  j_to_fun, oid_to_j
end

function DiscreteGeometry(f::Function,model::DiscreteModel;name::String="")
  geo = AnalyticalGeometry(f;name=name)
  discretize(geo,model)
end

function DiscreteGeometry(f::Function,Ω::Triangulation;name::String="")
  geo = AnalyticalGeometry(f;name=name)
  discretize(geo,Ω)
end

function DiscreteGeometry(
  point_to_value::AbstractVector,point_to_coords::AbstractVector;name::String="")
  data = (point_to_value,name,nothing)
  tree = Leaf(data)
  DiscreteGeometry(tree,point_to_coords)
end

# Level sets defined on a subdomain

struct SubdomainValues{T,A<:AbstractVector{T},B<:Triangulation} <: AbstractVector{T}
  values::A
  domain::B
end

Base.size(a::SubdomainValues) = size(a.values)
Base.getindex(a::SubdomainValues,i::Integer) = a.values[i]
Base.IndexStyle(::Type{<:SubdomainValues}) = IndexLinear()

_map_values(f,a::AbstractVector) = map(f,a)
_map_values(f,a::SubdomainValues) = SubdomainValues(map(f,a.values),a.domain)

function discretize(a::AnalyticalGeometry,Ω::Triangulation)
  geo = discretize(a,get_background_model(Ω))
  tree = get_tree(geo)
  j_to_ls, oid_to_j = _find_unique_leaves(tree)
  j_to_sls = [ SubdomainValues(ls,Ω) for ls in j_to_ls ]

  function conversion(data)
    ls,name,meta = data
    j_to_sls[oid_to_j[objectid(ls)]], name, meta
  end

  newtree = replace_data(identity,conversion,tree)
  DiscreteGeometry(newtree,geo.point_to_coords)
end

# NOTE 1: This assumes that the level set φh is 1st order, i.e that there is a 1-to-1 correspondence
# between nodes in the mesh and dofs in φh. 
# Even if we allowed higher order, the cuts are always linear. Not only it would be a waste
# of time to use higher order, but cuts could actually be wrong.
# This might be developped in the future.
# NOTE 2: When φh has complex-valued DOFs, we define the geometry using the real part of the dofs.
function DiscreteGeometry(φh::CellField,model::DiscreteModel;name::String="")
  Ω, Ωbg = get_triangulation(φh), Triangulation(model)
  @check is_change_possible(Ω,Ωbg) "φh must be defined on a triangulation of model"
  grid = get_grid(model)
  T = real(eltype(get_free_dof_values(φh)))
  point_to_value = ones(T,num_nodes(grid)) # nodes outside Ω: ignored
  for (nodes,values) in zip(get_cell_node_ids(grid),get_cell_dof_values(φh,Ωbg))
    if !isempty(values) # cells outside Ω have no dofs
      point_to_value[nodes] .= real.(values)
    end
  end
  point_to_coords = collect1d(get_node_coordinates(grid))
  covers_model = num_cells(Ω) == num_cells(model)
  values = covers_model ? point_to_value : SubdomainValues(point_to_value,Ω)
  DiscreteGeometry(values,point_to_coords;name)
end

# Mask on the cells of `grid`, which are the d-faces of the background model (d = num_cell_dims(grid)),
# true for the d-faces in the closure of `Ω`.
function _domain_mask(Ω::Triangulation,grid::Grid)
  model = get_background_model(Ω)
  D, d = num_cell_dims(model), num_cell_dims(grid)
  @check num_cells(grid) == num_faces(model,d)
  mask = fill(false,num_cells(grid))
  cell_to_faces = get_faces(get_grid_topology(model),D,d)
  for (faces,in_Ω) in zip(cell_to_faces,bgcell_mask(Ω))
    if in_Ω
      mask[faces] .= true
    end
  end
  mask
end
