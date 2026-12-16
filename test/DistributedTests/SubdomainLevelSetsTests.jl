module DistributedSubdomainLevelSetsTests

# Level sets defined on a sub-triangulation D_φ, and restriction to a triangulation Ωt,
# for distributed models. D_φ crosses the part interfaces.

using Test
using LinearAlgebra
using Gridap
using Gridap.Arrays, Gridap.Geometry
using GridapDistributed
using PartitionedArrays
using GridapEmbedded
using GridapEmbedded.Interfaces, GridapEmbedded.LevelSetCutters
using GridapEmbedded.LevelSetCutters: DifferentiableTriangulation

area(t) = sum(∫(1)Measure(t,2))
num_owned_cells(t) = reduce(+,map(num_cells,local_views(t)),init=0)
bgcells(t) = sort(get_glue(t,Val(num_cell_dims(get_background_model(t)))).tface_to_mface)
same_cells(t1,t2) = reduce(&,map((a,b) -> bgcells(a) == bgcells(b),local_views(t1),local_views(t2)),init=true)

function cells_in_box(model)
  inbox(c) = (p = sum(c)/length(c); 0.3 < p[1] < 0.7 && 0.3 < p[2] < 0.7)
  findall(inbox,collect1d(get_cell_coordinates(model)))
end

function main(distribute,parts)
  ranks = distribute(LinearIndices((prod(parts),)))
  model = CartesianDiscreteModel(ranks,parts,(0,1,0,1),(10,10))

  # D_φ = [0.3,0.7]², without ghost cells (as users usually get it)
  Ωφ_ghost = GridapDistributed.DistributedTriangulation(
    map(m -> Triangulation(m,cells_in_box(m)),local_views(model)),model)
  Ωφ = GridapDistributed.remove_ghost_cells(Ωφ_ghost,get_cell_gids(model))
  Vφ = FESpace(Ωφ,ReferenceFE(lagrangian,Float64,1))

  φh = interpolate(x -> x[1] - x[2] - 0.13,Vφ)
  geoφ = DiscreteGeometry(φh,model,name="φ")
  geoD = DiscreteGeometry(x -> -1.0,Ωφ,name="Dφ") # D_φ itself, never cut
  geo = union(geoφ,!geoD)                         # Ω(φ) ∪ (D \ D_φ)
  cutgeo = cut(model,geo)                         # checks that all parts agree on the ghost cells

  A_φ = 0.16 - 0.27^2/2
  @test area(Triangulation(cutgeo,PHYSICAL,"φ")) ≈ A_φ
  @test area(Triangulation(cutgeo,PHYSICAL)) ≈ 0.84 + A_φ
  @test area(Triangulation(cutgeo,PHYSICAL_OUT)) ≈ 0.27^2/2
  @test area(EmbeddedBoundary(cutgeo)) ≈ 0.27*sqrt(2)

  # Restriction to Ωt = D_φ
  @test area(Triangulation(Ωφ,cutgeo)) ≈ A_φ
  @test area(Triangulation(Ωφ,cutgeo,PHYSICAL_OUT)) ≈ 0.27^2/2
  @test area(Triangulation(Ωφ,cutgeo,PHYSICAL,geoφ)) ≈ A_φ
  @test area(EmbeddedBoundary(Ωφ,cutgeo)) ≈ 0.27*sqrt(2)
  @test same_cells(Triangulation(Ωφ,cutgeo,ACTIVE),Triangulation(cutgeo,ACTIVE,"φ"))
  @test num_owned_cells(GhostSkeleton(Ωφ,cutgeo)) == num_owned_cells(GhostSkeleton(cutgeo,"φ"))
  @test num_owned_cells(GhostSkeleton(Ωφ,cutgeo)) < num_owned_cells(GhostSkeleton(cutgeo))

  # Ω(φ) | Ω_r on ∂D_φ, ⁺ in Ω(φ)
  geoDc = !(geoD,name="Ωr")
  cutf = cut_facets(model,union(geoφ,geoDc))
  Γφr = Interface(cutf,PHYSICAL_IN,"φ","Ωr")
  @test area(Γφr) ≈ 1.6 - 2*0.27
  @test area(Interface(cutf,PHYSICAL_IN,geoφ,geoDc)) ≈ 1.6 - 2*0.27
  @test reduce(&,map((Γ,m) -> issubset(bgcells(Γ.⁺),cells_in_box(m)),local_views(Γφr),local_views(model)),init=true)

  # Shape derivatives w.r.t. φh ∈ V(D_φ), for a level set crossing ∂D_φ.
  # NOTE: every part owns some cells inside it. Otherwise, the local triangulations do not
  # all have the same type, and the distributed AD silently returns zero.
  ψh = interpolate(x -> sqrt((x[1]-0.55)^2 + (x[2]-0.5)^2) - 0.19,Vφ)
  function J(ψ)
    cj = cut(model,DiscreteGeometry(FEFunction(Vφ,ψ),model))
    area(Triangulation(cj,PHYSICAL)) + area(EmbeddedBoundary(cj))
  end
  c = cut(model,DiscreteGeometry(ψh,model))
  dΩ = Measure(DifferentiableTriangulation(Triangulation(c,PHYSICAL),Vφ),2)
  dΓ = Measure(DifferentiableTriangulation(EmbeddedBoundary(c),Vφ),2)
  dJ = assemble_vector(gradient(ψ -> ∫(1)dΩ + ∫(1)dΓ,ψh),Vφ)
  x = get_free_dof_values(ψh)
  d = get_free_dof_values(interpolate(x -> sin(5x[1])*cos(3x[2]),Vφ))
  fd = (J(x + 1e-6*d) - J(x - 1e-6*d))/2e-6
  @test dot(dJ,d) ≈ fd rtol=1e-5
end

end # module
