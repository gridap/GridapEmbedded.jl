module RestrictedTriangulationsTests

# Triangulation(Ωt,cutgeo,...), EmbeddedBoundary(Ωt,cutgeo,...), GhostSkeleton(Ωt,cutgeo,...):
# restriction to a triangulation Ωt (or a mask) of the background model.

using Test
using LinearAlgebra
using Gridap
using Gridap.Arrays, Gridap.Geometry, Gridap.CellData, Gridap.FESpaces
using GridapEmbedded
using GridapEmbedded.Interfaces, GridapEmbedded.LevelSetCutters
using GridapEmbedded.Interfaces: SubCellTriangulation, SubFacetTriangulation
using GridapEmbedded.Interfaces: bgcell_mask, bgfacet_mask
using GridapEmbedded.LevelSetCutters: DifferentiableTriangulation

bgcells(t) = get_glue(t,Val(num_cell_dims(get_background_model(t)))).tface_to_mface
sortedcells(t) = sort(bgcells(t))
skel_facets(t) = sort(get_glue(t.plus,Val(1)).tface_to_mface)
area(t) = num_cells(t) == 0 ? 0.0 : sum(∫(1)Measure(t,2))
cells_where(f,model) = findall(c -> f(sum(c)/length(c)),collect1d(get_cell_coordinates(model)))

model = CartesianDiscreteModel((0,1,0,1),(10,10))

# Reference: cutting again, with Ωt as a geometry that is never cut
g = disk(0.27,x0=Point(0.45,0.5),name="disk")
Ωt = Triangulation(model,cells_where(p -> p[1] < 0.5,model))
gT = DiscreteGeometry(x -> -1.0,Ωt,name="T")
c = cut(model,g)
ref_in = cut(model,intersect(g,gT))
ref_out = cut(model,intersect(!g,gT))
for (X,ref,Y) in ((PHYSICAL_IN,ref_in,PHYSICAL_IN),(PHYSICAL_OUT,ref_out,PHYSICAL_IN),
                  (ACTIVE_IN,ref_in,ACTIVE_IN),(ACTIVE_OUT,ref_out,ACTIVE_IN),
                  (IN,ref_in,IN),(OUT,ref_out,IN),(CUT,ref_in,CUT))
  t, r = Triangulation(Ωt,c,X), Triangulation(ref,Y)
  @test area(t) ≈ area(r) atol=1e-14
  @test typeof(t) == typeof(r)
end
@test area(Triangulation(Ωt,c,PHYSICAL)) + area(Triangulation(Ωt,c,PHYSICAL_OUT)) ≈ 0.5
Γt = EmbeddedBoundary(Ωt,c)
@test Γt isa SubFacetTriangulation
@test area(Γt) ≈ area(EmbeddedBoundary(ref_in)) atol=1e-14
@test skel_facets(GhostSkeleton(Ωt,c)) == skel_facets(GhostSkeleton(ref_in))

# Masks directly
@test sortedcells(Triangulation(bgcell_mask(Ωt),c,ACTIVE)) == sortedcells(Triangulation(Ωt,c,ACTIVE))
@test skel_facets(GhostSkeleton(bgfacet_mask(Ωt),c)) == skel_facets(GhostSkeleton(Ωt,c))

# All signatures
cg = cut(model,union(g,gT))
gd = GridapEmbedded.CSG.get_geometry(cg.geo,"disk")
@test area(Triangulation(Ωt,cg,"disk")) ≈ area(Triangulation(Ωt,c,PHYSICAL))
@test area(Triangulation(Ωt,cg,gd)) ≈ area(Triangulation(Ωt,c,PHYSICAL))
@test area(Triangulation(Ωt,cg,ACTIVE,"disk")) ≈ area(Triangulation(Ωt,c,ACTIVE))
@test area(Triangulation(Ωt,cg,PHYSICAL,gd)) ≈ area(Triangulation(Ωt,c,PHYSICAL))
@test area(EmbeddedBoundary(Ωt,cg,"disk")) ≈ area(Γt)
@test area(EmbeddedBoundary(Ωt,cg,gd)) ≈ area(Γt)
@test num_cells(GhostSkeleton(Ωt,cg,"disk")) == num_cells(GhostSkeleton(Ωt,c))
@test num_cells(GhostSkeleton(Ωt,cg,gd)) == num_cells(GhostSkeleton(Ωt,c))
@test num_cells(GhostSkeleton(Ωt,cg,ACTIVE,"disk")) == num_cells(GhostSkeleton(Ωt,c))
@test num_cells(GhostSkeleton(Ωt,cg,ACTIVE_OUT,gd)) == num_cells(GhostSkeleton(Ωt,c,ACTIVE_OUT))

# The whole background model is the stock call
Ωbg = Triangulation(model)
for X in (PHYSICAL,PHYSICAL_OUT,ACTIVE,ACTIVE_OUT,IN,OUT,CUT)
  @test typeof(Triangulation(Ωbg,c,X)) == typeof(Triangulation(c,X))
  @test area(Triangulation(Ωbg,c,X)) == area(Triangulation(c,X))
end

# Ωt can be any triangulation glued to background cells
c2 = cut(model,disk(0.2,x0=Point(0.5,0.3)))
Ωa2 = Triangulation(c2,ACTIVE)
@test issubset(bgcells(Triangulation(Ωa2,c,ACTIVE)),bgcells(Ωa2))
@test sortedcells(Triangulation(Triangulation(c2,CUT_IN),c,ACTIVE)) ==
      sortedcells(Triangulation(Triangulation(c2,CUT),c,ACTIVE))

# With a level set on a subdomain D_φ: restricting to D_φ / to D \ D_φ
cells_φ = cells_where(p -> 0.3 < p[1] < 0.7 && 0.3 < p[2] < 0.7,model)
Ωφ = Triangulation(model,cells_φ)
Ωr = Triangulation(model,setdiff(1:num_cells(model),cells_φ))
Vφ = FESpace(Ωφ,ReferenceFE(lagrangian,Float64,1))
geoφ = DiscreteGeometry(interpolate(x -> x[1] - x[2] - 0.13,Vφ),model,name="φ")
geoD = DiscreteGeometry(x -> -1.0,Ωφ,name="Dφ")
cutgeo = cut(model,union(geoφ,!geoD))
@test sortedcells(Triangulation(Ωφ,cutgeo,ACTIVE)) == sortedcells(Triangulation(cutgeo,ACTIVE,"φ"))
@test area(Triangulation(Ωφ,cutgeo)) ≈ 0.16 - 0.27^2/2
@test area(Triangulation(Ωφ,cutgeo,PHYSICAL_OUT)) ≈ 0.27^2/2
@test area(EmbeddedBoundary(Ωφ,cutgeo)) ≈ 0.27*sqrt(2)
Ωr_phys = Triangulation(Ωr,cutgeo,PHYSICAL)
@test Ωr_phys isa Gridap.Geometry.BodyFittedTriangulation
@test sortedcells(Ωr_phys) == sortedcells(Ωr)
@test num_cells(EmbeddedBoundary(Ωr,cutgeo)) == 0
@test skel_facets(GhostSkeleton(Ωφ,cutgeo)) == skel_facets(GhostSkeleton(cutgeo,"φ"))
@test num_cells(GhostSkeleton(Ωφ,cutgeo)) < num_cells(GhostSkeleton(cutgeo))

# Shape derivatives through restricted triangulations
Ωs = Triangulation(model,cells_where(p -> p[2] < 0.5,model))
wh = interpolate(x -> 1 + x[1]^2 + 0.5x[2],FESpace(model,ReferenceFE(lagrangian,Float64,1)))
ψh = interpolate(x -> sqrt((x[1]-0.62)^2 + (x[2]-0.48)^2) - 0.17,Vφ)
function J(ψ)
  cj = cut(model,DiscreteGeometry(FEFunction(Vφ,ψ),model))
  sum(∫(wh)Measure(Triangulation(Ωs,cj,PHYSICAL),2)) + sum(∫(wh)Measure(EmbeddedBoundary(Ωs,cj),2))
end
cψ = cut(model,DiscreteGeometry(ψh,model))
Ωin, Γin = Triangulation(Ωs,cψ,PHYSICAL), EmbeddedBoundary(Ωs,cψ)
@test Ωin.a isa SubCellTriangulation
dΩ = Measure(DifferentiableTriangulation(Ωin,Vφ),2)
dΓ = Measure(DifferentiableTriangulation(Γin,Vφ),2)
dJ = assemble_vector(gradient(ψ -> ∫(wh)dΩ + ∫(wh)dΓ,ψh),Vφ)
x = get_free_dof_values(ψh)
@test norm(dJ) > 0
for k in 1:3
  d = [sin(1.7k*i + 0.3k) for i in eachindex(x)]
  fd = (J(x .+ 1e-6 .* d) - J(x .- 1e-6 .* d))/2e-6
  @test dot(dJ,d) ≈ fd rtol=1e-5
end

end # module
