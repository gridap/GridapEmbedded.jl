module SubdomainLevelSetsTests

# Level sets defined on a sub-triangulation D_φ of the background model D:
#   Ω(φ) = {x ∈ D_φ : φ(x) < 0}, i.e. OUT outside D_φ. The zero level set may cross ∂D_φ.

using Test
using LinearAlgebra
using Gridap
using Gridap.Arrays, Gridap.ReferenceFEs, Gridap.Geometry, Gridap.CellData, Gridap.FESpaces
using GridapEmbedded
using GridapEmbedded.Interfaces, GridapEmbedded.LevelSetCutters
using GridapEmbedded.LevelSetCutters: DifferentiableTriangulation

bgcells(t) = get_glue(t,Val(num_cell_dims(get_background_model(t)))).tface_to_mface
area(t) = num_cells(t) == 0 ? 0.0 : sum(∫(1)Measure(t,2))

function box_cells(model,(x0,x1,y0,y1))
  inbox(c) = (p = sum(c)/length(c); x0 < p[1] < x1 && y0 < p[2] < y1)
  findall(inbox,collect1d(get_cell_coordinates(model)))
end

n = 10; h = 1/n
model = CartesianDiscreteModel((0,1,0,1),(n,n))
cells_φ = box_cells(model,(0.3,0.7,0.3,0.7))   # D_φ = [0.3,0.7]²
Ωφ = Triangulation(model,cells_φ)
Ωr = Triangulation(model,setdiff(1:num_cells(model),cells_φ))
Vφ = FESpace(Ωφ,ReferenceFE(lagrangian,Float64,1))

φh = interpolate(x -> x[1] - x[2] - 0.13,Vφ)   # P1-exact: all cut measures are exact
geoφ = DiscreteGeometry(φh,model,name="φ")
geoD = DiscreteGeometry(x -> -1.0,Ωφ,name="Dφ") # D_φ itself, never cut
geo = union(geoφ,!geoD)                         # Ω(φ) ∪ (D \ D_φ)

# φh on the whole model: plain nodal values, independent of the dof numbering
ls_values(g) = first(GridapEmbedded.CSG.get_tree(g).data)
φ_lin(x) = x[1] - x[2] - 0.13
φh_bg = interpolate(φ_lin,FESpace(model,ReferenceFE(lagrangian,Float64,1)))
φh_bg_D = interpolate(φ_lin,TrialFESpace(FESpace(model,ReferenceFE(lagrangian,Float64,1),dirichlet_tags="boundary"),φ_lin))
@test ls_values(DiscreteGeometry(φh_bg,model)) isa Vector{Float64}
@test ls_values(DiscreteGeometry(φh_bg_D,model)) == ls_values(DiscreteGeometry(φh_bg,model))
@test ls_values(geoφ) isa GridapEmbedded.LevelSetCutters.SubdomainValues

for cutter in (LevelSetCutter(),RecursivePlaneCutter())
  cutgeo = cut(cutter,model,geo)
  Ω = Triangulation(cutgeo,PHYSICAL)
  Ωact = Triangulation(cutgeo,ACTIVE)
  Γ = EmbeddedBoundary(cutgeo)
  Γr = BoundaryTriangulation(Interface(Ωr,Ωφ).⁺,cut_facets(cutter,model,geo),PHYSICAL_OUT,geo)
  Ωφ_in = Triangulation(cutgeo,PHYSICAL,"φ")

  @test area(Ωφ_in) ≈ 0.16 - 0.27^2/2
  @test area(Ω) ≈ area(Ωr) + area(Ωφ_in)
  @test area(Ωact) ≈ area(Ωr) + area(Triangulation(cutgeo,ACTIVE,"φ"))
  @test area(Γ) ≈ 0.27*sqrt(2)
  @test area(Γr) ≈ 2*0.27                       # ∂D_φ ∩ {φ > 0}
  cutf = cut_facets(cutter,model,geo)
  @test area(BoundaryTriangulation(Interface(Ωr,Ωφ).⁺,cutf,PHYSICAL_OUT,"φ")) ≈ 2*0.27
  @test area(SkeletonTriangulation(Interface(Ωr,Ωφ),cutf,PHYSICAL_OUT,"φ")) ≈ 2*0.27

  # Ω(φ) | Ω_r on ∂D_φ: each side of the facets sees its own level sets, ⁺ in the first geometry
  geoDc = !(geoD,name="Ωr")
  cutf_r = cut_facets(cutter,model,union(geoφ,geoDc))
  for facets in (Interface(Ωφ,Ωr),Interface(Ωr,Ωφ),Skeleton(model))
    Γφr = Interface(facets,cutf_r,PHYSICAL_IN,"φ","Ωr")
    @test area(Γφr) ≈ 1.6 - 2*0.27
    @test issubset(bgcells(Γφr.⁺),bgcells(Ωφ)) && issubset(bgcells(Γφr.⁻),bgcells(Ωr))
  end
  Γrφ = Interface(cutf_r,PHYSICAL_IN,geoDc,geoφ)
  @test area(Γrφ) ≈ 1.6 - 2*0.27
  @test issubset(bgcells(Γrφ.⁺),bgcells(Ωr)) && issubset(bgcells(Γrφ.⁻),bgcells(Ωφ))
  @test area(Interface(Interface(Ωφ,Ωr),cutf_r,PHYSICAL_OUT,"φ","Ωr")) ≈ 2*0.27
  @test area(Triangulation(cutgeo,PHYSICAL_OUT)) ≈ 0.27^2/2
  @test issubset(bgcells(Triangulation(cutgeo,ACTIVE,"φ")),bgcells(Ωφ))
  @test compute_bgcell_to_inoutcut(cutter,model,geo) == compute_bgcell_to_inoutcut(cutgeo,geo)
  Γg_φ = GhostSkeleton(cutgeo,"φ")
  @test issubset(bgcells(Γg_φ.plus),bgcells(Ωφ)) && issubset(bgcells(Γg_φ.minus),bgcells(Ωφ))
  @test num_cells(GhostSkeleton(cutgeo)) > num_cells(Γg_φ)
end

# CutFEM Poisson on Ω_r ∪ Ω(φ): Nitsche on Γ and on Γ_r, ghost penalty
cutgeo = cut(model,geo)
Ω = Triangulation(cutgeo,PHYSICAL)
Ωact = Triangulation(cutgeo,ACTIVE)
Γ = EmbeddedBoundary(cutgeo)
Γg = GhostSkeleton(cutgeo)
Γr = BoundaryTriangulation(Interface(Ωr,Ωφ).⁺,cut_facets(model,geo),PHYSICAL_OUT,geo)

u(x) = x[1] + 2x[2] - 0.5
V = FESpace(Ωact,ReferenceFE(lagrangian,Float64,1),dirichlet_tags="boundary")
U = TrialFESpace(V,u)
dΩ, dΓ, dΓr, dΓg = Measure(Ω,2), Measure(Γ,2), Measure(Γr,2), Measure(Γg,2)
nΓ, nΓr, nΓg = get_normal_vector(Γ), get_normal_vector(Γr), get_normal_vector(Γg)
γd, γg = 10.0, 0.1
a(u,v) = ∫(∇(v)⋅∇(u))dΩ +
  ∫((γd/h)*v*u - v*(nΓ⋅∇(u)) - (nΓ⋅∇(v))*u)dΓ +
  ∫((γd/h)*v*u - v*(nΓr⋅∇(u)) - (nΓr⋅∇(v))*u)dΓr +
  ∫((γg*h)*jump(nΓg⋅∇(v))*jump(nΓg⋅∇(u)))dΓg
l(v) = ∫((γd/h)*v*u - (nΓ⋅∇(v))*u)dΓ + ∫((γd/h)*v*u - (nΓr⋅∇(v))*u)dΓr
uh = solve(AffineFEOperator(a,l,U,V))
e = u - uh
@test sqrt(sum(∫(e*e)dΩ)) < 1e-10

# CSG: Ω_r ∪ (Ω(φ) \ hole)
geoC = DiscreteGeometry(x -> sqrt((x[1]-0.5)^2 + (x[2]-0.5)^2) - 0.17,Ωφ,name="hole")
c = cut(model,union(setdiff(geoφ,geoC),!geoD))
@test area(Triangulation(c,PHYSICAL)) ≈ area(Ωr) + area(Triangulation(c,PHYSICAL,setdiff(geoφ,geoC)))
@test area(Triangulation(c,PHYSICAL)) ≈ area(Ω) - area(Triangulation(cut(model,intersect(geoφ,geoC)),PHYSICAL))

# Two level sets on two overlapping triangulations
m = CartesianDiscreteModel((0,1,0,1),(20,20))
Ω1 = Triangulation(m,box_cells(m,(0.2,0.6,0.2,0.6)))
Ω2 = Triangulation(m,box_cells(m,(0.4,0.8,0.35,0.75)))
Ω12 = Triangulation(m,intersect(bgcells(Ω1),bgcells(Ω2)))
φ1(x) = sqrt((x[1]-0.42)^2 + (x[2]-0.40)^2) - 0.15
φ2(x) = x[1] + 0.5x[2] - 0.85
g1 = DiscreteGeometry(φ1,Ω1,name="1")
g2 = DiscreteGeometry(φ2,Ω2,name="2")
A(g) = area(Triangulation(cut(m,g),PHYSICAL))
L(g) = area(EmbeddedBoundary(cut(m,g)))
@test A(union(g1,g2)) + A(intersect(g1,g2)) ≈ A(g1) + A(g2) atol=1e-12
@test A(setdiff(g1,g2)) ≈ A(g1) - A(intersect(g1,g2)) atol=1e-12
@test A(!g1) ≈ 1 - A(g1) atol=1e-12
@test L(union(g1,g2)) < L(g1) + L(g2)
c12 = cut(m,union(g1,g2))
@test issubset(bgcells(Triangulation(c12,ACTIVE,"1")),bgcells(Ω1))
@test issubset(bgcells(Triangulation(c12,ACTIVE,"2")),bgcells(Ω2))
# reference: level sets defined everywhere, cut on the sub-models
function A_ref(Ω,fs...)
  mΩ = get_active_model(Ω)
  X = collect1d(get_node_coordinates(mΩ))
  gs = [DiscreteGeometry(map(f,X),X) for f in fs]
  area(Triangulation(cut(mΩ,length(gs) == 1 ? gs[1] : intersect(gs...)),PHYSICAL))
end
@test A(g1) ≈ A_ref(Ω1,φ1) atol=1e-12
@test A(g2) ≈ A_ref(Ω2,φ2) atol=1e-12
@test A(intersect(g1,g2)) ≈ A_ref(Ω12,φ1,φ2) atol=1e-12
# mixed with an analytical geometry (defined everywhere)
d0 = disk(0.1,x0=Point(0.8,0.2))
@test A(union(g1,d0)) ≈ A(g1) + A(d0) atol=1e-12

# Shape derivatives w.r.t. φh ∈ V(D_φ), for a level set crossing ∂D_φ
wh = interpolate(x -> 1 + x[1]^2 + 0.5x[2],FESpace(model,ReferenceFE(lagrangian,Float64,1)))
ψh = interpolate(x -> sqrt((x[1]-0.62)^2 + (x[2]-0.48)^2) - 0.17,Vφ)
function J(ψ)
  cj = cut(model,DiscreteGeometry(FEFunction(Vφ,ψ),model))
  sum(∫(wh)Measure(Triangulation(cj,PHYSICAL),2)) + sum(∫(wh)Measure(EmbeddedBoundary(cj),2))
end
c = cut(model,DiscreteGeometry(ψh,model))
dΩ = Measure(DifferentiableTriangulation(Triangulation(c,PHYSICAL),Vφ),2)
dΓ = Measure(DifferentiableTriangulation(EmbeddedBoundary(c),Vφ),2)
dJ = assemble_vector(gradient(ψ -> ∫(wh)dΩ + ∫(wh)dΓ,ψh),Vφ)
x = get_free_dof_values(ψh)
for k in 1:3
  d = [sin(1.7k*i + 0.3k) for i in eachindex(x)]
  fd = (J(x .+ 1e-6 .* d) - J(x .- 1e-6 .* d))/2e-6
  @test dot(dJ,d) ≈ fd rtol=1e-5
end

end # module
