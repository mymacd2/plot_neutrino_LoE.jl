
proj_dir = "/Users/kiara/harvard_grad/research_projects/project_TANDEM/"
using Pkg
Pkg.activate( proj_dir )

include( PalomaPath * "/scripts/setup_CairoMakie.jl" )
plotpath = proj_dir*"figures/"

# using Revise
using MilkyWayGalaxy
using GalacticNeutrinos
using AsymmetricMeasurements
using StructArrays
using DelimitedFiles

include(proj_dir*"scripts/setup_disjoint_spatial_term.jl")
gasmodel_name = :GALPROPInferred
# gasmodel_name = :JohannessonAnalytic
# gasmodel_name = :MertschBayesian
# gasmodel_name = :SodingBayesian
gas_j(x) = ( SolarCentered{Spherical}(x).r < 0.1kpc ) ? 
    0*cm^(-3) : gasmodels[gasmodel_name](x)
    
f_spatial(x) = CR_i(x) * gas_j(x)


using ParticleCrossSections
begin
# integral of GSF flux
u = 2.7:0.05:6.7   # < -- adjusting u is very important !!
#

    begin
    # p-p 
        f, f_low, f_up = GalacticNeutrinos.load_GSF_flux( cr_nuclei[1] );

        d_xsec( u, v ) = sum( 
            ParticleCrossSections.dσ_nucnuc_AAfrag( 
                exp10.(u)*1GeV, exp10.(v)*1GeV, 
                Particle("p+"), Particle("p+"),
                Particle(pid) 
            ) for pid in (12, -12, 14, -14)
        )

        # d_xsec( u, v ) = aafragpy.get_cross_section( 
        #     "nu_all", "p-p", exp10(u), exp10(v)
        # )[1][1] * mb/GeV

        g1 = calc_emissivity_per_target.(u, Ref(f), Ref(d_xsec) )
        g1_low = calc_emissivity_per_target.(u, Ref(f_low), Ref(d_xsec) )
        g1_up = calc_emissivity_per_target.(u, Ref(f_up), Ref(d_xsec) )

        # aafrag_xs = ( get_dsig_aafrag( "p-p", targ ) for targ in ("nu_e", "nu_mu", "anu_e", "anu_mu") )
        # d_xsec_v2( E1, E2 ) = sum( xs(E1, E2) for xs in aafrag_xs )
        # g1 = calc_emissivity_per_target.(u, Ref(f), Ref(d_xsec_v2) )
        # g1_low = calc_emissivity_per_target.(u, Ref(f_low), Ref(d_xsec_v2) )
        # g1_up = calc_emissivity_per_target.(u, Ref(f_up), Ref(d_xsec_v2) )

        unit_g = unit( g1[1] )

        g1 = StructArray( AsymmetricMeasurement.(
            g1,
            g1 .- g1_low,
            g1_up .- g1
        )) / ( 1 * unit_g )
    end;

    begin
    # He-p 
        f, f_low, f_up = GalacticNeutrinos.load_GSF_flux( cr_nuclei[2] )

        d_xsec( u, v ) = sum( 
            ParticleCrossSections.dσ_nucnuc_AAfrag( 
                exp10.(u)*1GeV, exp10.(v)*1GeV, 
                isotopes[2,4], Particle("p+"),
                Particle(pid) 
            ) for pid in (12, -12, 14, -14)
        )


        g2 = calc_emissivity_per_target.(u, Ref(f), Ref(d_xsec) )
        g2_low = calc_emissivity_per_target.(u, Ref(f_low), Ref(d_xsec) )
        g2_up = calc_emissivity_per_target.(u, Ref(f_up), Ref(d_xsec) )

        g2 = StructArray( AsymmetricMeasurement.(
            g2,
            g2 .- g2_low,
            g2_up .- g2
        )) / ( 1 * unit_g )
    end;

g = ( g1 .+ g2 ) * (1 * unit_g)
end


f_xs_gal(E) = σ_tot_CCDIS(E, Particle(12)) + σ_tot_NCDIS(E, Particle(12))

g2 = g.val .* f_xs_gal.( exp10.(u) * GeV )

# x = L/E
# dL dE = E dE dx 

# ∫ dx dN/dx = N = ∫ dE ∫ dr ϵ(r,l,b,E)
# -> dN/dx = ∫ E dE ϵ(..., E)

# dE = E log(10) du 
# -> dN/dx = ∫ du log(10) ϵ(..., u)
# -> dN/dx = ∫ du log(10) [ g(u) E^(-2.7) ] f( 2piEx, Ω )

# lines( u, g2 )

function calc_dN_dLoE( x, Ω, u, g, f )

    E = exp10.(u) * GeV
    # r = unnatural.(kpc, E * x )
    r = uconvert.(kpc, E * x )
    
    uconvert( 
        GeV * ( s * sr * km)^(-1),
        sum( 
            E.^(-27//10 + 2) .* 
            g .* #f_xs_gal.( exp10.(u)*GeV ) .* 
            f.( SolarCentered.( Spherical.(r, Ω.l, Ω.b) ) )
        ) * step(u) * log(10), #* ( 1cm / natural(1cm) ) 
    )

end

# x = (8kpc / (1TeV * 2pi))
# Ω = Galactic(30°, 0°)
# # calc_dN_dLoE( x, Ω, u, g.val, f_spatial )
# # @time calc_dN_dLoE( x, Ω, u, g2, f_spatial )

# u_y = 1/(s*sr)
# u_x = 1km/GeV
# x = unnatural.( km/GeV, exp10.( 10:0.05:18 ) * eV^(-2))
# @time dphi_dx = [ calc_dN_dLoE( x, Ω, u, g2, f_spatial ) for x in x ]


# dphi_dx[ dphi_dx .<= 0 * unit(dphi_dx[1]) ] .= 1e-50 * dphi_dx[1]

# # fig, ax = lines( x1/(1km/GeV), 1e40 * (x1 .* dphi_dx)/u_y, 
# #     axis=(xscale=log10, yscale=log10, limits=((1e9, 1e16), (1e-20, 1e0))) 
# # )
# lines!( ax, x1/(1km/GeV), 1e40 * (x1 .* dphi_dx)/u_y, 
# ); fig 

# # ----
# u_mat = unit(dphi_dx[1])
# vals_logx = log10.( x / u_x )
# tab = reduce( hcat, [vals_logx, dphi_dx/u_mat] )
# writedlm( proj_dir * "saved_output/fluxes_dLoE/gal_0.0_.txt", tab )


# v_sky = IntegrationVolume{Galactic}( ((-180°, 180°), (-90°, 90°)), Galactic(1.0°,1°) )

lcut = 80
dϕ = 1


# win = "inner"
# v_sky = IntegrationVolume{Galactic}( ((-lcut*°, lcut*°), (-10°, 10°)), Galactic(dϕ*°,dϕ*°) )

# win = "high"
# v_sky = [     
#     IntegrationVolume{Galactic}( ((-180°, 180°), (10°, 90°)), Galactic(dϕ*°,dϕ*°) ),
#     IntegrationVolume{Galactic}( ((-180°, 180°), (-90°, -10°)), Galactic(dϕ*°,dϕ*°) ),
# ]

win = "outer"
v_sky = IntegrationVolume{Galactic}( ((lcut*°, (360 - lcut)°), (-10°, 10°)), Galactic(dϕ*°,dϕ*°) )

# @time integrate_over_volume(
#     ( dir -> calc_dN_dLoE(x, dir, u, g2, f_spatial) ),
#     v_sky
# )

u_x = 1km/GeV
x = unnatural.( km/GeV, exp10.( 10:0.1:15 ) * eV^(-2) )
dR_dLoE = [ @time integrate_over_volume(
        ( dir -> calc_dN_dLoE(x, dir, u, g2, f_spatial) ),
        v_sky
    ) for x in x 
]

u_mat = (1GeV/km/s)

vals_logx = log10.( x / u_x )
tab = reduce( hcat, [vals_logx, dR_dLoE/u_mat] )
writedlm( proj_dir * "saved_output/fluxes_dLoE/gal_$(win).txt", tab )

