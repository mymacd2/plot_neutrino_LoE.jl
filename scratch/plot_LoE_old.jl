
proj_dir = "/Users/kiara/harvard_grad/research_projects/project_TANDEM/"
using Pkg
Pkg.activate( proj_dir )

include( PalomaPath * "/scripts/setup_CairoMakie.jl" )
plotpath = proj_dir*"figures/"

# using Revise
ref_mat_path = "/Users/kiara/harvard_grad/research_projects/ref_material/"
GUNS_path = ref_mat_path * "fluxes/grand_unified_neutrino_spectrum/"
include( GUNS_path * "load_GUNS.jl" )
include( ref_mat_path * "fluxes/atmospheric/honda2014/read_HondaTable.jl" )

using ParticleTable
using ParticleCrossSections
using AsymmetricMeasurements

using QuasiDiracOscillations

σ_tot_DISnu(E) = σ_tot_CCDIS( E, Particle(14) ) + σ_tot_NCDIS( E, Particle(14) )
# for f = function of energy
# dR_dx( x, f::Function, Lhat ) = Lhat / x^2 * f( Lhat/x )
dR_dx( ene, f, Lhat ) = ( ene.^2 ./ Lhat ) .* f
const kg = u"kg"

ntargs_kTyr = 1e3 * 1000kg / uconvert(kg, m_proton/AstroParticleUnits.c^2) * (1u"yr"/1s)



using GalacticNeutrinos
using StructArrays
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


# import CairoMakie.Makie.MathTeXEngine: texfont
# FontFamily() = FontFamily("TeXGyreHeros")
# # FontFamily() = FontFamily("NewComputerModern")
# update_theme!( 
#     fonts=(; regular=texfont(:regular),
#     )
# )

# ======
# # additional plots, as checks

#     begin
#     # plot fluxes 
#     u_x = 1GeV
#     u_y = 1/(eV * cm^2 * s) 

#     c_solar = distinct_sequential[12][5]
#     c_atmo = distinct_sequential[12][3:4]
#     c_solar_atmo = distinct_sequential[12][9:12]
#     c_galactic = distinct_sequential[12][1]
#     lw = 2

#         fig = Figure(size=(5inch, 4inch), fontsize=11pt)
#         ax = Axis( fig[1,1], xscale=log10, yscale=log10,
#             xlabel="neutrino energy [$(unit(u_x))]",
#             ylabel="flux [$(unit(u_y))]",
#             xticks=LogTicks(-3:3:18)
#         )

#         # from kinetic energy of neutrino-electron scattering
#         Emin(T) = T/2 * ( 1 + sqrt( 1 + 2m_electron/T ) )

#         # solar fluxes 
#         for str in ("B8", "pp") #"hep", "N13", "O15")

#             c = c_solar

#             # @SuperK IV
#             if str == "B8"; Tmin = 3.5MeV

#             # @Borexino
#             elseif str in ("pp", "Be7"); Tmin=0.19MeV
#             end

#             t = load_flux_solar_nuclear( str )
#             if length(t) == 2
#                 x, y = t

#             # (min/max bands)
#             elseif length(t) == 3
#                 x, y1, y2 = t
#                 y = (y1 .+ y2)/2
#             end

#             x = [ x..., x[end] ]
#             y = [ y..., 1e-30*y[end] ]

#             @println str * (@sprintf ", Emin = %.2f MeV, Emax = %.2f MeV" (Emin(Tmin)/1MeV) x[end]/1MeV )

#             ixs = (x .> Emin(Tmin) )
#             lines!( ax, x/u_x, y/u_y, color=c, linestyle=(:dash, :dense),)
#             lines!( ax, x[ixs]/u_x, y[ixs]/u_y, color=c, linestyle=:solid, linewidth=lw)
#             text!( ax, 1.0 * x[end-50]/u_x, 3 * y[end-50]/u_y; text=str, color=c_solar )

#         end

#         for str in ("Be7",)

#             c = c_solar

#             # @SuperK IV
#             if str == "B8"; Tmin = 3.5MeV

#             # @Borexino
#             elseif str in ("pp", "Be7"); Tmin=0.19MeV
#             end

#             x, y = load_flux_solar_nuclear( str )

#             # individual lines 
#             for i in eachindex(x)

#                 if x[i] > Emin(Tmin)
#                     @println (@sprintf "E = %.2f MeV" (x[i]/1MeV) )
#                     lines!( ax, x[i]/u_x * [1,1], y[i]/(u_y * 1eV) * [1e-30, 1], color=c, linewidth=lw )
#                 end
#             end
#         end

#         # atmospheric fluxes:

#             fname = "south_pole/spl-ally-20-12-solmax.d"
#             tup, flux = read_Honda_FluxTable(fname);


#             vals_ene = tup[3]
#             vals_loge = try_make_range( log10.(tup[3]/1GeV), 0.01 )

#             d_cosz = abs( step( tup[1] ) )
#             d_az = abs( step(tup[2]) )

#             dΩ = uconvert( sr, d_cosz * d_az )

#             for (n, pid_str) in enumerate( ["numu", "numubar", "nue", "nuebar"] )

#                 c1, c2 = c_atmo
#                 c = [c1, c1, c2, c2][n]
#                 ls = [:solid, (:dash, :dense)][1 + Int((n+1)%2)]

#                 x = vals_ene
#                 y = sum( flux[:,:,:,n], dims=(1,2) )[1,1,:]
#                 lines!( ax, x/u_x, y/u_y, label=pid_str, color=c, linestyle=ls, linewidth=lw )
#             end
#         #

#         # galactic
#             c = c_galactic
#             ene = exp10.(u)*GeV
#             ρtot = 17.97e21 * sr / cm^2 
#             flu = g.val .* ene.^(-27//10) * ρtot
#             lines!( ene/u_x, flu/u_y, color=c, linewidth=lw
#             )
#         #

#         # solar atmospherics
#             fpath = "/Users/kiara/harvard_grad/research_projects/ref_material/"
#             fdir = "fluxes/solar_atmospherics/FJAWs2017/PostPropagation/"
#             fname = "SIBYLL2.3_pp_GaisserHonda_nu.txt"
#             out = readdlm( fpath * fdir * fname )
#             for (j, nu_str) in enumerate(( "nue", "numu", "nutau" ))
#                 c = c_solar_atmo[j]
#                 x, y = out[:,1], out[:,j+1]
#                 y[ y .< 0 ] .= 1e-40

#                 x = x * 1GeV
#                 y = y * (1GeV * m^2 * s)^(-1)
#                 lines!( ax, x/u_x, y/u_y, color=c )
#             end
#         #

#         fig
#     end

#     begin
#     # plot flux * xs
#     u_x = 1MeV
#     u_y = 1/(eV * s) 

#     c_solar = distinct_sequential[12][5]
#     c_atmo = distinct_sequential[12][3:4]
#     c_solar_atmo = distinct_sequential[12][9:12]
#     lw = 2

#         fig = Figure()
#         ax = Axis( fig[1,1], 
#             xscale=log10, yscale=log10,
#             xticks=LogTicks(-3:3:12),
#             xlabel="neutrino energy [$(unit(u_x))]",
#             ylabel="flux × cross-section [$(unit(u_y))]"
#         )
#         # ylims!( ax, 1e-50, 1e-30 )

#         # solar 
#             # from kinetic energy of neutrino-electron scattering
#             Emin(T) = T/2 * ( 1 + sqrt( 1 + 2m_electron/T ) )
#             f_xs = σ_tot_nuele

#             for str in ("B8", "pp") #"hep", "N13", "O15")

#                 c = c_solar

#                 # @SuperK IV
#                 if str == "B8"; Tmin = 3.5MeV

#                 # @Borexino
#                 elseif str in ("pp", "Be7"); Tmin=0.19MeV
#                 end

#                 t = load_flux_solar_nuclear( str )
#                 if length(t) == 2
#                     x, y = t

#                 # (min/max bands)
#                 elseif length(t) == 3
#                     x, y1, y2 = t
#                     y = (y1 .+ y2)/2
#                 end

#                 y = y .* f_xs.( x, Particle(12), Tmin )
#                 y[ y.< 0.0*u_y ] .= 1e-50 * u_y

#                 ixs = (x .> Emin(Tmin) )
#                 x, y = x[ixs], y[ixs]


#                 x = [ x[1], x..., x[end] ]
#                 y = [ 1e-30*y[1], y..., 1e-30*y[end] ]

#                 lines!( ax, x/u_x, y/u_y, color=c, linestyle=:solid, linewidth=lw)
#                 text!( ax, 1.0 * x[end-50]/u_x, 3 * y[end-50]/u_y; text=str, color=c_solar )

#             end

#             for str in ("Be7",)

#                 c = c_solar

#                 # @SuperK IV
#                 if str == "B8"; Tmin = 3.5MeV

#                 # @Borexino
#                 elseif str in ("pp", "Be7"); Tmin=0.19MeV
#                 end

#                 x, y = load_flux_solar_nuclear( str )

#                 # individual lines 
#                 for i in eachindex(x)

#                     if x[i] > Emin(Tmin)

#                         xi = x[i]
#                         yi = y[i] * f_xs( xi, Particle(12), Tmin )
#                         lines!( ax, xi/u_x * [1,1], yi/(u_y * 1eV) * [1e-30, 1], color=c, linewidth=lw )
#                         text!( ax, 0.9 * xi/u_x, 1.1 * yi/(u_y * 1eV); text=str, color=c_solar )

#                     end
#                 end
#             end
#         #

#         # atmospherics
#             f_xs = σ_tot_DISnu

#             fname = "south_pole/spl-ally-20-12-solmax.d"
#             tup, flux = read_Honda_FluxTable(fname);

#             vals_ene = tup[3]
#             vals_loge = try_make_range( log10.(tup[3]/1GeV), 0.01 )

#             d_cosz = abs( step( tup[1] ) )
#             d_az = abs( step(tup[2]) )

#             dΩ = uconvert( sr, d_cosz * d_az )

#             for (n, pid_str) in enumerate( ["numu", "numubar", "nue", "nuebar"] )

#                 c1, c2 = c_atmo
#                 c = [c1, c1, c2, c2][n]
#                 ls = [:solid, (:dash, :dense)][1 + Int((n+1)%2)]

#                 x = vals_ene
#                 y = sum( flux[:,:,:,n], dims=(1,2) )[1,1,:]

#                 y = y .* f_xs.(vals_ene)

#                 lines!( ax, x/u_x, y/u_y, label=pid_str, color=c, linestyle=ls, linewidth=lw )
#             end
#         #

#         # solar atmospherics
#             f_xs = σ_tot_DISnu
#             fpath = "/Users/kiara/harvard_grad/research_projects/ref_material/"
#             fdir = "fluxes/solar_atmospherics/FJAWs2017/PostPropagation/"
#             fname = "SIBYLL2.3_pp_GaisserHonda_nu.txt"
#             out = readdlm( fpath * fdir * fname )
#             for (j, nu_str) in enumerate(( "nue", "numu", "nutau" ))
#                 c = c_solar_atmo[j]
#                 x, y = out[:,1], out[:,j+1]
#                 y[ y .< 0 ] .= 1e-40

#                 x = x * 1GeV
#                 y = y * (1GeV * m^2 * s)^(-1)

#                 y = y .* f_xs.(x)
#                 lines!( ax, x/u_x, y/u_y, color=c, linewidth=lw )
#             end
#         #

#         # galactic
#             c = c_galactic
#             f_xs = σ_tot_DISnu
#             ene = exp10.(u)*GeV
#             ρtot = 17.97e21 * sr / cm^2 
#             flu = g.val .* ene.^(-27//10) * ρtot
#             y = flu .* f_xs.(ene)
#             lines!( ene/u_x, y/u_y, color=c, linewidth=lw
#             )
#         #


#     fig
#     end


#     begin
#     # plot rate per log[E]
#     u_x = 1MeV
#     u_y = 1/s * 1/ntargs_kTyr

#     c_solar = distinct_sequential[12][5]
#     c_atmo = distinct_sequential[12][3:4]
#     c_solar_atmo = distinct_sequential[12][9:12]
#     lw = 2

#         fig = Figure()
#         ax = Axis( fig[1,1], 
#             xscale=log10, yscale=log10,
#             xticks=LogTicks(-3:3:12),
#             xlabel="neutrino energy [$(unit(u_x))]",
#             ylabel="rate [1/kton-years]"
#         )
#         ylims!( ax, 1e-10, 1e8 )

#         # solar 
#             # from kinetic energy of neutrino-electron scattering
#             Emin(T) = T/2 * ( 1 + sqrt( 1 + 2m_electron/T ) )
#             f_xs = σ_tot_nuele

#             for str in ("B8", "pp") #"hep", "N13", "O15")

#                 c = c_solar

#                 # @SuperK IV
#                 if str == "B8"; Tmin = 3.5MeV

#                 # @Borexino
#                 elseif str in ("pp", "Be7"); Tmin=0.19MeV
#                 end

#                 t = load_flux_solar_nuclear( str )
#                 if length(t) == 2
#                     x, y = t

#                 # (min/max bands)
#                 elseif length(t) == 3
#                     x, y1, y2 = t
#                     y = (y1 .+ y2)/2
#                 end

#                 y = y .* f_xs.( x, Particle(12), Tmin )
#                 y[ y.< 0.0*unit(y[1]) ] .= 1e-50 * unit(y[1])

#                 ixs = (x .> Emin(Tmin) )
#                 x, y = x[ixs], y[ixs]


#                 x = [ x[1], x..., x[end] ]
#                 y = [ 1e-30*y[1], y..., 1e-30*y[end] ] .* x

#                 lines!( ax, x/u_x, y/u_y, color=c, linestyle=:solid, linewidth=lw)
#                 text!( ax, 1.0 * x[end-50]/u_x, 3 * y[end-50]/u_y; text=str, color=c_solar )

#             end

#             for str in ("Be7",)

#                 c = c_solar

#                 # @SuperK IV
#                 if str == "B8"; Tmin = 3.5MeV

#                 # @Borexino
#                 elseif str in ("pp", "Be7"); Tmin=0.19MeV
#                 end

#                 x, y = load_flux_solar_nuclear( str )

#                 # individual lines 
#                 for i in eachindex(x)

#                     if x[i] > Emin(Tmin)

#                         xi = x[i]
#                         yi = y[i] * f_xs( xi, Particle(12), Tmin )

#                         yi = yi .* xi

#                         lines!( ax, xi/u_x * [1,1], yi/(u_y * 1eV) * [1e-30, 1], color=c, linewidth=lw )
#                         text!( ax, 0.9 * xi/u_x, 1.1 * yi/(u_y * 1eV); text=str, color=c_solar )

#                     end
#                 end
#             end
#         #

#         # atmospherics
#             f_xs = σ_tot_DISnu

#             fname = "south_pole/spl-ally-20-12-solmax.d"
#             tup, flux = read_Honda_FluxTable(fname);

#             vals_ene = tup[3]
#             vals_loge = try_make_range( log10.(tup[3]/1GeV), 0.01 )

#             d_cosz = abs( step( tup[1] ) )
#             d_az = abs( step(tup[2]) )

#             dΩ = uconvert( sr, d_cosz * d_az )

#             for (n, pid_str) in enumerate( ["numu", "numubar", "nue", "nuebar"] )

#                 c1, c2 = c_atmo
#                 c = [c1, c1, c2, c2][n]
#                 ls = [:solid, (:dash, :dense)][1 + Int((n+1)%2)]

#                 x = vals_ene
#                 y = sum( flux[:,:,:,n], dims=(1,2) )[1,1,:]

#                 y = y .* f_xs.(vals_ene)
#                 y = y .* x

#                 lines!( ax, x/u_x, y/u_y, label=pid_str, color=c, linestyle=ls, linewidth=lw )
#             end
#         #

#         # solar atmospherics
#             f_xs = σ_tot_DISnu
#             fpath = "/Users/kiara/harvard_grad/research_projects/ref_material/"
#             fdir = "fluxes/solar_atmospherics/FJAWs2017/PostPropagation/"
#             fname = "SIBYLL2.3_pp_GaisserHonda_nu.txt"
#             out = readdlm( fpath * fdir * fname )
#             for (j, nu_str) in enumerate(( "nue", "numu", "nutau" ))
#                 c = c_solar_atmo[j]
#                 x, y = out[:,1], out[:,j+1]
#                 y[ y .< 0 ] .= 1e-40

#                 x = x * 1GeV
#                 y = y * (1GeV * m^2 * s)^(-1)

#                 y = y .* f_xs.(x) .* x

#                 lines!( ax, x/u_x, y/u_y, color=c, linewidth=lw )
#             end
#         #

#         # galactic
#             c = c_galactic
#             f_xs = σ_tot_DISnu
#             ene = exp10.(u)*GeV
#             ρtot = 17.97e21 * sr / cm^2 
#             flu = g.val .* ene.^(-27//10) * ρtot
#             y = flu .* f_xs.(ene) .* ene

#             lines!( ene/u_x, y/u_y, color=c, linewidth=lw
#             )
#         #


#     fig
#     end

# #

begin
# plot rate per log(L/E): 
u_x = 1*km/GeV
u_y = (1/s * 1/km * GeV)
u_yint = (1/s)

lims_x = (1e-5, 1e21)
y_min = 1e-14


# setup 
fig = Figure( 
    size=(3.375inch, 3.5inch), 
    # fontsize=10pt 
    fontsize=10pt
    )
    ax = Axis(fig[1,1], xscale=log10,
        xlabel="L/E [$(unit(u_x))]",
        ylabel="neutrino rate [kiloton-year]⁻¹",
        # ylabel="rate per unit L/E [$(unit(u_y))] per kiloton-year",
        xticks=LogTicks(-3:6:21),
        xminorticksvisible=true,
        xminorticks=exp10.(-6:1:21),
        ygridvisible=false, xgridvisible=false,
        yminorticksvisible=true,
        yminorticks=exp10.(-15:1:10),
        # xgridwidth=0.5,
        yscale=log10,
        limits=(lims_x..., y_min, 1e7)
    )

    # add vertical axis for exposure? 
        # ax_x = Axis(
        #     # fig[1,1],
        #     # yaxisposition=:right,
        #     fig[1,0],
        #     ygridvisible=false, 
        #     xgridvisible=false,
        #     limits=(0,1,1e-10,1e15),
        #     yreversed=true, 
        #     yticks=LogTicks(-10:5:15),
        #     yminorticksvisible=true, yminorticks=exp10.(-10:15),
        #     yscale=log10
        # )
        # hidexdecorations!( ax_x,  )
        # hidespines!( ax_x, :t, :r, :b )
        # colsize!( fig.layout, 0, Auto(0.01) )
    #

    u_dm = 1eV^2
    lims_dm = (
        2pi/(lims_x[2] * natural(u_x)) / u_dm,
        2pi/(lims_x[1] * natural(u_x)) / u_dm,
    )
    ax_dm = Axis(
        fig[2,1],
        ygridvisible=false,
        xgridvisible=false,
        xscale=log10,
        xreversed=true,
        limits=( lims_dm..., 0, 1),
        xticks=LogTicks(-21:6:6),
        xminorticksvisible=true,
        xminorticks=exp10.(-21:5),
        xlabel="δm² [$(unit(u_dm))]"
    )
    hideydecorations!( ax_dm )
    hidespines!(ax_dm, :t, :l, :r)
    rowsize!( fig.layout, 2, Auto(0.1))

#

c_solar = :tomato #distinct_sequential[12][5]
c_atmo = distinct_sequential[12][1]

c_galactic = PalominaUtils.sunstar_7[3]
# c_solar_atmo = PalominaUtils.sunstar_7[1] 
c_solar_atmo = gpb_pastel_12[7]

c_NGC =  distinct_sequential[12][8]
# c_SN1987A = distinct_sequential[12][]

lw = 2
fa = 0. #0.2

Δmsq_sol = QuasiDiracOscillations.PMNS_args_NuFit_noSuperK_NO.Δmsq_21

Δmsq_atm = QuasiDiracOscillations.PMNS_args_NuFit_noSuperK_NO.Δmsq_3l


# plot standard splittings: 

    mrk = :dtriangle
    ms = 12
    yloc = 0.5

    # vlines!( ax_dm, Δmsq_sol/u_dm,
    #     color=c_solar
    # )
    # vlines!( ax_dm, Δmsq_atm/u_dm,
    #     color=c_atmo
    # )

    scatter!( 
        ax_dm, Δmsq_sol/u_dm, yloc,
        marker=mrk, markersize=ms, strokewidth=0,
        color=c_solar
    )
    scatter!( 
        ax_dm, Δmsq_atm/u_dm, yloc,
        marker=mrk, markersize=ms, strokewidth=0,
        color=c_atmo
    )
#

# plot solar δm² constraint:
    lines!( ax_dm, [1e-6, 1e-12], yloc*[1,1],
        color=c_solar
    )
    scatter!( ax_dm, 1e-6, yloc,
        color=c_solar, marker=:ltriangle )
    scatter!( ax_dm, 1e-12, yloc,
        color=c_solar, marker=:vline )
#

# plot main curves:

    # atmospheric
        x = []
        ys = []
        for (n, pid_str) in enumerate( [ "numu", "numubar", "nue", "nuebar" ] )
            out = readdlm( proj_dir * "saved_output/fluxes_dLoE/conv_atmo_$(pid_str).txt" )

            ls = [:solid, (:dash, :dense)][1 + Int((n+1)%2)]
            lw = 2
            
            logx = try_make_range( out[:,1] )
            x = exp10.(logx) * u_x
            y = out[:,2] * u_y

            push!( ys, y )
            # lines!( ax, x/u_x, ntargs_kTyr * y/u_y, label="atmospheric $(pid_str)", 
            #     color=c, linestyle=ls, linewidth=lw 
            # )
            # lines!( ax, x/u_x, ntargs_kTyr * (y .* x)/u_yint, label="atmospheric $(pid_str)", 
            #     color=c, linestyle=ls, linewidth=lw 
            # )
        end
        y = sum(ys)

        x, y = x/u_x, ntargs_kTyr * (y .* x)/u_yint

        ixs = .!( y .== 0. )
        ixs .&= (y .> 8e-2 )
        x, y = x[ixs], y[ixs]

        # x = [ x[1], x..., x[end] ]
        # y = [ y_min, y..., y_min ]
        lines!( ax, x, y,   
            label="atmospheric", 
            color=c_atmo, linewidth=lw 
        )
        band!( ax, x, fill(y_min, length(y)), y,
            color=(c_atmo, fa)
        )
    #

    # solar
        # from kinetic energy of neutrino-electron scattering
        Emin(T) = T/2 * ( 1 + sqrt( 1 + 2m_electron/T ) )
        f_xs_sol = σ_tot_nuele
        Lhat = uconvert(km, 1AU)

        for str in ("B8", "pp") #"hep", "N13", "O15")

            c = c_solar

            # @SuperK IV
            if str == "B8"; Tmin = 3.5MeV

            # @Borexino
            elseif str in ("pp", "Be7"); Tmin=0.19MeV
            end

            t = load_flux_solar_nuclear( str )
            if length(t) == 2
                x, y = t

            # (min/max bands)
            elseif length(t) == 3
                x, y1, y2 = t
                y = (y1 .+ y2)/2
            end

            y = y .* f_xs_sol.( x, Particle(12), Tmin )
            y0 = 1e-50 * unit(y[1])
            y[ y.< 0.0*unit(y[1]) ] .= y0
            ixs = (x .> Emin(Tmin) )

            x, y = x[ixs], y[ixs]
            x, y = [x[1], x..., x[end]], [y0, y..., y0]
            e, f = x, y

            # x = energy
            # y = flux * xs (energy)

            x =  (Lhat ./ e)/u_x
            y = ntargs_kTyr * (dR_dx(e, f, Lhat) .* (Lhat ./ e))/u_yint

            ixs = .!( y .== 0. )
            x, y = x[ixs], y[ixs]

            # x = [ x[1], x..., x[end] ]
            # y = [ y_min, y..., y_min ]

            lines!( ax, x, y,
                color=c_solar, label="solar $(str)",
                linewidth=lw,
            )

            band!( ax, x, fill(y_min, length(y)), y,
                color=(c_solar, fa)
            )

        end
    #

    # solar atmospherics
        f_xs = σ_tot_DISnu
        Lhat = uconvert(km, 1AU)

        fpath = "/Users/kiara/harvard_grad/research_projects/ref_material/"
        fdir = "fluxes/solar_atmospherics/FJAWs2017/PostPropagation/"
        fname = "SIBYLL2.3_pp_GaisserHonda_nu.txt"
        out = readdlm( fpath * fdir * fname )

        
        # for (j, nu_str) in enumerate(( "nue", "numu", "nutau" ))
        #     c = c_solar_atmo[j]
        #     x, y = out[:,1], out[:,j+1]
        #     y[ y .< 0 ] .= 1e-40
        x = out[:,1]
        y = sum( out[:,2:4], dims=2 )[:,1]
        y[ y .< 0 ] .= 1e-40

            x = x * 1GeV
            y = y * (1GeV * m^2 * s)^(-1)

            y = y .* f_xs.(x)

            e, f = x, y

            # lines!( ax, (Lhat ./ x)/u_x, ntargs_kTyr * dR_dx(e, f, Lhat)/u_y, 
            #     label="solar atmospheric",
            #     color=c, 
            #     # linewidth=lw 
            # )

            y = ntargs_kTyr * (dR_dx(e, f, Lhat) .* (Lhat ./ x))/u_yint
            x = (Lhat ./ x)/u_x

            ixs = .!( y .== 0. )
            x, y = x[ixs], y[ixs]
    
            # x = [ x[1], x..., x[end] ]
            # y = [ y_min, y..., y_min ]

            lines!( ax, x, y,  
                label="solar atmospheric",
                color=c_solar_atmo, 
                linewidth=lw 
            )
            band!( ax, x, fill(y_min, length(y)), y,
                color=(c_solar_atmo, fa)
            )
    #

    # Galactic
        x = []
        ys = []
        for (j,win) in enumerate( ("inner", "outer", "high") )

            ls = (:solid, (:dash, :dense), (:dot))
            out = readdlm( proj_dir * "saved_output/fluxes_dLoE/gal_$(win).txt" )
            logx = try_make_range( out[:,1] )
            x = exp10.(logx) * u_x
            y = out[:,2] * u_y # sr 

            x = x 
            push!( ys, y )
            # lines!( ax, x/u_x, ntargs_kTyr * (y .* x)/u_yint, label="galactic", 
            #     color=c_galactic, linewidth=1, linestyle=ls[j]
            # )
        end
        y = sum( ys )

        y = ntargs_kTyr * (y .* x)/u_yint
        x = x/u_x

        ixs = .!( y .== 0. )
        x, y = x[ixs], y[ixs]

        # x = [ x[1], x..., x[end] ]
        # y = [ y_min, y..., y_min ]

        lines!( ax, x, y,                
            label="galactic", 
            color=c_galactic, linewidth=lw
        )
        band!( ax, x, fill(y_min, length(y)), y,
            color=(c_galactic, fa)
        )
    #

    # NGC-1068

        f_xs = σ_tot_DISnu

        ϕ_1TeV = ( 
            AsymmetricMeasurement( 5.0, 1.5, 1.5 ) + AsymmetricMeasurement( 0., 0.6, 0.6 ) 
            ) * (1e-11 * 1/TeV * 1/cm^2 * 1/s)
            
        γ = AsymmetricMeasurement( 3.2, 0.2, 0.2 ) + AsymmetricMeasurement( 3.2, 0.07, 0.07 )

        E = exp10.( range( log10(2TeV/1TeV), log10(20TeV/1TeV), 30 ) ) * TeV
        phi = ϕ_1TeV.val * ( (E ./ 1TeV) .^ (-γ.val) ) 

        f = phi .* f_xs.( E )

        Lhat = 14.4 * Mpc
        x1 = Lhat ./ E 

        x = x1/u_x
        y = ntargs_kTyr * (dR_dx(E, f, Lhat) .* x1)/u_yint

        ixs = .!( y .== 0. )
        x, y = x[ixs], y[ixs]

        # x = [ x[1], x..., x[end] ]
        # y = [ y_min, y..., y_min ]

        lines!( 
            ax, x, y,
            color=c_NGC,
            label="NGC-1068",
            linewidth=lw
        )

        band!( ax, x, fill(y_min, length(y)), y,
            color=(c_NGC, fa)
        )
    #

    # # SN1987A -- hard to do because no rate (sporadic single event )

    #     f_xs = σ_tot_IBD
    #     Lhat = 51.4 * kpc

    #     out = readdlm(ref_mat_path*"fluxes/SN1987A/ivan.csv", ',')
    #     ene = out[:,1] * MeV
    #     esq_flux = out[:,2] * 1e10 * MeV / cm^2

    #     rate_term = 1/100u"yr" #? 

    #     f = ( esq_flux ./ (ene.^2) .* f_xs.(ene) ) * rate_term 
    #     x1 = Lhat ./ ene

    #     lines!( 
    #         ax, 
    #         x1/u_x, 
    #         ntargs_kTyr * (dR_dx(ene, f, Lhat) .* x1)/u_yint, 
    #         color=c_SN1987A,
    #         label="SN-1987A"
    #     )
    # #

#

hlines!( ax, 1 ./ [1e7, 1e3], linewidth=1, color=:grey80, linestyle=(:dash, 2) )


# text_fs = 10pt
text_fs=10pt
# text labels
    text!( ax, 
        1e-4, 1e4, 
        text="atmospheric", color=c_atmo
    )
    text!( ax, 
        1e6, 1e2, 
        text="solar", color=c_solar
    )
    text!( ax, 
        2e-1, 3e-12, 
        text="solar\natmospheric", 
        color=c_solar_atmo
    )
    text!( ax, 
        5e14, 2e-6, 
        text="galactic", 
        color=c_galactic
    )
    text!( ax, 
        1e12, 7e-14, 
        text="NGC-1068", 
        color=c_NGC
    )
#

text!( ax, 4e-5, 1e-3, 
    text="Super-Kamiokande",
    color=:grey70,
    fontsize=text_fs
)
text!( ax, 4e-5, 1e-7, 
    text="IceCube",
    color=:grey70,
    fontsize=text_fs
)
# scatter!( ax, 4e-5, 1e-6,
#     color=:grey70,
#     marker=:utriangle,
#     markersize=8
# )
# lines!( ax, [4e-5, 4e-5], 
#     [1e-7, 2e-6],
#     color=:grey70,
# )

resize_to_layout!(fig)
save(plotpath*"fig1_LoE.pdf", fig )
fig
end

