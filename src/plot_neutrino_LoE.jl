module plot_neutrino_LoE

using AstroParticleUnits
using ParticleTable
using ParticleCrossSections

using CSV
using TypedTables

using CairoMakie
import CairoMakie.Makie.MathTeXEngine: FontFamily, texfont, set_texfont_family!

using LaTeXStrings

function try_make_range( x, rtol=1e-5 )

    xr = range( x[1], x[end], length(x) )
    xmax = maximum( x )

    if all( abs.( x .- xr ) .< xmax * rtol )
        return xr 
    else
        error("steps not approx. equal")
    end
end

proj_dir = pkgdir(@__MODULE__) * "/"

function __init__()
    set_texfont_family!( FontFamily("TeXGyrePagella") )
    update_theme!( 
        fonts=(; 
            regular=texfont(:regular),
            bold=texfont(:bold),
            italic=texfont(:italic),
            bolditalic=texfont(:bolditalic)
        )
    )
end

# these are relative to 1 CSS px
const inch = 96
const pt = 4/3

const yr = u"yr"
const kg = u"kg"
const ntargs_per_kTyr = 1e3 * 1000kg/unnatural(kg, m_proton) * (1yr/1s)


calc_drate_dLoE( rate, ene, L_hat ) = ( ene.^2 ./ L_hat ) .* rate

# ===============================================

include( "load_GUNS.jl" )

function load_atmo_rate_per_LoE( pid_str="numu" )

    t = CSV.read( proj_dir * "data_flux/conv_atmo/$(pid_str).csv", Table )

    # unpack
    x = exp10.( try_make_range( t.log_LoE ) ) * 1km/GeV
    y = (t.drate_dLoE * GeV/km/s .* x)

    return x, y
end

function load_galactic_rate_per_LoE()

    # t = CSV.read( proj_dir * "data_flux/galactic/CRINGE_Johannesson2018_p-H.csv", Table )

    # # unpack
    # x = exp10.( try_make_range( t.log_LoE ) ) * 1km/GeV
    # y = (t.drate_dLoE * GeV/km/s .* x)

    # return x, y

    # total DIS xs for ν_mu
    f_xs = (E -> σ_tot_CCDIS( E, Particle(14) ) + σ_tot_NCDIS( E, Particle(14) ) )

    ϕ_100TeV = 22 * 1e-12TeV/cm^2/s / (100TeV)^2
    gamma = 2.7

    ene = exp10.( range( log10(500GeV/100TeV), log10(100TeV/100TeV), 30 ) ) * TeV
    flux = ϕ_100TeV .* ( ene ./ 100TeV ).^( -gamma )
    
    rate = flux .* f_xs.( ene )

    L_hat = 1 * kpc

    LoE = L_hat ./ ene 
    rate_per_LoE = calc_drate_dLoE( rate, ene, L_hat ) .* LoE

    return LoE, rate_per_LoE
end

function load_solar_rate_per_LoE( str="pp" )

    f_xs_sol = σ_tot_nuele
    L_hat = uconvert(km, 1AU)

    # from kinetic energy of neutrino-electron scattering
    Emin(T) = T/2 * ( 1 + sqrt( 1 + 2m_electron/T ) )

    # @SuperK IV
    if str == "B8"; Tmin = 3.5MeV

    # @Borexino
    elseif str in ("pp", "Be7"); Tmin=0.19MeV
    end

    t = load_flux_solar_nuclear( str )

    if length(t) == 2
        ene, flux = t 

    # min / max bands
    elseif length(t) == 3
        ene = t[1]
        flux = (t[2] .+ t[3])/2

    end

    rate = flux .* f_xs_sol.( ene, Particle(12), Tmin )
    r_min = 1e-50 * unit( rate[1] )

    rate[ rate .< 0 * rate[1] ] .= r_min
    # crop by lower energy limit
    ixs = ( ene .> Emin( Tmin ) )
    ene, rate = ene[ixs], rate[ixs]
    ene, rate = [ ene[1], ene..., ene[end] ], [ r_min, rate..., r_min ]

    LoE = ( L_hat ./ ene )
    rate_per_LoE = calc_drate_dLoE( rate, ene, L_hat ) .* LoE

    return LoE, rate_per_LoE

end

function load_solar_atmo_rate_per_LoE()

    # total DIS xs for ν_mu
    f_xs = (E -> σ_tot_CCDIS( E, Particle(14) ) + σ_tot_NCDIS( E, Particle(14) ) )
    L_hat = uconvert(km, 1AU)

    fdir = proj_dir * "data_flux/solar_atmospherics/FJAWs2017/PostPropagation/"
    fname = "SIBYLL2.3_pp_GaisserHonda_nu.txt"
    out = readdlm( fdir * fname )

    ene = out[:,1] * 1GeV
    flux = sum( out[:,2:4], dims=2 )[:,1] * (1GeV * m^2 * s)^(-1)

    rate = flux .* f_xs.( ene )
    r_min = 1e-50 * unit( rate[1] )

    rate[ rate .< 0 * rate[1] ] .= r_min

    LoE = ( L_hat ./ ene )
    rate_per_LoE = calc_drate_dLoE( rate, ene, L_hat ) .* LoE

    return LoE, rate_per_LoE

end

function load_NGC1068_rate_per_LoE()

    # total DIS xs for ν_mu
    f_xs = (E -> σ_tot_CCDIS( E, Particle(14) ) + σ_tot_NCDIS( E, Particle(14) ) )

    ϕ_1TeV = 5.0 * 1e-11/TeV/cm^2/s
    gamma = 3.2

    ene = exp10.( range( log10(2TeV/1TeV), log10(20TeV/1TeV), 30 ) ) * TeV
    flux = ϕ_1TeV .* ( ene ./ 1TeV ).^( -gamma )
    
    rate = flux .* f_xs.( ene )

    L_hat = 14.4 * Mpc

    LoE = L_hat ./ ene 
    rate_per_LoE = calc_drate_dLoE( rate, ene, L_hat ) .* LoE

    return LoE, rate_per_LoE
end

# ===============================================

const u_x = 1km/GeV
const u_y = 1/s/(ntargs_per_kTyr)
const u_dm = 1eV^2

function plot_atmo_rate_per_LoE!( ax; kwargs... )

    # add up contribs from all flavors 
    x, y = load_atmo_rate_per_LoE( "numu" )
    for pid_str in ("numubar", "nue", "nuebar")
        y .+= load_atmo_rate_per_LoE( pid_str )[2]
    end
    
    # clean up negatives
    ixs = ( y .> 0 * u_y )
    x, y = x[ixs], y[ixs]

    lines!( ax, x/u_x, y/u_y; kwargs... )
end

function plot_galactic_rate_per_LoE!( ax; kwargs... )

    # add up contribs from all flavors 
    x, y = load_galactic_rate_per_LoE()
    
    # clean up negatives
    ixs = ( y .> 0 * u_y )
    x, y = x[ixs], y[ixs]

    lines!( ax, x/u_x, y/u_y; kwargs... )
end

function plot_solar_rate_per_LoE!( ax; kwargs... )

    for str in ("B8", "pp") #"hep", "N13", "O15")

        x, y = load_solar_rate_per_LoE( str )

        # clean up negatives
        ixs = ( y .> 0 * u_y )
        x, y = x[ixs], y[ixs]

        lines!( ax, x/u_x, y/u_y; kwargs... )
    end

end

function plot_solar_atmo_rate_per_LoE!( ax; kwargs... )

    x, y = load_solar_atmo_rate_per_LoE()

    # clean up negatives
    ixs = ( y .> 0 * u_y )
    x, y = x[ixs], y[ixs]

    lines!( ax, x/u_x, y/u_y; kwargs... )

end

function plot_NGC1068_rate_per_LoE!( ax; kwargs... )

    x, y = load_NGC1068_rate_per_LoE()

    # clean up negatives
    ixs = ( y .> 0 * u_y )
    x, y = x[ixs], y[ixs]

    lines!( ax, x/u_x, y/u_y; kwargs... )

end

function setup_log_dmsq_axis!( g; lims_x = (1e-5, 1e21) )

    lims_dm = (
        2π / ( lims_x[2] * natural(u_x)) / u_dm,
        2π / ( lims_x[1] * natural(u_x)) / u_dm,
    )

    ax_dm = Axis(
        g[1,1],
        ygridvisible=false,
        xgridvisible=false,
        xscale=log10,
        xreversed=true,
        limits=( lims_dm..., 0, 1),
        xticks=LogTicks(-21:6:6),
        xminorticksvisible=true,
        xminorticks=exp10.(-21:5),
        xlabel=L"\delta m^2\; [\textrm{eV}^2]"
    )
    hideydecorations!( ax_dm )
    hidespines!(ax_dm, :t, :l, :r)

    return ax_dm

end

function setup_rate_per_LoE_axis!( g; lims_x = (1e-5, 1e21), y_min = 1e-14 )
    ax = Axis( g[1,1],
        xscale = log10,
        xlabel=L"L/E\; [\textrm{km/GeV}]",
        yscale=log10,
        ylabel="rate [kiloton-year]⁻¹",
        xticks=LogTicks(-3:6:21),
        xminorticksvisible=true, xminorticks=exp10.(-6:1:21),
        ygridvisible=false, xgridvisible=false,
        yminorticksvisible=true, yminorticks=exp10.(-15:1:10),
        limits=(lims_x..., y_min, 1e7)
    )
end

export setup_rate_per_LoE_plot, plot_atmo_rate_per_LoE!, plot_solar_rate_per_LoE!, plot_solar_atmo_rate_per_LoE!, plot_NGC1068_rate_per_LoE!, plot_galactic_rate_per_LoE!

end # module plot_neutrino_LoE
