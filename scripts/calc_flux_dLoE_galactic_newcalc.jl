using AstroParticleUnits
using MilkyWayGalaxy
using GalacticNeutrinos

using DelimitedFiles

using MilkyWayGalaxy.HDF5
using Interpolations

# Parent folder directory
pdir = "/Users/millermacdonald/Desktop/Research_shit/Harvard_Research/gp_bsm_sensitivities_cleaned/"

# Directory for the target gas maps
gasdir= "/Users/millermacdonald/.julia/packages/MilkyWayGalaxy/CNH0Y/data/"


# I tweaked some of the GalacticNeutrinos and MilkyWayGalaxy functions in my various implementations and these are reflected below

# Gas map options: 

abstract type GasMap end

struct HI_Map <: GasMap
    info::String
    load_density_func::Function
end

HI_Mertsch = HI_Map( "Mertsch 2023 HI Gas Map, arXiv:2202.02341", get_Density_HI_Mertsch2023 )
HI_Johannesson = HI_Map( "Johannesson 2018 HI Gas Map, arXiv:1802.08646", get_Density_HI_Johannesson2018 )
HI_GALPROP = HI_Map( "GALPROP54 HI Gas Map, arXiv:ADD", get_Density_HI_GALPROP54 )
HI_Soding = HI_Map( "Söding et al. 2024 HI Gas Map, arXiv:2407.02859", get_Density_HI_Soding2024 )

struct HII_Map <: GasMap
    info::String
    load_density_func::Function
end

HII_Mertsch = HII_Map( "Mertsch 2020 HII Gas Map, arXiv:2012.15770", get_Density_H2_Mertsch2020 )
HII_Johannesson = HII_Map( "Johannesson 2018 HII Gas Map, arXiv:1802.08646", get_Density_H2_Johannesson2018 )
HII_GALPROP = HII_Map( "GALPROP54 HII Gas Map, arXiv:ADD", get_Density_H2_GALPROP54 )
HII_Soding = HII_Map( "Söding et al. 2024 HII Gas Map, arXiv:2407.02859", get_Density_H2_Soding2024 )

# Directory for the CR density runs, loaded as weights relative to the local (GSF) normalization
crdir = pdir * "data/CR_info/"


# Defining possible options
const UF23_models = ( "base", "expX", "spur", "neCL", "twistX", "nebCor", "cre10", "synCG" )
const source_dist = ( "SNR", "Pulsar" )

struct CR_Density <: AbstractArray{String, 3}
    B_model::String 
    source_dist::String 
    CR_species::String 
end

function get_savedir( sim_args::CR_Density )
    fdir = crdir * "runs/"
    fdir = fdir * "UF23$(sim_args.B_model)"
    fdir = fdir * "_src$(sim_args.source_dist)"
    fdir = fdir * "_$(sim_args.CR_species)"
    return fdir 
end

# Defining a benchmark scenario
sim_args_benchmark = CR_Density( "base", "SNR", "Hydrogen_1" )


function load_cr_density(; B_model, src="Pulsar", E_inj="100PeV" )

    savepath =  crdir * "crpropa_nov192025/"
    fdir = savepath * B_model * "_src$(src)_proton/$(string(E_inj))/"

    return load_GridBased_ScalarField_from_HDF5( fdir * "dist3D.hdf5", "f_mean" )
end

# The MilkyWayGalaxy.load_Itp1D_from_HDF5 function extrapolates to 0.0 outside the knots, this modified version
# extrapolates linearly outside the knots
function load_Itp1D_linearextrap_from_HDF5(fname, dname)
    fid = h5open( fname, "r" )
    did = fid[dname]

    vals = read(did)
    val_unit = uparse( read_attribute(did, "units") )

    i = 1
    knots = range( 
        read_attribute(did, "axis$(i)_start"),
        read_attribute(did, "axis$(i)_stop"),
        step=read_attribute(did, "axis$(i)_step"),
    ) * (
        read_attribute(did, "axis$(i)_unit") == "" ?
        1 : uparse(read_attribute(did, "axis$(i)_unit")) 
    )

    return ScalarFunction(
        linear_interpolation( knots, vals, extrapolation_bc=Line() ),
        val_unit
    )

end

# Loading the energy dependence of the CR flux

f_He = load_Itp1D_linearextrap_from_HDF5( crdir * "energy_dependence/disjoint_flux.hdf5", "He-p/g_mean" )
f_pp = load_Itp1D_linearextrap_from_HDF5( crdir * "energy_dependence/disjoint_flux.hdf5", "p-p/g_mean" )

f_edep( u ) = f_He( u ) + f_pp( u )

# Function that returns a map of the 3D neutrino emission in the Galaxy, dependent on the input gas map and CR simulation
# With new CR runs
function f_emiss( HIgasmap::HI_Map, HIIgasmap::HII_Map; B_model="UF23.base", src="SNR", E_inj="100PeV" )

    # Knots (spatial and log energy)
    xs = (-19.5:1.0:19.5) * kpc
    ys = (-19.5:1.0:19.5) * kpc
    zs = (-1.5:1.0:1.5) * kpc
    urange_edep = range( log10(5e-1), log10(4e3), 100 ) .+ 3 # log10( E/GeV )

    crdens = load_cr_density(; B_model=B_model, src=src, E_inj=E_inj  )

    # Emissivity function evaluated at various knot points
    dϵ_vals = [ crdens( GalCentered{Cartesian3D}( x, y, z ) ) * f_edep( u ) 
                            for x in xs, y in ys, z in zs, u in urange_edep ] 

    # Constructing the knots to interpolate over
    knotunits = [ kpc, kpc, kpc, 1 ]
    ranges = [ ustrip.(xs), ustrip.(ys), ustrip.(zs), urange_edep ]
    fluxknots = [ ranges[i]*knotunits[i] for i in 1:4 ]


    # Differential neutrino emissivity function that you integrate against the dust density to get the neutrino flux
    dϵ = ScalarFunction(
        MilkyWayGalaxy.GridBased_ScalarFieldMap{GalCentered{Cartesian3D}}(
            ustrip.( dϵ_vals ),
            fluxknots
        ),
        GeV^(17//10) * (sr * s)^(-1)
    )

    f_emiss = (x,u) -> dϵ_test(x,u) * ( me_HI(x) + me_H2(x) )

    # Loading the HI and HII gas densities
    HI = HIgasmap.load_density_func( gasdir )
    HII = HIIgasmap.load_density_func( gasdir )

    # 3D emission function
    f_emiss = (x,u) -> dϵ(x,u) * ( HI(x) + HII(x) )

    return f_emiss
    
end


####–––––––––––––––On to the actual calculation–––––––––––––––####


# Constants and standard quantities

galdir = "/Users/millermacdonald/Desktop/Research_shit/Harvard_Research/gp_bsm_sensitivities/plot_neutrino_LoE.jl/data_flux/galactic/"

const yr = u"yr"
const kg = u"kg"
const ntargs_per_kTyr = 1e3 * 1000kg/unnatural(kg, m_proton) * (1yr/1s)

const u_x = 1km/GeV
const u_y = 1/s/(ntargs_per_kTyr)

dl = 2°
db = 2°

vals_l = range(-180°, 180°, step=dl)
vals_b = range(-90°, 90°, step=db)
vals_ene = exp10.( 2.7:0.1:6 ) * 1GeV

vals_logL = 15.5:0.1:18
vals_r = exp10.( vals_logL ) * 1km 

# Matrix of steradian values
dΩ( l, b, dl, db ) = uconvert(sr, abs( dl * db ) * cos(b))
srvalsmat = zeros( typeof( 1.0*sr ), length(vals_l), length(vals_b) ) 
for i in eachindex(vals_l), j in eachindex(vals_b)
        srvalsmat[i, j] = dΩ( vals_l[i], vals_b[j], 1°, 1° )
end;

# Reading in the cross section data because I was too lazy to install ParticleCrossSections.jl in this venv 
# Comes from this script:
# f_xs_gal(E) = σ_tot_CCDIS(E, Particle(12)) + σ_tot_NCDIS(E, Particle(12))
# vals_ene_gal = exp10.( 2.7:0.1:6 ) * 1GeV
# xs_gal = f_xs_gal.( vals_ene_gal )
# writedlm( "xs_gal.txt", ustrip.(uconvert.(cm^2, xs_gal)) )
xs_gal = readdlm( galdir*"xs_gal.txt" ) .* cm^2

# Helper functions

function try_make_range( x, rtol=1e-5 )

    xr = range( x[1], x[end], length(x) )
    xmax = maximum( x )

    if all( abs.( x .- xr ) .< xmax * rtol )
        return xr 
    else
        error("steps not approx. equal")
    end
end

# Function that calculates the rate diferential in energy and baseline 
function dN_dEdL_gal( f_emiss )

    dN_dEdL_mat = zeros( typeof( 1.0*(GeV * km * cm^2 * s)^(-1) ), length(vals_ene), length(vals_r), length(vals_l), length(vals_b) )


    for (i, E) in enumerate(vals_ene)
        for (j, r) in enumerate(vals_r)
            for (k, l) in enumerate(vals_l)
                for (m, b) in enumerate(vals_b)
                    dN_dLdEdΩ = f_emiss( SolarCentered{Spherical}( r, l, b ), log10(E/GeV) ) * E^(-27//10)
                    dN_dEdL_mat[i, j, k, m] = dN_dLdEdΩ * srvalsmat[k, m]
                end
            end
        end
    end

    dN_dEdL = sum( dN_dEdL_mat, dims=(3, 4) )[:, :, 1, 1]

    return (vals_r = vals_r, vals_ene = vals_ene), dN_dEdL
end

# Function that calculaes the rate differential in L/E, essentially grabbed from the atmospheric implementation
function calc_rate_dLoE( tup, drate_dEdL )

    vals_ene, vals_L = getproperties( tup, (:vals_ene, :vals_r))
    vals_logL = log10.(vals_L/km)
    vals_logE = try_make_range( log10.(vals_ene/1GeV), 1e-4 )
    dlogE = step( vals_logE )
    
    # cover the whole spread
    vals_logx = (minimum(vals_logL) - maximum(vals_logE)):0.05:(maximum(vals_logL)-minimum(vals_logE))
    
    rate_dLoE = zeros( 
        typeof( 1.0 * GeV/km/s ),
        length( vals_logx )
    )
    
    for (i, logE) in enumerate(vals_logE)
    
        E = exp10( logE ) * 1GeV
        dE = log(10) * dlogE * E
        
        for (j, logL) in enumerate( vals_logL )
    
            k = findfirst( isapprox.(vals_logx, logL - logE) )
            isnothing(k) && println(logL, logE)
    
            rate_dLoE[k] += drate_dEdL[i,j] * E * dE 
    
        end
    end
    
    return vals_logx, rate_dLoE 

end


# Multiplies with cross section and reports values in 1/(kt yt)
function calc_dN_dLoE_gal(; HIgas=HI_Soding, HIIgas=HII_Soding, B_model="UF23.base" )
    f_emiss = f_emiss( HIgas, HIIgas; B_model=B_model, src="SNR", E_inj="100PeV" )
    tupf, dN_dEdL = dN_dEdL_gal( f_emiss )
    drate_dEdL = dN_dEdL .* xs_gal
    vals_logx, rate_dLoE = calc_rate_dLoE( tupf, drate_dEdL )
    
    x = exp10.( try_make_range( vals_logx ) ) * 1km/GeV
    y = (ustrip.(rate_dLoE) * GeV/km/s .* x)
    ixs = ( y .> 0 * u_y )
    x, y = x[ixs], y[ixs]

    x, y = x/u_x, y/u_y
end

cr_dens_f_str = "base"
gas_dens_f_str = "Soding"

x, y = calc_dN_dLoE_gal(; HIgas=HI_Soding, HIIgas=HII_Soding, B_model="UF23.base" )

t = Table( log_LoE = log10.(x), drate_dLoE = y )

CSV.write( savedir * "$(cr_dens_f_str)_$(gas_dens_f_str)_p-H.csv", t )