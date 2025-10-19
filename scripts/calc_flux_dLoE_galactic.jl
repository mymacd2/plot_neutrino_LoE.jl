
using CSV

TANDEM_path = "/Users/kiara/harvard_grad/research_projects/project_TANDEM_v2/"
include( TANDEM_path * "scripts_setup/setup_nuflux.jl" )

function calc_fullsky_dens( r_vals; NSIDE,
    gas_dens_f_str,
    cr_dens_f_str, cr_pid_str,
    )

    cr_projectile = get_cr_density(; cr_dens_f_str, cr_pid_str )
    gas_target = (
        density=get_gas_density(; gas_dens_f_str),
        rescale_factor=1.0 # ignore for now + rescale at end
    )

    dens = zeros( 
        typeof( 1.0 / cm^3 ),
        length( r_vals )
    )

    npix = pyconvert( Int, hp.nside2npix( NSIDE ) )
    for pix in 1:npix

        dir = pix2dir( pix; NSIDE )
        I = _to_int_over_r_for_weighted_coldens(
            dir, gas_target.density, cr_projectile.density
        )

        dens .+= I.( r_vals )
    end

    return dens * 4π * sr 
end

function calc_emissivity_at_energies( E_vals; 
    cr_pid_str, cr_dens_f_str="CRINGE", cr_flux_f_str=cr_dens_f_str,
    gas_pid_str, 
    xsec_str="AAfrag101_jl"
    )

    gas_target = ( pid=get_pid(gas_pid_str), )
    xsec = get_xsec_func(xsec_str) 
    cr_projectile = get_cr_flux(; cr_flux_f_str, cr_pid_str)

    # E_max = max CR energy/nucleus for which CR flux is evaluated 
    # let's not evaluate for E_nu > E_max / ...
    ixs = E_vals .< (cr_projectile.E_max / 20)

    u_emiss = 1/GeV/sr/s
    out = zeros( length(E_vals) ) .* u_emiss
    out[ixs] .= calc_emissivity.( E_vals[ixs];
        gas_target,
        cr_projectile,
        xsec
    )

    return out 
end

function calc_rate_dLoE( tup, drate_dEdL )

    vals_ene, vals_logL = getproperties( tup, (:vals_ene, :vals_logL))
    vals_logE = try_make_range( log10.(vals_ene/1GeV), 1e-4 )
    dlogE = step( vals_logE )

    # cover the whole spread
    vals_logx = (minimum(vals_logL) - maximum(vals_logE)):dlogE:(maximum(vals_logL)-minimum(vals_logE))

    rate_dLoE = zeros( 
        typeof( 1.0 * GeV/km/s ),
        length( vals_logx )
    )

    for (i, logE) in enumerate(vals_logE)

        E = exp10( logE ) * 1GeV
        dE = log(10) * dlogE * E
        
        for (j, logL) in enumerate( vals_logL )

            k = findfirst( isapprox.(vals_logx, logL - logE) )
            isnothing(k) && @println (logL, logE)

            rate_dLoE[k] += drate_dEdL[i,j] * E * dE 

        end
    end

    return vals_logx, rate_dLoE 
end


cr_dens_f_str = "CRINGE"
cr_pid_str = "p"

gas_dens_f_str = "Johannesson2018"
gas_pid_str = "H"

NSIDE = 32

vals_logL = 15.5:0.1:18
r_vals = exp10.( vals_logL ) * 1km 
fullsky_dens = calc_fullsky_dens( r_vals; 
    NSIDE, gas_dens_f_str, cr_dens_f_str, cr_pid_str
)

# t = load_emiss_and_ene(; cr_pid_str, cr_dens_f_str, gas_pid_str )

vals_ene = exp10.( 2.7:0.1:6 ) * 1GeV
emiss = calc_emissivity_at_energies( vals_ene; cr_pid_str, cr_dens_f_str, gas_pid_str )


# total DIS xs ... 
f_xs_gal(E) = σ_tot_CCDIS(E, Particle(12)) + σ_tot_NCDIS(E, Particle(12))
xs = f_xs_gal.( vals_ene )


mat_drate = [ xs[i] * emiss[i] * fullsky_dens[j] for i in eachindex(vals_ene), j in eachindex(vals_logL) ] 
mat_drate = uconvert.( (GeV * km * s)^(-1), mat_drate )

vals_logx, drate = calc_rate_dLoE(
    (vals_ene = vals_ene, vals_logL = vals_logL ),
    mat_drate
)


savedir=(@__DIR__) * "/../data/galactic/" 

u_drate = 1GeV/km/s
t = Table( log_LoE = vals_logx, drate_dLoE = drate/u_drate )
CSV.write( savedir * "$(cr_dens_f_str)_$(gas_dens_f_str)_$(cr_pid_str)-$(gas_pid_str).csv", t )


# include( PalomaPath * "scripts/setup_CairoMakie.jl")
# scatterlines( vals_logx, rate_dLoE )