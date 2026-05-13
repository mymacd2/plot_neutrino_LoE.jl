
# path to folder containing subdirectories `flux` and `production_height`,
# as downloaded from http://www-rccn.icrr.u-tokyo.ac.jp/mhonda/public/nflx2014/index.html
honda_path = "/Users/millermacdonald/Desktop/Research_shit/Harvard_Research/ref_material/fluxes/atmospheric/honda2014/"

# -------------------------

using ParticleCrossSections
using DelimitedFiles
using Dierckx
using Interpolations
using CSV

get_centers( x ) = 0.5 .* (x[1:end-1] .+ x[2:end])
get_centers( x::AbstractRange ) = range( first(x)+step(x)/2, last(x)-step(x)/2, step=step(x) )

function read_Honda_FluxTables(; honda_dir=honda_path )

    fname = "south_pole/spl-ally-20-12-solmax.d"
    out = readdlm( honda_dir * "flux/" * fname )
    
    u_flux = (m^2 * s * sr * GeV)^(-1)

    i_first = findall( out[:,1] .== 1e-1 )
    i_last = findall( out[:,1] .== 1e4 )

    # az increments internally, cosz second 
    edg_cosz = 1:-0.1:-1
    edg_az = range(0°, 360°, step=30°)

    vals_en = out[i_first[1]:i_last[1], 1] * GeV
    vals_type = (14, -14, 12, -12)

    mat = zeros( 20, 12, 101, 4 )
    for i in 1:(length(edg_cosz)-1), j in 1:(length(edg_az)-1)
        t = (length(edg_az)-1)*(i-1) + j

        mat[i, j, :, :] .= out[ i_first[t]:i_last[t], 2:5 ]

    end
    # mat = stack(
    #      out[n_first:n_last, 1:5] for (n_first, n_last) in zip(i_first, i_last),
    #      dims=3
    # )
    return (
        binedges_cosz = edg_cosz, 
        binedges_az = edg_az, 
        vals_ene = vals_en, 
        vals_type = vals_type
    ), mat * u_flux
end

"""
    read_Honda_FluxTable(; pid_str="numu", honda_dir=honda_path )

Returns the flux in a given direction bin (cosz, az) at a given energy (ene), as a huge 3D matrix.
"""
function read_Honda_FluxTable(; pid_str="numu", honda_dir=honda_path )

    valid_pid_strs = ("numu", "numubar", "nue", "nuebar")
    if !(pid_str in valid_pid_strs)
        error("pid_str = $(pid_str) is invalid! please choose one of $(valid_pid_strs).")
    end

    idx = findfirst( pid_str .== valid_pid_strs )
    tupf, flux = read_Honda_FluxTables(; honda_dir )
    return getproperties( tupf, (:binedges_cosz, :binedges_az, :vals_ene) ), flux[:,:,:,idx]
end

"""
    read_Honda_HeightTable(; pid_str="numu", honda_dir=honda_path )

Returns the heights corresponding to different quantiles of the height distribution in a given direction (cosz, az) at a given energy (ene), as a huge 4dim matrix.
"""
function read_Honda_HeightTable(; pid_str="numu", honda_dir=honda_path )

    valid_pid_strs = ("numu", "numubar", "nue", "nuebar")
    if !(pid_str in valid_pid_strs)
        error("pid_str = $(pid_str) is invalid! please choose one of $(valid_pid_strs).")
    end

    fname = "south_pole/spl-ally-$(pid_str).d"
    out = readdlm( honda_dir * "production_height/" * fname )

    u_height = 1m # (?)

    # indices of first element of new matrix 
    table_i = axes(out,1)[( out[:,1] .== out[2,1] )]

    vals_prob = collect(out[1, 5:end]) #* 1/u_height
    vals_en = collect( out[ table_i[1]:(table_i[2]-2), 1 ] ) * GeV

    # az increments internally, cosz second 
    edg_cosz = 1:-0.1:-1
    edg_az = range(0°, 360°, step=30°)

    mat = zeros( 
        length(edg_cosz)-1, length(edg_az)-1, 
        length(vals_en), length(vals_prob)
    )
    for ind in eachindex(table_i)
        n_first = table_i[ind]
        if ind == length(table_i);  n_last = size(out,1)
        else;                       n_last = table_i[ind+1] - 2
        end
        i, j = out[(n_first-1), 3:4]
        # @show i, j
        # @show n_first:n_last
        mat[i, j, :, :] .= out[n_first:n_last, 2:(end-3)]
    end
    return (
        binedges_cosz = edg_cosz, 
        binedges_az = edg_az, 
        vals_ene = vals_en, 
        vals_prob = vals_prob
    ), mat * u_height
end

# ==========================

function convert_HeightTable_to_pdfs( tuph, height_qs; vals_logh = -0.5:0.05:2 )

    tup = getproperties( tuph, (:binedges_cosz, :binedges_az, :vals_ene) )
    extra_dims = size(height_qs)[1:3]
    pdfs = zeros( extra_dims..., length(vals_logh) );

    for ind in CartesianIndices( extra_dims )

        h_pts = height_qs[ind,:]/1km
        cdf = Spline1D( tuph.vals_prob, h_pts; k=3 )

        h = evaluate( cdf, 0:0.01:1 ) 
        p = 1 ./ derivative( cdf, 0:0.01:1 )

        ixs = sortperm(h)
        pdf = linear_interpolation( log10.(h[ixs]), p[ixs], 
            extrapolation_bc=0. )

        pdfs[ind, :] .= pdf.( vals_logh )
    end

    return ( tup..., vals_logh=vals_logh ), pdfs * 1/km 
end

# New implementation of integrator that uses the exact formula for L(h, cosz) as well as correctly interpolating the height pdfs in energy
function integrate_flux_per_distance_over_full_sky(tupf, flux, tuph, pdfs; vals_logL=-0.5:0.05:4.5)

    bine_cosz, bine_az = getproperties(tuph, (:binedges_cosz, :binedges_az))
    binc_cosz = get_centers(bine_cosz)

    vals_ene = tupf.vals_ene
    vals_logh = tuph.vals_logh

    d_cosz = abs(step(bine_cosz))
    d_az = abs(step(bine_az))
    dΩ = uconvert(sr, d_cosz * d_az)

    R_earth = 6371km

    exact_L(h, μ) =
        (2R_earth*h + h^2) / (R_earth*μ + sqrt((R_earth*μ)^2 + 2R_earth*h + h^2))

    tot_flux = zeros(
        typeof(1.0 * (GeV * m^2 * s * km)^(-1)),
        (length(vals_ene), length(vals_logL))
    )

    for (i, E) in enumerate(vals_ene)

        # the energy binning for flux, pdfs are different 
        # so do a quick local linear interpolation

        i1 = clamp( searchsortedfirst( tuph.vals_ene, E ), 2, length(tuph.vals_ene) )
        i0 = i1 - 1 
        E1, E0 = tuph.vals_ene[[i1,i0]]
        # Corrected linear interpolation
        w = (E - E0) / (E1 - E0)
        pdf_vs = (1 - w) .* pdfs[:, :, i0, :] .+ w .* pdfs[:, :, i1, :]

        dlogh = step(vals_logh)
        dlogL = step(vals_logL)

        L_centers = exp10.(vals_logL) .* 1km
        dL_bins = log(10) .* L_centers .* dlogL

        for (j, logh) in enumerate(vals_logh)
            h = exp10(logh) * 1km
            dh = log(10) * h * dlogh

            for (k, μ) in enumerate(binc_cosz)
                L = exact_L(h, μ)
                logL = log10(L / 1km)

                if first(vals_logL) <= logL <= last(vals_logL)
                    j0 = searchsortedlast(vals_logL, logL)

                    tot_flux[i, j0] += sum(
                        flux[k, :, i] .* pdf_vs[k, :, j]
                    ) * dΩ * dh / dL_bins[j0]
                end
            end
        end
    end


    return (
        vals_ene = vals_ene,
        vals_logL = vals_logL,
    ), tot_flux
end

function calc_rate_dLoE( tup, drate_dEdL )

    vals_ene, vals_logL = getproperties( tup, (:vals_ene, :vals_logL))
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
            isnothing(k) && @println (logL, logE)

            rate_dLoE[k] += drate_dEdL[i,j] * E * dE 

        end
    end

    return vals_logx, rate_dLoE 
end

# ==========================

function main( pid_str; savedir=(@__DIR__) * "/../data/conv_atmo/" )

    # 1. load Honda flux + height table 
    pid = (14,-14,12,-12)[ findfirst( pid_str .== ("numu", "numubar", "nue", "nuebar") ) ]
    tupf, flux = read_Honda_FluxTable(; pid_str );

    # (2, 3). load + convert height quantiles => height pdf 
    tuph, height_qs = read_Honda_HeightTable(; pid_str );
    tuph, pdfs = convert_HeightTable_to_pdfs( tuph, height_qs )

    # 4. convert height -> length + integrate flux per distance over full sky.
    tup, tot_dflux = integrate_flux_per_distance_over_full_sky(
        tupf, flux, tuph, pdfs
    )

    # 5. multiply flux per distance by xsec 
    # f_xs(E) = (E < 1GeV ? 0mb : ( σ_tot_CCDIS(E, Particle(pid)) + σ_tot_NCDIS(E, Particle(pid)) ) )
    f_xs(E) = ( σ_tot_CCDIS(E, Particle(pid)) + σ_tot_NCDIS(E, Particle(pid)) )
    mat_drate = ( f_xs.( tup.vals_ene) .* tot_dflux )

    # 6. calc drate/dLoE
    vals_logx, drate = calc_rate_dLoE( tup, mat_drate )

    # save.
    mkpath( savedir )
    u_drate = 1GeV/km/s
    t = Table( log_LoE = vals_logx, drate_dLoE = drate/u_drate )
    CSV.write( savedir * pid_str * ".csv", t )

end

# # 1. load Honda flux + height table 
# pid_str = "numu"
# pid = (14,-14,12,-12)[ findfirst( pid_str .== ("numu", "numubar", "nue", "nuebar") ) ]
# tupf, flux = read_Honda_FluxTable(; pid_str );

# # (2, 3). load + convert height quantiles => height pdf 
# tuph, height_qs = read_Honda_HeightTable(; pid_str );
# tuph, pdfs = convert_HeightTable_to_pdfs( tuph, height_qs )

# # 4. convert height -> length + integrate flux per distance over full sky.
# tup, tot_dflux = integrate_flux_per_distance_over_full_sky(
#     tupf, flux, tuph, pdfs
# )

# # 5. multiply flux per distance by xsec 
# # f_xs(E) = (E < 1GeV ? 0mb : ( σ_tot_CCDIS(E, Particle(pid)) + σ_tot_NCDIS(E, Particle(pid)) ) )
# f_xs(E) = ( σ_tot_CCDIS(E, Particle(pid)) + σ_tot_NCDIS(E, Particle(pid)) )
# mat_drate = ( f_xs.( tup.vals_ene) .* tot_dflux )

# # 6. calc drate/dLoE
# vals_logx, drate = calc_rate_dLoE( tup, mat_drate )

# # save.
# savedir = (@__DIR__) * "/../data/conv_atmo/"
# mkpath( savedir )

# u_drate = 1GeV/km/s
# t = Table( log_LoE = vals_logx, drate_dLoE = drate/u_drate )
# CSV.write( savedir * pid_str * ".csv", t )

begin
fig = Figure()
ax = Axis( fig[1,1], yticks=0:0.1:2 )

for pid_str in ("numu", "numubar", "nue", "nuebar")

    fname = (@__DIR__) * "/../data/conv_atmo/$(pid_str).csv"

    if !isfile( fname )
        main( pid_str )
    end

    t = CSV.read( fname, Table )
    scatterlines!( ax, t.log_LoE, t.drate_dLoE/1e-40 )

end

fig
end