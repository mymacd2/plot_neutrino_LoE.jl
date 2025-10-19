
proj_dir = "/Users/kiara/harvard_grad/research_projects/project_TANDEM/"
using Pkg
Pkg.activate( proj_dir )

using Dierckx
using Interpolations

include( PalomaPath * "/scripts/setup_CairoMakie.jl" )

using Revise
includet("/Users/kiara/harvard_grad/research_projects/ref_material/fluxes/atmospheric/honda2014/read_HondaTable.jl")

using ParticleTable
using ParticleCrossSections

n = 4

fname = "south_pole/spl-ally-20-12-solmax.d"
tup, flux = read_Honda_FluxTable(fname);
pid = tup[4][n]
flux = flux[:,:,:,n]

f_xs(E) = (E < 1GeV ? 0mb : (σ_tot_CCDIS(E, Particle(n)) + σ_tot_NCDIS(E, Particle(n))) )

pid_str = [ "numu", "numubar", "nue", "nuebar" ][n]
fname = "south_pole/spl-ally-$(pid_str).d"
tup, cdfs = read_Honda_HeightTable( fname );


d_cosz = abs( step( tup[1] ) )
d_az = abs( step(tup[2]) )

vals_ene = tup[3]
vals_loge = try_make_range( log10.(tup[3]/1GeV), 0.01 )

vals_logh = -0.5:0.05:2
pdfs = zeros( size(flux)..., length(vals_logh) );
@time for ind in CartesianIndices( flux )

    h_pts = cdfs[ind,:]/1km
    cdf = Spline1D( tup[4], h_pts; k=3 )

    h = evaluate( cdf, 0:0.01:1 ) 
    p = 1 ./ derivative( cdf, 0:0.01:1 )

    ixs = sortperm(h)
    pdf = linear_interpolation( log10.(h[ixs]), p[ixs], 
        extrapolation_bc=0. )

    pdfs[ind, :] .= pdf.( vals_logh )
end

# begin
# # plot pdfs 
#     fig = Figure(); 
#     ax = Axis(fig[1,1], xscale=log10, 
#     xminorticksvisible=true, xminorgridvisible=true,
#     xminorticks=IntervalsBetween(9), 
#     )

#     for k in 1:20:101
#         scatter!(ax, exp10.(vals_logh), pdfs[15,11,k,:], markersize=5 )
#         lines!(ax, exp10.(vals_logh), pdfs[15,11,k,:], )

#     end

#     fig
# end


# change variables: (cosz, h) -> (cosz, L)
# L = h if cosz > 0; 
# L = h - 2R cosz if cosz < 0

i_center = findfirst( tup[1] .== 0 )

# positive cosz bins
bins_pcosz = 1:(i_center-1)
bins_ncosz = i_center:20

const R_earth = 6371km

vals_logL = -0.5:0.05:4.5

begin
int = zeros( 
    typeof( 1.0 * (GeV * m^2 * s * km)^(-1) ),
    length(tup[3]), length(vals_logL) 
)

for (i,E) in enumerate(tup[3]), (j, logh) in enumerate(vals_logh)

    dΩ = uconvert( sr, d_cosz * d_az )

    # add positive cosz bins
    int[i,j] += sum( flux[bins_pcosz,:,i] .* pdfs[bins_pcosz,:,i,j] ) * 1/km * dΩ

    # add contrib. of negative cosz bins 
    for k in bins_ncosz

        L = exp10(logh)*1km - 2R_earth * get_centers(tup[1])[k]
        logL = log10( L / 1km )

        j1 = findfirst( vals_logL .> logL )
        j0 = j1 - 1

        # @println exp10( vals_logL[j0] ) * 1km 
        # @println L
        # println() 

        int[i, j0] += sum(
            flux[k, :, i] .* pdfs[k,:,i,j]
        ) * 1/km * dΩ
    end

end
end

mat = ( f_xs.(tup[3]) .* int ) #/ (1 * (km^(-1) * GeV^(-1) * s^(-1)) )


vals_logx = (minimum(vals_logL) - maximum(vals_loge)):0.05:(maximum(vals_logL)-minimum(vals_loge))
begin
mat_flat = zeros( typeof(1.0 * (1/s * 1/km * GeV)), length(vals_logx) )
for (i, loge) in enumerate(vals_loge)
    for (j, logL) in enumerate( vals_logL )
        k = findfirst( isapprox.(vals_logx, logL - loge) )
        mat_flat[k] += ( mat[i,j] * 
            # E dE = E^2 * log(10) * dlogE
            ( exp10(loge) * GeV )^2 * log(10) * step(vals_loge)
            # = dh * h * x^(-2) = dlogh * h^2 * x^(-2) * log(10)
        )
    end
end
end

begin

    u_x = 1*km/GeV
    u_y = (1/s * 1/km * GeV)

    fig = Figure()
    ax = Axis( fig[1,1],
        xscale=log10, #yscale=log10,
        xlabel="L/E [$(unit(u_x))]",
        ylabel="d(flux × cross-section) [$(unit(u_y))]",
        xticks=LogTicks(-3:1:3)
    )
    # ylims!( ax, 1e-5, 1e2)

lines!( ax, exp10.(vals_logx), mat_flat/u_y )

fig
end


u_mat = 1.0 * (GeV * km^(-1) * s^(-1))
tab = reduce( hcat, [vals_logx, mat_flat/u_mat] )
writedlm( proj_dir * "saved_output/fluxes_dLoE/conv_atmo_$(pid_str).txt", tab )




# begin
# #  plot xs 
#     u_x = 1GeV
#     u_y = 1cm^2

#     fig = Figure()
#     ax = Axis(fig[1,1], yscale=log10, xscale=log10)

#     ene = exp10.(log10(50):0.1:12) * GeV
#     lines!(ax, ene/u_x, σ_tot_CCDIS.(ene, Particle(12))/u_y )
#     lines!(ax, ene/u_x, σ_tot_CCDIS.(ene, Particle(-12))/u_y )
#     lines!(ax, ene/u_x, σ_tot_NCDIS.(ene, Particle(12))/u_y )
#     lines!(ax, ene/u_x, σ_tot_NCDIS.(ene, Particle(-12))/u_y )

#     lines!(ax, ene/u_x, σ_tot_nuele.(ene, Particle(-12))/u_y )
#     lines!(ax, ene/u_x, σ_tot_nuele.(ene, Particle(12))/u_y )

# fig
# end
