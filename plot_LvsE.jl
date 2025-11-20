
include( PalomaPath * "scripts/setup_CairoMakie.jl" )
using Colors

# using QuasiDiracOscillations

const PMNS_args_NuFit_noSuperK_NO = ( 
    Δmsq_21 = 1e-5eV^2 * 7.41, # ± (0.21, 0.20)
    Δmsq_3l = 1e-3eV^2 * 2.511, # ± (0.027, 0.027)

    # Δmsq_31 = Δmsq_3l,
    # Δmsq_32 = Δmsq_31 - Δmsq_21,
    Δmsq_31 = 1e-3eV^2 * 2.511, # ± (0.027, 0.027)
    Δmsq_32 = 1e-3eV^2 * 2.511 - 1e-5eV^2 * 7.41,

    θ12 = 33.66°, # ± ( 0.73, 0.70 )
    θ23 = 49.1°, # ± ( 1.0, 1.3 )
    θ13 = 8.54°, # ± ( 0.11, 0.11 )
    δCP = 197°, # ± (41, 25)
)
PMNS = PMNS_args_NuFit_noSuperK_NO

using QuadGK
include( "/Users/kiara/julia_packages/QuasiDiracOscillations.jl/src/cosmo.jl")

function plot_square!( ax, x_bds, y_bds; kwargs... )
    poly!( ax,
        [ x_bds[1], x_bds[2], x_bds[2], x_bds[1], x_bds[1] ],
        [ y_bds[1], y_bds[1], y_bds[2], y_bds[2], y_bds[1] ];
        kwargs...
    )   
end

to_log_E( log_L, log_dmsq ) = log_L + log_dmsq - log10(2pi)
to_log_L( log_E, log_dmsq ) = log_E + log10(2pi) - log_dmsq
to_log_dmsq( log_L, log_E ) = log_E - log_L + log10( 2pi )

function plot_dmsq_limit!( ax, lim_dmsq; y=0, y_min=-3, kwargs... )

    if length(lim_dmsq) > 1
        x1, x2 = to_log_L.( y_min, log10.( lim_dmsq ./ 1eV^2 ) )
    else
        x1 = -2.1
        x2 = to_log_L( y_min, log10( lim_dmsq/1eV^2 ) )
    end

    lines!( ax, [ x1, x2 ], fill(y, 2); kwargs... )

    if length( lim_dmsq ) == 1
        scatter!( ax,  x2, y; marker=:vline, color=kwargs[:color] )
        arrows2d!( ax, x1, y, -1, 0; arrow_kwargs=(color=kwargs[:color], lengthscale=0.5) )
    else
        scatter!( ax, 
            [x1, x2], fill(y, 2);
            marker=:vline, 
            color=kwargs[:color]
        )
    end
end

# ========================================================


box_tup = (
    atmospheric = ( [10MeV, 10TeV],  [13km, 2 * 6378km] ),
    accelerator = ( [10MeV, 10GeV], [10km, 0.34 * 6478km ] ),
    reactor     = ( [1.2MeV, 9MeV], [1m,  0.175*6378km ] ),
    #
    solar       = ( [0.33MeV, 15MeV], 1AU * [0.75,1.25] ),
    solar_atmo  = ( [10GeV, 1TeV], 1AU * [0.75,1.25] ),
    #
    SN          = ( [1.2MeV,  50MeV],   [0.1kpc, 100kpc] ),
    SN1987A     = ( [7MeV,  35MeV],    50kpc * [0.75, 1.25] ),
    DSNB        = ( [10MeV, 53MeV],   [Leff(8.5e-4, 2), Leff(10, 2)] ),
    astro       = ( [1TeV, 1PeV],     [Leff(0.001, 2), Leff(10, 2)] ),
    cosmo       = ( [100PeV, 10EeV], [Leff(0.001, 2), Leff(10, 2) ] ),
    #
    galactic    = ( [500GeV, 50TeV], [0.1kpc, 30kpc ] ),
    NGC1068     = ( [500GeV, 10TeV], Leff(0.0038, 2) * [0.75,1.25] ),
    TXS0506     = ( [1TeV, 109TeV], Leff(0.3367, 2) * [0.75,1.25] )
)

lims_dmsq_1 = (
    AF2023 = 1.5e-12*eV^2,  # @2σ
)

lims_dmsq_2 = (
    AF2023 = 2e-11*eV^2,
)

lims_dmsq = (
    MSPGS22 = (2.56e-20, 3.53e-20) .* eV^2,
)

sens_dmsq = (
    JPGT2023_wpp    = 2.9e-13*eV^2,
    JPGT2023        = 1.9e-13*eV^2,
    dGMSPGS2020     = (2.65, 7.54) .* 1e-24eV^2,
    KMSABD2024      = (2.09e-21, 7.57e-18) .* eV^2,
    MDCABMS2025     = (1e-14, exp10(-11.6)) .* eV^2
)

color_tup = (
    atmospheric = lighten( distinct_sequential[12][1], 0.75 ),
    reactor     = shift_hue( lighten( sunstar_7[4], 0.75 ), 10 ),
    accelerator = colorant"pink", #saturate( lighten( distinct_sequential[12][7], 0.78 ), 0.7 ),
    #
    solar       = colorant"tomato",
    solar_atmo  = lighten( distinct_sequential[12][8], 0.8 ),
    
    galactic    = saturate( lighten( PalominaUtils.sunstar_7[3], 0.45 ), 0.4),
    NGC1068     = distinct_sequential[12][8],
    TXS0506     = distinct_sequential[12][8],
    astro       = saturate( lighten( distinct_sequential[12][8], 0.8 ), 0.7),
    cosmo       = distinct_sequential[12][4],
    #
    SN1987A     = saturate( lighten( gpb_pastel_12[1], 0.5 ), 0.75 ),
    SN          = saturate( lighten( gpb_pastel_12[1], 0.9 ), 0.6 ),
    DSNB        = lighten( saturate( gpb_pastel_12[10], 0.8 ), 0.6 )
)

begin
# entirely filled-out version
fig = Figure( size=(6.5inch, 5inch), fontsize=11pt )

    E_min, E_max = 1MeV, 1e9GeV
    L_min, L_max = 1m, 1e27m 
    u_E = 1GeV
    u_L = 1km 

    x_min, x_max = log10.([ L_min, L_max]/u_L)
    y_min, y_max = log10.([ E_min, E_max]/u_E)

    # main L vs E axis 
        ax = Axis( fig[1,1],
            # xscale=log10, yscale=log10,
            xlabel="L [km]", ylabel="E [GeV]",
            limits=( x_min, x_max, y_min, y_max ),
            xticks=range(x_min, x_max, step=3), yticks=range(y_min, y_max, step=3),
            xtickformat=(xs -> [ L"10^{%$x}" for x in Int.(xs) ]),
            ytickformat=(xs -> [ L"10^{%$x}" for x in Int.(xs) ]),
            # aspect=DataAspect(),
            # xgridwidth=0.5, ygridwidth=0.5
            xgridvisible=false, ygridvisible=false,
            xaxisposition=:top
        )
        for log_dmsq in 0:-3:-24
            x = x_min:1:x_max
            lines!( ax, x, to_log_E.(x, log_dmsq); 
                color=:grey80, linewidth=0.5,
            )
        end
    #
    vspan!( ax, log10( Leff(12, 2)/u_L ), x_max; color=:grey90, alpha=0.5 )
    x = x_min:1:x_max
    band!( ax, x, to_log_E.(x, 0), fill(y_max, length(x) ); color=:grey90, alpha=0.5 )

    # secondary dmsq axis
        ax_dm = Axis( fig[2,1],
            xticks=to_log_L.(y_min, -24:3:0),
            xtickformat=( xs -> [ L"10^{%$d}" for d in 
                round.( Int, to_log_dmsq.(xs, y_min) ) ] ),
            xlabel=L"\delta m^2 [\textrm{eV}^2]",
            topspinevisible = false,
            rightspinevisible = false,
            leftspinevisible = false 
        )
        rowsize!( fig.layout, 2, Auto(0.4) )
        rowgap!( fig.layout, 1, 0 )
        xlims!( ax_dm, x_min, x_max )
        hideydecorations!( ax_dm )
    #
    ylims!( ax_dm, -1, 8 )
    # hlines!( ax_dm, 0:7; color=:grey90 )

    # plot box 
    for (i, key) in enumerate( keys(box_tup) )
        #
        E_bds, L_bds = box_tup[key]
        color = color_tup[key]
        color = lighten( color, HSL(color).l+0.05 )

        x, y = log10.(L_bds/u_L), log10.(E_bds/u_E)
        plot_square!( ax, x, y; 
            color = color
        )
    end

    # plot standard Δmsq
        x = x_min:1:x_max
        lines!( ax, x, to_log_E.(x, log10(PMNS.Δmsq_32/1eV^2)); color=color_tup[:atmospheric] )
        lines!( ax, x, to_log_E.(x, log10(PMNS.Δmsq_21/1eV^2)); color=color_tup[:solar] )

        scatter!( ax_dm, to_log_L( y_min, log10(PMNS.Δmsq_32/1eV^2) ), 6; 
            marker=:star8, color=color_tup[:atmospheric], markersize=16
        )
        scatter!( ax_dm, to_log_L( y_min, log10(PMNS.Δmsq_21/1eV^2) ), 6; 
            marker=:star8, color=color_tup[:solar], markersize=16
        )
    #

    # plot box labels
    for (i, key) in enumerate( keys(box_tup) )
        #
        E_bds, L_bds = box_tup[key]
        x, y = log10.(L_bds/u_L), log10.(E_bds/u_E)

        text = "$(key)"
        (key == :solar_atmo) && (text="solar\natmospherics")
        (key == :NGC1068) && (text="NGC\n1068")
        (key == :TXS0506) && (text="TXS\n0506\n+056")
        (key == :astro) && (text="astrophysical")

        offset = (0,0)
        (key == :atmospheric) && (offset = (-5, 128))
        (key == :accelerator) && (offset = (-20, 40))
        (key == :reactor) && (offset = (5, 0))
        (key == :solar) && (offset = (7, 20))
        (key == :solar_atmo) && (offset = (7, 0))
        (key == :SN1987A) && (offset = (-25, 13))
        (key == :SN) && (offset = (5, 0))
        (key == :galactic) && (offset = (3, 42))
        (key == :NGC1068) && (offset = (-35, -23))
        (key == :TXS0506) && (offset = (-10, -45))
        (key == :astro) && (offset = (-25, 65))
        (key == :cosmo) && (offset = (5, 0))

        text!( ax, x[1], y[1]; text, offset ) 
    end

    # plot limits
        plot_dmsq_limit!( ax_dm, lims_dmsq_1.AF2023; y=3,   color=color_tup[:solar] )
        plot_dmsq_limit!( ax_dm, lims_dmsq_2.AF2023; y=2.5, color=color_tup[:solar] )
        plot_dmsq_limit!( ax_dm, lims_dmsq.MSPGS22; y=1.5,  color=color_tup[:SN1987A] )
    #

    # plot sensitivities
        plot_dmsq_limit!( ax_dm, sens_dmsq.JPGT2023; 
            y=1.5,  color=color_tup[:solar], linestyle=(:dash, 1) )
        plot_dmsq_limit!( ax_dm, sens_dmsq.KMSABD2024; 
            y=1.1,  color=color_tup[:NGC1068], linestyle=(:dash, 1) )
        plot_dmsq_limit!( ax_dm, sens_dmsq.dGMSPGS2020; 
            y=1.5,  color=color_tup[:DSNB], linestyle=(:dash, 1) )
        plot_dmsq_limit!( ax_dm, sens_dmsq.MDCABMS2025; 
            y=1.1,  color=color_tup[:galactic], linestyle=(:dash, 1) )
    #

save("LoE.png", fig)
fig
end

begin
# empty version
fig = Figure( size=(6.5inch, 5inch), fontsize=11pt )

    E_min, E_max = 1MeV, 1e9GeV
    L_min, L_max = 1m, 1e27m 
    u_E = 1GeV
    u_L = 1km 

    x_min, x_max = log10.([ L_min, L_max]/u_L)
    y_min, y_max = log10.([ E_min, E_max]/u_E)

    # main L vs E axis 
        ax = Axis( fig[1,1],
            # xscale=log10, yscale=log10,
            xlabel="L [km]", ylabel="E [GeV]",
            limits=( x_min, x_max, y_min, y_max ),
            xticks=range(x_min, x_max, step=3), yticks=range(y_min, y_max, step=3),
            xtickformat=(xs -> [ L"10^{%$x}" for x in Int.(xs) ]),
            ytickformat=(xs -> [ L"10^{%$x}" for x in Int.(xs) ]),
            # aspect=DataAspect(),
            # xgridwidth=0.5, ygridwidth=0.5
            xgridvisible=false, ygridvisible=false,
            xaxisposition=:top
        )
        for log_dmsq in 0:-3:-24
            x = x_min:1:x_max
            lines!( ax, x, to_log_E.(x, log_dmsq); 
                color=:grey80, linewidth=0.5,
            )
        end
    #
    vspan!( ax, log10( Leff(12, 2)/u_L ), x_max; color=:grey90, alpha=0.5 )
    x = x_min:1:x_max
    band!( ax, x, to_log_E.(x, 0), fill(y_max, length(x) ); color=:grey90, alpha=0.5 )

    # secondary dmsq axis
        ax_dm = Axis( fig[2,1],
            xticks=to_log_L.(y_min, -24:3:0),
            xtickformat=( xs -> [ L"10^{%$d}" for d in 
                round.( Int, to_log_dmsq.(xs, y_min) ) ] ),
            xlabel=L"\delta m^2 [\textrm{eV}^2]",
            topspinevisible = false,
            rightspinevisible = false,
            leftspinevisible = false 
        )
        rowsize!( fig.layout, 2, Auto(0.4) )
        rowgap!( fig.layout, 1, 0 )
        xlims!( ax_dm, x_min, x_max )
        hideydecorations!( ax_dm )
    #
    ylims!( ax_dm, -1, 8 )
    # hlines!( ax_dm, 0:7; color=:grey90 )

    keys_to_plot = [:atmospheric, :accelerator, :reactor, :solar]

    # plot box 
    for (i, key) in enumerate( keys_to_plot )
        #
        E_bds, L_bds = box_tup[key]
        color = color_tup[key]
        color = lighten( color, HSL(color).l+0.05 )

        x, y = log10.(L_bds/u_L), log10.(E_bds/u_E)
        plot_square!( ax, x, y; 
            color = color
        )
    end

    # plot standard Δmsq
        x = x_min:1:x_max
        lines!( ax, x, to_log_E.(x, log10(PMNS.Δmsq_32/1eV^2)); color=color_tup[:atmospheric] )
        lines!( ax, x, to_log_E.(x, log10(PMNS.Δmsq_21/1eV^2)); color=color_tup[:solar] )

        scatter!( ax_dm, to_log_L( y_min, log10(PMNS.Δmsq_32/1eV^2) ), 6; 
            marker=:star8, color=color_tup[:atmospheric], markersize=16
        )
        scatter!( ax_dm, to_log_L( y_min, log10(PMNS.Δmsq_21/1eV^2) ), 6; 
            marker=:star8, color=color_tup[:solar], markersize=16
        )
    #

    # plot box labels
    for (i, key) in enumerate( keys_to_plot )
        #
        E_bds, L_bds = box_tup[key]
        x, y = log10.(L_bds/u_L), log10.(E_bds/u_E)

        text = "$(key)"
        (key == :solar_atmo) && (text="solar\natmospherics")
        (key == :NGC1068) && (text="NGC\n1068")
        (key == :TXS0506) && (text="TXS\n0506\n+056")
        (key == :astro) && (text="astrophysical")

        offset = (0,0)
        (key == :atmospheric) && (offset = (-5, 128))
        (key == :accelerator) && (offset = (-20, 40))
        (key == :reactor) && (offset = (5, 0))
        (key == :solar) && (offset = (7, 20))
        (key == :solar_atmo) && (offset = (7, 0))
        (key == :SN1987A) && (offset = (-25, 13))
        (key == :SN) && (offset = (5, 0))
        (key == :galactic) && (offset = (3, 42))
        (key == :NGC1068) && (offset = (-35, -23))
        (key == :TXS0506) && (offset = (-10, -45))
        (key == :astro) && (offset = (-25, 65))
        (key == :cosmo) && (offset = (5, 0))

        text!( ax, x[1], y[1]; text, offset ) 
    end

    # # plot limits
    #     plot_dmsq_limit!( ax_dm, lims_dmsq_1.AF2023; y=3,   color=color_tup[:solar] )
    #     plot_dmsq_limit!( ax_dm, lims_dmsq_2.AF2023; y=2.5, color=color_tup[:solar] )
    #     plot_dmsq_limit!( ax_dm, lims_dmsq.MSPGS22; y=1.5,  color=color_tup[:SN1987A] )
    # #

    # # plot sensitivities
    #     plot_dmsq_limit!( ax_dm, sens_dmsq.JPGT2023; 
    #         y=1.5,  color=color_tup[:solar], linestyle=(:dash, 1) )
    #     plot_dmsq_limit!( ax_dm, sens_dmsq.KMSABD2024; 
    #         y=1.1,  color=color_tup[:NGC1068], linestyle=(:dash, 1) )
    #     plot_dmsq_limit!( ax_dm, sens_dmsq.dGMSPGS2020; 
    #         y=1.5,  color=color_tup[:DSNB], linestyle=(:dash, 1) )
    #     plot_dmsq_limit!( ax_dm, sens_dmsq.MDCABMS2025; 
    #         y=1.1,  color=color_tup[:galactic], linestyle=(:dash, 1) )
    # #

save("LoE_v0.png", fig)
fig
end

begin
# + solar constraints
fig = Figure( size=(6.5inch, 5inch), fontsize=11pt )

    E_min, E_max = 1MeV, 1e9GeV
    L_min, L_max = 1m, 1e27m 
    u_E = 1GeV
    u_L = 1km 

    x_min, x_max = log10.([ L_min, L_max]/u_L)
    y_min, y_max = log10.([ E_min, E_max]/u_E)

    # main L vs E axis 
        ax = Axis( fig[1,1],
            # xscale=log10, yscale=log10,
            xlabel="L [km]", ylabel="E [GeV]",
            limits=( x_min, x_max, y_min, y_max ),
            xticks=range(x_min, x_max, step=3), yticks=range(y_min, y_max, step=3),
            xtickformat=(xs -> [ L"10^{%$x}" for x in Int.(xs) ]),
            ytickformat=(xs -> [ L"10^{%$x}" for x in Int.(xs) ]),
            # aspect=DataAspect(),
            # xgridwidth=0.5, ygridwidth=0.5
            xgridvisible=false, ygridvisible=false,
            xaxisposition=:top
        )
        for log_dmsq in 0:-3:-24
            x = x_min:1:x_max
            lines!( ax, x, to_log_E.(x, log_dmsq); 
                color=:grey80, linewidth=0.5,
            )
        end
    #
    vspan!( ax, log10( Leff(12, 2)/u_L ), x_max; color=:grey90, alpha=0.5 )
    x = x_min:1:x_max
    band!( ax, x, to_log_E.(x, 0), fill(y_max, length(x) ); color=:grey90, alpha=0.5 )

    # secondary dmsq axis
        ax_dm = Axis( fig[2,1],
            xticks=to_log_L.(y_min, -24:3:0),
            xtickformat=( xs -> [ L"10^{%$d}" for d in 
                round.( Int, to_log_dmsq.(xs, y_min) ) ] ),
            xlabel=L"\delta m^2 [\textrm{eV}^2]",
            topspinevisible = false,
            rightspinevisible = false,
            leftspinevisible = false 
        )
        rowsize!( fig.layout, 2, Auto(0.4) )
        rowgap!( fig.layout, 1, 0 )
        xlims!( ax_dm, x_min, x_max )
        hideydecorations!( ax_dm )
    #
    ylims!( ax_dm, -1, 8 )
    # hlines!( ax_dm, 0:7; color=:grey90 )

    keys_to_plot = [:atmospheric, :accelerator, :reactor, :solar]

    # plot box 
    for (i, key) in enumerate( keys_to_plot )
        #
        E_bds, L_bds = box_tup[key]
        color = color_tup[key]
        color = lighten( color, HSL(color).l+0.05 )

        x, y = log10.(L_bds/u_L), log10.(E_bds/u_E)
        plot_square!( ax, x, y; 
            color = color
        )
    end

    # plot standard Δmsq
        x = x_min:1:x_max
        lines!( ax, x, to_log_E.(x, log10(PMNS.Δmsq_32/1eV^2)); color=color_tup[:atmospheric] )
        lines!( ax, x, to_log_E.(x, log10(PMNS.Δmsq_21/1eV^2)); color=color_tup[:solar] )

        scatter!( ax_dm, to_log_L( y_min, log10(PMNS.Δmsq_32/1eV^2) ), 6; 
            marker=:star8, color=color_tup[:atmospheric], markersize=16
        )
        scatter!( ax_dm, to_log_L( y_min, log10(PMNS.Δmsq_21/1eV^2) ), 6; 
            marker=:star8, color=color_tup[:solar], markersize=16
        )
    #

    # plot box labels
    for (i, key) in enumerate( keys_to_plot )
        #
        E_bds, L_bds = box_tup[key]
        x, y = log10.(L_bds/u_L), log10.(E_bds/u_E)

        text = "$(key)"
        (key == :solar_atmo) && (text="solar\natmospherics")
        (key == :NGC1068) && (text="NGC\n1068")
        (key == :TXS0506) && (text="TXS\n0506\n+056")
        (key == :astro) && (text="astrophysical")

        offset = (0,0)
        (key == :atmospheric) && (offset = (-5, 128))
        (key == :accelerator) && (offset = (-20, 40))
        (key == :reactor) && (offset = (5, 0))
        (key == :solar) && (offset = (7, 20))
        (key == :solar_atmo) && (offset = (7, 0))
        (key == :SN1987A) && (offset = (-25, 13))
        (key == :SN) && (offset = (5, 0))
        (key == :galactic) && (offset = (3, 42))
        (key == :NGC1068) && (offset = (-35, -23))
        (key == :TXS0506) && (offset = (-10, -45))
        (key == :astro) && (offset = (-25, 65))
        (key == :cosmo) && (offset = (5, 0))

        text!( ax, x[1], y[1]; text, offset ) 
    end

    plot_dmsq_limit!( ax_dm, lims_dmsq_1.AF2023; y=3,   color=color_tup[:solar] )
    plot_dmsq_limit!( ax_dm, lims_dmsq_2.AF2023; y=2.5, color=color_tup[:solar] )

    # plot_dmsq_limit!( ax_dm, lims_dmsq.MSPGS22; y=1.5,  color=color_tup[:SN1987A] )


    # # plot sensitivities
    #     plot_dmsq_limit!( ax_dm, sens_dmsq.JPGT2023; 
    #         y=1.5,  color=color_tup[:solar], linestyle=(:dash, 1) )
    #     plot_dmsq_limit!( ax_dm, sens_dmsq.KMSABD2024; 
    #         y=1.1,  color=color_tup[:NGC1068], linestyle=(:dash, 1) )
    #     plot_dmsq_limit!( ax_dm, sens_dmsq.dGMSPGS2020; 
    #         y=1.5,  color=color_tup[:DSNB], linestyle=(:dash, 1) )
    #     plot_dmsq_limit!( ax_dm, sens_dmsq.MDCABMS2025; 
    #         y=1.1,  color=color_tup[:galactic], linestyle=(:dash, 1) )
    # #

save("LoE_v1.png", fig)
fig
end
