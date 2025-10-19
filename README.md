# plot_neutrino_LoE.jl

This package provides the calculations and plotting code needed to plot the neutrino rate per unit log(L/E) for different natural sources of neutrinos, as shown below:

This is interesting because it gives a high-level overview of which sources are sensitive to which parts of neutrino oscillation parameter space, since most oscillation physics scales with the product $\delta m^2 L / E$.

````julia
using plot_neutrino_LoE

begin
fig, axs = setup_rate_per_LoE_plot()

plot_atmo_rate_per_LoE!( axs[1] )
plot_solar_rate_per_LoE!( axs[1]; color=:tomato )
plot_solar_atmo_rate_per_LoE!( axs[1]; )
plot_NGC1068_rate_per_LoE!( axs[1])
plot_galactic_rate_per_LoE!( axs[1] )

fig
end
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

