
These files contain the differential conventional atmospheric neutrino rate per unit `x = L/E`. These are calculated from the Honda2014 flux and production height tables as follows:

1. load Honda flux: `ϕ( cosz, az, ene | pid )` in` 1/GeV/m²/s/sr`
2. load Honda height table: `h( cosz, az, ene, cumulative_prob | pid )` in `m` 
3. convert the height table to height distributions: `pdf( h | cosz, az, ene, pid )` in `1/km`
4. convert height to length, and integrate the flux against the probabilities over the full sky to get `dN / dA dE dt dL`. Note that in the northern sky (`cosz < 0`) the height to length conversion is given by `L = h - 2R * cosz`, and in the southern sky (`cosz > 0`) it is simply `L = h`.
5. multiply the flux by the xsec (CC + NC) to get a proxy for the rate per unit energy per unit distance, `f = dN / dt dE dL` in `1/km/GeV/s`
6. convert to `dN / dt dx`, where `x = L / E`. To do this, we use the fact that `dx = 1/E dL`, and thus `dE dL` = `E dE dx`. we therefore just need to integrate `E * f` over energy in strips of constant `x`.

The Honda flux and production height tables can be downloaded from http://www-rccn.icrr.u-tokyo.ac.jp/mhonda/public/nflx2014/index.html.