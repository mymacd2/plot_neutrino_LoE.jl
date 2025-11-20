
using DelimitedFiles

if !( @isdefined proj_dir )
    proj_dir = (@__DIR__) * "/../"
end

# ===========================

function load_flux_CnuB()
    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "CNB.dat"

    out = readdlm( fpath, '\n', skipstart=1 )
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out) ])
    out = parse.( Float64, out )

    iseven = (eachindex(out) .% 2 .== 0)

    x = out[.! iseven] * eV
    y = out[iseven] * 1/eV * 1/cm^2 * 1/s
    (x, y)
end

# ===========================

function load_flux_BBN( str )
    if str == "neutron"; return load_flux_BBN_n()
    elseif str == "tritium"; return load_flux_BBN_3H()
    end
end

function load_flux_BBN_n()
    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "BBN-neutron.dat"
    
    out = readdlm( fpath, '\n', skipstart=1 )
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out) ])
    out = parse.( Float64, out )

    iseven = (eachindex(out) .% 2 .== 0)

    x = out[.! iseven] * eV
    y = out[iseven] * 1/eV * 1/cm^2 * 1/s
    (x, y)
end

function load_flux_BBN_3H()
    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "BBN-tritium.dat"
    
    out = readdlm( fpath, '\n', skipstart=1 )
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out) ])
    out = parse.( Float64, out )
    pushfirst!( out, 5.1e-6 )

    iseven = (eachindex(out) .% 2 .== 0)

    x = out[.! iseven] * eV
    y = out[iseven] * 1/eV * 1/cm^2 * 1/s
    (x, y)
end

# ===========================


function load_flux_solar_thermal()
    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "Sun-thermal.dat"
    
    out = readdlm( fpath, '\n', skipstart=1 )
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out) ])
    out = parse.( Float64, out )
    pushfirst!( out, 2.2387211e-2 )

    iseven = (eachindex(out) .% 2 .== 0)

    x = out[.! iseven] * eV
    y = out[iseven] * 1/eV * 1/cm^2 * 1/s
    (x, y)
end


function load_flux_solar_nuclear( str )
    if str == "B8";     return load_sun_nuclear_B8()
    elseif str == "pp"; return load_sun_nuclear_pp()
    elseif str == "hep"; return load_sun_nuclear_hep()
    elseif str == "N13"; return load_sun_nuclear_N13()
    elseif str == "O15"; return load_sun_nuclear_O15()
    elseif str == "Be7"; 
        x, y = eachcol( [
            3.8600000e+05 4.6140100e+02 
            8.6300000e+05 4.0182200e+03 
        ] )
        return x * eV, y * (1/cm^2/s)
    elseif str == "pep";
        x, y = 1.4450000e+06, 1.3513500e+02
        return x * eV, y * (1/cm^2/s)
    end
end

function load_sun_nuclear_B8()
    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "Sun-nuclear-B8.dat"
    
    out = readdlm( fpath, '\n', skipstart=1 )
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out) ])
    out = parse.( Float64, out )
    pushfirst!( out, 2e4 )

    iseven = (eachindex(out) .% 2 .== 0)

    x = out[.! iseven] * eV
    y = out[iseven] * 1/eV * 1/cm^2 * 1/s
    (x, y)
end

function load_sun_nuclear_pp()
    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "Sun-nuclear-pp.dat"
    
    out = readdlm( fpath, '\n', skipstart=1 )
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out) ])
    out = parse.( Float64, out )
    pushfirst!( out, 1e4 )

    iseven = (eachindex(out) .% 2 .== 0)

    x = out[.! iseven] * eV
    y = out[iseven] * 1/eV * 1/cm^2 * 1/s
    (x, y)
end

function load_sun_nuclear_hep()
    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "Sun-nuclear-hep.dat"
    
    out = readdlm( fpath, '\n', skipstart=1 )
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out) ])
    out = parse.( Float64, out )

    x     = out[(eachindex(out) .% 3 .== 1)] * eV
    y_min = out[(eachindex(out) .% 3 .== 2)] * 1/eV * 1/cm^2 * 1/s
    y_max = out[(eachindex(out) .% 3 .== 0)] * 1/eV * 1/cm^2 * 1/s

    (x, y_min, y_max)
end

function load_sun_nuclear_N13()
    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "Sun-nuclear-N13.dat"
    
    out = readdlm( fpath, '\n', skipstart=1 )
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out) ])
    out = parse.( Float64, out )

    x     = out[(eachindex(out) .% 3 .== 1)] * eV
    y_min = out[(eachindex(out) .% 3 .== 2)] * 1/eV * 1/cm^2 * 1/s
    y_max = out[(eachindex(out) .% 3 .== 0)] * 1/eV * 1/cm^2 * 1/s

    (x, y_min, y_max)
end

function load_sun_nuclear_O15()
    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "Sun-nuclear-O15.dat"
    
    out = readdlm( fpath, '\n', skipstart=1 )
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out) ])
    out = parse.( Float64, out )

    x     = out[(eachindex(out) .% 3 .== 1)] * eV
    y_min = out[(eachindex(out) .% 3 .== 2)] * 1/eV * 1/cm^2 * 1/s
    y_max = out[(eachindex(out) .% 3 .== 0)] * 1/eV * 1/cm^2 * 1/s

    (x, y_min, y_max)
end


# ===========================

function load_flux_geo()

    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "Geoneutrinos.dat"
    
    out = readdlm( fpath, '\n', skipstart=1 )
    lastv = out[end]
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out[1:end-1]) ])
    out = parse.( Float64, out )
    pushfirst!( out, 1.225e5 )
    push!( out, lastv )

    iseven = (eachindex(out) .% 2 .== 0)

    x = out[.! iseven] * eV
    y = out[iseven] * 1/eV * 1/cm^2 * 1/s
    (x, y)
end

# ===========================

function load_flux_DSNB()
    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "DSNB.dat"
    
    out = readdlm( fpath, '\n', skipstart=1 )
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out)[1:end] ])
    out = parse.( Float64, out )

    x = out[(eachindex(out) .% 5 .== 1)] * eV
    y_nu_min = out[(eachindex(out) .% 5 .== 2)] * 1/eV * 1/cm^2 * 1/s
    y_nu_max = out[(eachindex(out) .% 5 .== 3)] * 1/eV * 1/cm^2 * 1/s
    y_anu_min = out[(eachindex(out) .% 5 .== 4)] * 1/eV * 1/cm^2 * 1/s
    y_anu_max = out[(eachindex(out) .% 5 .== 0)] * 1/eV * 1/cm^2 * 1/s

    x, y_nu_min, y_nu_max, y_anu_min, y_anu_max
end

# ===========================

function load_flux_atmospheric()
    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "Atmospheric.dat"
    
    out = readdlm( fpath, '\n', skipstart=1 )
    lastv = out[end,1]
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out)[1:end-1] ])
    out = parse.( Float64, out )
    push!( out, lastv )

    x = out[(eachindex(out) .% 3 .== 1)] * eV
    y_nu = out[(eachindex(out) .% 3 .== 2)] * 1/eV * 1/cm^2 * 1/s
    y_anu = out[(eachindex(out) .% 3 .== 0)] * 1/eV * 1/cm^2 * 1/s
    x, y_nu, y_anu
end

# ===========================

function load_flux_cosmogenic()
    ref_path = proj_dir * "data_flux/guns_tables/"
    fpath = ref_path * "Cosmogenic.dat"
    
    out = readdlm( fpath, '\n', skipstart=1 )
    out = reduce(vcat, [ split(r[1]) for r in eachrow(out)[1:end] ])
    out = parse.( Float64, out )

    x = out[(eachindex(out) .% 3 .== 1)] * eV
    y_nu_He = out[(eachindex(out) .% 3 .== 2)] * 1e-30/(eV * cm^2 * s)
    y_nu_Fe = out[(eachindex(out) .% 3 .== 0)] * 1e-30/(eV * cm^2 * s)
    (x, y_nu_He, y_nu_Fe)
end
